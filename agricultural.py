"""Shared PLINK settings and phenotype preflight for diploid GWAS."""
from argparse import ArgumentParser, Namespace
from collections.abc import Sequence
import math
from pathlib import Path

from audit import numeric_value, sample_table
from phenotype import fam_phenotypes

PhenotypeRow = tuple[tuple[str, str], float | None]


def add_options(parser: ArgumentParser) -> None:
    """Register the shared chromosome, QC and LD options."""
    parser.add_argument("--profile", choices=["legacy", "agriculture"], default="legacy")
    parser.add_argument("--chr-set", type=int, help="Number of diploid autosomes")
    parser.add_argument("--allow-extra-chr", action="store_true")
    parser.add_argument("--geno", type=float, default=.02)
    parser.add_argument("--mind", type=float, default=.02)
    parser.add_argument("--maf", type=float, default=.05)
    parser.add_argument("--hwe", type=float, help="HWE cutoff; 0 disables filtering")
    parser.add_argument("--relatedness", choices=["keep", "prune"])
    parser.add_argument("--ld-window", type=int, default=50, help="LD window in variants")
    parser.add_argument("--ld-step", type=int, default=5, help="LD step in variants")
    parser.add_argument("--ld-r2", type=float, default=.2)


def external_phenotypes(args: Namespace) -> list[PhenotypeRow] | None:
    """Align a selected phenotype column to FAM order before creating output."""
    pheno = getattr(args, "pheno", None)
    trait = getattr(args, "trait", None)
    if bool(pheno) != bool(trait):
        raise ValueError("--pheno and --trait must be supplied together")
    if not pheno:
        return None
    table = sample_table(pheno, [trait])
    rows = []
    with Path(str(args.bfile) + ".fam").open(encoding="utf-8") as stream:
        for line in stream:
            if line.strip():
                key = tuple(line.split()[:2])
                value = numeric_value(table[key][0], allow_plink_minus9=True) if key in table else None
                if value is not None and not math.isfinite(value):
                    raise ValueError("Phenotypes must be finite or missing")
                rows.append((key, value))
    return rows


def write_external_phenotypes(rows: Sequence[PhenotypeRow] | None, output: Path) -> list[str]:
    """Write an aligned phenotype table exclusively and return the PLINK arguments."""
    if rows is None:
        return []
    path = output.resolve() / "phenotype.input.tsv"
    with path.open("x", encoding="utf-8") as stream:
        stream.write("FID\tIID\ttrait\n")
        for (fid, iid), value in rows:
            stream.write(f"{fid}\t{iid}\t{value if value is not None else '-9'}\n")
    return ["--pheno", str(path), "--pheno-name", "trait", "--allow-no-sex"]


def configure(args: Namespace) -> dict[str, str | list[str] | bool]:
    """Validate shared settings and build the chromosome, filter, QC and LD flags."""
    agriculture = getattr(args, "profile", "legacy") == "agriculture"
    chromosome_count = getattr(args, "chr_set", None)
    if chromosome_count is not None and not 1 <= chromosome_count <= 95:
        raise ValueError("--chr-set must be between 1 and 95")
    if agriculture and chromosome_count is None:
        raise ValueError("--profile agriculture requires --chr-set for the study species")
    chromosomes = []
    if chromosome_count is not None:
        chromosomes = ["--chr-set", str(chromosome_count), "no-x", "no-y", "no-xy", "no-mt"]
    if getattr(args, "allow_extra_chr", False):
        chromosomes.append("--allow-extra-chr")
    qc = []
    for name, default, upper in (("geno", .02, 1), ("mind", .02, 1), ("maf", .05, .5)):
        value = getattr(args, name, default)
        if not math.isfinite(value) or not 0 <= value <= upper:
            raise ValueError(f"--{name} must be between 0 and {upper}")
        qc.extend(["--" + name, str(value)])
    hwe = getattr(args, "hwe", None)
    if hwe is None and not agriculture and getattr(args, "backend", "plink") != "gemma":
        hwe = 1e-6
    if hwe is not None:
        if not math.isfinite(hwe) or not 0 <= hwe <= 1:
            raise ValueError("--hwe must be between 0 and 1")
        if hwe > 0:
            qc.extend(["--hwe", str(hwe)])
    relatedness = getattr(args, "relatedness", None) or ("keep" if agriculture else "prune")
    window, step = getattr(args, "ld_window", 50), getattr(args, "ld_step", 5)
    r2 = getattr(args, "ld_r2", .2)
    if window < 2 or step < 1 or step > window or not math.isfinite(r2) or not 0 < r2 < 1:
        raise ValueError("LD needs window >= 2, 1 <= step <= window and 0 < r2 < 1")
    if getattr(args, "backend", "plink") == "gemma":
        if getattr(args, "relatedness", None) == "prune":
            raise ValueError("GEMMA models kinship with all QC samples; use --relatedness keep")
        relatedness = "keep"
    return dict(profile=getattr(args, "profile", "legacy"), chromosome_args=chromosomes,
                filter_args=[] if agriculture or getattr(args, "backend", "plink") == "gemma" else ["--autosome"],
                qc_args=qc, relatedness=relatedness,
                ld_args=["--indep-pairwise", str(window), str(step), str(r2)],
                kinship_model=getattr(args, "backend", "plink") == "gemma")


def check_phenotype(
    path: Path, model: str, pcs: int, rows: Sequence[PhenotypeRow] | None = None
) -> dict[str, int | str]:
    """Validate phenotype variation and complete sample size for the selected model."""
    rows = fam_phenotypes(path) if rows is None else rows
    values = [value for _, value in rows if value is not None]
    if model == "logistic":
        values = [value for value in values if value != 0]
        if set(values) != {1, 2}:
            raise ValueError("Logistic regression requires both phenotype classes 1 and 2")
    if len(values) <= pcs + 2 or len(set(values)) < 2:
        raise ValueError("A varying phenotype and complete N > covariates + 2 are required")
    return dict(complete_samples=len(values), model=model)
