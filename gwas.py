"""Small PLINK 1.9 GWAS driver. Python 3.8+; no third-party modules."""
from decimal import Decimal, InvalidOperation
import argparse
import json
import heapq
import math
import re
from collections import deque
import shutil
import subprocess
import sys
from pathlib import Path

DEFAULT_THRESHOLD = 5e-8


def inspect(prefix):
    for ext in (".bed", ".bim", ".fam"):
        if not Path(str(prefix) + ext).is_file():
            raise ValueError(f"Missing {prefix}{ext}")
    ids = set()
    with open(str(prefix) + ".fam") as f:
        for line in f:
            row = line.split()
            if not row:
                continue
            if len(row) != 6 or tuple(row[:2]) in ids:
                raise ValueError("Invalid FAM row or duplicate FID/IID")
            ids.add(tuple(row[:2]))
    bim = Path(str(prefix) + ".bim")
    variants = 0
    variant_ids = set()
    with bim.open(encoding="utf-8-sig") as f:
        for line_no, line in enumerate(f, 1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 6:
                raise ValueError(f"{bim}:{line_no}: expected six BIM fields")
            try:
                distance = float(fields[2])
            except ValueError:
                raise ValueError(f"{bim}:{line_no}: invalid genetic distance") from None
            if not math.isfinite(distance):
                raise ValueError(f"{bim}:{line_no}: invalid genetic distance")
            if not re.fullmatch(r"[+-]?[0-9]+", fields[3]):
                raise ValueError(f"{bim}:{line_no}: invalid base-pair coordinate")
            variant_id = fields[1]
            if variant_id in variant_ids:
                raise ValueError(f"{bim}:{line_no}: duplicate variant ID {variant_id!r}")
            variant_ids.add(variant_id)
            variants += 1
    bed = Path(str(prefix) + ".bed")
    with bed.open("rb") as f:
        if f.read(3) != bytes([108, 27, 1]):
            raise ValueError("Expected SNP-major PLINK BED")
    if not ids or not variants or bed.stat().st_size != 3 + ((len(ids)+3)//4)*variants:
        raise ValueError("Empty or inconsistent genotype files")
    return len(ids), variants


class AssociationHeader(list):
    source_format = "plink"


def association_header(stream):
    header = AssociationHeader(stream.readline().split())
    if len(header) != len(set(header)):
        raise ValueError("Duplicate association column names")
    if {"chr", "rs", "ps", "p_wald"}.issubset(header):
        mapping = {"chr": "CHR", "rs": "SNP", "ps": "BP", "p_wald": "P",
                   "beta": "BETA", "se": "SE", "allele1": "A1", "allele0": "A0"}
        header = AssociationHeader([mapping.get(field, field) for field in header] + ["TEST"])
        header.source_format = "gemma_wald"
        if len(set(header)) != len(header):
            raise ValueError("Ambiguous GEMMA association columns")
    if not {"TEST", "P"}.issubset(header):
        raise ValueError("Association table needs TEST and P columns")
    return header


def additive_records(stream, header, exact=False, seen=None):
    """Yield validated ADD rows and P values, retaining missing tests as None."""
    if seen is None:
        seen = {}
    identity = [field for field in ("CHR", "BP", "SNP", "TEST") if field in header]
    for number, line in enumerate(stream, 2):
        fields = line.split()
        if not fields:
            continue
        if getattr(header, "source_format", "plink") == "gemma_wald":
            fields.append("ADD")
        if len(fields) != len(header):
            raise ValueError(f"Invalid association row at line {number}")
        row = dict(zip(header, fields))
        if row["TEST"] != "ADD":
            continue
        if "BP" in row:
            try:
                bp = int(row["BP"])
            except ValueError:
                raise ValueError(f"Invalid BP at line {number}") from None
            if bp < 0:
                raise ValueError(f"Invalid BP at line {number}")
        if "SNP" in row or {"CHR", "BP"}.issubset(header):
            key = tuple(str(bp) if field == "BP" else row[field] for field in identity)
            if key in seen:
                raise ValueError(f"Duplicate association record at line {number}; "
                                 f"first occurrence at line {seen[key]}")
            seen[key] = number
        if row["P"].upper() in {"NA", "NAN", "."}:
            yield row, None
            continue
        try:
            value = Decimal(row["P"])
        except InvalidOperation:
            raise ValueError(f"Invalid P value at line {number}") from None
        if not value.is_finite() or not 0 <= value <= 1:
            raise ValueError(f"Invalid P value at line {number}")
        if getattr(header, "source_format", "plink") == "gemma_wald":
            for field in ("BETA", "SE"):
                if field in row:
                    try:
                        estimate = float(row[field])
                    except ValueError:
                        raise ValueError(f"Invalid GEMMA {field} at line {number}") from None
                    if not math.isfinite(estimate) or (field == "SE" and estimate <= 0):
                        raise ValueError(f"Invalid GEMMA {field}")
        yield row, value if exact else float(value)


def summarize_association(path, threshold):
    hits = 0
    with path.open(encoding="utf-8-sig") as stream:
        header = association_header(stream)
        def additive_rows():
            nonlocal hits
            for row, value in additive_records(stream, header, exact=True):
                if value is None:
                    continue
                hits += value < Decimal(str(threshold))
                yield value, [row[field] for field in header]

        ranked = [row for _, row in heapq.nsmallest(20, additive_rows(), key=lambda item: item[0])]
    if not ranked:
        raise ValueError("No valid additive tests; inspect phenotype and association.log")
    return header, ranked, hits


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plink", default="plink", help="PLINK 1.9 executable")
    p.add_argument("--json", action="store_true", help="Output a JSON report")
    sub = p.add_subparsers(dest="command", required=True)
    sub.add_parser("check").add_argument("--bfile", required=True)
    for name in ("demo", "run"):
        s = sub.add_parser(name)
        s.add_argument("--out", required=True, type=Path, help="New output directory")
        s.add_argument("--model", choices=["linear", "logistic"], default=None)
        from agricultural import add_options
        add_options(s)
        s.add_argument("--alpha", type=float, default=.05)
        s.add_argument("--pcs", type=int, default=10)
        s.add_argument("--threshold", type=float, default=DEFAULT_THRESHOLD,
                       help="Count additive tests with P below this value (default: %(default)g)")
        if name == "run":
            s.add_argument("--bfile", required=True, help="BED/BIM/FAM prefix; phenotype in FAM column 6")
            s.add_argument("--covar", type=Path)
            s.add_argument("--covar-cols", nargs="+")
            s.add_argument("--pheno", type=Path)
            s.add_argument("--trait", help="Named column in the FID/IID phenotype table")
            s.add_argument("--transform", choices=["none", "int"], default="none")
            s.add_argument("--backend", choices=["plink", "gemma"], default="plink")
            s.add_argument("--gemma", default="gemma")
            s.add_argument("--threads", type=int)
    from cluster import add_slurm_parser
    add_slurm_parser(sub)
    for command in sub.choices.values():
        command.add_argument("--json", action="store_true", default=argparse.SUPPRESS,
                             help="Output a JSON report")
    args = p.parse_args()
    if hasattr(args, "model") and args.model is None:
        args.model = "linear" if args.profile == "agriculture" else "logistic"
    return args


def main(report, args=None):
    a = args if args is not None else parse_args()
    if a.command == "slurm":
        from cluster import generate_slurm
        report.update(generate_slurm(a))
        return
    transform = getattr(a, "transform", "none")
    if transform == "int" and a.model != "linear":
        raise ValueError("--transform int requires --model linear")
    if getattr(a, "backend", "plink") == "gemma" and a.model != "linear":
        raise ValueError("GEMMA LMM requires --model linear")
    if getattr(a, "threads", None) is not None and a.threads < 1:
        raise ValueError("--threads must be positive")
    if a.command == "check":
        report["counts"]["input"] = dict(zip(("samples","variants"), inspect(a.bfile)))
        return
    if a.pcs < 1:
        raise ValueError("--pcs must be positive")
    if not 0 < a.threshold <= 1:
        raise ValueError("--threshold must be in (0, 1]")
    from agricultural import configure, check_phenotype, external_phenotypes, write_external_phenotypes
    settings = configure(a)
    if not 0 < a.alpha < 1:
        raise ValueError("--alpha must be between 0 and 1")
    import covariates
    covariate_table = covariates.load(a)
    report["analysis_settings"] = settings
    report["threshold"] = a.threshold
    report["transform"] = dict(method=transform, enabled=transform != "none")
    report["backend"] = getattr(a, "backend", "plink")
    exe = a.plink if Path(a.plink).is_file() else shutil.which(a.plink)
    if not exe:
        raise ValueError("PLINK 1.9 missing; supply --plink PATH before the subcommand")
    exe = str(Path(exe).resolve())
    version = subprocess.check_output([exe, "--version"], stderr=subprocess.STDOUT, text=True, errors="replace")
    if "PLINK v1.9" not in version:
        raise ValueError("Requires PLINK 1.9")
    phenotype_rows = None
    if a.command == "run":
        source = str(Path(a.bfile).resolve())
        counts = inspect(source)
        phenotype_rows = external_phenotypes(a)
        checked_rows = phenotype_rows
        if covariate_table is not None:
            from phenotype import fam_phenotypes
            checked_rows = [(key, value) for key, value in
                            (phenotype_rows if phenotype_rows is not None else fam_phenotypes(Path(source + ".fam")))
                            if key in covariate_table]
        report["phenotype_preflight"] = check_phenotype(
            Path(source + ".fam"), a.model, a.pcs + len(getattr(a, "covar_cols", None) or []), checked_rows)
    if getattr(a, "backend", "plink") == "gemma":
        from gemma_backend import run_gemma
        run_gemma(a, report, exe, version)
        return
    a.out.mkdir(parents=True, exist_ok=False)
    (a.out/"version.txt").write_text(version)
    input_phenotype_args = write_external_phenotypes(phenotype_rows, a.out)

    def run(*args):
        stage = args[args.index("--out")+1]
        report["failed_step"] = stage
        log = a.out/(stage+".log")
        report["artifacts"]["current_log"] = str(log.resolve())
        with (a.out/(stage+".console")).open("wb") as console:
            thread_args = ["--threads", str(a.threads)] if getattr(a, "threads", None) else []
            proc = subprocess.run([exe, *settings["chromosome_args"], *thread_args, *args], cwd=a.out, stdout=console, stderr=subprocess.STDOUT)
        if proc.returncode:
            details = []
            for file in (a.out/(stage+".console"), log):
                if file.exists():
                    with file.open(errors="replace") as stream:
                        details.extend(deque(stream, maxlen=20))
            raise ValueError(f"PLINK exit {proc.returncode}\n" + "".join(details))

    def record(stage, counts):
        report["counts"][stage] = dict(zip(("samples", "variants"), counts))
        with (a.out/"counts.tsv").open("w") as out:
            out.write("stage\tsamples\tvariants\n")
            for name, row in report["counts"].items():
                out.write(f"{name}\t{row['samples']}\t{row['variants']}\n")

    if a.command == "demo":
        args = ["--dummy", "240", "1200"]
        if a.model == "linear":
            args.append("scalar-pheno")
        run(*args, "--seed", "251", "--make-bed", "--out", "demo")
        source = "demo"
        counts = inspect(a.out/source)
    keep_args = covariates.keep_samples(
        covariate_table, Path(source + ".fam"), a.out, report) if a.command == "run" else []
    record("input", counts)
    run("--bfile", source, *input_phenotype_args, "--missing", "--out", "baseline")
    run("--bfile", source, *input_phenotype_args, *keep_args, *settings["filter_args"], "--geno", str(max(.2, a.geno)), "--mind", str(max(.2, a.mind)),
        "--make-bed", "--out", "loose")
    record("loose", inspect(a.out/"loose"))
    run("--bfile", "loose", *settings["qc_args"], "--make-bed", "--out", "qc")
    record("strict", inspect(a.out/"qc"))
    run("--bfile", "qc", *settings["ld_args"], "--out", "ld")
    removed = set()
    if settings["relatedness"] == "prune":
        run("--bfile","qc","--extract","ld.prune.in","--genome","--min","0.1875","--out","related")
        with (a.out/"related.genome").open() as pairs:
            header = pairs.readline().split()
            for line in pairs:
                row = dict(zip(header,line.split()))
                one, two = (row["FID1"],row["IID1"]), (row["FID2"],row["IID2"])
                if float(row["PI_HAT"]) > 0.1875 and not removed.intersection((one,two)):
                    removed.add(two)
    remove_args = []
    if removed:
        (a.out/"removed.tsv").write_text("".join(f"{f}\t{i}\n" for f,i in sorted(removed)))
        remove_args = ["--remove","removed.tsv"]
    retained = "unrelated" if settings["relatedness"] == "prune" else "retained"
    run("--bfile","qc",*remove_args,"--make-bed","--out",retained)
    record(retained,inspect(a.out/retained))
    run("--bfile",retained,"--extract","ld.prune.in","--pca",str(a.pcs),"--out","structure")
    with (a.out/"structure.eigenvec").open() as f:
        first = f.readline().split()
        if len(first) != a.pcs+2:
            raise ValueError("Unexpected number of PCs; inspect structure.log")
        n = 1 + sum(1 for _ in f)
    record("pca",(n,len((a.out/"ld.prune.in").read_text().splitlines())))
    report["phenotype_post_qc"] = check_phenotype(a.out/(retained+".fam"), a.model, a.pcs)
    phenotype_args = []
    if transform == "int":
        from phenotype import write_int
        report["transform"] = write_int(a.out/(retained+".fam"), a.out/"phenotype.int.tsv")
        phenotype_args = ["--pheno", "phenotype.int.tsv", "--pheno-name", "INT"]
    covar_path = "structure.eigenvec"
    if covariate_table is not None:
        covar_path = covariates.write_plink(a, a.out/(retained+".fam"),
                                            a.out/"structure.eigenvec", covariate_table, a.out).name
        report["artifacts"]["covariates"] = str((a.out/covar_path).resolve())
    run("--bfile",retained,*phenotype_args,"--covar",covar_path,"--allow-no-sex",
        "--"+a.model,"hide-covar","--adjust","--out","association")
    logtext = (a.out/"association.log").read_text(errors="replace")
    match = re.search(r"lambda[^=\n]*=\s*([\d.eE+-]+)",logtext,re.I)
    if match:
        report["lambda_gc"] = float(match.group(1).rstrip("."))
    result = a.out/("association.assoc."+a.model)
    from multiple_testing import adjust
    report["multiple_testing"] = adjust(result, a.out/"association.corrected.tsv", a.alpha)
    report["artifacts"]["corrected"] = report["multiple_testing"]["output"]
    header, ranked, hits = summarize_association(result, a.threshold)
    (a.out/"top20.tsv").write_text("\n".join("\t".join(r) for r in [header,*ranked])+"\n")
    report["top_hit"] = dict(zip(header, ranked[0]))
    report["genome_wide_sig_hits"] = hits
    for key,file in (("top20","top20.tsv"),("counts","counts.tsv"),("association",result.name)):
        report["artifacts"][key] = str((a.out/file).resolve())


if __name__ == "__main__":
    report = dict(status="success", failed_step="preflight", error_detail=None,
                  genome_wide_sig_hits=None, lambda_gc=None, counts={}, top_hit=None, artifacts={})
    args = parse_args()
    try:
        main(report, args)
        report["failed_step"] = None
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        report.update(status="error", error_detail=str(error))
    if args.json:
        print(json.dumps(report, ensure_ascii=True, allow_nan=False))
    elif report["error_detail"]:
        print(report["failed_step"], report["error_detail"], file=sys.stderr)
    elif args.command == "slurm":
        print("Generated:", report["sbatch"])
    else:
        print("Counts:", report["counts"], "Results:", report["artifacts"].get("top20",""))
    sys.exit(int(report["status"] == "error"))
