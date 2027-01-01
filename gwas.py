"""Small PLINK 1.9 GWAS driver. Python 3.10+."""
import argparse
import json
import re
from collections import deque
from collections.abc import Sequence
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Callable

import covariates
from agricultural import (
    add_options,
    check_phenotype,
    configure,
    external_phenotypes,
    write_external_phenotypes,
)
from cluster import add_slurm_parser, generate_slurm
from gemma_backend import run_gemma
from io_utils import (
    DEFAULT_THRESHOLD as DEFAULT_THRESHOLD,
    AssociationHeader as AssociationHeader,
    additive_records as additive_records,
    association_header as association_header,
    file_sha256,
    inspect as inspect,
    summarize_association as summarize_association,
)
from multiple_testing import adjust
from phenotype import fam_phenotypes, write_int


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """Parse CLI options and apply the selected profile defaults."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plink", default="plink", help="PLINK 1.9 executable")
    p.add_argument("--json", action="store_true", help="Output a JSON report")
    sub = p.add_subparsers(dest="command", required=True)
    sub.add_parser("check").add_argument("--bfile", required=True)
    for name in ("demo", "run"):
        s = sub.add_parser(name)
        s.add_argument("--out", required=True, type=Path, help="New output directory")
        s.add_argument("--model", choices=["linear", "logistic"], default=None)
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
    add_slurm_parser(sub)
    for command in sub.choices.values():
        command.add_argument("--json", action="store_true", default=argparse.SUPPRESS,
                             help="Output a JSON report")
    args = p.parse_args(argv)
    if hasattr(args, "model") and args.model is None:
        args.model = "linear" if args.profile == "agriculture" else "logistic"
    return args


def _execute(a: argparse.Namespace, report: dict[str, Any]) -> None:
    if a.command == "slurm":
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
    settings = configure(a)
    if not 0 < a.alpha < 1:
        raise ValueError("--alpha must be between 0 and 1")
    report["analysis_settings"] = settings
    report["threshold"] = a.threshold
    report["transform"] = dict(method=transform, enabled=transform != "none")
    report["backend"] = getattr(a, "backend", "plink")
    exe, version = _plink_version(a.plink)
    report["plink_version"] = version.strip()
    if a.command == "run":
        report["input_sha256"] = _input_hashes(a, Path(a.bfile).resolve())
    covariate_table = covariates.load(a)
    source, counts, phenotype_rows = _input_preflight(a, report, covariate_table)
    if getattr(a, "backend", "plink") == "gemma":
        run_gemma(a, report, exe, version)
    else:
        _run_plink(a, report, exe, version, settings, source, counts, phenotype_rows, covariate_table)
    report["failed_step"] = "provenance"
    source_path = Path(source) if a.command == "run" else a.out / "demo"
    if _input_hashes(a, source_path) != report["input_sha256"]:
        raise ValueError("Genotype, phenotype or covariate inputs changed during analysis")
    report["artifact_sha256"] = {name: file_sha256(report["artifacts"][name])
                                 for name in ("association", "corrected", "kinship", "covariates")
                                 if name in report["artifacts"]}
    report["result_sha256"] = report["artifact_sha256"]["association"]


def _input_hashes(args, prefix):
    paths = {name: str(prefix) + "." + name for name in ("bed", "bim", "fam")}
    paths.update({name: getattr(args, name, None) for name in ("pheno", "covar")})
    return {name: file_sha256(path) for name, path in paths.items() if path is not None}


def _plink_version(plink: str) -> tuple[str, str]:
    exe = plink if Path(plink).is_file() else shutil.which(plink)
    if not exe:
        raise ValueError("PLINK 1.9 missing; supply --plink PATH before the subcommand")
    exe = str(Path(exe).resolve())
    version = subprocess.check_output([exe, "--version"], stderr=subprocess.STDOUT, text=True, errors="replace")
    if "PLINK v1.9" not in version:
        raise ValueError("Requires PLINK 1.9")
    return exe, version


def _input_preflight(a, report, covariate_table):
    source, counts, phenotype_rows = "", (0, 0), None
    if a.command == "run":
        source = str(Path(a.bfile).resolve())
        counts = inspect(source)
        phenotype_rows = external_phenotypes(a)
        checked_rows = phenotype_rows
        if covariate_table is not None:
            checked_rows = [(key, value) for key, value in
                            (phenotype_rows if phenotype_rows is not None else fam_phenotypes(Path(source + ".fam")))
                            if key in covariate_table]
        report["phenotype_preflight"] = check_phenotype(
            Path(source + ".fam"), a.model, a.pcs + len(getattr(a, "covar_cols", None) or []), checked_rows)
    return source, counts, phenotype_rows


def _run_plink(a, report, exe, version, settings, source, counts, phenotype_rows, covariate_table):
    a.out.mkdir(parents=True, exist_ok=False)
    (a.out/"version.txt").write_text(version, encoding="utf-8")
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
                    with file.open(encoding="utf-8", errors="replace") as stream:
                        details.extend(deque(stream, maxlen=20))
            raise ValueError(f"PLINK exit {proc.returncode}\n" + "".join(details))

    def record(stage, counts):
        report["counts"][stage] = dict(zip(("samples", "variants"), counts))
        with (a.out/"counts.tsv").open("w", encoding="utf-8") as out:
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
        report["input_sha256"] = _input_hashes(a, a.out/source)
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
    retained, remove_args = _relatedness_filter(a.out, settings["relatedness"], run)
    run("--bfile","qc",*remove_args,"--make-bed","--out",retained)
    record(retained,inspect(a.out/retained))
    run("--bfile",retained,"--extract","ld.prune.in","--pca",str(a.pcs),"--out","structure")
    with (a.out/"structure.eigenvec").open(encoding="utf-8") as f:
        first = f.readline().split()
        if len(first) != a.pcs+2:
            raise ValueError("Unexpected number of PCs; inspect structure.log")
        n = 1 + sum(1 for _ in f)
    record("pca",(n,len((a.out/"ld.prune.in").read_text(encoding="utf-8").splitlines())))
    retained_fam = a.out / (retained + ".fam")
    eigenvec = a.out / "structure.eigenvec"
    n_covariates = a.pcs + len(getattr(a, "covar_cols", None) or [])
    report["phenotype_post_qc"] = check_phenotype(retained_fam, a.model, n_covariates)
    phenotype_args = []
    if getattr(a, "transform", "none") == "int":
        report["transform"] = write_int(a.out/(retained+".fam"), a.out/"phenotype.int.tsv")
        phenotype_args = ["--pheno", "phenotype.int.tsv", "--pheno-name", "INT"]
    covar_path = "structure.eigenvec"
    if covariate_table is not None:
        covar_path = covariates.write_plink(a, retained_fam, eigenvec, covariate_table, a.out).name
        report["artifacts"]["covariates"] = str((a.out/covar_path).resolve())
    else:
        covariates.design(a, retained_fam, eigenvec, None)
        report["artifacts"]["covariates"] = str(eigenvec.resolve())
    run("--bfile",retained,*phenotype_args,"--covar",covar_path,"--allow-no-sex",
        "--"+a.model,"hide-covar","--adjust","--out","association")
    _summarize_plink(a, report)


def _summarize_plink(a: argparse.Namespace, report: dict[str, Any]) -> None:
    logtext = (a.out/"association.log").read_text(encoding="utf-8", errors="replace")
    match = re.search(r"lambda[^=\n]*=\s*([\d.eE+-]+)",logtext,re.I)
    if match:
        report["lambda_gc"] = float(match.group(1).rstrip("."))
    result = a.out/("association.assoc."+a.model)
    report["multiple_testing"] = adjust(result, a.out/"association.corrected.tsv", a.alpha)
    report["artifacts"]["corrected"] = report["multiple_testing"]["output"]
    header, ranked, hits = summarize_association(result, a.threshold)
    (a.out/"top20.tsv").write_text("\n".join("\t".join(r) for r in [header,*ranked])+"\n", encoding="utf-8")
    report["top_hit"] = dict(zip(header, ranked[0]))
    report["genome_wide_sig_hits"] = hits
    for key,file in (("top20","top20.tsv"),("counts","counts.tsv"),("association",result.name)):
        report["artifacts"][key] = str((a.out/file).resolve())


def _relatedness_filter(
    out: Path, relatedness: str, run: Callable[..., None]
) -> tuple[str, list[str]]:
    removed = set()
    if relatedness == "prune":
        run("--bfile","qc","--extract","ld.prune.in","--genome","--min","0.1875","--out","related")
        with (out/"related.genome").open(encoding="utf-8") as pairs:
            header = pairs.readline().split()
            for line in pairs:
                row = dict(zip(header,line.split()))
                one, two = (row["FID1"],row["IID1"]), (row["FID2"],row["IID2"])
                if float(row["PI_HAT"]) > 0.1875 and not removed.intersection((one,two)):
                    removed.add(two)
    remove_args = []
    if removed:
        (out/"removed.tsv").write_text("".join(f"{f}\t{i}\n" for f,i in sorted(removed)), encoding="utf-8")
        remove_args = ["--remove","removed.tsv"]
    retained = "unrelated" if relatedness == "prune" else "retained"
    return retained, remove_args


def _new_report() -> dict[str, Any]:
    return dict(status="success", failed_step="preflight", error_detail=None,
                  genome_wide_sig_hits=None, lambda_gc=None, counts={}, top_hit=None, artifacts={})


def execute(args: argparse.Namespace, *, report: dict[str, Any] | None = None) -> dict[str, Any]:
    """Run parsed GWAS options and return a report, raising on invalid input or execution failure.

    Supply a report initialized by the caller to retain stage diagnostics on errors.
    """
    if report is None:
        report = _new_report()
    try:
        _execute(args, report)
    except (OSError, subprocess.CalledProcessError) as error:
        raise RuntimeError(str(error)) from error
    report["failed_step"] = None
    return report


def main(report: dict[str, Any] | None = None, args: argparse.Namespace | None = None) -> int | None:
    """Run the CLI or populate a caller's report through the legacy Python interface."""
    if report is not None:
        _execute(args if args is not None else parse_args(), report)
        return None
    report = _new_report()
    args = args if args is not None else parse_args()
    try:
        execute(args, report=report)
    except (ValueError, RuntimeError) as error:
        report.update(status="error", error_detail=str(error))
    if args.json:
        print(json.dumps(report, ensure_ascii=True, allow_nan=False))
    elif report["error_detail"]:
        print(report["failed_step"], report["error_detail"], file=sys.stderr)
    elif args.command == "slurm":
        print("Generated:", report["sbatch"])
    else:
        print("Counts:", report["counts"], "Results:", report["artifacts"].get("top20",""))
    return int(report["status"] == "error")


if __name__ == "__main__":
    sys.exit(main())
