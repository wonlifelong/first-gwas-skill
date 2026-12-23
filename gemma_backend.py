"""PLINK QC/PCA followed by a centered GEMMA kinship matrix and Wald LMM."""
from argparse import Namespace
import json
import os
from pathlib import Path
import shutil
import subprocess
from typing import Any

import covariates
from agricultural import configure, external_phenotypes, write_external_phenotypes
from io_utils import inspect, summarize_association
from multiple_testing import adjust
from phenotype import fam_phenotypes, rank_int


def execute_gemma(a: Namespace, plink: str, plink_version: str) -> dict[str, Any]:
    """Run GEMMA with validated PLINK settings and return its analysis report."""
    report = dict(status="success", failed_step="preflight", error_detail=None,
                  counts={}, artifacts={}, top_hit=None, lambda_gc=None,
                  genome_wide_sig_hits=None, backend="gemma", threshold=a.threshold,
                  transform=dict(method=a.transform, enabled=a.transform != "none"))
    run_gemma(a, report, plink, plink_version)
    report["failed_step"] = None
    return report


def run_gemma(a: Namespace, report: dict[str, Any], plink: str, plink_version: str) -> dict[str, Any]:
    """Run QC, kinship and association, updating the supplied report with stage diagnostics."""
    try:
        _run_gemma(a, report, plink, plink_version)
    except (OSError, subprocess.CalledProcessError) as error:
        raise RuntimeError(str(error)) from error
    return report


def _run_gemma(a: Namespace, report: dict[str, Any], plink: str, plink_version: str) -> None:
    a.threads = a.threads or 1
    executable = shutil.which(a.gemma)
    if not executable:
        raise ValueError("GEMMA missing; supply run --gemma PATH")
    executable = str(Path(executable).resolve())
    env = {**os.environ, "OPENBLAS_NUM_THREADS": str(a.threads), "OMP_NUM_THREADS": str(a.threads)}
    a.out.mkdir(parents=True, exist_ok=False)
    out = a.out.resolve()
    (out/"version.txt").write_text(plink_version, encoding="utf-8")
    source = str(Path(a.bfile).resolve())
    a.backend = "gemma"
    settings = configure(a)
    report["analysis_settings"] = settings
    input_phenotype_args = write_external_phenotypes(external_phenotypes(a), out)
    covariate_table = covariates.load(a)
    keep_args = covariates.keep_samples(covariate_table, Path(source+".fam"), out, report)
    commands = []
    def run(stage, command):
        if command[0] == plink:
            command = [plink, *settings["chromosome_args"], *command[1:]]
        report["failed_step"] = stage
        log = out/(stage+".console")
        report["artifacts"]["current_log"] = str(log)
        commands.append(command)
        (out/"commands.json").write_text(json.dumps(commands, indent=2), encoding="utf-8")
        with log.open("w", encoding="utf-8") as stream:
            proc = subprocess.run(command, cwd=out, stdout=stream, stderr=subprocess.STDOUT, env=env)
        if proc.returncode:
            raise ValueError(f"{stage} exited {proc.returncode}; see {log}")
    run("gemma-version", [executable, "-h"])
    qc = str(out/"qc")
    run("qc", [plink, "--bfile", source, *input_phenotype_args, *keep_args, *settings["filter_args"], *settings["qc_args"],
               "--threads", str(a.threads), "--make-bed", "--out", qc])
    counts = inspect(qc)
    report["counts"]["input"] = dict(zip(("samples", "variants"), inspect(source)))
    report["counts"]["qc"] = dict(zip(("samples", "variants"), counts))
    n_covariates = a.pcs + len(getattr(a, "covar_cols", None) or [])
    rows = _prepare_phenotype(out, n_covariates, a.transform, report)
    run("ld", [plink, "--bfile", qc, *settings["ld_args"],
               "--threads", str(a.threads), "--out", str(out/"ld")])
    run("pca", [plink, "--bfile", qc, "--extract", str(out/"ld.prune.in"),
                "--pca", str(a.pcs), "--threads", str(a.threads), "--out", str(out/"structure")])
    _, covar_names, matrix = covariates.design(a, out/"qc.fam", out/"structure.eigenvec", covariate_table)
    covar = out/"gemma.covariates.txt"
    covar.write_text("".join(" ".join(map(str, [1., *matrix[key]]))+"\n" for key, _ in rows), encoding="utf-8")
    report["covariate_columns"] = covar_names
    run("kinship", [executable, "-bfile", qc, "-gk", "1", "-outdir", str(out), "-o", "kinship"])
    kinship = out/"kinship.cXX.txt"
    if not kinship.is_file():
        raise ValueError("GEMMA did not produce a kinship matrix")
    run("association", [executable, "-bfile", qc, "-k", str(kinship), "-c", str(covar),
                        "-lmm", "1", "-outdir", str(out), "-o", "association"])
    _summarize_gemma(out, a, report, kinship, covar)


def _summarize_gemma(out: Path, a: Namespace, report: dict[str, Any], kinship: Path, covar: Path) -> None:
    result = out/"association.assoc.txt"
    report["multiple_testing"] = adjust(result, out/"association.corrected.tsv", getattr(a, "alpha", .05))
    report["artifacts"]["corrected"] = report["multiple_testing"]["output"]
    header, ranked, hits = summarize_association(result, a.threshold)
    (out/"top20.tsv").write_text("\n".join("\t".join(row) for row in [header, *ranked])+"\n", encoding="utf-8")
    (out/"counts.tsv").write_text("stage\tsamples\tvariants\n"+"".join(
        f"{stage}\t{c['samples']}\t{c['variants']}\n" for stage, c in report["counts"].items()), encoding="utf-8")
    report.update(top_hit=dict(zip(header, ranked[0])), genome_wide_sig_hits=hits,
                  model="GEMMA univariate LMM Wald, centered K + intercept + covariates",
                  kinship_method="gk 1; genome-wide (not LOCO)")
    for name, path in (("association", result), ("top20", out/"top20.tsv"),
                       ("counts", out/"counts.tsv"), ("kinship", kinship),
                       ("covariates", covar), ("commands", out/"commands.json")):
        report["artifacts"][name] = str(path)


def _prepare_phenotype(
    out: Path, n_covariates: int, transform: str, report: dict[str, Any]
) -> list[tuple[tuple[str, str], float | None]]:
    # Keep related individuals: their covariance is modeled by K, not removed.
    rows = fam_phenotypes(out/"qc.fam")
    values = [value for _, value in rows]
    valid = [value for value in values if value is not None]
    if len(valid) <= n_covariates + 2 or len(set(valid)) < 2:
        raise ValueError("GEMMA needs a varying phenotype and complete N > covariates + 2")
    if transform == "int":
        values = rank_int(values)
    # GEMMA reads FAM phenotype in binary input mode. Copy only the FAM metadata
    # after QC; the user's original genotype and phenotype files are untouched.
    fam_lines = (out/"qc.fam").read_text(encoding="utf-8").splitlines()
    output_lines = []
    for line, value in zip((line for line in fam_lines if line.strip()), values):
        fields = line.split()
        fields[5] = str(value) if value is not None else "-9"
        output_lines.append(" ".join(fields))
    (out/"qc.fam").write_text("\n".join(output_lines)+"\n", encoding="utf-8")
    with (out/"phenotype.tsv").open("x", encoding="utf-8") as stream:
        stream.write("FID\tIID\ttrait\n")
        for (key, _), value in zip(rows, values):
            stream.write("\t".join([*key, str(value) if value is not None else "NA"])+"\n")
    report["transform"].update(valid_n=len(valid), phenotype_file=str(out/"phenotype.tsv"))
    if transform == "int":
        report["transform"].update(formula="Blom (rank-3/8)/(n+1/4)", ties="average")
    return rows
