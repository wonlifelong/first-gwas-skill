"""PLINK QC/PCA followed by a centered GEMMA kinship matrix and Wald LMM."""
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

from phenotype import fam_phenotypes, rank_int


def run_gemma(a, report, plink, plink_version):
    from gwas import inspect, summarize_association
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
    from agricultural import configure, external_phenotypes, write_external_phenotypes
    a.backend = "gemma"
    settings = configure(a)
    report["analysis_settings"] = settings
    input_phenotype_args = write_external_phenotypes(external_phenotypes(a), out)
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
    run("qc", [plink, "--bfile", source, *input_phenotype_args, *settings["filter_args"], *settings["qc_args"],
               "--threads", str(a.threads), "--make-bed", "--out", qc])
    counts = inspect(qc)
    report["counts"]["input"] = dict(zip(("samples", "variants"), inspect(source)))
    report["counts"]["qc"] = dict(zip(("samples", "variants"), counts))
    # Keep related individuals: their covariance is modeled by K, not removed.
    rows = fam_phenotypes(out/"qc.fam")
    values = [value for _, value in rows]
    valid = [value for value in values if value is not None]
    if len(valid) <= a.pcs+2 or len(set(valid)) < 2:
        raise ValueError("GEMMA needs a varying phenotype and complete N > PCs + 2")
    if a.transform == "int":
        values = rank_int(values)
    # GEMMA reads FAM phenotype in binary input mode. Copy only the FAM metadata
    # after QC; the user's original genotype and phenotype files are untouched.
    fam_lines = (out/"qc.fam").read_text().splitlines()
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
    if a.transform == "int":
        report["transform"].update(formula="Blom (rank-3/8)/(n+1/4)", ties="average")
    run("ld", [plink, "--bfile", qc, *settings["ld_args"], "--out", str(out/"ld")])
    run("pca", [plink, "--bfile", qc, "--extract", str(out/"ld.prune.in"),
                "--pca", str(a.pcs), "--out", str(out/"structure")])
    pcs = {}
    for line in (out/"structure.eigenvec").read_text().splitlines():
        fields = line.split()
        if len(fields) != a.pcs+2 or tuple(fields[:2]) in pcs:
            raise ValueError("Invalid PCA row or duplicate sample")
        numbers = [float(v) for v in fields[2:]]
        if not all(math.isfinite(v) for v in numbers):
            raise ValueError("Nonfinite PCA coordinate")
        pcs[tuple(fields[:2])] = numbers
    if set(pcs) != {key for key, _ in rows}:
        raise ValueError("PCA and QC FAM sample IDs differ")
    from audit import dependent_covariates
    if dependent_covariates([f"PC{i+1}" for i in range(a.pcs)],
                            [pcs[key] for (key, _), value in zip(rows, values) if value is not None]):
        raise ValueError("Dependent PCs in complete phenotype samples")
    covar = out/"gemma.covariates.txt"
    covar.write_text("".join(" ".join(map(str, [1., *pcs[key]]))+"\n" for key, _ in rows), encoding="utf-8")
    run("kinship", [executable, "-bfile", qc, "-gk", "1", "-outdir", str(out), "-o", "kinship"])
    kinship = out/"kinship.cXX.txt"
    if not kinship.is_file():
        raise ValueError("GEMMA did not produce a kinship matrix")
    run("association", [executable, "-bfile", qc, "-k", str(kinship), "-c", str(covar),
                        "-lmm", "1", "-outdir", str(out), "-o", "association"])
    result = out/"association.assoc.txt"
    header, ranked, hits = summarize_association(result, a.threshold)
    (out/"top20.tsv").write_text("\n".join("\t".join(row) for row in [header, *ranked])+"\n", encoding="utf-8")
    (out/"counts.tsv").write_text("stage\tsamples\tvariants\n"+"".join(
        f"{stage}\t{c['samples']}\t{c['variants']}\n" for stage, c in report["counts"].items()), encoding="utf-8")
    report.update(top_hit=dict(zip(header, ranked[0])), genome_wide_sig_hits=hits,
                  model="GEMMA univariate LMM Wald, centered K + intercept + PCs",
                  kinship_method="gk 1; genome-wide (not LOCO)")
    for name, path in (("association", result), ("top20", out/"top20.tsv"),
                       ("counts", out/"counts.tsv"), ("kinship", kinship),
                       ("covariates", covar), ("commands", out/"commands.json")):
        report["artifacts"][name] = str(path)
