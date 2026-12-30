"""Generate, but never submit, a POSIX Slurm job."""
import math
import posixpath
import re
import shlex
from pathlib import Path, PurePosixPath
from agricultural import add_options
from agricultural import configure


def add_slurm_parser(sub):
    p = sub.add_parser("slurm", help="Generate a cluster-side sbatch script")
    p.add_argument("--out", type=Path, required=True, help="New local .sbatch file")
    for name in ("bfile", "workdir", "run-out"):
        p.add_argument("--"+name, required=True, help="Absolute POSIX path on the cluster")
    p.add_argument("--log-dir", help="Cluster path; default RUN_OUT.logs")
    p.add_argument("--samples", type=int, required=True)
    p.add_argument("--snps", type=int, required=True)
    p.add_argument("--cpus", type=int, default=1)
    p.add_argument("--mem-gb", type=int)
    p.add_argument("--time", default="24:00:00")
    p.add_argument("--partition")
    p.add_argument("--job-name", default="gwas")
    p.add_argument("--backend", choices=["plink", "gemma"], default="plink")
    p.add_argument("--model", choices=["linear", "logistic"], default=None)
    p.add_argument("--transform", choices=["none", "int"], default="none")
    add_options(p)
    p.add_argument("--covar")
    p.add_argument("--covar-cols", nargs="+")
    p.add_argument("--alpha", type=float, default=.05)
    p.add_argument("--pheno", help="Absolute POSIX phenotype table on the cluster")
    p.add_argument("--trait")
    p.add_argument("--pcs", type=int, default=10)
    p.add_argument("--threshold", type=float, default=5e-8)
    p.add_argument("--python", default="python3")
    p.add_argument("--gemma", default="gemma")


def generate_slurm(a):
    if min(a.samples, a.snps, a.cpus, a.pcs) < 1 or a.samples <= a.pcs+2:
        raise ValueError("Positive sizes/resources and samples > PCs + 2 are required")
    if not 0 < a.threshold <= 1:
        raise ValueError("Threshold must be in (0, 1]")
    if a.model != "linear" and (a.backend == "gemma" or a.transform == "int"):
        raise ValueError("GEMMA and INT require a linear model")
    for value in (a.job_name, a.partition):
        if value is not None and not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", value):
            raise ValueError("Invalid Slurm job name or partition")
    if not re.fullmatch(r"(?:[0-9]+-)?[0-9]{1,3}:[0-5][0-9]:[0-5][0-9]", a.time) or not any(c in "123456789" for c in a.time):
        raise ValueError("Time must be a positive [days-]hours:minutes:seconds")
    if bool(a.pheno) != bool(a.trait):
        raise ValueError("--pheno and --trait must be supplied together")
    if a.pheno and (not a.pheno.startswith("/") or any(c in a.pheno for c in "\r\n\0")):
        raise ValueError("--pheno must be an absolute POSIX path")
    if bool(a.covar) != bool(a.covar_cols):
        raise ValueError("--covar and --covar-cols must be supplied together")
    if a.covar and (not a.covar.startswith("/") or any(c in a.covar for c in "\r\n\0")):
        raise ValueError("--covar must be an absolute POSIX path")
    if not 0 < a.alpha < 1:
        raise ValueError("--alpha must be between 0 and 1")
    logdir = a.log_dir or a.run_out+".logs"
    for value in (a.bfile, a.workdir, a.run_out, logdir):
        if not value.startswith("/") or any(c in value for c in "\r\n\0"):
            raise ValueError("Use absolute POSIX cluster paths without control characters")
    normalized_log = PurePosixPath(posixpath.normpath(logdir))
    normalized_out = PurePosixPath(posixpath.normpath(a.run_out))
    if normalized_log == normalized_out or normalized_out in normalized_log.parents:
        raise ValueError("Log directory must be outside the new analysis directory")
    if a.out.suffix != ".sbatch":
        raise ValueError("Output must have .sbatch extension")
    # Deliberately conservative planning heuristic, not a scheduler guarantee.
    estimated = max(4, math.ceil(a.samples*a.snps*8/2**30 +
                               (a.samples**2*32/2**30 if a.backend == "gemma" else 0) + 2))
    memory = a.mem_gb if a.mem_gb is not None else estimated
    if memory < 1:
        raise ValueError("--mem-gb must be positive")
    command = [a.python, str(PurePosixPath(a.workdir)/"gwas.py"), "--plink", a.plink,
               "run", "--bfile", a.bfile, "--out", a.run_out, "--model", a.model,
               "--backend", a.backend, "--transform", a.transform, "--gemma", a.gemma,
               "--threads", str(a.cpus), "--pcs", str(a.pcs), "--threshold", str(a.threshold), "--json"]
    configure(a)
    for name in ("profile", "chr_set", "geno", "mind", "maf", "hwe", "relatedness", "ld_window", "ld_step", "ld_r2", "pheno", "trait", "covar", "alpha"):
        value = getattr(a, name, None)
        if value is not None:
            command.extend(["--" + name.replace("_", "-"), str(value)])
    if a.covar_cols:
        command.extend(["--covar-cols", *a.covar_cols])
    if a.allow_extra_chr:
        command.append("--allow-extra-chr")
    lines = ["#!/usr/bin/env bash", f"#SBATCH --job-name={a.job_name}",
             "#SBATCH --nodes=1", "#SBATCH --ntasks=1", f"#SBATCH --cpus-per-task={a.cpus}",
             f"#SBATCH --mem={memory}G", f"#SBATCH --time={a.time}",
             "#SBATCH --output=slurm-%j.bootstrap.log"]
    if a.partition:
        lines.append(f"#SBATCH --partition={a.partition}")
    # Python is already required by the generated job. Resolve missing path
    # components and symlinks on POSIX hosts without GNU-specific realpath flags.
    resolve_path = shlex.join([a.python, "-c", "import os, sys; print(os.path.realpath(sys.argv[1]))"])
    lines += ["set -euo pipefail", "set -o noclobber", f"cd -- {shlex.quote(a.workdir)}",
              f"log_dir={shlex.quote(logdir)}", f"run_out={shlex.quote(a.run_out)}",
              f'resolved_log=$({resolve_path} "$log_dir")',
              f'resolved_out=$({resolve_path} "$run_out")',
              'if [[ "$resolved_log" == "$resolved_out" || "$resolved_log" == "$resolved_out/"* ]]; then',
              '  echo "Log directory must be outside the new analysis directory" >&2; exit 1',
              'fi', 'mkdir -p -- "$log_dir"',
              'job_id=${SLURM_JOB_ID:-manual}',
              'exec >"$log_dir/$job_id.out" 2>"$log_dir/$job_id.err"',
              f"bfile={shlex.quote(a.bfile)}",
              'for ext in bed bim fam; do',
              '  [[ -r "$bfile.$ext" ]] || { echo "Missing input: $bfile.$ext" >&2; exit 1; }',
              'done', '[[ ! -e "$run_out" && ! -L "$run_out" ]] || { echo "Output exists" >&2; exit 1; }',
              f"command -v {shlex.quote(a.python)} >/dev/null",
              f"command -v {shlex.quote(a.plink)} >/dev/null"]
    if a.backend == "gemma":
        lines.append(f"command -v {shlex.quote(a.gemma)} >/dev/null")
    lines += [f"export OMP_NUM_THREADS={a.cpus}", f"export OPENBLAS_NUM_THREADS={a.cpus}",
              shlex.join(command)+' >"$log_dir/$job_id.report.json"', ""]
    with a.out.open("x", encoding="utf-8", newline="\n") as stream:
        stream.write("\n".join(lines))
    return dict(sbatch=str(a.out.resolve()), submitted=False, memory_gb=memory,
                estimated_memory_gb=estimated, resource_note="Planning heuristic; benchmark on your cluster",
                log_directory=logdir)
