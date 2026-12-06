"""Small PLINK 1.9 GWAS driver. Python 3.8+; no third-party modules."""
import argparse
import json
import csv
import re
from collections import deque
import math
import shutil
import subprocess
import sys
from pathlib import Path
if __package__:
    from .probability import json_p, parse_p, threshold_p
else:
    from probability import json_p, parse_p, threshold_p


def inspect(prefix):
    for ext in (".bed", ".bim", ".fam"):
        if not Path(str(prefix) + ext).is_file():
            raise ValueError(f"Missing {prefix}{ext}")
    ids = set()
    with open(str(prefix) + ".fam") as f:
        for line in f:
            row = line.split()
            if len(row) != 6 or tuple(row[:2]) in ids:
                raise ValueError("Invalid FAM row or duplicate FID/IID")
            ids.add(tuple(row[:2]))
    with open(str(prefix) + ".bim") as f:
        variants = 0
        for number, line in enumerate(f, 1):
            row = line.split()
            if len(row) != 6:
                raise ValueError(f"Invalid BIM row at line {number}: expected six columns")
            try:
                int(row[3])
            except ValueError as error:
                raise ValueError(f"Invalid BIM position at line {number}: {row[3]}") from error
            variants += 1
    bed = Path(str(prefix) + ".bed")
    with bed.open("rb") as f:
        if f.read(3) != bytes([108, 27, 1]):
            raise ValueError("Expected SNP-major PLINK BED")
    if not ids or not variants or bed.stat().st_size != 3 + ((len(ids)+3)//4)*variants:
        raise ValueError("Empty or inconsistent genotype files")
    return len(ids), variants


def validate_trait(prefix, model, pcs):
    with Path(str(prefix) + ".fam").open() as stream:
        raw = [line.split()[5] for line in stream]
    values = [float(value) for value in raw if value.upper() not in {"NA", "NAN", ".", "-9"}]
    if model == "logistic":
        values = [value for value in values if value != 0]
        if set(values) != {1, 2}:
            raise ValueError("Binary phenotype requires both classes encoded 1 and 2")
    elif any(not math.isfinite(value) for value in values) or len(set(values)) < 2:
        raise ValueError("Quantitative phenotype must be finite and vary")
    if len(values) <= pcs + 2:
        raise ValueError("Too few complete phenotypes for intercept, SNP and PCs")


def main(report):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plink", default="plink", help="PLINK 1.9 executable")
    sub = p.add_subparsers(dest="command", required=True)
    sub.add_parser("check").add_argument("--bfile", required=True)
    for name in ("demo", "run"):
        s = sub.add_parser(name)
        s.add_argument("--out", required=True, type=Path, help="New output directory")
        s.add_argument("--model", choices=["linear", "logistic"], default="logistic")
        s.add_argument("--pcs", type=int, default=10)
        s.add_argument("--chr-set", type=int, help="Diploid nonhuman autosome count")
        s.add_argument("--species", choices=["human", "nonhuman"], default="human")
        for flag in ("geno", "mind", "maf", "hwe", "ld-r2"):
            s.add_argument("--" + flag, type=float)
        s.add_argument("--threshold")
        s.add_argument("--ld-window", type=int, default=50)
        s.add_argument("--ld-step", type=int, default=5)
        s.add_argument("--skip-related", action="store_true")
        if name == "demo":
            s.add_argument("--samples", type=int, default=240)
            s.add_argument("--snps", type=int, default=1200)
        if name == "run":
            s.add_argument("--bfile", required=True, help="BED/BIM/FAM prefix; phenotype in FAM column 6")
    a = p.parse_args([x for x in sys.argv[1:] if x != "--json"])
    if a.command == "check":
        report["counts"]["input"] = dict(zip(("samples","variants"), inspect(a.bfile)))
        return
    nonhuman = a.species == "nonhuman"
    if nonhuman and (a.chr_set is None or not 1 <= a.chr_set <= 95):
        raise ValueError("Nonhuman run requires an explicit --chr-set (1–95)")
    if a.chr_set is not None and not nonhuman:
        raise ValueError("--chr-set requires --species nonhuman")
    defaults = {} if nonhuman else {"geno": .02, "mind": .02, "maf": .05, "hwe": 1e-6}
    filters = []
    for flag, maximum in (("geno", 1), ("mind", 1), ("maf", .5), ("hwe", 1)):
        value = getattr(a, flag)
        value = defaults.get(flag) if value is None else value
        if value is not None:
            if not 0 <= value <= maximum:
                raise ValueError(f"--{flag} must be in [0, {maximum}]")
            if value:
                filters.extend(["--" + flag, str(value)])
    threshold = None if nonhuman and a.threshold is None else threshold_p(a.threshold or "5e-8")
    ld_r2 = .2 if a.ld_r2 is None else a.ld_r2
    if not 0 < ld_r2 <= 1 or not 1 <= a.ld_step <= a.ld_window:
        raise ValueError("Invalid LD pruning parameters")
    report.update(species=a.species, threshold=json_p(threshold) if threshold is not None else None, model=a.model, qc_flags=filters)
    chr_args = ["--chr-set", str(a.chr_set), "no-x", "no-y", "no-xy", "no-mt"] if nonhuman else []
    if a.pcs < 1:
        raise ValueError("--pcs must be positive")
    if a.command == "demo" and (a.samples < 20 or a.snps <= 35):
        raise ValueError("demo requires --samples >= 20 and --snps > 35")
    if a.command == "demo" and a.samples <= a.pcs + 2:
        raise ValueError("demo requires more samples than --pcs + 2")
    exe = a.plink if Path(a.plink).is_file() else shutil.which(a.plink)
    if not exe:
        raise ValueError("PLINK 1.9 missing; supply --plink PATH before the subcommand")
    exe = str(Path(exe).resolve())
    version = subprocess.check_output([exe, "--version"], stderr=subprocess.STDOUT, text=True, errors="replace")
    if "PLINK v1.9" not in version:
        raise ValueError("Requires PLINK 1.9")
    if a.command == "run":
        source = str(Path(a.bfile).resolve())
        counts = inspect(source)
        validate_trait(source, a.model, a.pcs)
    a.out.mkdir(parents=True, exist_ok=False)
    (a.out/"version.txt").write_text(version)
    report["plink_version"] = version.strip()

    def run(*args):
        stage = args[args.index("--out")+1]
        report["failed_step"] = stage
        log = a.out/(stage+".log")
        report["artifacts"]["current_log"] = str(log.resolve())
        with (a.out/(stage+".console")).open("wb") as console:
            proc = subprocess.run([exe, *chr_args, *args], cwd=a.out, stdout=console, stderr=subprocess.STDOUT)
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
        args = ["--dummy", str(a.samples), str(a.snps)]
        if a.model == "linear":
            args.append("scalar-pheno")
        run(*args, "--seed", "251", "--make-bed", "--out", "demo")
        source = "demo"
        counts = inspect(a.out/source)
    record("input", counts)
    run("--bfile", source, "--missing", "--out", "baseline")
    loose_filters = [] if nonhuman else ["--geno", "0.2", "--mind", "0.2"]
    run("--bfile", source, "--autosome", *loose_filters,
        "--make-bed", "--out", "loose")
    record("loose", inspect(a.out/"loose"))
    run("--bfile", "loose", *filters, "--make-bed", "--out", "qc")
    record("strict", inspect(a.out/"qc"))
    run("--bfile", "qc", "--indep-pairwise", str(a.ld_window), str(a.ld_step), str(ld_r2), "--out", "ld")
    removed = set()
    if not (a.skip_related or nonhuman):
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
    run("--bfile","qc",*remove_args,"--make-bed","--out","unrelated")
    record("unrelated",inspect(a.out/"unrelated"))
    run("--bfile","unrelated","--extract","ld.prune.in","--pca",str(a.pcs),"--out","structure")
    with (a.out/"structure.eigenvec").open() as f:
        first = f.readline().split()
        if len(first) != a.pcs+2:
            raise ValueError("Unexpected number of PCs; inspect structure.log")
        n = 1 + sum(1 for _ in f)
    record("pca",(n,len((a.out/"ld.prune.in").read_text().splitlines())))
    validate_trait(a.out / "unrelated", a.model, a.pcs)
    run("--bfile","unrelated","--covar","structure.eigenvec","--allow-no-sex",
        "--"+a.model,"hide-covar","--adjust","--out","association")
    logtext = (a.out/"association.log").read_text(errors="replace")
    match = re.search(r"lambda[^=\n]*=\s*([\d.eE+-]+)",logtext,re.I)
    if match:
        value = float(match.group(1).rstrip("."))
        if math.isfinite(value):
            report["lambda_gc"] = value
    result = a.out/("association.assoc."+a.model)
    import heapq
    with result.open() as f:
        header = f.readline().split()
        pi, test = header.index("P"), header.index("TEST")
        hits = zero_p = 0

        def scored_rows():
            nonlocal hits, zero_p
            for number, line in enumerate(f, 2):
                row = line.split()
                if not row:
                    continue
                if len(row) != len(header):
                    raise ValueError(f"Invalid association row at line {number}")
                if row[test] != "ADD":
                    continue
                value = parse_p(row[pi])
                if value is None:
                    continue
                zero_p += value == 0
                hits += threshold is not None and value < threshold
                yield value, row

        ranked = [row for _, row in heapq.nsmallest(20, scored_rows(), key=lambda pair: pair[0])]
    if not ranked:
        raise ValueError("No valid additive tests; inspect phenotype and association.log")
    (a.out/"top20.tsv").write_text("\n".join("\t".join(r) for r in [header,*ranked])+"\n")
    report["top_hit"] = dict(zip(header, ranked[0]))
    report["reported_zero_p"] = zero_p
    report["genome_wide_sig_hits"] = hits if threshold is not None else None
    for key,file in (("top20","top20.tsv"),("counts","counts.tsv"),("association",result.name)):
        report["artifacts"][key] = str((a.out/file).resolve())


def cli():
    report = dict(status="success", failed_step="preflight", error_detail=None,
                  genome_wide_sig_hits=None, lambda_gc=None, counts={}, top_hit=None, artifacts={})
    try:
        main(report)
        report["failed_step"] = None
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        report.update(status="error", error_detail=str(error))
    if "--json" in sys.argv:
        print(json.dumps(report, ensure_ascii=True, allow_nan=False))
    elif report["error_detail"]:
        print(report["failed_step"], report["error_detail"], file=sys.stderr)
    else:
        print("Counts:", report["counts"], "Results:", report["artifacts"].get("top20",""))
    sys.exit(int(report["status"] == "error"))


if __name__ == "__main__":
    cli()
