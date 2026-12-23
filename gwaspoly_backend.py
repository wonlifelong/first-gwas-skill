"""Version-locked R process boundary. No R dependency during preflight."""
import csv
import subprocess
from pathlib import Path
from typing import Any

import poly_assets
from dosage_preflight import PolyploidOptions, Study

VERSION = "2.14"
ADAPTER = Path(poly_assets.__file__).with_name("gwaspoly.R")


def run_backend(options: PolyploidOptions, study: Study, report: dict[str, Any]) -> None:
    out = Path(options.out)
    ids = [f"s{i+1}" for i in range(len(study.samples))]
    with (out/"traits.tsv").open("x", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["id", "trait", *[f"x{i}" for i in range(len(options.covar_cols))]])
        for key, values in zip(ids, study.observations):
            writer.writerow([key, *values])
    chrom = {}
    with (out/"markers.tsv").open("x", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["Marker", "Chrom", "Position", "REF", "ALT", *ids])
        for i, m in enumerate(study.markers, 1):
            code = chrom.setdefault(m.chrom, len(chrom)+1)
            writer.writerow([f"m{i}", code, m.bp, m.ref, m.alt, *m.values])
    command = [str(options.rscript), "--vanilla", str(ADAPTER), str(options.ploidy), VERSION]
    report.update(command=command, n_before_kinship=len(ids))
    with (out/"backend.log").open("x", encoding="utf8") as log:
        result = subprocess.run(command, cwd=out, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"GWASpoly exited {result.returncode}; see backend.log")
