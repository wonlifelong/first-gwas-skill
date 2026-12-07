"""Convert a maize stress.py report to the CSV used by plot_examples.R."""

import argparse
import csv
import json
from pathlib import Path
import sys


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("report", type=Path)
args = parser.parse_args()
with args.report.open(encoding="utf-8") as stream:
    report = json.load(stream)
writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(["marker", "group", "baseline_n", "baseline_beta", "deleted_beta",
                 "random_low", "random_high", "supported_draws", "draws"])
for marker, locus in report["loci"].items():
    for group, comparison in locus["groups"].items():
        low, high = comparison["random_effect_range"] or (None, None)
        writer.writerow([marker, group, locus["full"]["n"], locus["full"]["beta"],
                         comparison["left_out"]["beta"], low, high,
                         comparison["random_estimable"], report["draws"]])
