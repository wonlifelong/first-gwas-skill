"""Community abundance versus environmental exposure, with MaAsLin 2."""
import argparse
import math
import subprocess
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

import numpy as np

import microbe_assets
from microbe_io import check_design, check_ids, cli, hashes, number, probability, publish, results, table, write_table

VERSION = "1.15.1"
SCRIPT = Path(microbe_assets.__file__).with_name("maaslin2.R")


@dataclass(frozen=True)
class AbundanceOptions:
    abundance: Path
    metadata: Path
    exposure: str
    input_type: str
    out: Path
    covariates: tuple[str, ...] = ()
    random_effects: tuple[str, ...] = ()
    normalization: str = "tss"
    transform: str = "log"
    min_prevalence: float = .1
    reference: str | None = None
    batch: str | None = None
    rscript: str = "Rscript"


def _encode(values, reference=None):
    levels = sorted(set(values))
    if len(levels) < 2:
        raise ValueError("Constant exposure or covariate")
    if any(v.lower().lstrip("+-") in ("nan", "inf", "infinity") for v in values):
        raise ValueError("Nonfinite metadata")
    if reference is None:
        try:
            numeric = list(map(float, values))
        except ValueError:
            numeric = None
        if numeric is not None:
            return [list(map(number, values))], ["per_unit"]
    ref = reference if reference is not None else levels[0]
    if ref not in levels:
        raise ValueError("Invalid exposure reference")
    others = [v for v in levels if v != ref]
    return [[int(v == level) for v in values] for level in others], [f"{level}_vs_{ref}" for level in others]


def _prepare(o: AbundanceOptions):
    if o.input_type not in ("count", "relative") or not 0 <= o.min_prevalence <= 1:
        raise ValueError("Declare count or relative abundance and prevalence in [0,1]")
    if o.normalization not in ("tss", "clr") or o.transform not in ("log", "none"):
        raise ValueError("Invalid normalization or transform")
    if o.normalization == "clr" and o.transform != "none":
        raise ValueError("CLR requires --transform none")
    paths = dict(abundance=o.abundance, metadata=o.metadata)
    digest = hashes(paths)
    features, rows = table(o.abundance, ("sample_id",))
    fields, metadata = table(o.metadata, ("sample_id",))
    reordered = check_ids(rows, metadata, "metadata")
    terms = [o.exposure, *o.covariates, *o.random_effects]
    if len(set(terms)) != len(terms):
        raise ValueError("Duplicate model terms")
    batch = o.batch or next((x for x in fields if x.lower() in {"batch", "sequencing_batch"}), None)
    selected = list(dict.fromkeys(terms + ([batch] if batch else [])))
    indices = [fields.index(name) for name in selected]
    excluded = [i for i in rows if any(metadata[i][j] == "NA" for j in indices)]
    ids = [i for i in rows if i not in excluded]
    n = len(ids)
    values = {}
    for key, tokens in rows.items():
        data = [number(v) for v in tokens]
        if any(Decimal(v) < 0 for v in tokens):
            raise ValueError(f"{key}: negative abundance")
        if o.input_type == "count" and any(Decimal(v) != Decimal(v).to_integral_value() for v in tokens):
            raise ValueError("Counts must be integers")
        if not any(data):
            raise ValueError(f"{key}: all-zero sample")
        if o.input_type == "relative" and (max(data) > 1 or not math.isclose(sum(data), 1, abs_tol=1e-5)):
            raise ValueError("Relative abundances must sum to one")
        values[key] = data

    def column(name):
        return [metadata[key][fields.index(name)] for key in ids]

    fixed, contrasts = _encode(column(o.exposure), o.reference)
    if batch == o.exposure:
        raise ValueError("Batch and exposure are confounded")
    if batch:
        groups = column(batch)
        if len(set(groups)) > 1:
            indicators = [[int(v == level) for v in groups] for level in sorted(set(groups))]
            if np.linalg.matrix_rank(np.array(indicators + fixed).T) < len(indicators)+len(fixed):
                raise ValueError("Batch and exposure are confounded")
    for name in o.covariates:
        fixed.extend(_encode(column(name))[0])
    check_design(fixed, n)
    random = []
    for name in o.random_effects:
        levels = column(name)
        counts = Counter(levels)
        pattern = list(_codes(levels))
        if sum(v >= 2 for v in counts.values()) < 2 or pattern in random:
            raise ValueError("Random effects need independent repeated groups")
        random.append(pattern)
    matrix = np.asarray([values[i] for i in ids])
    prevalence = (matrix > 0).mean(axis=0)
    keep = (prevalence > 0) & (prevalence >= o.min_prevalence)
    retained = [f for f, ok in zip(features, keep) if ok]
    matrix = matrix[:, keep]
    if len(retained) < 2 or np.any(matrix.sum(axis=1) == 0):
        raise ValueError("Insufficient composition after prevalence filtering")
    if hashes(paths) != digest:
        raise ValueError("Inputs changed during preflight")
    report = dict(input_sha256=digest, analysis_n=n, reordered=reordered, excluded_samples=excluded,
                  prevalence=dict(zip(features, prevalence.tolist())), retained=retained,
                  excluded_features={f: "all_zero" if p == 0 else "low_prevalence"
                                     for f, p, ok in zip(features, prevalence, keep) if not ok},
                  contrasts=contrasts, planned_tests=len(retained)*len(contrasts),
                  correction="Backend BH across fitted fixed effects; preserve qval without re-adjustment",
                  batch_checked=batch, sample_ids=ids, normalization=o.normalization, transform=o.transform,
                  zero_rule="half feature minimum positive before log2" if o.transform == "log" else None,
                  clr_pseudocount=1 if o.normalization == "clr" else None,
                  warnings=["Compositional effects reflect relative abundance, not absolute microbial load."])
    return report, matrix, fixed, random


def preflight(options: AbundanceOptions) -> dict:
    return _prepare(options)[0]


def execute(options: AbundanceOptions) -> dict:
    report, matrix, fixed, random = _prepare(options)

    def backend(out, report):
        n = len(matrix)
        ids = [f"s{i}" for i in range(n)]
        features = {f"f{i}": key for i, key in enumerate(report["retained"])}
        names = [f"x{i}" for i in range(len(fixed))]
        contrasts = dict(zip(names, report["contrasts"]))
        write_table(out/"community.tsv", ["id", *features], ([k, *v] for k, v in zip(ids, matrix)))
        groups = [[f"g{j}" for j in values] for values in random]
        write_table(out/"design.tsv", ["id", *names, *[f"r{i}" for i in range(len(random))]],
                    zip(ids, *fixed, *groups))
        cmd = [str(options.rscript), "--vanilla", str(SCRIPT), VERSION,
               options.normalization.upper(), options.transform.upper()]
        report.update(command=cmd, Maaslin2=VERSION, adapter_sha256=hashes({"R": SCRIPT})["R"])
        with (out/"backend.log").open("x") as stream:
            proc = subprocess.run(cmd, cwd=out, stdout=stream, stderr=subprocess.STDOUT)
        if proc.returncode:
            raise RuntimeError("MaAsLin 2 failed; see backend.log")
        valid = {}
        seen = set()
        for row in results(out/"maaslin"/"all_results.tsv", ["feature", "metadata", "coef", "pval", "qval", "N"]):
            f, x = row["feature"], row["metadata"]
            if f not in features or x not in names or (f, x) in seen or row["N"] != str(n):
                raise ValueError("Unexpected MaAsLin 2 feature, term or N")
            seen.add((f, x))
            if x in contrasts and "NA" not in (row["coef"], row["pval"], row["qval"]):
                valid[f, x] = (number(row["coef"]), probability(row["pval"]), probability(row["qval"]))
        if not seen:
            raise ValueError("Empty MaAsLin 2 output")
        rows = []
        for f, feature in features.items():
            for x, contrast in contrasts.items():
                effect = valid.get((f, x), ("NA", "NA", "NA"))
                rows.append([feature, options.exposure, contrast, *effect, n, "ok" if (f, x) in valid else "failed"])
        report.update(valid_tests=len(valid), failed_tests=len(rows)-len(valid))
        return "abundance.tsv", "FEATURE EXPOSURE CONTRAST BETA P Q N STATUS".split(), rows

    return publish(options, report, backend)


def _codes(values):
    codes = {}
    for value in values:
        yield codes.setdefault(value, len(codes))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--abundance", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--exposure", required=True)
    parser.add_argument("--input-type", choices=["count", "relative"], required=True)
    parser.add_argument("--normalization", choices=["tss", "clr"], default="tss")
    parser.add_argument("--transform", choices=["log", "none"], default="log")
    parser.add_argument("--covariates", nargs="+", default=[])
    parser.add_argument("--random-effects", nargs="+", default=[])
    parser.add_argument("--batch")
    parser.add_argument("--reference")
    parser.add_argument("--min-prevalence", type=float, default=.1)
    parser.add_argument("--rscript", default="Rscript")
    cli(parser, AbundanceOptions, preflight, execute)
