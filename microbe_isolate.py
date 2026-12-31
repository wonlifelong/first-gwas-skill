"""Isolate-level ecological traits. Only quantitative PAV LMM runs are enabled."""
import argparse
import subprocess
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from microbe_io import check_design, check_ids, cli, hashes, number, probability, publish, results, table, write_table

VERSION = "1.4.2"


@dataclass(frozen=True)
class IsolateOptions:
    features: Path
    feature_format: str
    phenotypes: Path
    trait: str
    trait_type: str
    model: str
    structure: Path
    structure_format: str
    out: Path
    covariates: Path | None = None
    min_carriers: int = 1
    pyseer: str = "pyseer"


def _prepare(o: IsolateOptions):
    if o.feature_format not in ("pav", "unitig", "snp") or o.min_carriers < 1:
        raise ValueError("Invalid feature format or minimum carrier count")
    if o.trait_type not in ("quantitative", "binary") or o.model not in ("fixed", "lmm"):
        raise ValueError("Invalid model or phenotype type")
    if o.structure_format not in ("kinship", "distance"):
        raise ValueError("Unknown structure format")
    if o.model == "lmm" and (o.trait_type != "quantitative" or o.structure_format != "kinship"):
        raise ValueError("LMM requires quantitative phenotype and kinship")
    paths = dict(features=o.features, phenotypes=o.phenotypes, structure=o.structure, covariates=o.covariates)
    digest = hashes(paths)
    ids, features = table(o.features, ("feature_id", "FEATURE_ID", "Gene"))
    n = len(ids)
    keys = ("sample_id", "isolate_id")
    names, traits = table(o.phenotypes, keys)
    order = {"phenotypes": check_ids(ids, traits, "phenotypes")}
    col = names.index(o.trait)
    y = [number(traits[i][col]) for i in ids]
    if o.trait_type == "binary" and set(y) != {0, 1}:
        raise ValueError("Binary trait requires both 0 and 1")
    if o.trait_type == "quantitative" and len(set(y)) < 3:
        raise ValueError("Quantitative phenotype requires at least three distinct values")
    cov = []
    if o.covariates:
        fields, rows = table(o.covariates, keys)
        order["covariates"] = check_ids(ids, rows, "covariates")
        cov = [[number(rows[i][j]) for i in ids] for j in range(len(fields))]
    design = check_design(cov, n, extra=1)
    if np.linalg.matrix_rank(np.column_stack((design, y))) == design.shape[1]:
        raise ValueError("Phenotype confounded with covariates")
    columns, rows = table(o.structure, (*keys, ""))
    order["structure_rows"] = check_ids(ids, rows, "structure rows")
    order["structure_columns"] = check_ids(ids, columns, "structure columns")
    index = [columns.index(i) for i in ids]
    matrix = np.array([[number(rows[i][j]) for j in index] for i in ids])
    # Check K relative to its scale, without changing the backend input.
    kinship = o.structure_format == "kinship"
    scale = float(np.max(np.abs(matrix))) if kinship else 1.
    checked = matrix / scale if scale else matrix
    tolerance = 64 * n * np.finfo(float).eps if kinship else 1e-8
    if not np.allclose(checked, checked.T, atol=tolerance, rtol=0):
        raise ValueError("Structure matrix must be symmetric")
    if kinship:
        if np.trace(checked) <= 0 or np.linalg.eigvalsh(checked).min() < -tolerance:
            raise ValueError("Kinship must be positive semidefinite")
    elif matrix.min() < 0 or not np.allclose(matrix.diagonal(), 0, atol=1e-8):
        raise ValueError("Distance must be nonnegative with zero diagonal")
    stats, kept = {}, {}
    sample_missing = Counter()
    for key, calls in features.items():
        allowed = {"0", "1", "NA"}
        if o.feature_format == "snp":
            allowed.add(".")
        if not set(calls) <= allowed:
            raise ValueError(f"{key}: expected binary presence or haploid GT; no mixed ploidy")
        carriers, absent = calls.count("1"), calls.count("0")
        missing = n-carriers-absent
        sample_missing.update(i for i, v in zip(ids, calls) if v in ("NA", "."))
        if missing:
            status = "missing"
        elif not min(carriers, absent):
            status = "monomorphic"
        elif min(carriers, absent) < o.min_carriers:
            status = "low_frequency"
        elif np.linalg.matrix_rank(np.column_stack((design, np.asarray(calls, float)))) == design.shape[1]:
            status = "confounded"
        else:
            status = "retained"
            kept[key] = calls
        stats[key] = dict(carriers=carriers, absent=absent, missing=missing, status=status)
    if not kept:
        raise ValueError("No estimable features")
    if hashes(paths) != digest:
        raise ValueError("Inputs changed during preflight")
    report = dict(input_sha256=digest, reordered=order, analysis_n=n, total_features=len(features),
                  sample_ids=ids, sample_missing={i: sample_missing[i] for i in ids},
                  filter_counts=dict(Counter(entry["status"] for entry in stats.values())),
                  unique_patterns=len(set(map(tuple, features.values()))),
                  retained_patterns=len(set(map(tuple, kept.values()))), planned_tests=len(kept),
                  feature_qc=stats, minor_class=min(Counter(y).values()) if o.trait_type == "binary" else None,
                  warnings=["Clonal structure and long LD can duplicate signals. Check lineage confounding, "
                            "differential missingness, separation and convergence."])
    return report, y, cov, matrix, kept


def preflight(options: IsolateOptions) -> dict:
    return _prepare(options)[0]


def execute(options: IsolateOptions) -> dict:
    report, y, cov, matrix, kept = _prepare(options)
    if (options.feature_format, options.trait_type, options.model) != ("pav", "quantitative", "lmm"):
        raise ValueError("Only quantitative PAV LMM is supported for run")

    def backend(out, report):
        version = subprocess.run([str(options.pyseer), "--version"], capture_output=True, text=True)
        if version.returncode or (version.stdout + version.stderr).strip().split()[-1:] != [VERSION]:
            raise RuntimeError(f"pyseer {VERSION} required")
        ids = [f"s{i}" for i in range(len(y))]
        mapping = {f"f{i}": key for i, key in enumerate(kept)}
        write_table(out/"traits.tsv", ["id", "trait"], zip(ids, y))
        write_table(out/"kinship.tsv", ["id", *ids], ([i, *v] for i, v in zip(ids, matrix)))
        write_table(out/"calls.Rtab", ["Gene", *ids], ([i, *kept[k]] for i, k in mapping.items()))
        cmd = [str(options.pyseer), "--phenotypes", "traits.tsv", "--pres", "calls.Rtab",
               "--lmm", "--similarity", "kinship.tsv", "--continuous", "--print-filtered",
               "--min-af", "0", "--max-af", "1", "--filter-pvalue", "1", "--lrt-pvalue", "1"]
        if cov:
            write_table(out/"cov.tsv", ["id", *[f"x{i}" for i in range(len(cov))]], zip(ids, *cov))
            cmd.extend(["--covariates", "cov.tsv", "--use-covariates", *[f"{i+2}q" for i in range(len(cov))]])
        report.update(command=cmd, pyseer=VERSION, feature_map=mapping)
        raw = out/"pyseer.tsv"
        with raw.open("x") as stream, (out/"backend.log").open("x") as log:
            proc = subprocess.run(cmd, cwd=out, stdout=stream, stderr=log)
        if proc.returncode:
            raise RuntimeError("pyseer failed; see backend.log")
        valid, seen = {}, set()
        for row in results(raw, ["variant", "lrt-pvalue", "beta"]):
            token = row["variant"]
            if token not in mapping or token in seen:
                raise ValueError("Unexpected or repeated pyseer feature")
            seen.add(token)
            p, beta = row["lrt-pvalue"], row["beta"]
            if p.lower() not in ("na", "nan", "") and beta.lower() not in ("na", "nan", ""):
                valid[mapping[token]] = (probability(p), number(beta))
        if seen != set(mapping):
            raise ValueError("Incomplete pyseer output")
        rows = []
        for key in kept:
            p, beta = valid.get(key, ("NA", "NA"))
            rows.append([key, p, beta, len(y), "ok" if key in valid else "failed"])
        report.update(valid_tests=len(valid), failed_tests=len(kept)-len(valid))
        return "isolate.tsv", ["FEATURE_ID", "P", "BETA", "N", "STATUS"], rows

    return publish(options, report, backend)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for field in ("features", "phenotypes", "structure"):
        parser.add_argument("--"+field, required=True, type=Path)
    parser.add_argument("--feature-format", required=True, choices=["pav", "unitig", "snp"])
    parser.add_argument("--trait", required=True)
    parser.add_argument("--trait-type", required=True, choices=["quantitative", "binary"])
    parser.add_argument("--model", required=True, choices=["lmm", "fixed"])
    parser.add_argument("--structure-format", required=True, choices=["kinship", "distance"])
    parser.add_argument("--covariates", type=Path)
    parser.add_argument("--min-carriers", type=int, default=1)
    parser.add_argument("--pyseer", default="pyseer")
    cli(parser, IsolateOptions, preflight, execute)
