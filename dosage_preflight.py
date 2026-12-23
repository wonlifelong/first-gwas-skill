"""Align samples and define the complete additive LOCO test family."""
from collections import Counter
from dataclasses import dataclass, replace
import math
from pathlib import Path
from typing import Any

import numpy as np

from dosage_io import Marker, numeric_table, read_dosage


@dataclass(frozen=True)
class PolyploidOptions:
    genotypes: Path
    pheno: Path
    trait: str
    out: Path
    ploidy: int
    inheritance: str
    dosage_kind: str
    input_format: str = "dosage-tsv"
    covar: Path | None = None
    covar_cols: tuple[str, ...] = ()
    allow_intersection: bool = False
    min_minor_copies: float = 0.0
    hwe: float | None = None
    rscript: str = "Rscript"


@dataclass
class Study:
    samples: list[str]
    observations: list[list[float]]
    markers: list[Marker]
    qc: dict[str, Any]


def prepare(options: PolyploidOptions) -> Study:
    if not math.isfinite(options.min_minor_copies) or options.min_minor_copies < 0:
        raise ValueError("Minimum minor copies must be finite and nonnegative")
    if options.hwe is not None:
        raise ValueError("--hwe is forbidden for dosage analysis, including 0")
    if options.inheritance != "autopolyploid" or options.input_format != "dosage-tsv":
        raise ValueError("Only autopolyploid dosage-tsv is supported")
    if bool(options.covar) != bool(options.covar_cols):
        raise ValueError("--covar and --covar-cols must be supplied together")
    ids, markers = read_dosage(options.genotypes, options.ploidy, options.dosage_kind)
    pheno = numeric_table(options.pheno, (options.trait,))
    sets = {"genotypes": set(ids), "pheno": set(pheno)}
    covar = {}
    if options.covar:
        covar = numeric_table(options.covar, tuple(options.covar_cols))
        sets["covar"] = set(covar)
    common = set.intersection(*sets.values())
    excluded = {key: sorted(group - common) for key, group in sets.items()}
    if any(excluded.values()) and not options.allow_intersection:
        raise ValueError(f"Sample ID sets differ: {excluded}")
    indices = [i for i, key in enumerate(ids) if key in common]
    samples = [ids[i] for i in indices]
    n = len(samples)
    obs = [pheno[key] + covar.get(key, []) for key in samples]
    if n <= len(options.covar_cols) + 2:
        raise ValueError("Insufficient residual degrees of freedom")
    if len({row[0] for row in obs}) < 3:
        raise ValueError("A varying continuous trait is required; binary traits unsupported")
    design = np.asarray(obs)
    outcome = design[:, 0].copy()
    design[:, 0] = 1

    def independent(vector: np.ndarray) -> bool:
        return np.linalg.matrix_rank(np.column_stack((design, vector))) == design.shape[1] + 1

    if np.linalg.matrix_rank(design) != design.shape[1] or not independent(outcome):
        raise ValueError("Rank-deficient covariates or trait fully explained by fixed effects")
    missing = Counter()
    reasons = Counter()
    stats = {}
    retained = []
    for marker in markers:
        values = tuple(marker.values[i] for i in indices)
        missing.update(key for key, v in zip(samples, values) if v is None)
        counts = Counter(v for v in values if v is not None)
        observed = [v for v in values if v is not None]
        minor = min(math.fsum(observed), math.fsum(options.ploidy-v for v in observed))
        if None in values:
            reason = "missing_dosage"
        elif len(counts) == 1:
            reason = "monomorphic"
        elif minor < options.min_minor_copies:
            reason = "low_information"
        elif not independent(np.asarray(values)):
            reason = "confounded"
        else:
            reason = "retained"
            retained.append(replace(marker, values=values))
        reasons[reason] += 1
        stats[marker.snp] = dict(missing_rate=values.count(None)/n, distribution=dict(counts),
                                 monomorphic=len(counts) == 1, status=reason)
        field = "minor_copies" if options.dosage_kind == "hard" else "expected_minor_copies"
        stats[marker.snp][field] = minor
    chrom = Counter(m.chrom for m in retained)
    if len(chrom) < 2:
        raise ValueError("LOCO requires informative markers on at least two chromosomes")
    qc = dict(analysis_n=n, min_minor_copies=options.min_minor_copies, samples=samples, excluded=excluded, input_markers=len(markers),
              sample_missing_rate={key: missing[key]/len(markers) for key in samples},
              variants=stats, filter_counts=dict(reasons), planned_tests=len(retained),
              loco_background={key: len(retained)-count for key, count in chrom.items()})
    return Study(samples, obs, retained, qc)
