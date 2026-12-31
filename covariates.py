"""Align numeric external covariates and validate the complete-case design."""
import math

from audit import sample_table, covariate_values, dependent_covariates
from io_utils import fam_fields
from phenotype import fam_phenotypes


def load(args):
    path, names = getattr(args, "covar", None), getattr(args, "covar_cols", None)
    if bool(path) != bool(names):
        raise ValueError("--covar and --covar-cols must be supplied together")
    if not path:
        return None
    reserved = {"FID", "IID", *[f"PC{i+1}" for i in range(args.pcs)]}
    if len(names) != len(set(names)) or reserved.intersection(names):
        raise ValueError("Covariate names must be unique and distinct from FID/IID/PC names")
    rows = sample_table(path, names)
    complete = {}
    for key, tokens in rows.items():
        values = covariate_values(key, names, tokens)
        if all(value is not None for value in values):
            complete[key] = values
    return complete


def keep_samples(table, fam, output, report):
    if table is None:
        return []
    keys = [tuple(fields[:2]) for fields in fam_fields(fam)]
    selected = [key for key in keys if key in table]
    if not selected:
        raise ValueError("No genotype samples with complete external covariates")
    path = output.resolve() / "covariates.keep.tsv"
    path.write_text("".join("\t".join(key) + "\n" for key in selected), encoding="utf-8")
    report["covariate_samples"] = dict(input=len(keys), retained=len(selected),
                                     excluded=len(keys)-len(selected))
    return ["--keep", str(path)]


def design(args, fam, eigenvec, table):
    rows = fam_phenotypes(fam)
    pcs = {}
    with eigenvec.open(encoding="utf-8") as stream:
        for line in stream:
            fields = line.split()
            if len(fields) != args.pcs + 2 or tuple(fields[:2]) in pcs:
                raise ValueError("Invalid PCA row or duplicate sample")
            values = [float(token) for token in fields[2:]]
            if not all(math.isfinite(value) for value in values):
                raise ValueError("Nonfinite PCA coordinate")
            pcs[tuple(fields[:2])] = values
    if set(pcs) != {key for key, _ in rows}:
        raise ValueError("PCA and FAM sample IDs differ")
    names = [f"PC{i+1}" for i in range(args.pcs)]
    if table is not None:
        names += args.covar_cols
        if any(key not in table for key, _ in rows):
            raise ValueError("Retained sample missing external covariates")
    matrix = {key: pcs[key] + (table[key] if table is not None else []) for key, _ in rows}
    complete = [matrix[key] for key, value in rows
                if value is not None and not (getattr(args, "model", "linear") == "logistic" and value == 0)]
    if len(complete) <= len(names) + 2:
        raise ValueError("Complete N must exceed covariates + intercept + SNP")
    dependent = dependent_covariates(names, complete)
    if dependent:
        raise ValueError("Dependent covariates in complete samples: " + ", ".join(dependent))
    return rows, names, matrix


def _plink_scale(values):
    # PLINK 1.9 also treats -9 as missing in covariates. Powers of two
    # preserve binary precision and the fitted model's column space.
    if -9.0 not in values:
        return 1.0
    for exponent in range(1, 53):
        for factor in (2.0 ** exponent, 2.0 ** -exponent):
            if all(v * factor != -9 and math.isfinite(v * factor)
                   and (v * factor) / factor == v for v in values):
                return factor
    raise ValueError("Cannot safely encode PLINK covariate containing -9")


def write_plink(args, fam, eigenvec, table, output, report=None):
    rows, names, matrix = design(args, fam, eigenvec, table)
    factors = {}
    for j, name in enumerate(names):
        factor = _plink_scale([row[j] for row in matrix.values()])
        if factor != 1:
            factors[name] = factor
            for row in matrix.values():
                row[j] *= factor
    if report is not None:
        report["plink_covariate_multipliers"] = factors
    path = output / "association.covariates.tsv"
    with path.open("x", encoding="utf-8") as stream:
        stream.write("\t".join(["FID", "IID", *names]) + "\n")
        for key, _ in rows:
            stream.write("\t".join([*key, *map(str, matrix[key])]) + "\n")
    return path
