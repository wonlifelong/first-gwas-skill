"""Table readers and statistical transformations used by plot.py."""
import csv
from decimal import DecimalException
from probability import parse_p
import re

import numpy as np

MISSING = {"", ".", "NA", "NAN", "N/A"}


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        first = stream.readline()
        stream.seek(0)
        if "\t" in first:
            rows = csv.reader(stream, delimiter="\t")
        elif "," in first:
            rows = csv.reader(stream)
        else:
            rows = (line.split() for line in stream)
        header = [name.lstrip("#") for name in next(rows, [])]
        if not header or len(set(header)) != len(header):
            raise ValueError(f"{path}: missing or duplicate headers")
        for number, row in enumerate(rows, 2):
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"{path}:{number}: wrong column count")
            yield number, dict(zip(header, row))


def ranks(p):
    """Benjamini-Hochberg adjusted probabilities, in original row order."""
    order = np.argsort(p, kind="stable")
    adjusted = np.empty(len(p))
    values = np.asarray(p)[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted[order] = np.minimum(1, np.minimum.accumulate(values[::-1])[::-1])
    return adjusted


def chromosome_order(value):
    return tuple((0, int(part)) if part.isdigit() else (1, part.casefold())
                 for part in re.split(r"(\d+)", value))


def association(path, overrides, zero_floor, test):
    valid, excluded = [], []
    columns = None
    for line, row in read_table(path):
        if columns is None:
            choices = {"chrom": ("CHR", "CHROM"), "snp": ("SNP", "ID"),
                       "pos": ("BP", "POS"), "p": ("P",)}
            columns = {key: overrides.get(key) or next((n for n in names if n in row), None)
                       for key, names in choices.items()}
            if any(name not in row for name in columns.values()):
                raise ValueError(f"Missing association columns: {columns}")
        chrom, snp, pos, token = (row[columns[key]] for key in ("chrom", "snp", "pos", "p"))
        reason = None
        try:
            if "TEST" in row and row["TEST"] != test:
                reason = "other_test"
            elif token.upper() in MISSING:
                reason = "missing_p"
            else:
                probability = parse_p(token)
                if int(pos) < 1 or not chrom or not snp:
                    reason = "invalid_coordinate_or_identifier"
                else:
                    y = float(-probability.log10()) if probability else zero_floor
                    valid.append(dict(line=line, chrom=chrom, snp=snp, pos=int(pos),
                                      p_raw=token, p=probability, neglog10=y,
                                      zero_censored=not probability))
        except DecimalException:
            reason = "invalid_p"
        except ValueError:
            try:
                parse_p(token)
            except ValueError:
                reason = "invalid_p"
            else:
                reason = "invalid_position"
        if reason:
            excluded.append(dict(line=line, chrom=chrom, snp=snp, pos=pos, p_raw=token, reason=reason))
    return valid, excluded


def eigenvectors(path):
    lines = [line.split() for line in path.read_text(encoding="utf-8-sig").splitlines() if line.strip()]
    if lines and lines[0][0].lstrip("#") in {"FID", "IID"}:
        header = [value.lstrip("#") for value in lines.pop(0)]
        iid_only = "FID" not in header
        ids = [header.index("IID")] if iid_only else [header.index("FID"), header.index("IID")]
        scores = [index for index, name in enumerate(header) if re.fullmatch(r"PC\d+", name)]
        if [header[index] for index in scores] != [f"PC{i+1}" for i in range(len(scores))]:
            raise ValueError("Expected sequential PC columns starting at PC1")
        width = len(header)
    elif lines:
        width = len(lines[0])
        ids, scores, iid_only = [0, 1], list(range(2, width)), False
    else:
        raise ValueError("Empty eigenvector table")
    if not scores:
        raise ValueError("No PC columns")
    data = {}
    for row in lines:
        if len(row) != width:
            raise ValueError("Inconsistent eigenvector width")
        key = ("", row[ids[0]]) if iid_only else tuple(row[index] for index in ids)
        values = np.array([float(row[index]) for index in scores])
        if key in data or not np.isfinite(values).all():
            raise ValueError(f"Duplicate ID or non-finite PC: {key}")
        data[key] = values
    if not data:
        raise ValueError("Empty eigenvector table")
    return data, iid_only
