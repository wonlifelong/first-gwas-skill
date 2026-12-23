"""Strict TSV, keyed alignment and exclusive publication for ecological studies."""
import csv
import hashlib
import json
import math
import re
from dataclasses import asdict
from decimal import Decimal
from pathlib import Path

import numpy as np


def table(path, first):
    with Path(path).open(encoding="utf-8-sig") as stream:
        header = stream.readline().rstrip("\n").split("\t")
        if len(header) < 2 or header[0] not in first or len(set(header)) != len(header):
            raise ValueError(f"{path}: invalid or duplicate header, expected {first}")
        if any(not x or re.search(r"\s", x) for x in header[1:]):
            raise ValueError(f"{path}: invalid column name")
        rows = {}
        for line, text in enumerate(stream, 2):
            key, *values = text.rstrip("\n").split("\t")
            if len(values) != len(header)-1 or key in rows or any(
                    not v or re.search(r"[\s\x00]", v) for v in [key, *values]):
                raise ValueError(f"{path}:{line}: duplicate ID, bad width or empty/whitespace field")
            rows[key] = values
    if not rows:
        raise ValueError(f"{path}: no rows")
    return header[1:], rows


def check_ids(ids, other, label):
    if set(ids) != set(other):
        raise ValueError(f"{label}: sample IDs differ: {sorted(set(ids) ^ set(other))}")
    return list(ids) != list(other)


def number(value):
    if not re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?", value) or not math.isfinite(float(value)):
        raise ValueError(f"Invalid finite number: {value}")
    return float(value)


def probability(value):
    if not 0 <= number(value) <= 1 or not 0 <= Decimal(value) <= 1:
        raise ValueError("Probability out of bounds")
    return value


def check_design(columns, n, extra=0):
    design = np.column_stack([np.ones(n), *columns])
    if n <= design.shape[1] + extra or np.linalg.matrix_rank(design) != design.shape[1]:
        raise ValueError("Collinear design or insufficient residual degrees of freedom")
    return design


def hashes(paths):
    return {name: hashlib.sha256(Path(path).read_bytes()).hexdigest()
            for name, path in paths.items() if path is not None}


def write_table(path, header, rows):
    with path.open("x", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n",
                            quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writerow(header)
        writer.writerows(rows)


def results(path, required):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        names = reader.fieldnames or []
        if len(set(names)) != len(names) or not set(required) <= set(names):
            raise ValueError("Malformed backend header")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError("Malformed backend row")
            yield row


def publish(options, report, backend=None):
    out = Path(options.out)
    try:
        out.mkdir(parents=True)
    except OSError as exc:
        raise ValueError(f"New output directory required: {exc}") from exc
    report.update(options=asdict(options), published=False, status="success")
    try:
        if backend:
            name, header, rows = backend(out, report)
            write_table(out/"result.tmp", header, rows)
            (out/"result.tmp").rename(out/name)
            report.update(published=True, result=name, result_sha256=hashes({"result": out/name})["result"])
    except (OSError, ValueError, RuntimeError, ArithmeticError) as exc:
        report.update(status="error", error=str(exc))
        raise RuntimeError(str(exc)) from exc
    finally:
        with (out/"report.json").open("x", encoding="utf8") as stream:
            json.dump(report, stream, indent=2, default=str, allow_nan=False)
    return report


def cli(parser, options_type, preflight, execute):
    parser.add_argument("action", choices=["preflight", "run"])
    parser.add_argument("--out", type=Path, required=True)
    args = vars(parser.parse_args())
    action = args.pop("action")
    options = options_type(**args)
    try:
        report = execute(options) if action == "run" else publish(options, preflight(options))
        print(json.dumps(report, default=str, allow_nan=False))
    except (OSError, ValueError, RuntimeError) as exc:
        parser.exit(1, f"{exc}\n")
