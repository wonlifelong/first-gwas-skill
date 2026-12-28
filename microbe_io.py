"""Strict TSV, keyed alignment and exclusive publication for ecological studies."""
import csv
import hashlib
import json
import math
import re
import sys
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


def model_columns(diagnostic, has_estimate):
    """Feature-level evidence is shared by all exposure contrasts."""
    if diagnostic is None:  # Fixed-only runs do not collect mixed-model checks.
        return ("fitted" if has_estimate else "unassessed", "not_applicable", "NA")
    convergence = diagnostic["convergence"]
    if convergence == "fit_failed":
        return ("fit_failed", "not_applicable", "NA")
    singular = diagnostic["singular"]
    has_fit = has_estimate or singular is not None or convergence in {"converged", "nonconverged"}
    return ("fitted" if has_fit else "unassessed", convergence,
            "NA" if singular is None else str(singular).upper())


def read_plot_report(path):
    def unique_fields(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"Duplicate report.json key: {key}")
            result[key] = value
        return result

    return json.loads(path.read_text(encoding="utf-8-sig"), object_pairs_hook=unique_fields)


def check_plot_report(rows, models, report):
    """Compare feature-level evidence independently of the published file hash."""
    if report is None:
        return "no_report"
    if "retained" in report and (not isinstance(report["retained"], list) or
                                 not all(isinstance(x, str) for x in report["retained"]) or
                                 sorted(report["retained"]) != sorted(models)):
        raise ValueError("Feature set mismatch between abundance.tsv and report.json")
    estimates = {row["FEATURE"] for row in rows if row["STATUS"] == "ok"}
    details = report.get("fit_diagnostics", {})
    fixed_only = report.get("random_effects") == []
    if not isinstance(details, dict) or (not details and not fixed_only):
        raise ValueError("Missing or invalid report.json fit_diagnostics for abundance.tsv")
    if details and set(details) != set(models):
        raise ValueError("Feature set mismatch in report.json fit_diagnostics")
    explicit = "fit_diagnostics_version" in report or any(
        isinstance(item, dict) and "fit_status" in item for item in details.values())
    derived = False
    for name, actual in models.items():
        item = details.get(name)
        if details:
            if not isinstance(item, dict) or not {"convergence", "singular"} <= item.keys():
                raise ValueError(f"Incomplete report.json fit_diagnostics for {name}")
            conv, flag = item["convergence"], item["singular"]
            allowed = ("converged", "nonconverged", "unassessed", "fit_failed", "not_applicable")
            if conv not in allowed or (flag is not None and type(flag) is not bool):
                raise ValueError(f"Invalid report.json convergence or singular flag for {name}")
            if report.get("random_effects") and conv == "not_applicable":
                raise ValueError(f"Invalid CONVERGENCE_STATUS for random fit {name} in report.json")
            if fixed_only and (conv != "not_applicable" or flag is not None):
                raise ValueError(f"Unexpected mixed-model diagnostics for {name} in report.json")
            if conv == "fit_failed" and flag is not None:
                raise ValueError(f"Unexpected SINGULAR flag for failed fit {name} in report.json")
        expected = model_columns(item, name in estimates)
        if item is not None and "fit_status" in item:
            if item["fit_status"] != expected[0]:
                raise ValueError(f"FIT_STATUS mismatch for {name} in report.json")
        elif explicit:
            raise ValueError(f"Missing FIT_STATUS for {name} in report.json")
        else:
            derived = True
        for field, observed, target in zip(("FIT_STATUS", "CONVERGENCE_STATUS", "SINGULAR"), actual, expected):
            if observed != target:
                raise ValueError(f"{name} {field} mismatch: abundance.tsv={observed}, report.json={target}")
    for field, index, value in [
        ("singular_features", 2, "TRUE"), ("nonconverged_features", 1, "nonconverged"),
        ("failed_fit_features", 0, "fit_failed"), ("convergence_unassessed", 1, "unassessed"),
    ]:
        if field in report:
            names = {name for name, values in models.items() if values[index] == value}
            if (not isinstance(report[field], list) or
                    not all(isinstance(x, str) for x in report[field]) or sorted(report[field]) != sorted(names)):
                raise ValueError(f"Diagnostic mismatch in report.json {field}")
    if "singular_unassessed" in report:
        unknown = [name for name, values in models.items() if values[2] == "NA" and
                   (values[1] != "not_applicable" or values[0] == "fit_failed")]
        unassessed = report["singular_unassessed"]
        if (not isinstance(unassessed, list) or not all(isinstance(x, str) for x in unassessed)
                or sorted(unassessed) != sorted(unknown)):
            raise ValueError("Diagnostic mismatch in report.json singular_unassessed")
    return "derived" if derived else "matched"


def check_backend_diagnostics(directory, report, names, models, metadata):
    """Resolve f0... against the retained feature order, independently of TSV row order in R."""
    if directory is None:
        return "not_checked"
    paths = {name: directory/name for name in ("singularity.tsv", "convergence.tsv")}
    present = {name: path for name, path in paths.items() if path.exists()}
    report = report or {}
    strict = report.get("fit_diagnostics_version") == 3
    mixed = bool(report.get("random_effects") or report.get("backend_diagnostic_sha256") is not None
                 or any(conv != "not_applicable" or fit == "fit_failed" for fit, conv, _ in models.values()))
    if not present and not mixed:
        return "not_applicable" if report.get("random_effects") == [] else "unavailable"
    if strict and mixed and len(present) != 2:
        raise ValueError("Missing backend diagnostics: " + ", ".join(sorted(paths.keys() - present.keys())))
    if present and report.get("random_effects") == []:
        raise ValueError("Unexpected backend diagnostics for fixed-only report.json")
    if len(present) != 2:
        message = "Backend diagnostics incomplete: " + ", ".join(sorted(paths.keys() - present.keys()))
        print("Warning: " + message, file=sys.stderr)
        if metadata is not None:
            metadata.setdefault("warnings", []).append(message)
        if not present:
            return "unavailable"
    retained = report.get("retained", names)
    if retained != names:
        raise ValueError("Backend feature mapping mismatch: report.json retained order vs abundance.tsv")
    mapping = {f"f{i}": name for i, name in enumerate(names)}
    details = report.get("fit_diagnostics", {})
    if not isinstance(details, dict) or not all(isinstance(v, dict) for v in details.values()):
        raise ValueError("Invalid report.json fit_diagnostics")
    flags = {}
    compared = False
    for filename, path in present.items():
        seen = set()
        convergence = filename == "convergence.tsv"
        required = ["feature", "convergence" if convergence else "singular"]
        if strict and convergence:
            required += ["singular", "optimizer_code", "lme4_code", "detail"]
        for row in results(path, required):
            key = row["feature"]
            if key not in mapping or key in seen:
                raise ValueError(f"{filename}: duplicate or unexpected feature {key}")
            seen.add(key)
            name = mapping[key]
            item = details.get(name, {})
            model = models.get(name)
            if "singular" in row:
                flag = row["singular"]
                if flag not in {"TRUE", "FALSE", "NA"} or flags.setdefault(key, flag) != flag:
                    raise ValueError(f"{filename}: {name} inconsistent backend SINGULAR")
                if model and model[2] != flag:
                    raise ValueError(f"{filename}: {name} SINGULAR mismatch with abundance.tsv")
                if "singular" in item and item["singular"] is not {"TRUE": True, "FALSE": False, "NA": None}[flag]:
                    raise ValueError(f"{filename}: {name} singular mismatch with report.json")
                compared |= bool(model or "singular" in item)
            if convergence:
                state = row["convergence"]
                if state not in {"converged", "nonconverged", "fit_failed", "unassessed"}:
                    raise ValueError(f"{filename}: invalid convergence for {name}")
                if model and ((model[0] == "fit_failed") != (state == "fit_failed") or
                              (state != "fit_failed" and model[1] != state)):
                    raise ValueError(f"{filename}: {name} FIT_STATUS or CONVERGENCE_STATUS mismatch")
                for field in ("convergence", "optimizer_code", "lme4_code", "detail"):
                    if strict and field not in item:
                        raise ValueError(f"Missing {field} for {name} in report.json")
                    if field in row and field in item and (row[field] or None) != item[field]:
                        raise ValueError(f"{filename}: {name} {field} mismatch with report.json")
                compared |= bool(model or "convergence" in item)
        if seen != mapping.keys():
            raise ValueError(f"{filename}: missing features {sorted(mapping.keys() - seen)}")
    if strict or "backend_diagnostic_sha256" in report:
        if report.get("backend_diagnostic_sha256") != hashes(present):
            raise ValueError("Backend diagnostic SHA-256 mismatch with report.json")
    if not compared:
        return "unavailable"
    return "matched" if len(present) == 2 and models and report else "partial"


def plot_diagnostics(rows, metadata, report=None, directory=None):
    """Summarize once per feature before filtering missing effects or P values."""
    if report is not None:
        version = report.get("fit_diagnostics_version")
        if "fit_diagnostics_version" in report and (type(version) is not int or version not in (1, 2, 3)):
            raise ValueError("Invalid or unsupported report.json fit_diagnostics_version")
        if "backend_diagnostic_sha256" in report and version != 3:
            raise ValueError("Backend hashes require fit_diagnostics_version 3")
        if version == 3:
            for field in ("retained", "random_effects"):
                if not isinstance(report.get(field), list):
                    raise ValueError(f"Missing or invalid {field} in report.json")
            if report["random_effects"] and not isinstance(report.get("backend_diagnostic_sha256"), dict):
                raise ValueError("Missing backend diagnostic SHA-256 hashes in report.json")
    fields = ("FIT_STATUS", "CONVERGENCE_STATUS", "SINGULAR")
    present = set(fields).intersection(rows[0]) if rows else set()
    names = list(dict.fromkeys(row["FEATURE"] for row in rows if "FEATURE" in row))
    if not present:
        if report and report.get("fit_diagnostics_version") == 3:
            raise ValueError("Missing abundance.tsv diagnostic columns for version 3 report")
        backend = check_backend_diagnostics(directory, report, names, {}, metadata)
        if metadata is not None:
            metadata["model_diagnostics"] = {"available": False, "report_check": "legacy_table", "backend_check": backend}
        return {}, "Model diagnostics unavailable in this table"
    if len(present) != len(fields) or "FEATURE" not in rows[0]:
        raise ValueError("Incomplete abundance model diagnostic columns")
    models = {}
    for row in rows:
        name = row["FEATURE"]
        fit, conv, singular = values = tuple(row[field] for field in fields)
        if (fit not in {"fitted", "fit_failed", "unassessed"} or
                conv not in {"converged", "nonconverged", "not_applicable", "unassessed"} or
                singular not in {"TRUE", "FALSE", "NA"}):
            raise ValueError(f"Invalid model diagnostics for {name}")
        if models.setdefault(name, values) != values:
            raise ValueError(f"Inconsistent model diagnostics across contrasts for {name}")

    check = check_plot_report(rows, models, report)
    backend = check_backend_diagnostics(directory, report, names, models, metadata)
    if check == "no_report":
        message = "No report.json: model diagnostics could not be cross-checked"
        print("Warning: " + message, file=sys.stderr)
        if metadata is not None:
            metadata.setdefault("warnings", []).append(message)
    labels = {"S": "Singular", "N": "Nonconverged", "F": "Fit failed", "U": "Unassessed"}
    groups = {code: [] for code in labels}
    flags = {}
    for name, (fit, conv, singular) in models.items():
        codes = ""
        if singular == "TRUE":
            codes += "S"
        if conv == "nonconverged":
            codes += "N"
        if fit == "fit_failed":
            codes += "F"
        elif fit == "unassessed" or conv == "unassessed" or (singular == "NA" and conv != "not_applicable"):
            codes += "U"
        if codes:
            flags[name] = codes
            for code in codes:
                groups[code].append(name)

    if metadata is not None:
        metadata["model_diagnostics"] = {
            "available": True, "report_check": check, "backend_check": backend, "feature_count": len(models),
            "features": {labels[k].lower().replace(" ", "_"): v for k, v in groups.items()},
        }
    summary = []
    for code, names in groups.items():
        if not names:
            continue
        summary.append(f"[{code}] {labels[code]} ({len(names)})")
        message = f"{labels[code]}: {len(names)} feature(s): " + ", ".join(names)
        print("Warning: " + message, file=sys.stderr)
        if metadata is not None:
            metadata.setdefault("warnings", []).append(message)
    return flags, "   |   ".join(summary)
