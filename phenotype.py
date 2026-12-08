"""Continuous-phenotype diagnostics and deterministic Blom INT (stdlib only)."""
import math
from statistics import NormalDist


def phenotype_value(token):
    if token.upper() in {"NA", "NAN", ".", "-9", ""}:
        return None
    value = float(token)
    if not math.isfinite(value):
        raise ValueError("Phenotypes must be finite or missing")
    return None if value == -9 else value


def fam_phenotypes(path):
    rows, seen = [], set()
    with path.open(encoding="utf-8-sig") as stream:
        for line in stream:
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 6 or tuple(fields[:2]) in seen:
                raise ValueError("Invalid FAM row or duplicate FID/IID")
            seen.add(tuple(fields[:2]))
            rows.append((tuple(fields[:2]), phenotype_value(fields[5])))
    return rows


def rank_int(values):
    """Phi^-1((average_rank - 3/8)/(n + 1/4)); preserve None and order."""
    valid = sorted((value, i) for i, value in enumerate(values) if value is not None)
    if not valid or any(not math.isfinite(value) for value, _ in valid):
        raise ValueError("INT requires finite, nonmissing phenotypes")
    if valid[0][0] == valid[-1][0]:
        raise ValueError("INT requires a phenotype that varies")
    result = [None] * len(values)
    start = 0
    while start < len(valid):
        end = start + 1
        while end < len(valid) and valid[end][0] == valid[start][0]:
            end += 1
        rank = (start + 1 + end) / 2
        score = NormalDist().inv_cdf((rank - .375) / (len(valid) + .25))
        for _, index in valid[start:end]:
            result[index] = score
        start = end
    return result


def distribution(rows):
    """Population moment skew/excess kurtosis; sample SD; linear quantiles."""
    complete = [(key, value) for key, value in rows if value is not None]
    n = len(complete)
    report = dict(n=n, missing=len(rows)-n, skewness=None, kurtosis=None,
                  excess_kurtosis=None, sd=None, outliers=[], warnings=[],
                  definitions="Moment skewness and Pearson kurtosis; excess=kurtosis-3; "
                  "sample SD (ddof=1); linear Q1/Q3; strict 3*IQR fences or 4*SD from mean")
    if not n:
        report["warnings"].append("No complete continuous phenotypes")
        return report
    values = [value for _, value in complete]
    if any(not math.isfinite(value) for value in values):
        raise ValueError("Nonfinite phenotype")
    scale = max(map(abs, values)) or 1.
    x = [v / scale for v in values]
    mean = math.fsum(v / n for v in x)
    centered = [v - mean for v in x]
    m2 = math.fsum(v*v / n for v in centered)
    sd = math.sqrt(m2 * n/(n-1)) if n > 1 else 0.
    ordered = sorted(x)
    def quantile(q):
        position = (n-1)*q
        lo = int(position)
        return ordered[lo] + (ordered[min(lo+1, n-1)]-ordered[lo])*(position-lo)
    q1, q3 = quantile(.25), quantile(.75)
    low, high = q1-3*(q3-q1), q3+3*(q3-q1)
    reported_sd = sd*scale if n > 1 else None
    if reported_sd is not None and not math.isfinite(reported_sd):
        reported_sd = None
        report["warnings"].append("SD exceeds floating-point range; reported as null")
    report.update(mean=mean*scale, sd=reported_sd,
                  q1=q1*scale, q3=q3*scale)
    if m2 and n >= 3:
        z = [v/math.sqrt(m2) for v in centered]
        report["skewness"] = math.fsum(v**3/n for v in z)
        if n >= 4:
            report["kurtosis"] = math.fsum(v**4/n for v in z)
            report["excess_kurtosis"] = report["kurtosis"]-3
    if report["skewness"] is not None and abs(report["skewness"]) > 1:
        report["warnings"].append("Absolute skewness > 1 (descriptive heuristic)")
    if report["excess_kurtosis"] is not None and abs(report["excess_kurtosis"]) > 3:
        report["warnings"].append("Absolute excess kurtosis > 3 (descriptive heuristic)")
    if not m2:
        report["warnings"].append("Constant phenotype; standardized moments are undefined")
    if n < 4:
        report["warnings"].append("Fewer than four complete samples; moments are limited")
    for (key, value), v in zip(complete, x):
        rules = []
        if v < low or v > high:
            rules.append("3*IQR")
        if sd and abs(v-mean) > 4*sd:
            rules.append("4*SD")
        if rules:
            report["outliers"].append(dict(FID=key[0], IID=key[1], value=value, rules=rules))
    if report["outliers"]:
        report["warnings"].append("Review flagged samples; no samples were automatically removed")
    report["warnings"].append("Marginal shape is not a test of model residual normality; INT is optional")
    return report


def write_int(fam, output):
    rows = fam_phenotypes(fam)
    transformed = rank_int([value for _, value in rows])
    with output.open("x", encoding="utf-8") as stream:
        stream.write("FID\tIID\tINT\n")
        for ((fid, iid), _), value in zip(rows, transformed):
            stream.write(f"{fid}\t{iid}\t{value if value is not None else 'NA'}\n")
    return dict(method="int", enabled=True, formula="Blom (rank-3/8)/(n+1/4)",
                ties="average", valid_n=sum(v is not None for v in transformed),
                phenotype_file=str(output.resolve()))
