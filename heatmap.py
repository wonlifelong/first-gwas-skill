"""Read and plot numeric matrices and PLINK linkage disequilibrium tables."""
import csv
import math
import warnings
from argparse import Namespace
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.figure import Figure
from matplotlib.patches import Patch
from numpy.typing import NDArray

import plot_theme as theme

MISSING_COLOR = theme.MISSING_GRAY


@dataclass(frozen=True)
class HeatmapData:
    """A numeric grid with labels and an explicit mask for unreported cells."""

    values: NDArray[np.float64]
    missing: NDArray[np.bool_]
    rows: list[str]
    columns: list[str]
    input_format: str
    diagnostic_flags: dict[str, str] | None = None
    diagnostic_caption: str = ""


def _fields(path: Path, delimiter: str | None) -> Iterator[tuple[int, list[str]]]:
    with path.open(encoding="utf-8-sig", newline="") as stream:
        if delimiter is None:
            for line_no, line in enumerate(stream, 1):
                if line.strip():
                    yield line_no, line.split()
            return
        reader = csv.reader(stream, delimiter=delimiter, strict=True)
        try:
            for row in reader:
                if row:
                    yield reader.line_num, [cell.strip() for cell in row]
        except csv.Error as error:
            raise ValueError(f"{path}:{reader.line_num}: invalid delimited input: {error}") from error


def _number(token: str, location: str) -> float:
    try:
        if "_" in token:
            raise ValueError
        value = float(token)
    except ValueError:
        raise ValueError(f"{location}: invalid numeric value {token!r}") from None
    if not math.isfinite(value):
        raise ValueError(f"{location}: values must be finite")
    return value


def _labels(labels: list[str], axis: str) -> None:
    if "" in labels or len(set(labels)) != len(labels):
        raise ValueError(f"{axis} labels must be nonempty and unique")


def _matrix(path: Path, labels: str) -> HeatmapData:
    delimiter = {".csv": ",", ".tsv": "\t"}.get(path.suffix.lower())
    reader = _fields(path, delimiter)
    has_rows = labels in {"rows", "both"}
    columns = []
    if labels in {"columns", "both"}:
        _, header = next(reader, (0, []))
        columns = header[int(has_rows):]
        if not columns:
            raise ValueError("Matrix column header is empty")
        _labels(columns, "Column")
    width = len(columns)
    rows = []
    values = []
    for line_no, row in reader:
        data = row[int(has_rows):]
        if not width:
            width = len(data)
        if not data or len(data) != width:
            raise ValueError(f"{path}:{line_no}: expected a consistent, nonzero number of numeric columns")
        if has_rows:
            rows.append(row[0])
        values.append([_number(token, f"{path}:{line_no}, column {index}")
                       for index, token in enumerate(data, 1 + int(has_rows))])
    if not values:
        raise ValueError("Matrix has no numeric rows")
    _labels(rows, "Row")
    grid = np.array(values, dtype=np.float64)
    return HeatmapData(grid, np.zeros(grid.shape, dtype=bool), rows, columns, "matrix")


MAX_LD_SNPS = 2_000


def _ld(path: Path) -> HeatmapData:
    reader = _fields(path, None)
    _, header = next(reader, (0, []))
    required = ("SNP_A", "SNP_B", "R2")
    if any(header.count(name) != 1 for name in required):
        raise ValueError("PLINK LD header must contain unique SNP_A, SNP_B and R2 columns")
    first, second, r_squared = (header.index(name) for name in required)
    coordinate_columns = []
    for side, snp_column in (("A", first), ("B", second)):
        for field in ("CHR", "BP"):
            name = f"{field}_{side}"
            if header.count(name) > 1:
                raise ValueError(f"PLINK LD header contains duplicate {name} columns")
            if name in header:
                coordinate_columns.append((snp_column, field, header.index(name)))
    if coordinate_columns and len(coordinate_columns) != 4:
        raise ValueError("LD coordinates require CHR_A, BP_A, CHR_B and BP_B together")
    coordinates = {}
    snps = {}
    pairs = {}
    for line_no, row in reader:
        location = f"{path}:{line_no}"
        if len(row) != len(header):
            raise ValueError(f"{location}: LD row width differs from the header")
        value = _number(row[r_squared], location)
        if not 0 <= value <= 1:
            raise ValueError(f"{location}: LD R2 must be in [0, 1]")
        a = snps.setdefault(row[first], len(snps))
        b = snps.setdefault(row[second], len(snps))
        if len(snps) > MAX_LD_SNPS:
            raise ValueError(f"LD heatmap supports up to {MAX_LD_SNPS:,} SNPs; use a smaller genomic window")
        for snp_column, field, column in coordinate_columns:
            snp, token = row[snp_column], row[column]
            if token.upper() in {".", "NA", "NAN"}:
                continue
            if field == "BP" and not token.isdecimal():
                raise ValueError(f"{location}: invalid BP coordinate {token!r} for SNP {snp!r}")
            coordinate = int(token) if field == "BP" else token
            previous = coordinates.setdefault((snp, field), coordinate)
            if previous != coordinate:
                raise ValueError(f"{location}: conflicting {field} coordinate for SNP {snp!r}: "
                                 f"{previous!r} and {coordinate!r}")
        key = min(a, b), max(a, b)
        if (a == b and value != 1) or (key in pairs and pairs[key] != value):
            raise ValueError(f"{location}: conflicting LD R2 for {row[first]!r} and {row[second]!r}")
        pairs[key] = value
    if not snps:
        raise ValueError("PLINK LD table contains no data rows")

    def genomic_key(snp):
        chrom = coordinates[snp, "CHR"]
        number = chrom[3:] if chrom.lower().startswith("chr") else chrom
        chrom_key = (0, int(number), chrom) if number.isdecimal() else (1, chrom)
        return chrom_key, coordinates[snp, "BP"], snp

    labels = list(snps)
    if coordinate_columns:
        for snp in labels:
            if (snp, "CHR") not in coordinates or (snp, "BP") not in coordinates:
                raise ValueError(f"{path}: missing LD coordinates for SNP {snp!r}")
        labels.sort(key=genomic_key)
    else:
        warnings.warn(f"{path}: LD coordinate columns are absent; axis order is unverified "
                      "and follows first SNP appearance", stacklevel=3)

    matrix_indices = [0] * len(snps)
    for index, snp in enumerate(labels):
        matrix_indices[snps[snp]] = index
    shape = (len(snps), len(snps))
    grid = np.full(shape, np.nan)
    np.fill_diagonal(grid, 1)
    for (a, b), value in pairs.items():
        i, j = matrix_indices[a], matrix_indices[b]
        grid[i, j] = grid[j, i] = value
    return HeatmapData(grid, np.isnan(grid), labels, labels, "ld")


def _effects(path: Path, metadata=None) -> HeatmapData:
    from microbe_io import hashes, number, plot_diagnostics, read_plot_report, results
    effects = {}
    records = list(results(path, ["FEATURE", "EXPOSURE", "CONTRAST", "BETA", "STATUS"]))
    report_path = path.parent/"report.json"
    report = None
    if report_path.exists() and records:
        report = read_plot_report(report_path)
        if (not isinstance(report, dict) or report.get("published") is not True or
                report.get("result_sha256") != hashes({"table": path})["table"]):
            raise ValueError("Heatmap requires a matching published report.json when present")
    flags, caption = plot_diagnostics(records, metadata, report, path.parent)
    for row in records:
        key = row["FEATURE"], f'{row["EXPOSURE"]}: {row["CONTRAST"]}'
        if key in effects or row["STATUS"] not in {"ok", "failed"}:
            raise ValueError("Duplicate or invalid community effect")
        effects[key] = number(row["BETA"]) if row["STATUS"] == "ok" else np.nan
    rows = list(dict.fromkeys(key[0] for key in effects))
    columns = list(dict.fromkeys(key[1] for key in effects))
    grid = np.array([[effects.get((r, c), np.nan) for c in columns] for r in rows])
    if not np.isfinite(grid).any():
        raise ValueError("No finite microbial effects")
    return HeatmapData(grid, np.isnan(grid), rows, columns, "effects", flags, caption)


def read_heatmap(path: Path, input_format: str = "auto", labels: str = "none", *, metadata=None) -> HeatmapData:
    """Read a matrix or PLINK LD table without coercing missing cells to zero."""
    if input_format == "auto":
        input_format = "ld" if path.suffix.lower() == ".ld" else "matrix"
    if labels not in {"none", "rows", "columns", "both"}:
        raise ValueError("Matrix labels must be none, rows, columns or both")
    if input_format == "ld":
        if labels != "none":
            raise ValueError("PLINK LD labels are read directly from SNP_A and SNP_B")
        return _ld(path)
    if input_format == "effects":
        return _effects(path, metadata)
    if input_format == "matrix":
        return _matrix(path, labels)
    raise ValueError("Heatmap input format must be auto, matrix, effects or ld")


def _color_range(data: HeatmapData, scale: str) -> tuple[str, float, float]:
    minimum, maximum = float(np.nanmin(data.values)), float(np.nanmax(data.values))
    if data.input_format == "ld":
        if scale == "correlation":
            raise ValueError("PLINK LD uses a fixed sequential [0, 1] scale")
        return "viridis", 0., 1.
    if scale == "correlation":
        if minimum < -1 or maximum > 1:
            raise ValueError("Correlation values must be in [-1, 1]")
        return "RdBu_r", -1., 1.
    if scale == "auto" and minimum < 0:
        bound = max(abs(minimum), abs(maximum))
        return "RdBu_r", -bound, bound
    if minimum == maximum:
        if minimum == 0:
            return "viridis", 0., 1.
        pad = abs(minimum) * .05
        if pad == 0:
            pad = abs(minimum)
        lower, upper = minimum - pad, maximum + pad
        minimum = lower if math.isfinite(lower) else minimum
        maximum = upper if math.isfinite(upper) else maximum
    return "viridis", minimum, maximum


def _hidden_cells(data: HeatmapData, triangle: str) -> NDArray[np.bool_]:
    if triangle == "full":
        return np.zeros(data.values.shape, dtype=bool)
    rows, columns = data.values.shape
    if (rows != columns or (data.rows and data.columns and data.rows != data.columns)
            or not np.array_equal(data.values, data.values.T, equal_nan=True)):
        raise ValueError("Triangle views require a symmetric square matrix with matching axis order")
    row, column = np.ogrid[:rows, :columns]
    return row > column if triangle == "upper" else row < column


def _ticks(size: int, labels: list[str]) -> tuple[NDArray[np.float64], list[str]]:
    positions = np.linspace(0, size - 1, min(size, 40), dtype=int)
    return positions + .5, [labels[i] if labels else str(i + 1) for i in positions]


def _effect_ticks(names, flags):
    """Choose labels in row order, reserving space for flagged features first."""
    n = len(names)
    priority = [i for i, name in enumerate(names) if name in flags]
    if len(priority) > 40:
        priority = [priority[i] for i in np.linspace(0, len(priority)-1, 40, dtype=int)]
    selected = []
    gap = math.ceil(n / 42)
    for i in priority + np.linspace(0, n-1, min(n, 40), dtype=int).tolist():
        if len(selected) == 40:
            break
        if all(abs(i-j) >= gap for j in selected):
            selected.append(i)
    return sorted(selected)


def _diagnostic_strip(ax, names, flags):
    """Fixed column positions carry meaning even in monochrome exports."""
    ax.set_label("fit diagnostics")
    ax.set_xlim(0, 4)
    ax.set_xticks(np.arange(4) + .5, list("SNFU"), fontweight="bold")
    ax.tick_params(axis="x", top=True, labeltop=True, bottom=False, labelbottom=False, length=0)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_facecolor("#f2f3f5")
    for spine in ax.spines.values():
        spine.set_visible(False)
    for col, (code, color) in enumerate(zip("SNFU", ("#0072B2", "#D55E00", "#332288", "#009E73"))):
        indices = [i for i, name in enumerate(names) if code in flags.get(name, "")]
        ax.barh(np.asarray(indices) + .5, .8, height=.8, left=col+.1,
                color=color, linewidth=0, antialiased=False, label=code)


def heatmap_plot(args: Namespace, provenance: dict[str, Any]) -> Figure:
    """Render a validated heatmap and record dimensions, missingness and styling."""
    data = read_heatmap(args.input, args.input_format, args.labels, metadata=provenance)
    cmap, minimum, maximum = _color_range(data, args.scale)
    hidden = _hidden_cells(data, args.triangle)
    rows, columns = data.values.shape
    visible_missing = data.missing & ~hidden
    provenance["heatmap"] = {
        "input_format": data.input_format, "rows": rows, "columns": columns,
        "missing_cells": int(data.missing.sum()), "triangle": args.triangle,
        "colormap": cmap, "vmin": minimum, "vmax": maximum,
    }

    effects = data.input_format == "effects"
    strip = effects and provenance["model_diagnostics"]["available"]
    if effects:
        # Leave room for 40 labels and at least two pixels per row at 100 dpi.
        height = max(9, 2 + rows * .024)
        fig = plt.figure(figsize=(10, height), layout="constrained")
        if strip:
            ax, side = fig.subplots(1, 2, sharey=True, gridspec_kw={"width_ratios": [7, 1]})
        else:
            ax = fig.subplots()
    else:
        fig, ax = plt.subplots(figsize=(8, 7), layout="constrained")
    try:
        if visible_missing.any():
            missing_layer = np.ma.masked_where(~visible_missing, np.ones(data.values.shape))
            ax.pcolormesh(missing_layer, cmap=ListedColormap([MISSING_COLOR]))
        mesh = ax.pcolormesh(np.ma.array(data.values, mask=data.missing | hidden),
                             cmap=cmap, vmin=minimum, vmax=maximum)
        flags = data.diagnostic_flags or {}
        if strip:
            _diagnostic_strip(side, data.rows, flags)
        colorbar = fig.colorbar(mesh, ax=[ax, side] if strip else ax, pad=.04, shrink=.87)
        colorbar.solids.set_rasterized(False)
        colorbar.set_label({"ld": "LD r²", "effects": "Effect"}.get(data.input_format, "Value"))
        if visible_missing.any():
            colorbar.ax.legend(handles=[Patch(facecolor=MISSING_COLOR, label="Unreported LD" if data.input_format == "ld" else "Missing effect")],
                               loc="upper left", bbox_to_anchor=(-.5, -.08),
                               frameon=False, fontsize=8)
        ax.set_xticks(*_ticks(columns, data.columns),
                      rotation=90 if data.columns or columns > 20 else 0)
        if effects:
            chosen = _effect_ticks(data.rows, flags)
            sampled = len(chosen) < rows
            labels = []
            for i in chosen:
                name = data.rows[i]
                label = f"{name} [{flags[name]}]" if name in flags else name
                labels.append(f"{i+1}  {label}" if sampled else label)
            ax.set_yticks(np.asarray(chosen) + .5, labels)
            if sampled:
                provenance["heatmap"]["row_map"] = [
                    (i, name, flags.get(name, "")) for i, name in enumerate(data.rows, 1)]
        else:
            ax.set_yticks(*_ticks(rows, data.rows))
        caption = data.diagnostic_caption
        if strip:
            caption = "     ".join(
                f"[{code}] {label} ({sum(code in value for value in flags.values())})"
                for code, label in zip("SNFU", ("Singular fit", "Nonconverged", "Fit failed", "Unassessed"))
            )
        if caption:
            fig.supxlabel(caption, fontsize=theme.TICK_SIZE)
        theme.apply_publication_style(ax)
        ax.tick_params(axis="both", length=0)
        ax.set_aspect("equal" if rows == columns and not effects else "auto")
        ax.invert_yaxis()
        if args.title:
            ax.set_title(args.title, pad=12)
    except Exception:
        plt.close(fig)
        raise
    return fig
