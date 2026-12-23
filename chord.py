"""Validate and render undirected, weighted chord diagrams."""
import csv
import math
from argparse import Namespace
from decimal import Decimal, InvalidOperation
from importlib import import_module, metadata
from pathlib import Path
from typing import Any

from matplotlib.figure import Figure
from matplotlib.patches import Patch

import plot_theme as theme

Edge = tuple[str, str, float]


def _weight(token: str) -> Decimal:
    try:
        value = Decimal(token)
    except InvalidOperation:
        raise ValueError(f"Invalid chord weight {token!r}") from None
    if not value.is_finite() or value < 0:
        raise ValueError("Chord weights must be finite and nonnegative")
    return value


def _matrix_edges(rows: list[list[str]]) -> list[tuple[str, str, Decimal]]:
    labels = rows[0][1:]
    if not labels or "" in labels or len(set(labels)) != len(labels):
        raise ValueError("Matrix column labels must be nonempty and unique")
    data = {}
    for row in rows[1:]:
        if len(row) != len(labels) + 1 or row[0] in data:
            raise ValueError("Expected a square matrix with unique row labels")
        data[row[0]] = dict(zip(labels, map(_weight, row[1:])))
    if data.keys() != set(labels):
        raise ValueError("Matrix row and column labels must match")
    edges = []
    for index, source in enumerate(labels):
        if data[source][source] != 0:
            raise ValueError("The matrix diagonal must be zero")
        for target in labels[index + 1:]:
            if data[source][target] != data[target][source]:
                raise ValueError(f"Matrix must be symmetric at {source!r}, {target!r}")
            edges.append((source, target, data[source][target]))
    return edges


def _table_edges(rows: list[list[str]]) -> list[tuple[str, str, Decimal]]:
    columns = ["source", "target", "weight"]
    if rows[0] != columns:
        raise ValueError("Expected an edge table with header source, target, weight")
    edges = []
    seen = set()
    for row in rows[1:]:
        if len(row) != 3 or not all(row[:2]):
            raise ValueError("Each edge needs a source, target and weight")
        source, target, token = row
        if source == target:
            raise ValueError(f"Self-links are not supported: {source!r}")
        key = frozenset((source, target))
        if key in seen:
            raise ValueError(f"Duplicate undirected edge: {source!r}, {target!r}")
        seen.add(key)
        edges.append((source, target, _weight(token)))
    return edges


def read_chord(path: Path, input_format: str = "auto") -> tuple[str, list[Edge]]:
    """Read a CSV/TSV matrix or edge table and return positive undirected edges."""
    delimiter = {".csv": ",", ".tsv": "\t"}.get(path.suffix.lower())
    if delimiter is None:
        raise ValueError("Chord input extension must be CSV or TSV")
    if input_format not in {"auto", "matrix", "edges"}:
        raise ValueError("Chord input format must be auto, matrix or edges")
    try:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            rows = [[cell.strip() for cell in row]
                    for row in csv.reader(stream, delimiter=delimiter, strict=True) if row]
    except csv.Error as error:
        raise ValueError(f"Invalid chord table: {error}") from error
    if not rows:
        raise ValueError("Chord input is empty")
    if input_format == "auto":
        input_format = "edges" if rows[0] == ["source", "target", "weight"] else "matrix"
    parsed = _table_edges(rows) if input_format == "edges" else _matrix_edges(rows)
    edges = []
    for source, target, weight in parsed:
        if weight == 0:
            continue
        value = float(weight)
        if not math.isfinite(value) or value == 0:
            raise ValueError("Positive chord weights must fit the plotting numeric range")
        first, second = sorted((source, target))
        edges.append((first, second, value))
    if not edges:
        raise ValueError("Chord input needs at least one positive edge")
    return input_format, sorted(edges)


def chord_plot(args: Namespace, provenance: dict[str, Any]) -> Figure:
    """Render a validated chord diagram and record its effective plotting inputs."""
    if args.max_sectors < 2:
        raise ValueError("--max-sectors must be at least 2")
    input_format, edges = read_chord(args.input, args.input_format)
    labels = sorted({label for source, target, _ in edges for label in (source, target)})
    if len(labels) > args.max_sectors:
        raise ValueError(f"Found {len(labels)} active sectors (limit {args.max_sectors}); "
                         "aggregate categories or raise --max-sectors")
    try:
        circos_class = import_module("pycirclize").Circos
    except ImportError as error:
        raise ValueError('Chord rendering requires pyCirclize and its dependencies. '
                         'Install with python -m pip install ".[chord]".') from error

    # A common scale preserves relative widths and avoids overflow in sector totals.
    scale = max(weight for _, _, weight in edges)
    positions = dict.fromkeys(labels, 0.0)
    links = []
    for source, target, weight in sorted(edges, key=lambda edge: edge[2]):
        width = weight / scale
        start_source, start_target = positions[source], positions[target]
        positions[source] += width
        positions[target] += width
        if positions[source] == start_source or positions[target] == start_target:
            raise ValueError("Chord weights span too wide a range to render all positive links")
        links.append(((source, start_source, positions[source]),
                      (target, start_target, positions[target])))

    colors = dict(zip(labels, theme.discrete_palette(len(labels))))
    numbered = len(labels) > 7 or any(len(label) > 24 for label in labels)
    circos = circos_class(positions, space=min(4, 60 / len(labels)))
    for index, sector in enumerate(circos.sectors, 1):
        sector.add_track((93, 100)).axis(fc=colors[sector.name], ec="#404040", lw=.4)
        sector.text(str(index) if numbered else sector.name, r=106, size=theme.LABEL_SIZE, family=theme.FONT,
                    orientation="vertical")
    for source, target in links:
        circos.link(source, target, color=colors[source[0]], alpha=.55,
                    ec="#404040", lw=.3, allow_twist=False)

    provenance["versions"]["pycirclize"] = metadata.version("pycirclize")
    provenance["chord"] = {
        "input_format": input_format, "sectors": len(labels), "edges": len(edges),
    }
    fig = circos.plotfig(figsize=(8, 8))
    if args.title:
        fig.suptitle(args.title, fontsize=theme.TITLE_SIZE, family=theme.FONT, weight="semibold")
    if numbered:
        handles = [Patch(facecolor=colors[label], label=f"{index}. {label}")
                   for index, label in enumerate(labels, 1)]
        columns = 2 if len(labels) > 1 else 1
        legend_height = .23 * math.ceil(len(labels) / columns)
        fig.set_figheight(8.65 + legend_height)
        fig.subplots_adjust(bottom=1 - 7.4 / fig.get_figheight())
        fig.legend(handles=handles, loc="lower center", ncol=columns,
                   frameon=False, fontsize=theme.TICK_SIZE)
    return fig
