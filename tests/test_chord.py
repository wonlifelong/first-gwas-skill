"""Tests for undirected chord input and shared plot publication."""
import hashlib
import json
import tempfile
import unittest
from importlib.util import find_spec
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import matplotlib.pyplot as plt
from matplotlib.colors import to_hex

from test_regressions import cli

from chord import chord_plot, read_chord
from plot_theme import discrete_palette
from plot import main


class ChordTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.input = self.root / "links.csv"
        self.input.write_text("source,target,weight\nA,B,2\nA,C,1\n", encoding="utf-8")
        self.output = self.root / "chord.svg"
        self.sidecar = self.output.with_suffix(".svg.json")

    def test_discrete_colors_and_fifteen_sectors(self):
        self.assertIn("#C99700", discrete_palette(8))
        for count in range(1, 16):
            colors = discrete_palette(count)
            self.assertEqual(len(colors), count)
            self.assertEqual(len(set(map(str.lower, colors))), count)
            self.assertNotIn("#F0E442", colors)

    @unittest.skipUnless(find_spec("pycirclize"), "optional chord dependencies are unavailable")
    def test_fifteen_sector_legend_contains_all_colors(self):
        self.input.write_text("source,target,weight\n" + "".join(f"S0,S{i},1\n" for i in range(1, 15)))
        args = SimpleNamespace(input=self.input, input_format="auto", title=None, max_sectors=15)
        fig = chord_plot(args, {"versions": {}})
        self.addCleanup(plt.close, fig)
        colors = [to_hex(handle.get_facecolor()) for handle in fig.legends[0].get_patches()]
        self.assertEqual(colors, [color.lower() for color in discrete_palette(15)])

    def test_csv_edges_and_reordered_tsv_matrix_are_equivalent(self):
        matrix = self.root / "matrix.tsv"
        matrix.write_text("\tA\tB\tC\nC\t1\t0\t0\nA\t0\t2\t1\nB\t2\t0\t0\n",
                          encoding="utf-8")
        kind, edges = read_chord(self.input)
        self.assertEqual(kind, "edges")
        self.assertEqual(edges, [("A", "B", 2.0), ("A", "C", 1.0)])
        self.assertEqual(read_chord(matrix), ("matrix", edges))

    def test_rejects_invalid_inputs(self):
        invalid = (
            (",A,B\nA,0,1\nB,2,0\n", "symmetric"),
            (",A,B\nA,1,2\nB,2,0\n", "diagonal"),
            (",A,B\nA,0,2\nC,2,0\n", "row and column labels"),
            ("source,target,weight\nA,B,-1\n", "nonnegative"),
            ("source,target,weight\nA,B,NaN\n", "finite"),
            ("source,target,weight\nA,B,inf\n", "finite"),
            ("source,target,weight\nA,B,0\n", "positive edge"),
            ("source,target,weight\nA,B,1\nB,A,2\n", "Duplicate"),
            ("source,target,weight\nA,A,2\n", "Self-links"),
        )
        for content, message in invalid:
            with self.subTest(message=message):
                self.input.write_text(content, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, message):
                    read_chord(self.input)

    def test_sector_limit_precedes_rendering(self):
        result = cli("plot.py", "chord", "--input", self.input,
                     "--out", self.output, "--max-sectors", "2")
        self.assertEqual(result.returncode, 1)
        self.assertIn("Found 3 active sectors (limit 2)", result.stderr)
        self.assertFalse(self.output.exists())
        self.assertFalse(self.sidecar.exists())

    def test_missing_dependency_has_install_hint(self):
        argv = ["plot.py", "chord", "--input", str(self.input), "--out", str(self.output)]
        with patch("sys.argv", argv), patch("chord.import_module", side_effect=ImportError), \
             patch("sys.stderr") as stderr, self.assertRaises(SystemExit) as error:
            main()
        self.assertEqual(error.exception.code, 1)
        self.assertIn('pip install ".[chord]"', stderr.write.call_args.args[0])
        self.assertFalse(self.output.exists())
        self.assertFalse(self.sidecar.exists())

    def test_existing_output_or_sidecar_is_preserved(self):
        for existing, absent in ((self.output, self.sidecar), (self.sidecar, self.output)):
            with self.subTest(existing=existing):
                existing.write_bytes(b"existing")
                result = cli("plot.py", "chord", "--input", self.input, "--out", self.output)
                self.assertEqual(result.returncode, 1)
                self.assertIn("already exists", result.stderr)
                self.assertEqual(existing.read_bytes(), b"existing")
                self.assertFalse(absent.exists())
                existing.unlink()

    @unittest.skipUnless(find_spec("pycirclize"), "optional chord dependencies are unavailable")
    def test_exports_and_records_provenance(self):
        for suffix, magic in (("png", b"\x89PNG"), ("pdf", b"%PDF-"), ("svg", b"<?xml")):
            with self.subTest(suffix=suffix):
                output = self.output.with_suffix("." + suffix)
                result = cli("plot.py", "chord", "--input", self.input, "--out", output,
                             "--model-description", "Cross-region association")
                self.assertEqual(result.returncode, 0, result.stderr)
                payload = output.read_bytes()
                self.assertTrue(payload.startswith(magic))
                report = json.loads(Path(str(output) + ".json").read_text(encoding="utf-8"))
                self.assertEqual(report["chord"], {"input_format": "edges", "sectors": 3, "edges": 2})
                self.assertEqual(report["parameters"]["model_description"], "Cross-region association")
                self.assertEqual(report["sources"]["input"]["sha256"],
                                 hashlib.sha256(self.input.read_bytes()).hexdigest())
                self.assertEqual(report["output"]["sha256"], hashlib.sha256(payload).hexdigest())
                self.assertIn("pycirclize", report["versions"])
                self.assertIn("chord.py", report["helper_script_sha256"])
