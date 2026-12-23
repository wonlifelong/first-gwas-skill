"""Regression tests for heatmap parsing, rendering and publication."""
import hashlib
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgba
from test_regressions import cli

from plot_theme import MISSING_GRAY
from heatmap import MISSING_COLOR, heatmap_plot, read_heatmap


class HeatmapTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.addCleanup(plt.close, "all")
        self.root = Path(folder.name)
        self.ld = self.root / "study.ld"
        self.ld.write_text("CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n"
                           "1 200 B 1 300 C .75\n1 100 A 1 200 B 0\n1 300 C 1 200 B .75\n",
                           encoding="utf-8")

    def test_labeled_tsv_and_unlabeled_gemma_matrix(self):
        tsv = self.root / "traits.tsv"
        tsv.write_text("\tA\tB\nA\t1\t-.25\nB\t-.25\t1\n", encoding="utf-8")
        gemma = self.root / "study.cXX.txt"
        gemma.write_text("1 -.25\n-.25 1\n", encoding="utf-8")
        labeled = read_heatmap(tsv, labels="both")
        np.testing.assert_array_equal(labeled.values, [[1, -.25], [-.25, 1]])
        self.assertEqual(labeled.rows, ["A", "B"])
        self.assertEqual(labeled.columns, ["A", "B"])
        np.testing.assert_array_equal(read_heatmap(gemma).values, labeled.values)

    def test_ld_mirrors_pairs_and_preserves_zero_and_missing(self):
        data = read_heatmap(self.ld)
        self.assertEqual(data.rows, ["A", "B", "C"])
        np.testing.assert_allclose(data.values, [[1, 0, np.nan], [0, 1, .75], [np.nan, .75, 1]])
        self.assertEqual(np.count_nonzero(data.missing), 2)
        self.assertFalse(data.missing[0, 1])
        self.assertTrue(data.missing[0, 2])

    def test_sparse_ld_axis_and_matrix_are_invariant_to_row_order(self):
        header = "CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n"
        pairs = ["1 100 A 1 400 D 0\n", "1 200 B 1 300 C .75\n", "1 200 B 1 400 D .5\n"]
        expected = [[1, np.nan, np.nan, 0], [np.nan, 1, .75, .5],
                    [np.nan, .75, 1, np.nan], [0, .5, np.nan, 1]]
        for order in ((0, 1, 2), (2, 0, 1)):
            with self.subTest(order=order):
                self.ld.write_text(header + "".join(pairs[i] for i in order), encoding="utf-8")
                data = read_heatmap(self.ld)
                self.assertEqual(data.rows, ["A", "B", "C", "D"])
                self.assertEqual(data.columns, data.rows)
                np.testing.assert_array_equal(data.values, expected)
                np.testing.assert_array_equal(data.missing, np.isnan(expected))

    def test_ld_sorts_chromosomes_numerically_before_positions(self):
        self.ld.write_text("CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n"
                           "10 20 C 2 400 B .2\n2 100 A X 10 D .3\n", encoding="utf-8")
        self.assertEqual(read_heatmap(self.ld).rows, ["A", "B", "C", "D"])

    def test_ld_rejects_inconsistent_coordinates_across_pair_endpoints(self):
        header = "CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n"
        for chrom, bp in (("2", 200), ("1", 201)):
            with self.subTest(chrom=chrom, bp=bp):
                self.ld.write_text(header + f"1 100 A 1 200 B .2\n{chrom} {bp} B 1 300 C .3\n",
                                   encoding="utf-8")
                with self.assertRaisesRegex(ValueError, r":3:.*conflicting.*coordinate.*'B'"):
                    read_heatmap(self.ld)

    def test_ld_without_coordinates_keeps_encounter_order(self):
        self.ld.write_text("SNP_A SNP_B R2\nD A 0\n", encoding="utf-8")
        with self.assertWarnsRegex(UserWarning, "order is unverified"):
            data = read_heatmap(self.ld)
        self.assertEqual(data.rows, ["D", "A"])
        self.assertFalse(data.missing[0, 1])

    def test_incomplete_ld_coordinates_are_rejected(self):
        for content in ("CHR_A SNP_A SNP_B R2\n1 D A 0\n",
                        "CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n1 . D 1 100 A 0\n"):
            with self.subTest(content=content):
                self.ld.write_text(content, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "coordinates"):
                    read_heatmap(self.ld)

    def test_triangle_masks_missing_and_hidden_cells_differently(self):
        self.assertEqual(MISSING_COLOR, MISSING_GRAY)
        self.assertEqual(MISSING_GRAY, "#CFCFCF")
        for triangle, zero, missing in (("upper", 1, 2), ("lower", 3, 6)):
            with self.subTest(triangle=triangle):
                args = SimpleNamespace(input=self.ld, input_format="auto", labels="none",
                                       triangle=triangle, scale="auto", title=None)
                metadata = {}
                fig = heatmap_plot(args, metadata)
                fig.canvas.draw()
                missing_colors, colors = [mesh.get_facecolors() for mesh in fig.axes[0].collections]
                hidden = 6 if triangle == "upper" else 2
                np.testing.assert_allclose(missing_colors[missing], to_rgba(MISSING_COLOR))
                self.assertEqual(colors[missing, 3], 0)
                self.assertEqual(colors[hidden, 3], 0)
                self.assertEqual(missing_colors[hidden, 3], 0)
                self.assertEqual(colors[zero, 3], 1)
                self.assertEqual(metadata["heatmap"]["missing_cells"], 2)
                self.assertEqual((metadata["heatmap"]["vmin"], metadata["heatmap"]["vmax"]), (0, 1))

    def test_invalid_matrix_and_ld_values(self):
        matrix = self.root / "matrix.csv"
        for content in ("1,NaN\n", "1,inf\n", "1,error\n", "1,1_0\n", "1,\n", "1,2\n3\n"):
            with self.subTest(content=content):
                matrix.write_text(content, encoding="utf-8")
                with self.assertRaises(ValueError):
                    read_heatmap(matrix)
        for content in ("A B NaN\n", "A B -0.01\n", "A B 1.1\n", "A B .1\nB A .2\n"):
            with self.subTest(ld=content):
                self.ld.write_text("SNP_A SNP_B R2\n" + content, encoding="utf-8")
                with self.assertRaises(ValueError):
                    read_heatmap(self.ld)

    def test_scales_triangle_validation_and_tick_thinning(self):
        matrix = self.root / "matrix.csv"
        matrix.write_text("1,-.5\n-.5,1\n", encoding="utf-8")
        args = SimpleNamespace(input=matrix, input_format="auto", labels="none",
                               triangle="upper", scale="auto", title=None)
        metadata = {}
        heatmap_plot(args, metadata)
        self.assertEqual(metadata["heatmap"]["colormap"], "RdBu_r")
        self.assertEqual((metadata["heatmap"]["vmin"], metadata["heatmap"]["vmax"]), (-1, 1))
        matrix.write_text("1,2\n1,1\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "symmetric"):
            heatmap_plot(args, {})
        args.triangle = "full"
        args.scale = "correlation"
        with self.assertRaisesRegex(ValueError, "Correlation values"):
            heatmap_plot(args, {})
        args.scale = "auto"
        np.savetxt(matrix, np.zeros((45, 43)), delimiter=",")
        fig = heatmap_plot(args, {})
        self.assertEqual(len(fig.axes[0].get_xticks()), 40)
        self.assertEqual(len(fig.axes[0].get_yticks()), 40)

    def test_exclusive_outputs_and_provenance(self):
        for suffix, magic in (("png", b"\x89PNG"), ("pdf", b"%PDF-"), ("svg", b"<?xml")):
            with self.subTest(suffix=suffix):
                output = self.root / f"ld.{suffix}"
                sidecar = Path(str(output) + ".json")
                command = ("plot.py", "heatmap", "--input", self.ld, "--triangle", "lower", "--out", output)
                result = cli(*command)
                self.assertEqual(result.returncode, 0, result.stderr)
                image, metadata = output.read_bytes(), sidecar.read_bytes()
                self.assertTrue(image.startswith(magic))
                if suffix == "svg":
                    self.assertNotIn(b"<image ", image)
                report = json.loads(metadata)
                self.assertEqual(report["heatmap"]["rows"], 3)
                self.assertEqual(report["heatmap"]["columns"], 3)
                self.assertEqual(report["heatmap"]["missing_cells"], 2)
                self.assertEqual(report["heatmap"]["triangle"], "lower")
                self.assertEqual(report["sources"]["input"]["sha256"],
                                 hashlib.sha256(self.ld.read_bytes()).hexdigest())
                self.assertEqual(report["output"]["sha256"], hashlib.sha256(image).hexdigest())
                self.assertIn("heatmap.py", report["helper_script_sha256"])
                self.assertEqual(report["helper_script_sha256"]["io_utils.py"],
                                 hashlib.sha256(Path("io_utils.py").read_bytes()).hexdigest())
                if suffix == "svg":
                    self.assertEqual(cli(*command).returncode, 1)
                    self.assertEqual(output.read_bytes(), image)
                    self.assertEqual(sidecar.read_bytes(), metadata)
                    output.unlink()
                    self.assertEqual(cli(*command).returncode, 1)
                    self.assertFalse(output.exists())
                    self.assertEqual(sidecar.read_bytes(), metadata)
