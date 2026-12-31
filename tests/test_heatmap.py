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

    def effects_table(self, n, flags, legacy=False):
        path = self.root / "effects.tsv"
        records = ["FEATURE EXPOSURE CONTRAST BETA P Q N STATUS FIT_STATUS CONVERGENCE_STATUS SINGULAR"]
        for i in range(1, n+1):
            code = flags.get(i, "")
            if code == "F":
                result = "NA NA NA 12 failed fit_failed not_applicable NA"
            else:
                conv = "nonconverged" if "N" in code else "converged"
                singular = "TRUE" if "S" in code else "NA" if "U" in code else "FALSE"
                result = f"{i-20} .1 .2 12 ok fitted {conv} {singular}"
            records.append(f"ASV{i} x b {result}")
        path.write_text("".join("\t".join(r.split()[:8 if legacy else 11])+"\n" for r in records))
        return SimpleNamespace(input=path, input_format="effects", labels="none", scale="auto",
                               triangle="full", title=None)

    def test_effect_strip_rendered_coordinates(self):
        import io
        from contextlib import redirect_stderr
        for n in (39, 40, 41, 100, 500, 1000):
            with self.subTest(n=n), redirect_stderr(io.StringIO()):
                flags = {1: "SN", n//2: "F", n: "U"}
                if n > 40:
                    flags[40] = "N"
                if n >= 500:
                    flags.update({i: "S" for i in range(75, 175)})
                args = self.effects_table(n, flags)
                original = args.input.read_bytes()
                meta = {}
                fig = heatmap_plot(args, meta)
                try:
                    fig.canvas.draw()
                    main, side, scale = fig.axes
                    pixels = np.asarray(fig.canvas.buffer_rgba())
                    self.assertEqual([t.get_text() for t in side.get_xticklabels()], list("SNFU"))
                    self.assertLess(main.bbox.x1, side.bbox.x0)
                    self.assertLess(side.bbox.x1, scale.bbox.x0)
                    legend = scale.get_legend().get_window_extent()
                    self.assertFalse(legend.overlaps(side.bbox))
                    self.assertFalse(legend.overlaps(fig.texts[-1].get_window_extent()))
                    labels = main.get_yticklabels()
                    boxes = [t.get_window_extent() for t in labels]
                    self.assertFalse(any(a.overlaps(b) for a, b in zip(boxes, boxes[1:])))
                    if n in (41, 100):
                        self.assertTrue(any("ASV40 [N]" in t.get_text() for t in labels))
                    if n > 40:
                        self.assertEqual(meta["heatmap"]["row_map"],
                                         [(i, f"ASV{i}", flags.get(i, "")) for i in range(1, n+1)])
                    mesh = main.collections[-1]
                    self.assertEqual(mesh.get_cmap().name, "RdBu_r")
                    expected = np.arange(1., n+1) - 20
                    expected[n//2-1] = np.nan
                    np.testing.assert_array_equal(mesh.get_array().filled(np.nan).ravel(), expected)
                    for j, (code, bars) in enumerate(zip("SNFU", side.containers)):
                        targets = sorted(i for i, codes in flags.items() if code in codes)
                        self.assertEqual(len(bars), len(targets))
                        for i, bar in zip(targets, bars):
                            x, y = bar.get_bbox().get_points().mean(axis=0)
                            np.testing.assert_allclose([x, y], [j+.5, i-.5])
                            px, py = side.transData.transform((x, y))
                            self.assertAlmostEqual(py, main.transData.transform((.5, i-.5))[1])
                            rgb = pixels[len(pixels)-1-int(py), int(px), :3]
                            np.testing.assert_allclose(rgb, np.array(bar.get_facecolor()[:3])*255, atol=1)
                    self.assertEqual(original, args.input.read_bytes())
                finally:
                    plt.close(fig)

    def test_asv40_single_warning_across_sampling_boundary(self):
        for n in (40, 41, 100):
            fig = heatmap_plot(self.effects_table(n, {40: "N"}), {})
            fig.canvas.draw()
            main, side, _ = fig.axes
            self.assertTrue(any(t.get_text().endswith("ASV40 [N]") for t in main.get_yticklabels()))
            self.assertEqual(len(side.patches), 1)
            np.testing.assert_allclose(side.patches[0].get_bbox().get_points().mean(axis=0), [1.5, 39.5])
            plt.close(fig)

    def test_effect_exports_and_row_table(self):
        for suffix in ("png", "pdf", "svg"):
            args = self.effects_table(100, {40: "N"})
            out = self.root / f"effects.{suffix}"
            command = ("plot.py", "heatmap", "--input", args.input, "--input-format", "effects",
                       "--dpi", "100", "--out", out)
            table = Path(str(out)+".rows.tsv")
            table.write_text("existing")
            self.assertNotEqual(cli(*command).returncode, 0)
            self.assertEqual(table.read_text(), "existing")
            self.assertFalse(out.exists())
            table.unlink()
            result = cli(*command)
            self.assertEqual(result.returncode, 0, result.stderr)
            lines = table.read_text().splitlines()
            self.assertEqual(len(lines), 101)
            self.assertEqual(lines[40], "40\tASV40\tN")
            if suffix == "png":
                rgb = plt.imread(out)[:, :, :3]
                self.assertTrue(np.any(np.all(np.isclose(rgb, [213/255, 94/255, 0]), axis=2)))
            elif suffix == "svg":
                self.assertIn("#d55e00", out.read_text(encoding="utf8").lower())
            else:
                self.assertTrue(out.read_bytes().startswith(b"%PDF-"))

    def test_normal_and_legacy_effects(self):
        for legacy in (True, False):
            fig = heatmap_plot(self.effects_table(100, {}, legacy), {})
            fig.canvas.draw()
            strips = [a for a in fig.axes if a.get_label() == "fit diagnostics"]
            self.assertEqual(len(strips), int(not legacy))
            if strips:
                self.assertFalse(strips[0].patches)
            plt.close(fig)
