import json
import hashlib
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_hex
from PIL import Image

import plot_theme as theme
from regional import pack_intervals, plot_region

from plot import association, association_plot, pca_plot, genotype_plot, sensitivity_plot
from test_regressions import cli


class PlotTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.addCleanup(plt.close, "all")
        self.root = Path(directory.name)
        self.input = self.root / "input.txt"

    def test_gene_packing_and_dense_labels(self):
        intervals = [(12, 15), (1, 10), (3, 4), (4, 9), (11, 11)]
        rows = pack_intervals(intervals)
        self.assertEqual(len(set(rows)), 3)
        for i, (left, right) in enumerate(intervals):
            for j, (a, b) in enumerate(intervals[:i]):
                if left <= b and a <= right:
                    self.assertNotEqual(rows[i], rows[j])
        self.assertEqual(pack_intervals([]), [])

        self.input.write_text("CHR SNP BP TEST P\n1 a 500 ADD .01\n1 b 510 ADD .1\n1 c 520 ADD .3\n")
        ld = self.root / "study.ld"
        ld.write_text("CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n1 500 a 1 510 b .8\n")
        genes = self.root / "genes.gff3"
        genes.write_text("".join(
            f"1\tx\tgene\t{x}\t{x+1}\t.\t+\t.\tID=g{x};Name=Long_gene_name_{x}\n"
            for x in (400, 402, 404, 800)))
        fig = plot_region(SimpleNamespace(input=self.input, ld=ld, annotation=genes,
                                         window_bp=499, lead="a", threshold=.05, title=None, build="test"))
        fig.canvas.draw()
        self.assertEqual(to_hex(fig.axes[0].collections[0].get_facecolors()[0]), theme.MISSING_GRAY.lower())
        boxes = [label.get_window_extent() for label in fig.axes[1].texts]
        self.assertEqual(len(boxes), 4)
        self.assertEqual(len({box.y0 for box in boxes}), 3)
        for i, box in enumerate(boxes):
            self.assertFalse(any(box.overlaps(other) for other in boxes[:i]))

    def test_dpi_export_and_theme_hash(self):
        self.input.write_text("1 1 .1 .2\n2 2 .2 .3\n")
        output = self.root / "pca.png"
        args = ("plot.py", "pca", "--input", self.input, "--out", output, "--dpi")
        self.assertNotEqual(cli(*args, "0").returncode, 0)
        result = cli(*args, "150")
        self.assertEqual(result.returncode, 0, result.stderr)
        with Image.open(output) as image:
            self.assertEqual(image.size, (1050, 750))
        report = json.loads(Path(str(output) + ".json").read_text())
        self.assertEqual(report["dpi"], 150)
        self.assertEqual(report["parameters"]["dpi"], 150)
        self.assertEqual(report["theme_version"], theme.THEME_VERSION)
        self.assertEqual(report["helper_script_sha256"]["plot_theme.py"],
                         hashlib.sha256(Path(theme.__file__).read_bytes()).hexdigest())

    def test_association_filters_covariates_and_missing_and_plots_zero(self):
        self.input.write_text("CHR SNP BP TEST P\n1 a 10 ADD .01\n"
                              "1 b 20 ADD NA\n2 c 30 ADD 0\n1 d 10 COV1 .001\n")
        for kind in ("manhattan", "qq"):
            args = SimpleNamespace(input=self.input, kind=kind, threshold=.05, title=None)
            fig = association_plot(args)
            self.assertFalse(fig.axes[0].spines["top"].get_visible())
            self.assertEqual(fig.axes[0].spines["left"].get_linewidth(), .8)
            self.assertIn("2 valid ADD tests; 1 missing P values; 1 zero", fig.texts[0].get_text())
            self.assertTrue(all(np.isfinite(c.get_offsets()).all()
                                for c in fig.axes[0].collections))

    def test_duplicate_additive_rows_are_rejected_including_missing_p(self):
        for second_p in ("NA", ".9"):
            self.input.write_text("CHR SNP BP TEST P\n1 a 10 ADD NA\n"
                                  f"1 a 10 ADD {second_p}\n")
            with self.assertRaisesRegex(ValueError, "line 3; first occurrence at line 2"):
                association(self.input)

    def test_qq_warning_and_provenance(self):
        self.input.write_text("CHR SNP BP TEST P\n1 a 10 ADD .01\n")
        output = self.root / "qq.png"
        result = cli("plot.py", "qq", "--input", self.input, "--out", output,
                     "--model-description", "PC-adjusted linear regression")
        self.assertEqual(result.returncode, 0, result.stderr)
        with Image.open(output) as image:
            self.assertEqual(image.size, (3000, 1500))
        self.assertIn("Only 1 valid tests", result.stderr)
        self.assertIn("completeness cannot be verified", result.stderr)
        report = json.loads(Path(str(output) + ".json").read_text())
        self.assertEqual(report["sources"]["input"]["sha256"],
                         hashlib.sha256(self.input.read_bytes()).hexdigest())
        self.assertEqual(report["output"]["sha256"],
                         hashlib.sha256(output.read_bytes()).hexdigest())
        self.assertEqual(report["parameters"]["model_description"], "PC-adjusted linear regression")
        self.assertEqual(report["association_counts"]["valid_additive_tests"], 1)
        self.assertNotIn(str(self.root), json.dumps(report))

    def test_existing_sidecar_is_preserved(self):
        self.input.write_text("1 1 .1 .2\n")
        output = self.root / "pca.png"
        sidecar = Path(str(output) + ".json")
        sidecar.write_text("existing")
        result = cli("plot.py", "pca", "--input", self.input, "--out", output)
        self.assertEqual(result.returncode, 1)
        self.assertFalse(output.exists())
        self.assertEqual(sidecar.read_text(), "existing")

    def test_pca_groups_are_joined_by_ids(self):
        self.input.write_text("#FID IID PC1 PC2\na 1 1 2\nb 2 3 4\n")
        groups = self.root / "groups.tsv"
        groups.write_text("FID IID group\nb 2 South\na 1 North\n")
        args = SimpleNamespace(input=self.input, groups=groups, x_pc=1, y_pc=2, title=None)
        fig = pca_plot(args)
        self.assertEqual(to_hex(fig.axes[0].collections[0].get_facecolors()[0]), "#0072b2")
        np.testing.assert_equal(fig.axes[0].collections[0].get_offsets(), [[1., 2.]])
        groups.write_text("FID IID group\nb 2 South\n")
        with self.assertRaisesRegex(ValueError, "every PCA sample"):
            pca_plot(args)

    def test_headered_pca_uses_names_and_rejects_duplicate_headers(self):
        self.input.write_text("FID IID PC2 PC1\na a 100 1\nb b 200 2\n")
        args = SimpleNamespace(input=self.input, groups=None, x_pc=1, y_pc=2, title=None)
        fig = pca_plot(args)
        np.testing.assert_equal(fig.axes[0].collections[0].get_offsets(), [[1, 100], [2, 200]])
        for header in ("FID IID PC1 PC1", "FID IID PC1 PC3"):
            self.input.write_text(header + "\na a 1 2\n")
            with self.assertRaises(ValueError):
                pca_plot(args)

    def test_genotype_counts_use_complete_pairs(self):
        self.input.write_text("sample_id,group,trait,snp\na,A,1,0\nb,A,2,1\n"
                              "c,B,NA,2\nd,B,4,2\n")
        args = SimpleNamespace(input=self.input, marker="snp", trait_label="Weight (g)", title=None)
        fig = genotype_plot(args)
        self.assertEqual(to_hex(fig.axes[0].collections[1].get_facecolors()[0]), "#e69f00")
        self.assertEqual([t.get_text() for t in fig.axes[0].get_xticklabels()],
                         ["0\nn=1", "1\nn=1", "2\nn=1"])
        self.input.write_text(self.input.read_text().replace(",B,", ",A,"))
        self.assertEqual(len(genotype_plot(args).axes[0].collections), 1)

    def test_sensitivity_preserves_unsupported_and_unestimable_groups(self):
        locus = {"full": {"beta": 1}, "groups": {
            "A": {"left_out": {"beta": 2, "status": "insufficient_allele_support", "n": 10},
                  "random_estimable": 2, "random_effect_range": [0, 3]},
            "B": {"left_out": {"beta": None, "status": "insufficient_n", "n": 0},
                  "random_estimable": 0, "random_effect_range": None}}}
        self.input.write_text(json.dumps({"draws": 4, "loci": {"snp": locus}}))
        fig = sensitivity_plot(SimpleNamespace(input=self.input, marker="snp",
                                               trait_label="Weight (g)", title=None))
        self.assertIn("supported draws 2/4", fig.axes[0].get_yticklabels()[0].get_text())
        self.assertIn("Not estimable", [t.get_text() for t in fig.axes[0].texts])

    def test_cli_exports_and_does_not_replace_existing_file(self):
        self.input.write_text("1 1 .1 .2\n2 2 .2 .3\n")
        for extension in ("png", "pdf", "svg"):
            output = self.root / f"pca.{extension}"
            args = ("pca", "--input", self.input, "--out", output)
            result = cli("plot.py", *args)
            self.assertEqual(result.returncode, 0, result.stderr)
            content = output.read_bytes()
            self.assertGreater(len(content), 100)
            result = cli("plot.py", *args)
            self.assertEqual(result.returncode, 1)
            self.assertEqual(output.read_bytes(), content)


if __name__ == "__main__":
    unittest.main()
