import json
import hashlib
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np

from plot import association, association_plot, pca_plot, genotype_plot, sensitivity_plot
from test_regressions import cli


class PlotTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.addCleanup(plt.close, "all")
        self.root = Path(directory.name)
        self.input = self.root / "input.txt"

    def test_association_filters_covariates_and_missing_and_plots_zero(self):
        self.input.write_text("CHR SNP BP TEST P\n1 a 10 ADD .01\n"
                              "1 b 20 ADD NA\n2 c 30 ADD 0\n1 d 10 COV1 .001\n")
        for kind in ("manhattan", "qq"):
            args = SimpleNamespace(input=self.input, kind=kind, threshold=.05, title=None)
            fig = association_plot(args)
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
