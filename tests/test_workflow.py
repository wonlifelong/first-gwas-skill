import argparse
import csv
from decimal import Decimal
import json
from pathlib import Path
import tempfile
import unittest
import xml.etree.ElementTree as ET

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

from annotate import enrich, map_genes
from audit import results, sample_table
from gwas import validate_trait
from plot import Output, main, draw_association, draw_pca
from plot_data import association, chromosome_order, ranks
from stress import audit, fit, chi_square_sf, test_interaction


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def file(self, name, value):
        path = self.root / name
        path.write_text(value, encoding="utf8")
        return path

    def output(self):
        return Output(self.root, argparse.Namespace())

    def test_bh_and_chisquare(self):
        np.testing.assert_allclose(ranks([.01, .04, .03, .002]), [.02, .04, .04, .008])
        self.assertAlmostEqual(chi_square_sf(3.841458820694, 1), .05, places=10)

    def test_probability_and_chromosomes(self):
        path = self.file("plink", "#CHROM ID POS P TEST\nchr2 a 5 1e-400 ADD\n"
                         "chr10 b 10 0 ADD\nchr2 c 6 NA ADD\nchr2 d 7 -0.1 ADD\n"
                         "chr2 e 8 0.1 DOM\nscaffold f 12 0.5 ADD\n")
        rows, excluded = association(path, {}, 300, "ADD")
        self.assertEqual(rows[0]["neglog10"], 400)
        self.assertTrue(rows[1]["zero_censored"])
        self.assertEqual([row["reason"] for row in excluded], ["missing_p", "invalid_p", "other_test"])
        self.assertEqual(sorted(["chr10", "scaffold", "chr2"], key=chromosome_order),
                         ["chr2", "chr10", "scaffold"])
        with self.assertRaisesRegex(ValueError, "missing or duplicate headers"):
            association(self.file("empty", ""), {}, 300, "ADD")

    def test_manhattan_mapping_and_threshold(self):
        path = self.file("assoc", "chrom id pos prob\nchr2 a 5 0.001\nchr10 b 10 0.02\n")
        fig, ax = plt.subplots()
        self.addCleanup(plt.close, fig)
        args = argparse.Namespace(input=path, kind="manhattan", p_floor=1e-300, test="ADD",
                                  chrom="chrom", snp="id", pos="pos", p="prob", chrom_order=None,
                                  colors=["blue", "orange"], size=10, alpha=1, linewidth=1,
                                  top=1, label=[], fdr=None, threshold=None, bonferroni=.05)
        out = self.output()
        draw_association(args, ax, out)
        self.assertEqual(out.meta["chromosome_offsets"], {"chr2": 0, "chr10": 5})
        self.assertAlmostEqual(ax.lines[0].get_ydata()[0], -np.log10(.025))
        np.testing.assert_allclose(ax.collections[1].get_offsets()[0], [15, -np.log10(.02)])

    def test_qq_known_values(self):
        path = self.file("assoc", "CHR SNP BP P\n1 a 5 0.5\n1 b 6 0.5\n")
        fig, ax = plt.subplots()
        self.addCleanup(plt.close, fig)
        args = argparse.Namespace(input=path, kind="qq", p_floor=1e-300, test="ADD",
                                  chrom=None, snp=None, pos=None, p=None, band=True,
                                  lambda_gc=True, linewidth=1, size=10, alpha=1)
        out = self.output()
        draw_association(args, ax, out)
        self.assertAlmostEqual(out.meta["lambda_gc"], 1)
        points = ax.collections[-1].get_offsets()
        np.testing.assert_allclose(points[:, 0], -np.log10(np.array([1,2])/3))

    def test_audit_adjustment_table(self):
        path = self.file("assoc", "TEST P\nADD 0.01\nADD 0.04\nADD 0.03\nADD 0.002\n")
        target = self.root / "adjusted.tsv"
        report = results(argparse.Namespace(file=path, threshold=.05, adjust_out=target))
        self.assertEqual(report["valid_tests"], 4)
        with target.open() as stream:
            table = list(csv.DictReader(stream, delimiter="\t"))
        np.testing.assert_allclose([float(row["P_BH"]) for row in table], [.02, .04, .04, .008])
        np.testing.assert_allclose([float(row["P_BONFERRONI"]) for row in table], [.04,.16,.12,.008])

    def test_underflow_preserves_rank_corrections_and_threshold(self):
        table = self.file("extreme", "CHR SNP BP TEST P\n1 a 1 ADD 1e-400\n"
                          "1 b 2 ADD 1e-550\n1 c 3 ADD 1e-450\n")
        target = self.root / "adjusted.tsv"
        report = results(argparse.Namespace(file=table, threshold="1e-500", adjust_out=target))
        self.assertEqual(report["top_hit"]["SNP"], "b")
        self.assertEqual(report["top_hit"]["P"], "1E-550")
        self.assertEqual(report["significant_rows"], 1)
        with target.open() as stream:
            result_rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual([Decimal(row["P_BH"]) for row in result_rows],
                         [Decimal("1e-400"), Decimal("3e-550"), Decimal("1.5e-450")])

        fig, axis = plt.subplots()
        self.addCleanup(plt.close, fig)
        args = argparse.Namespace(input=table, kind="qq", p_floor=1e-300, test="ADD",
                                  chrom=None, snp=None, pos=None, p=None, band=False,
                                  lambda_gc=True, linewidth=1, size=10, alpha=1)
        out = self.output()
        draw_association(args, axis, out)
        self.assertTrue(np.isfinite(out.meta["lambda_gc"]))
        with (self.root/"data.tsv").open() as stream:
            plot_rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual([Decimal(row["fdr"]) for row in plot_rows],
                         [Decimal(row["P_BH"]) for row in result_rows])
        table.write_text("CHR SNP BP TEST P\n1 z 1 ADD 0\n1 b 2 ADD 1e-550\n")
        draw_association(args, axis, self.output())
        report = results(argparse.Namespace(file=table, threshold="1e-500"))
        self.assertTrue(report["top_hit"]["P_reported_zero"])
        self.assertEqual(report["reported_zero_p"], 1)

    def test_interaction_against_joint_design_matrix(self):
        groups = np.repeat(["A", "B", "C"], 8)
        dosage = np.tile([0., 1., 0., 2., 0., 0., 2., 1.], 3)
        trait = (.4 + (groups == "B")) * dosage + np.random.default_rng(63).normal(size=24)
        out = test_interaction(groups, dosage, trait)
        categories = np.column_stack([groups == group for group in ("A", "B", "C")])
        design = np.column_stack([categories, dosage[:, None] * categories])
        inv = np.linalg.pinv(design)
        beta = inv @ trait
        residuals = trait - design @ beta
        scored = inv * residuals
        cov = (scored @ scored.T) * len(trait) / (len(trait)-design.shape[1])
        contrast = np.array([[0, 0, 0, -1, 1, 0], [0, 0, 0, -1, 0, 1]])
        delta = contrast @ beta
        expected = delta @ np.linalg.solve(contrast @ cov @ contrast.T, delta)
        self.assertAlmostEqual(out["wald"], expected)

    def test_single_carrier_and_family_dependence(self):
        group = np.repeat(["A", "B"], 8)
        dosage = np.tile([0., 0., 0., 1., 1., 1., 2., 2.], 2)
        family = np.repeat(np.arange(8), 2)
        y = dosage + np.repeat(np.arange(8) * .8, 2) + np.arange(16) % 3 / 10
        out = audit(group, y, dosage, 30, 25, family)
        self.assertEqual(out["interaction"]["status"], "family_dependence_unmodeled")
        self.assertIsNone(out["interaction"]["p"])
        self.assertEqual(out["groups"]["A"]["family_reference"]["status"], "ok")
        dosage[:8] = [0, 0, 0, 0, 0, 0, 0, 1]
        out = test_interaction(group, dosage, y)
        self.assertEqual(out["status"], "sparse_allele_support")
        self.assertIsNone(out["p"])
        self.assertIsNotNone(out["group_estimates"]["A"]["beta"])

    def test_pca_denominator_and_ids(self):
        path = self.file("pca", "F A 0 1\nF B 1 2\n")
        eigen = self.file("eigen", "4\n2\n")
        groups = self.file("groups", "FID IID group\nF B X\nF C Y\n")
        fig, ax = plt.subplots()
        self.addCleanup(plt.close, fig)
        args = argparse.Namespace(input=path, eigenval=eigen, pc=[1,2], total_variance=None,
                                  groups=groups, group_col="group", ellipse=False, labels=False,
                                  colors=["blue"], alpha=1, size=10, linewidth=1)
        out = self.output()
        draw_pca(args, ax, out)
        self.assertEqual(ax.get_xlabel(), "PC1")
        self.assertEqual(out.meta["unmatched_vectors"], 1)
        self.assertEqual(out.meta["unmatched_groups"], 1)
        args.total_variance = 10
        draw_pca(args, ax, out)
        self.assertEqual(ax.get_xlabel(), "PC1 (40.00%)")

    def test_missing_and_duplicate_input(self):
        duplicate = self.file("pheno", "FID IID y\nF A 2\nF A 3\n")
        with self.assertRaisesRegex(ValueError, "duplicate"):
            sample_table(duplicate, ["y"])
        self.file("cohort.fam", "F A 0 0 0 -9\nF B 0 0 0 1\n")
        with self.assertRaisesRegex(ValueError, "both classes"):
            validate_trait(self.root/"cohort", "logistic", 0)
        with self.assertRaisesRegex(ValueError, "vary"):
            validate_trait(self.root/"cohort", "linear", 0)

    def test_non_estimable_groups(self):
        result = fit(np.array(["A"]*4), np.zeros(4), np.arange(4, dtype=float))
        self.assertEqual(result["status"], "no_within_group_variation")
        self.assertEqual(fit(np.array(["A"]*2), np.arange(2, dtype=float),
                             np.arange(2, dtype=float))["status"], "insufficient_n")

    def test_family_reference_matches_deletion_size(self):
        groups = np.repeat(["A", "B", "C"], 8)
        families = np.repeat(np.arange(6), 4)
        dosage = np.tile([0., 1., 0., 2.], 6)
        outcome = dosage + np.random.default_rng(17).normal(size=24)
        result = audit(groups, outcome, dosage, 20, 17, families)
        reference = result["groups"]["B"]["family_reference"]
        self.assertEqual(reference["status"], "ok")
        self.assertEqual({row["n"] for row in reference["random_runs"]}, {16})
        self.assertEqual({row["n"] for row in result["groups"]["B"]["random_runs"]}, {16})
        dosage[0] = np.nan
        rejected = audit(groups, outcome, dosage, 3, 17, families)
        self.assertEqual(rejected["groups"]["B"]["family_reference"]["status"],
                         "unequal_family_sizes_after_missingness")

    def test_enrichment_and_mapping(self):
        args = argparse.Namespace(genes=self.file("genes", "a\nb\n"),
                                  background=self.file("bg", "a\nb\nc\nd\n"),
                                  terms=self.file("terms", "namespace gene term\nGO a T\nGO b T\nGO c U\n"),
                                  namespace="GO")
        rows, meta = enrich(args)
        self.assertAlmostEqual(rows[0]["p"], 1/6)
        self.assertAlmostEqual(rows[0]["fdr"], 1/3)
        self.assertEqual(meta["tested_terms"], 2)
        args = argparse.Namespace(variants=self.file("variants", "CHR SNP BP\nchr1 s 9\nchr2 t 3\n"),
                                  annotation=self.file("annotation", "chr1\tx\tgene\t10\t20\t.\t+\t.\tID=a\n"),
                                  chrom="CHR", pos="BP", snp="SNP", window=1)
        rows, meta = map_genes(args)
        self.assertEqual([r["gene"] for r in rows], ["a", ""])
        self.assertEqual(rows[0]["distance"], 1)
        self.assertEqual(meta["mapped_variants"], 1)

    def test_render_formats(self):
        from unittest.mock import patch
        table = self.file("assoc", "CHR SNP BP P\n1 a 6 0.05\n")
        target = self.root/"render"
        with patch("sys.argv", ["plot.py", "manhattan", str(table), "--out", str(target),
                               "--dpi", "90", "--format", "pdf", "svg", "png", "tiff"]):
            main()
        ET.parse(target/"figure.svg")
        self.assertTrue((target/"figure.pdf").read_bytes().startswith(b"%PDF"))
        for extension in ("png", "tiff"):
            with Image.open(target/f"figure.{extension}") as image:
                image.load()
                self.assertEqual(image.size, (810, 450))
        self.assertEqual(json.loads((target/"run.json").read_text())["valid"], 1)


if __name__ == "__main__":
    unittest.main()
