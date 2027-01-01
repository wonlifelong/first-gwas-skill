import json
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from gwas import DEFAULT_THRESHOLD, summarize_association
import gwas
from stress import audit, fit, read_input
from maize_example import prepare


ROOT = Path(__file__).resolve().parents[1]


def cli(script, *args):
    return subprocess.run([sys.executable, str(ROOT / script), *map(str, args)],
                          capture_output=True, encoding="utf-8", check=False,
                          env={**os.environ, "PYTHONIOENCODING": "utf-8"})


class StressTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.source = self.root / "input.csv"
        self.source.write_text("sample_id,group,trait,snp\n"
                               "a,A,1,0\nb,A,4,1\nc,A,2,2\nd,A,3,0\ne,B,2,NA\n",
                               encoding="utf-8")

    def test_output_cannot_overwrite_input_or_existing_report(self):
        original = self.source.read_bytes()
        existing = self.root / "existing.json"
        existing.write_bytes(b"existing report")
        for output, content in ((self.source, original), (existing, b"existing report")):
            with self.subTest(output=output):
                result = cli("stress.py", "--input", self.source, "--out", output, "--draws", 1)
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertEqual(output.read_bytes(), content)
                self.assertEqual(self.source.read_bytes(), original)

    def test_simulation_cannot_overwrite_existing_input(self):
        original = self.source.read_bytes()
        report = self.root / "new.json"
        result = cli("stress.py", "--simulate", self.source, "--out", report)
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(self.source.read_bytes(), original)
        self.assertFalse(report.exists())

    def test_no_estimable_candidate_effects_returns_failure_and_keeps_report(self):
        self.source.write_text("sample_id,group,trait,snp\na,A,NA,0\nb,B,NA,2\n",
                               encoding="utf-8")
        output = self.root / "report.json"
        result = cli("stress.py", "--input", self.source, "--out", output, "--draws", 1)
        self.assertEqual(result.returncode, 1, result.stderr)
        report = json.loads(output.read_text(encoding="utf-8"))
        self.assertEqual(report["status"], "error")
        self.assertEqual((report["total_loci"], report["estimable_loci"],
                          report["inferential_loci"]), (1, 0, 0))
        self.assertEqual(report["loci"]["snp"]["full"]["n"], 0)

    def test_group_without_complete_samples_is_reported(self):
        output = self.root / "report.json"
        result = cli("stress.py", "--input", self.source, "--out", output, "--draws", 1)
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(output.read_text(encoding="utf-8"))
        self.assertEqual(report["status"], "success")
        self.assertEqual((report["estimable_loci"], report["inferential_loci"]), (1, 0))
        self.assertIn("independent samples", report["inference_assumption"])
        locus = report["loci"]["snp"]
        self.assertEqual(locus["group_coverage"], {
            "A": {"input_n": 4, "complete_n": 4},
            "B": {"input_n": 1, "complete_n": 0},
        })
        self.assertEqual(locus["full"]["status"], "insufficient_allele_support")
        self.assertEqual(locus["interaction"]["status"], "not_estimable")
        self.assertEqual(locus["interaction"]["missing_groups"], ["B"])
        self.assertIsNone(locus["interaction"]["p_holm"])

    def test_single_carrier_cannot_produce_inference_with_either_allele_coding(self):
        groups = np.repeat("A", 10)
        dosage = np.array([0.] * 9 + [1.])
        trait = np.array([0., 1., -1.] * 3 + [3.])
        for calls in (dosage, 2 - dosage):
            with self.subTest(dosage=calls):
                result = fit(groups, calls, trait)
                self.assertEqual(result["status"], "insufficient_allele_support")
                self.assertAlmostEqual(abs(result["beta"]), 3)
                self.assertEqual(result["minor_allele_count"], 1)
                self.assertIsNone(result["p"])
                self.assertIsNone(result["ci95"])

    def test_high_leverage_suppresses_inference_despite_carrier_counts(self):
        calls = np.array([0.] * 14 + [1.] * 5 + [2.])
        result = fit(np.repeat("A", 20), calls, np.arange(20.))
        self.assertEqual(result["status"], "high_partial_leverage")
        self.assertIsNone(result["se"])

    def test_integer_arrays_match_float_fits(self):
        groups = np.repeat("A", 60)
        dosage = np.tile([0, 1, 2], 20)
        trait = np.arange(60)
        original = dosage.copy()
        integer = fit(groups, dosage, trait)
        floating = fit(groups, dosage.astype(float), trait.astype(float))
        self.assertEqual(integer, floating)
        np.testing.assert_equal(original, dosage)

    def test_csv_whitespace_cannot_create_duplicate_samples(self):
        self.source.write_text("sample_id,group,trait,snp\na,A,1,0\n a ,B,2,1\n")
        with self.assertRaisesRegex(ValueError, "sample ID"):
            read_input(self.source)

    def test_removing_supported_group_leaves_sparse_fit(self):
        groups = np.repeat(["sparse", "supported"], 20)
        calls = np.array([0.] * 19 + [1.] + [0., 2.] * 10)
        trait = np.random.default_rng(7).normal(size=40)
        result = audit(groups, trait, calls, draws=10, seed=7)
        self.assertEqual(result["full"]["status"], "ok")
        self.assertEqual(result["interaction"]["status"], "not_estimable")
        self.assertIsNone(result["interaction"]["p"])
        comparison = result["groups"]["supported"]
        self.assertIsNone(comparison["left_out"]["p"])
        self.assertEqual(comparison["random_supported_fraction"],
                         comparison["random_estimable"] / 10)


class AssociationTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "association.tsv"

    def test_threshold_applies_only_to_valid_additive_tests(self):
        self.path.write_text("SNP TEST P\nborder ADD 0.01\nbest ADD 0.001\n"
                             "covar COV 0.0001\nmissing ADD NA\n\n", encoding="utf-8")
        _, top, hits = summarize_association(self.path, 0.01)
        self.assertEqual([row[0] for row in top], ["best", "border"])
        self.assertEqual(hits, 1)
        result = cli("audit.py", "results", self.path)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)["threshold"], DEFAULT_THRESHOLD)

    def test_invalid_rows_produce_line_numbered_errors(self):
        for row in ("short ADD", "bad ADD -1", "bad ADD 1.01", "bad ADD inf", "bad ADD typo"):
            with self.subTest(row=row):
                self.path.write_text(f"SNP TEST P\n{row}\n", encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "line 2"):
                    summarize_association(self.path, 0.01)

    def test_invalid_cli_threshold_is_reported_without_plink(self):
        result = cli("gwas.py", "demo", "--out", self.path, "--threshold", "nan", "--json")
        self.assertEqual(result.returncode, 1, result.stderr)
        report = json.loads(result.stdout)
        self.assertEqual(report["failed_step"], "preflight")
        self.assertIn("--threshold", report["error_detail"])
        self.assertFalse(self.path.exists())

    def test_duplicate_p_column_is_rejected_by_both_entry_points(self):
        self.path.write_text("SNP TEST P P\nrs1 ADD 1e-9 0.9\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Duplicate association"):
            summarize_association(self.path, DEFAULT_THRESHOLD)
        result = cli("audit.py", "results", self.path)
        self.assertEqual(result.returncode, 1)
        self.assertIn("Duplicate association", json.loads(result.stdout)["error"])

    def test_duplicate_records_fail_in_audit_and_runner(self):
        for p in ("NA", "1e-9"):
            self.path.write_text("CHR SNP BP TEST P\n1 rs1 010 ADD " + p
                                 + "\n1 rs1 10 ADD 1e-9\n")
            with self.assertRaisesRegex(ValueError, "Duplicate association record"):
                summarize_association(self.path, DEFAULT_THRESHOLD)
            result = cli("audit.py", "results", self.path)
            self.assertEqual(result.returncode, 1)
            self.assertIn("Duplicate association record", json.loads(result.stdout)["error"])

    def test_no_valid_additive_tests_is_distinct_from_no_significant_hits(self):
        for p, code, hits in (("NA", 1, None), ("0.9", 0, 0)):
            with self.subTest(p=p):
                self.path.write_text(f"SNP TEST P\nrs1 ADD {p}\n", encoding="utf-8")
                result = cli("audit.py", "results", self.path)
                self.assertEqual(result.returncode, code, result.stderr)
                report = json.loads(result.stdout)
                self.assertEqual(report["status"], "error" if code else "success")
                self.assertEqual(report["valid_tests"], 1 - code)
                self.assertEqual(report["missing_tests"], code)
                self.assertEqual(report["significant_rows"], hits)


class InputAuditTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.prefix = Path(directory.name) / "genotypes"
        self.prefix.with_suffix(".bed").write_bytes(bytes([108, 27, 1, 0]))
        self.prefix.with_suffix(".bim").write_text("1 rs1 0 1 A G\n", encoding="utf-8")
        self.prefix.with_suffix(".fam").write_text(
            "".join(f"{sample} {sample} 0 0 0 -9\n" for sample in "abcd"),
            encoding="utf-8")
        self.phenotype = self.prefix.with_suffix(".tsv")

    def audit(self, model, *args, expected_code=0):
        result = cli("audit.py", "inputs", "--bfile", self.prefix, "--pheno",
                     self.phenotype, "--trait", "trait", "--model", model, *args)
        self.assertEqual(result.returncode, expected_code, result.stdout)
        return json.loads(result.stdout)

    def test_runner_rejects_inputs_changed_during_analysis(self):
        self.phenotype.write_text("FID IID trait\na a 1\nb b 2\nc c 3\nd d 4\n")
        args = gwas.parse_args(["run", "--bfile", str(self.prefix), "--pheno", str(self.phenotype),
                                "--trait", "trait", "--model", "linear", "--pcs", "1",
                                "--out", str(self.prefix.parent/"out")])
        before = hashlib.sha256(self.phenotype.read_bytes()).hexdigest()

        def mutate(*unused):
            self.phenotype.write_text("FID IID trait\na a 1\nb b 2\nc c 3\nd d 5\n")

        report = {"counts": {}, "artifacts": {}}
        with patch("gwas._plink_version", return_value=("plink", "PLINK v1.9")), \
             patch("gwas._run_plink", side_effect=mutate):
            with self.assertRaisesRegex(ValueError, "inputs changed during analysis"):
                gwas.execute(args, report=report)
        self.assertEqual(report["input_sha256"]["pheno"], before)
        self.assertEqual(report["failed_step"], "provenance")
        self.assertNotIn("result_sha256", report)

    def test_tsv_blank_and_numeric_missing_values(self):
        self.phenotype.write_text("FID\tIID\ttrait\na\ta\t\nb\tb\t-9.0\n"
                                  "c\tc\t3\nd\td\t4\n", encoding="utf-8-sig")
        report = self.audit("linear", expected_code=1)
        self.assertEqual(report["missing_trait"], 2)
        self.assertEqual(report["complete_samples"], 2)
        covariates = self.prefix.with_suffix(".covar")
        covariates.write_text("FID\tIID\tPC1\nc\tc\tNA\nd\td\t\n", encoding="utf-8")
        report = self.audit("linear", "--covar", covariates, "--covar-cols", "PC1",
                            expected_code=1)
        self.assertEqual(report["complete_samples"], 0)
        self.assertIn("No samples with complete", report["error"])

    def test_minus_nine_is_a_valid_covariate(self):
        self.phenotype.write_text("FID IID trait\na a 1\nb b 2\nc c 3\nd d 4\n")
        path = self.prefix.with_suffix(".covar")
        path.write_text("FID IID temp\na a -9.0\nb b 0\nc c 1\nd d 2\n")
        report = self.audit("linear", "--covar", path, "--covar-cols", "temp")
        self.assertEqual(report["complete_samples"], 4)

    def test_zero_matches_and_unusable_traits_fail_with_counts(self):
        for model, rows, matched, complete, message in (
            ("linear", "x x 2\ny y 3\n", 0, 0, "No matching FID/IID"),
            ("linear", "a a 2\nb b 2\n", 2, 2, "phenotype that varies"),
            ("logistic", "a a 0\nb b 1\n", 2, 1, "both controls (1) and cases (2)"),
        ):
            with self.subTest(model=model, rows=rows):
                self.phenotype.write_text("FID IID trait\n" + rows, encoding="utf-8")
                report = self.audit(model, expected_code=1)
                self.assertEqual(report["status"], "error")
                self.assertEqual(report["matched"], matched)
                self.assertEqual(report["complete_samples"], complete)
                self.assertIn(message, report["error"])

    def test_logistic_zero_is_missing_in_whitespace_table(self):
        self.phenotype.write_text("FID IID trait\na a 0.0\nb b 1\nc c 2\nd d -9\n",
                                  encoding="utf-8")
        report = self.audit("logistic", expected_code=1)
        self.assertEqual(report["missing_trait"], 2)
        self.assertEqual((report["controls"], report["cases"]), (1, 1))

    def test_covariate_preflight_detects_rank_and_residual_df(self):
        self.phenotype.write_text("FID IID trait\na a 1\nb b 2\nc c 3\nd d 4\n",
                                  encoding="utf-8")
        covariates = self.prefix.with_suffix(".covar")
        for second, message, dependent in (
            ((0, 2, 4, 6), "linearly dependent", ["PC2"]),
            ((1, 1, 1, 1), "linearly dependent", ["PC2"]),
            ((0, 1, 0, 1), "Too few complete samples", None),
        ):
            with self.subTest(second=second):
                rows = "".join(f"{sample} {sample} {index} {value}\n"
                               for index, (sample, value) in enumerate(zip("abcd", second)))
                covariates.write_text("FID IID PC1 PC2\n" + rows, encoding="utf-8")
                report = self.audit("linear", "--covar", covariates,
                                    "--covar-cols", "PC1", "PC2", expected_code=1)
                self.assertEqual(report["complete_samples"], 4)
                self.assertIn(message, report["error"])
                self.assertEqual(report.get("dependent_covariates"), dependent)
        report = self.audit("linear", "--covar", covariates, "--covar-cols", "PC1")
        self.assertEqual(report["status"], "success")

    def test_check_rejects_malformed_bim_even_when_bed_size_matches(self):
        bim = self.prefix.with_suffix(".bim")
        for line, error in (("not a BIM record", "expected six BIM fields"),
                            ("1 rs1 nan 1 A G", "invalid genetic distance"),
                            ("1 rs1 0 1.5 A G", "invalid base-pair coordinate")):
            with self.subTest(line=line):
                bim.write_text("\n" + line + "\n", encoding="utf-8")
                result = cli("gwas.py", "check", "--bfile", self.prefix, "--json")
                report = json.loads(result.stdout)
                self.assertEqual(result.returncode, 1)
                self.assertIn(f".bim:2: {error}", report["error_detail"])
        bim.write_text("\n1 rs1 0 1 A G\n\n", encoding="utf-8")
        result = cli("gwas.py", "check", "--bfile", self.prefix, "--json")
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertEqual(json.loads(result.stdout)["counts"]["input"]["variants"], 1)

    def test_check_rejects_duplicate_variant_ids(self):
        self.prefix.with_suffix(".bed").write_bytes(bytes([108, 27, 1, 0, 0]))
        self.prefix.with_suffix(".bim").write_text("1 rs1 0 1 A G\n1 rs1 0 2 A C\n",
                                                  encoding="utf-8")
        result = cli("gwas.py", "check", "--bfile", self.prefix, "--json")
        self.assertEqual(result.returncode, 1)
        self.assertIn(".bim:2: duplicate variant ID 'rs1'",
                      json.loads(result.stdout)["error_detail"])


class LogAuditTests(unittest.TestCase):
    def test_standalone_preserves_first_error(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "plink.log"
            path.write_text("Error: failed to open input\n" + "Warning: cleanup\n" * 35,
                            encoding="utf-8")
            result = cli("diagnose.py", path)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("1: Error: failed to open input", result.stdout)
            self.assertIn("建议核对", result.stdout)

    def test_warnings_cannot_crowd_out_first_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "plink.log"
            path.write_text("Warning: recoverable error in an optional step\n" * 30
                            + "Error: failed to open input\n" + "cleanup\n" * 9,
                            encoding="utf-8")
            result = cli("audit.py", "logs", path)
            self.assertEqual(result.returncode, 0, result.stdout)
            log = json.loads(result.stdout)["files"][0]
            evidence = log["evidence"]
            self.assertEqual(len(evidence), 30)
            self.assertEqual(evidence[-1]["line"], 31)
            self.assertTrue(evidence[-1]["checks"])
            self.assertNotIn(31, [entry["line"] for entry in log["tail"]])


class MaizePreparationTests(unittest.TestCase):
    def test_existing_output_and_duplicate_taxa_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            output = root / "maize.csv"
            output.write_text("keep")
            with self.assertRaises(FileExistsError):
                prepare(root / "traits", root / "hapmap", output)
            self.assertEqual(output.read_text(), "keep")
            traits = root / "traits"
            traits.write_text("Taxa\tEarHT\na\t1\na\t2\n")
            with self.assertRaisesRegex(ValueError, "duplicate trait sample"):
                prepare(traits, root / "hapmap", root / "new.csv")

    def test_valid_example_missing_traits_and_hapmap_validation(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            traits, hapmap = root / "traits", root / "hapmap"
            traits.write_text("Taxa\tEarHT\na\t1\nb\t2\nc\t3\nd\tNA\n")
            header = [f"meta{i}" for i in range(11)] + list("abcd")
            records = [[f"rs{i}", "A/G", chrom] + ["0"] * 8 + ["AA", "AG", "GG", "NN"]
                       for i, chrom in enumerate(["1", "1", "1", "2"])]
            content = "\n".join("\t".join(row) for row in [header, *records]) + "\n"
            hapmap.write_text(content)
            output = root / "new.csv"
            prepare(traits, hapmap, output)
            self.assertEqual(len(output.read_text().splitlines()), 4)
            hapmap.write_text(content + "\t".join(records[-1]) + "\n")
            with self.assertRaisesRegex(ValueError, "duplicate marker"):
                prepare(traits, hapmap, root / "other.csv")


class ValidationTests(unittest.TestCase):
    def test_invalid_counts_and_existing_output_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "calibration.csv"
            for flag in ("--repeats", "--draws"):
                result = cli("validate.py", "--out", path, flag, 0)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("must be positive", result.stderr)
                self.assertFalse(path.exists())
            path.write_text("keep", encoding="utf-8")
            result = cli("validate.py", "--out", path)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("already exists", result.stderr)
            self.assertEqual(path.read_text(encoding="utf-8"), "keep")


if __name__ == "__main__":
    unittest.main()
