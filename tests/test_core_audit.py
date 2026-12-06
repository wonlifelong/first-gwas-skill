import argparse
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from audit import dependent_covariates, inputs, logs, results
from gwas import inspect
from diagnose import diagnostic_hints


class CoreAuditTests(unittest.TestCase):
    def test_diagnostic_context_and_multiple_hints(self):
        self.assertFalse(diagnostic_hints("FID IID VIF"))
        self.assertFalse(diagnostic_hints("Warning: FID/IID report; VIF threshold 10"))
        self.assertEqual(len(diagnostic_hints(
            "Error: IID mismatch and singular matrix; VIF exceeds threshold")), 2)

    def test_binary_encoding_and_mixed_line_endings(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            bed = root / "test.bed"
            bed.write_bytes(bytes([108, 27, 1, 0, 0]))
            bed.with_suffix(".bim").write_bytes(b"1 rs1 0 1 A G\n")
            fam = bed.with_suffix(".fam")
            fam.write_bytes(b"".join(f"0 {i} 0 0 0 -9\r\n".encode() for i in range(5)))
            pheno, covar = root / "pheno", root / "covar"
            pheno.write_bytes(b"FID IID trait\n0 0 0\r\n0 1 1\n0 2 NA\n0 3 .\n0 4 -9\n")
            covar.write_bytes(b"FID IID age\n0 0 30\n0 1 40\n")
            report = inputs(argparse.Namespace(bfile=str(bed.with_suffix("")), model="logistic",
                                               one=True, pheno=pheno, trait="trait",
                                               covar=covar, covar_cols=["age"]))
            self.assertEqual((report["controls"], report["cases"], report["missing_trait"]), (1, 1, 3))
            self.assertEqual({Path(warning["path"]) for warning in report["warnings"]}, {fam, pheno})
            covar.write_bytes(b"FID IID age\r\n0 0 30\r\n0 1 40\r\n")
            report = inputs(argparse.Namespace(bfile=str(bed.with_suffix("")), model="logistic",
                                               one=True, pheno=pheno, trait="trait",
                                               covar=covar, covar_cols=["age"]))
            self.assertIn(covar, {Path(warning["path"]) for warning in report["warnings"]})

    def test_lambda_inverts_before_averaging_and_reports_status(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "association"
            for tokens, status in (
                (["0.5", "0.05"], "inflated"), (["0.5"], "normal"),
                (["1"], "deflated"), (["0", "0.5"], "unavailable"),
            ):
                path.write_text("TEST P\nDOM 1\nADD NA\n" +
                                "".join(f"ADD {token}\n" for token in tokens), encoding="utf-8")
                report = results(argparse.Namespace(file=path, threshold=.05))
                self.assertEqual(report["lambda_gc_status"], status)
                self.assertEqual(report["threshold_source"], "user")
                if len(tokens) == 2 and tokens[0] == "0.5":
                    self.assertAlmostEqual(report["lambda_gc"], (.4549364231 + 3.8414588207) / (.4549 * 2))

    def test_rank_deficiency_blocks_readiness(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory) / "cohort"
            base.with_suffix(".bed").write_bytes(bytes([108,27,1,0,0]))
            base.with_suffix(".bim").write_text("1 rs 0 1 A G\n")
            base.with_suffix(".fam").write_text("".join(f"0 {i} 0 0 0 -9\n" for i in range(8)))
            pheno, covars = base.with_suffix(".pheno"), base.with_suffix(".covar")
            pheno.write_text("FID IID trait\n"+"".join(f"0 {i} {1+i%2}\n" for i in range(8)))
            covars.write_text("FID IID PC1 PC2\n"+"".join(f"0 {i} {i} {i}\n" for i in range(8)))
            args = argparse.Namespace(bfile=str(base), pheno=pheno, covar=covars,
                                      covar_cols=["PC1","PC2"], trait="trait", model="logistic")
            report = inputs(args)
            self.assertFalse(report["ready_for_association"])
            self.assertEqual(report["dependent_covariates"], ["PC2"])
            table = {i: [i, i*i, i+i*i+7, 3] for i in range(8)}
            self.assertEqual(dependent_covariates(table, list(table), ["X","Y","sum","constant"]),
                             ["sum","constant"])

    def test_logs_keep_error_after_warning_limit(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "run.log"
            path.write_text("Warning: repeated notice\n"*31 +
                            "Error: cannot open genotype file\n" + "postscript\n"*8)
            report = logs(argparse.Namespace(files=[path]))["files"][0]
            self.assertEqual(report["omitted"], {"warning": 1, "error": 0})
            self.assertTrue(any(row["level"] == "error" and row["line"] == 32 and row["checks"]
                                for row in report["evidence"]))

    def test_inspect_rejects_bad_bim(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory) / "cohort"
            base.with_suffix(".bed").write_bytes(bytes([108,27,1,0]))
            base.with_suffix(".fam").write_text("0 1 0 0 0 -9\n")
            for content in ("malformed\n", "1 rs 0 invalid A G\n"):
                base.with_suffix(".bim").write_text(content)
                with self.assertRaisesRegex(ValueError, "BIM .*line 1"):
                    inspect(base)

    def test_demo_checks_size_before_starting_plink(self):
        driver = Path(__file__).resolve().parents[1] / "gwas.py"
        for option, value, expected in (("--samples", "19", ">= 20"), ("--snps", "35", "> 35"),
                                         ("--snps", "36", "PLINK 1.9 missing")):
            run = subprocess.run([sys.executable, "-S", str(driver), "--plink", "nonexistent-plink",
                                  "demo", "--out", "unused", option, value, "--json"],
                                 capture_output=True, text=True)
            self.assertEqual(run.returncode, 1)
            self.assertIn(expected, run.stdout)
