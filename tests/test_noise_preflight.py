import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from noise_preflight import adjusted_means, genotype


class NoisePreflightTests(unittest.TestCase):
    def test_connected_environment_model_and_aliasing(self):
        a, b = ("F", "A"), ("F", "B")
        rows = [(a, 1, {"env": "A"}), (a, 3, {"env": "B"}),
                (b, 5, {"env": "B"}), (b, 7, {"env": "B"})]
        estimates = adjusted_means(rows, ["env"])
        self.assertAlmostEqual(estimates[b][0] - estimates[a][0], 3)
        self.assertGreater(estimates[b][1], 0)
        with self.assertRaisesRegex(ValueError, "full-rank"):
            adjusted_means(rows[:1] + rows[2:], ["env"])

    def test_preflight_keeps_raw_rows_and_counts_technical_repeats(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            pheno, calls, out = (root / name for name in ("p.tsv", "g.tsv", "out.json"))
            pheno.write_text(
                "FID\tIID\ty\tunit\trepeat\tbatch\torigin\n"
                "F\tA\t1\tleaf1\ttechnical\tB1\tS1\nF\tA\t3\tleaf1\ttechnical\tB1\tS1\n"
                "F\tA\t4\tleaf2\tbiological\tB1\tS1\nF\tB\t5\tleaf1\tbiological\tB2\tS2\n",
                encoding="utf-8")
            calls.write_text("FID\tIID\tvariant\tdosage\tconfidence\nF\tA\tm1\t4\t.8\n"
                             "F\tB\tm1\t.\t.\n", encoding="utf-8")
            subprocess.run([sys.executable, "noise_preflight.py", "--pheno", str(pheno),
                            "--trait", "y", "--unit", "unit", "--repeat-type", "repeat",
                            "--batch", "batch", "--origin", "origin", "--method", "mean",
                            "--calls", str(calls), "--ploidy", "4", "--out", str(out)], check=True)
            report = json.loads(out.read_text(encoding="utf-8"))
            self.assertEqual(len(report["records"]), 4)
            self.assertTrue(report["batch_origin_aliased"])
            effect = report["effects"][0]
            self.assertEqual((effect["n"], effect["raw_n"], effect["estimate"]), (2, 3, 3))
            variant = report["genotype"]["variants"]["m1"]
            self.assertEqual(variant["dosage_counts"]["4"], 1)
            self.assertEqual(variant["dosage"]["missing_fraction"], .5)
            self.assertEqual(variant["confidence"]["low_fraction"], 1)

    def test_auto_unequal_repeats_without_factors_and_nested_output(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            pheno = root / "p.tsv"
            pheno.write_text("FID\tIID\ty\nF\tA\t1\nF\tA\t5\nF\tB\t7\n")
            out = root / "new" / "nested" / "report.json"
            cmd = [sys.executable, "noise_preflight.py", "--pheno", str(pheno),
                   "--trait", "y", "--out", str(out)]
            subprocess.run(cmd, check=True)
            original = out.read_bytes()
            report = json.loads(original)
            self.assertEqual(report["estimate_type"], "mean")
            a, b = report["effects"]
            self.assertAlmostEqual(a["se"], 2)
            self.assertEqual((b["n"], b["estimate"], b["se"]), (1, 7, None))
            self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
            self.assertEqual(out.read_bytes(), original)

    def test_genotype_rejects_header_only_calls(self):
        with tempfile.TemporaryDirectory() as folder:
            calls = Path(folder) / "calls.tsv"
            calls.write_text("FID\tIID\tvariant\tdosage\n", encoding="utf-8")
            args = SimpleNamespace(calls=calls, ploidy=2, trait_cut=[], min_dp=8,
                                   min_gq=20, min_confidence=.9)
            with self.assertRaisesRegex(ValueError, "calls.tsv: no genotype call records"):
                genotype(args, {"effects": []}, {})

    def test_calls_cli_distinguishes_empty_all_missing_and_phenotype_only(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            pheno, calls, out = (root / name for name in ("p.tsv", "calls.tsv", "out.json"))
            pheno.write_text("FID\tIID\ty\nF\tA\t1\nF\tB\t2\n", encoding="utf-8")
            header = "FID\tIID\tvariant\tdosage\tDP\n"
            command = [sys.executable, "noise_preflight.py", "--pheno", str(pheno),
                       "--trait", "y", "--out", str(out)]

            calls.write_text(header, encoding="utf-8")
            with_calls = command + ["--calls", str(calls)]
            result = subprocess.run(with_calls, capture_output=True, text=True)
            self.assertEqual(result.returncode, 2)
            self.assertIn("no genotype call records", result.stderr)
            self.assertFalse(out.exists())

            calls.write_text(header + "F\tA\tm1\t.\t31\nF\tB\tm1\tNA\t42\n", encoding="utf-8")
            result = subprocess.run(with_calls, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("No valid hard calls", result.stderr)
            report = json.loads(out.read_text(encoding="utf-8"))["genotype"]
            self.assertIn("No valid hard calls", report["quality_warning"])
            for group in (report["variants"]["m1"], report["strata"][0]):
                self.assertEqual(group["dosage"]["n"], 2)
                self.assertEqual(group["dosage"]["observed"], 0)
                self.assertEqual(group["dosage"]["missing_fraction"], 1)
                self.assertEqual(group["DP"]["evaluated_called"], 0)
                self.assertIsNone(group["DP"]["low_fraction"])

            phenotype_out = root / "phenotype.json"
            result = subprocess.run(command[:-1] + [str(phenotype_out)], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            phenotype = json.loads(phenotype_out.read_text(encoding="utf-8"))
            self.assertNotIn("genotype", phenotype)
            self.assertEqual(len(phenotype["effects"]), 2)
