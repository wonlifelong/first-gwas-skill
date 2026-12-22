import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from noise_preflight import adjusted_means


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
