import shutil
import subprocess
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

from microbe_abundance import VERSION, AbundanceOptions, execute, preflight
from test_regressions import cli

FIX = Path(__file__).parent/"fixtures"/"microbe"


class AbundanceTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.opt = AbundanceOptions(FIX/"asv.tsv", FIX/"metadata.tsv", "temp", "count", self.root/"out")

    def test_preflight(self):
        report = preflight(self.opt)
        self.assertTrue(report["reordered"])
        self.assertEqual(report["excluded_features"], {"rare": "low_prevalence", "zero": "all_zero"})
        self.assertEqual(preflight(replace(self.opt, exposure="site"))["contrasts"], ["B_vs_A"])
        self.assertEqual(preflight(replace(self.opt, normalization="clr", transform="none"))["clr_pseudocount"], 1)
        self.assertEqual(preflight(replace(self.opt, random_effects=["site"]))["analysis_n"], 12)
        result = cli("microbe_abundance.py", "preflight", "--abundance", self.opt.abundance,
                     "--metadata", self.opt.metadata, "--exposure", "temp", "--input-type", "count",
                     "--out", self.opt.out)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_bad_design(self):
        for kwargs in [dict(normalization="clr"), dict(input_type="unknown"), dict(input_type="relative"),
                       dict(covariates=["alias"]), dict(random_effects=["alias"]),
                       dict(exposure="site", batch="site", covariates=["site"]),
                       dict(exposure="temp", batch="alias"), dict(exposure="site", reference="missing")]:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                preflight(replace(self.opt, **kwargs))
        bad = self.root/"m.tsv"
        for change in ("other\t", "s1\t"):
            bad.write_text(self.opt.metadata.read_text().replace("s0\t", change))
            with self.assertRaises(ValueError):
                preflight(replace(self.opt, metadata=bad))
        bad.write_text(self.opt.metadata.read_text().replace("s0\t1\t", "s0\tNA\t"))
        self.assertEqual(preflight(replace(self.opt, metadata=bad))["excluded_samples"], ["s0"])

    def test_abundance_values(self):
        bad = self.root/"a.tsv"
        for token in ("-1", "NaN", "1.5", "Inf", " "):
            bad.write_text(self.opt.abundance.read_text().replace("s0\t1", "s0\t"+token))
            with self.assertRaises(ValueError):
                preflight(replace(self.opt, abundance=bad))
        for old, new in [("sample_id", "wrong"), ("s0\t", "s1\t"), ("ASV2", "ASV1"),
                         ("s0\t1\t15\t3\t1", "s0\t0\t0\t0\t0")]:
            bad.write_text(self.opt.abundance.read_text().replace(old, new))
            with self.assertRaises(ValueError):
                preflight(replace(self.opt, abundance=bad))
        bad.write_text("sample_id\ta\tb\n"+"".join(f"s{i}\t0.25\t0.75\n" for i in range(12)))
        preflight(replace(self.opt, abundance=bad, input_type="relative"))

    def test_invalid_q_cannot_publish(self):
        def fake(cmd, cwd, **kwargs):
            (cwd/"maaslin").mkdir()
            (cwd/"maaslin"/"all_results.tsv").write_text(
                "feature\tmetadata\tcoef\tpval\tqval\tN\nf0\tx0\t1\t.01\t1.1\t12\n")
            return subprocess.CompletedProcess(cmd, 0)
        with patch("microbe_abundance.subprocess.run", side_effect=fake), self.assertRaises(RuntimeError):
            execute(self.opt)
        self.assertFalse((self.opt.out/"abundance.tsv").exists())

    def test_results_and_plots(self):
        def fake(cmd, cwd, **kwargs):
            self.assertIsInstance(cmd, list)
            self.assertFalse(kwargs.get("shell"))
            self.assertEqual(cmd[-2:], ["TSS", "LOG"])
            (cwd/"maaslin").mkdir()
            (cwd/"maaslin"/"all_results.tsv").write_text(
                "feature\tmetadata\tcoef\tpval\tqval\tN\nf0\tx0\t1\t.01\t.047\t12\nf1\tx0\t-1\t.2\t.36\t12\n")
            return subprocess.CompletedProcess(cmd, 0)
        with patch("microbe_abundance.subprocess.run", side_effect=fake):
            report = execute(self.opt)
            self.assertEqual(report["failed_tests"], 1)
            with self.assertRaises(ValueError):
                execute(self.opt)
        path = self.opt.out/"abundance.tsv"
        self.assertIn("\t.047\t12\tok", path.read_text())
        for kind, source, flags in [("heatmap", path, ["--input-format", "effects"]),
                                    ("heatmap", self.opt.abundance, ["--labels", "both"]),
                                    ("qq", path, ["--input-format", "microbe"])]:
            result = cli("plot.py", kind, "--input", source, *flags, "--out", self.root/f"{source.stem}-{kind}.svg")
            self.assertEqual(result.returncode, 0, result.stderr)

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript unavailable")
    def test_real_maaslin(self):
        check = subprocess.run(["Rscript", "--vanilla", "-e", 'cat(as.character(packageVersion("Maaslin2")))'],
                               capture_output=True, text=True)
        if check.stdout.strip() != VERSION:
            self.skipTest("Pinned Maaslin2 unavailable")
        self.assertGreater(execute(self.opt)["valid_tests"], 0)
