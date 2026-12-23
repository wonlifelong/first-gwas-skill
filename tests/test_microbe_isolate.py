import shutil
import subprocess
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

from microbe_isolate import VERSION, IsolateOptions, execute, preflight
from test_regressions import cli

FIX = Path(__file__).parent/"fixtures"/"microbe"


class IsolateTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.opt = IsolateOptions(FIX/"pav.tsv", "pav", FIX/"traits.tsv", "height", "quantitative",
                                  "lmm", FIX/"kinship.tsv", "kinship", self.root/"run")

    def test_preflight(self):
        report = preflight(self.opt)
        self.assertEqual((report["total_features"], report["unique_patterns"], report["planned_tests"]), (5, 4, 3))
        self.assertTrue(report["reordered"]["structure_rows"])
        self.assertEqual(report["feature_qc"]["missing"]["status"], "missing")
        self.assertEqual(report["feature_qc"]["mono"]["status"], "monomorphic")
        self.assertFalse(self.opt.out.exists())
        for flag in ("--hwe", "--het"):
            args = ["microbe_isolate.py", "preflight", "--features", self.opt.features,
                    "--feature-format", "pav", "--phenotypes", self.opt.phenotypes, "--trait", "height",
                    "--trait-type", "quantitative", "--model", "lmm", "--structure", self.opt.structure,
                    "--structure-format", "kinship", "--out", self.opt.out]
            self.assertEqual(cli(*args, flag, 0).returncode, 2)
        self.assertEqual(cli(*args).returncode, 0)

    def test_bad_data(self):
        bad = self.root/"bad.tsv"
        for field, old, new in (("features", "p1\t1", "p1\t2"), ("features", "p1\t1", "p1\t "),
                                ("features", "p2\t", "p1\t"), ("features", "s0\t", "s1\t"),
                                ("phenotypes", "s0\t", "s1\t"), ("phenotypes", "s0\t", "other\t"),
                                ("structure", "s0\t", "other\t"), ("structure", "s0\t1", "s0\t-2"),
                                ("structure", "s0\t1", "s0\tNaN"), ("structure", "s0\t1\t0.3", "s0\t1\t0.5"),
                                ("structure", "s0\t1\t", "s0\t")):
            bad.write_text(getattr(self.opt, field).read_text().replace(old, new, 1))
            with self.subTest(field=field, new=new), self.assertRaises(ValueError):
                preflight(replace(self.opt, **{field: bad}))
        for gt in ("0/1", "1|1", "0/0", "0,1"):
            bad.write_text(self.opt.features.read_text().replace("p1\t1", "p1\t"+gt))
            with self.assertRaises(ValueError):
                preflight(replace(self.opt, feature_format="snp", features=bad))
        bad.write_text("sample_id\tx\nother\t0\n")
        with self.assertRaises(ValueError):
            preflight(replace(self.opt, covariates=bad))
        with self.assertRaises(ValueError):
            preflight(replace(self.opt, trait_type="binary"))

    def test_distance(self):
        opt = replace(self.opt, model="fixed", structure_format="distance", structure=FIX/"distance.tsv")
        preflight(opt)
        with self.assertRaises(ValueError):
            execute(opt)
        bad = self.root/"d.tsv"
        for value in ("1", "Inf", "-1"):
            bad.write_text(opt.structure.read_text().replace("s0\t0", "s0\t"+value))
            with self.assertRaises(ValueError):
                preflight(replace(opt, structure=bad))
        bad.write_text(opt.structure.read_text().replace("s0\t0\t1", "s0\t0\t-1").replace("s1\t1\t0", "s1\t-1\t0"))
        with self.assertRaises(ValueError):
            preflight(replace(opt, structure=bad))

    def test_incomplete_backend_cannot_publish(self):
        def fake(cmd, **kwargs):
            if "--version" in cmd:
                return subprocess.CompletedProcess(cmd, 0, "pyseer "+VERSION, "")
            kwargs["stdout"].write("variant\tlrt-pvalue\tbeta\nf0\t.01\t1\n")
            return subprocess.CompletedProcess(cmd, 0)
        with patch("microbe_isolate.subprocess.run", side_effect=fake), self.assertRaises(RuntimeError):
            execute(self.opt)
        self.assertFalse((self.opt.out/"isolate.tsv").exists())

    def test_backend_and_full_qq(self):
        def fake(cmd, **kwargs):
            self.assertIsInstance(cmd, list)
            self.assertFalse(kwargs.get("shell"))
            if "--version" in cmd:
                return subprocess.CompletedProcess(cmd, 0, "pyseer "+VERSION, "")
            self.assertIn("--lmm", cmd)
            kwargs["stdout"].write("variant\tlrt-pvalue\tbeta\nf0\t.02\t1\nf1\t.02\t1\nf2\t\t\n")
            return subprocess.CompletedProcess(cmd, 0)

        with patch("microbe_isolate.subprocess.run", side_effect=fake):
            report = execute(self.opt)
            self.assertEqual(report["failed_tests"], 1)
            with self.assertRaises(ValueError):
                execute(self.opt)
        path = self.opt.out/"isolate.tsv"
        self.assertEqual(path.read_text().splitlines()[0], "FEATURE_ID\tP\tBETA\tN\tSTATUS")
        args = ["plot.py", "qq", "--input-format", "microbe", "--input", path, "--out"]
        outcome = cli(*args, self.root/"qq.svg")
        self.assertEqual(outcome.returncode, 0, outcome.stderr)
        path.write_text(path.read_text().split("p2")[0])
        self.assertNotEqual(cli(*args, self.root/"subset.svg").returncode, 0)

    @unittest.skipUnless(shutil.which("pyseer"), "pyseer unavailable")
    def test_real_pyseer(self):
        version = subprocess.run(["pyseer", "--version"], capture_output=True, text=True)
        if (version.stdout + version.stderr).strip().split()[-1:] != [VERSION]:
            self.skipTest("Pinned pyseer unavailable")
        self.assertGreater(execute(self.opt)["valid_tests"], 0)
