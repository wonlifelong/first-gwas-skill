"""Synthetic tetraploid inputs and the R/publication boundary."""
import csv
import json
import shutil
import subprocess
import tempfile
import unittest
from dataclasses import replace
from decimal import Decimal
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import matplotlib.pyplot as plt

import multiple_testing
from dosage_io import read_dosage
from dosage_preflight import prepare
from gwaspoly_backend import VERSION
from plot import genotype_plot
from polyploid import PolyploidOptions, execute, preflight
from polyploid_results import score_to_p
from test_regressions import cli

FIX = Path(__file__).parent / "fixtures" / "polyploid"


class PolyploidTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.opt = PolyploidOptions(FIX/"hard.tsv", FIX/"pheno.tsv", "y", self.root/"out",
                                    4, "autopolyploid", "hard", covar=FIX/"covar.tsv", covar_cols=("x",))

    def test_strict_dosage(self):
        for name in ("invalid", "expected", "duplicate"):
            with self.assertRaises(ValueError):
                read_dosage(FIX/f"{name}.tsv", 4, "hard")
        self.assertEqual(read_dosage(FIX/"expected.tsv", 4, "expected")[1][0].values[1], 1.25)
        source = (FIX/"hard.tsv").read_text()
        path = self.root/"bad.tsv"
        for token in ("", " ", "NaN", "Inf", ".", "-1", "4.000000000000001"):
            path.write_text(source.replace("NA", token))
            with self.subTest(token=token), self.assertRaises(ValueError):
                read_dosage(path, 4, "expected")
        for original, bad in (("100", "0"), ("v2", "v1"), ("\tG\t", "\tG,C\t")):
            path.write_text(source.replace(original, bad, 1))
            with self.assertRaises(ValueError):
                read_dosage(path, 4, "hard")

    def test_qc_and_matching(self):
        data = prepare(self.opt)
        self.assertEqual(data.observations[0], [0., 0.])
        self.assertEqual(data.qc["filter_counts"], dict(retained=4, monomorphic=1, missing_dosage=1))
        self.assertEqual(data.qc["variants"]["v1"]["minor_copies"], 15)
        self.assertEqual(preflight(replace(self.opt, min_minor_copies=14))["filter_counts"]["low_information"], 1)
        self.assertEqual(data.qc["sample_missing_rate"]["a"], 1/6)
        self.assertFalse(self.opt.out.exists())
        pheno = self.root/"p.tsv"
        pheno.write_text(self.opt.pheno.read_text().replace("h\t6", "z\t6"))
        opt = replace(self.opt, pheno=pheno)
        with self.assertRaisesRegex(ValueError, "ID sets"):
            preflight(opt)
        report = preflight(replace(opt, allow_intersection=True))
        self.assertEqual(report["excluded"], dict(genotypes=["h"], pheno=["z"], covar=["h"]))
        self.assertEqual(report["analysis_n"], 7)

    def test_guards(self):
        for kwargs in (dict(ploidy=1), dict(hwe=0), dict(inheritance="mixed"), dict(input_format="bed")):
            with self.assertRaises(ValueError):
                preflight(replace(self.opt, **kwargs))
        source = self.root/"one.tsv"
        source.write_text(self.opt.genotypes.read_text().replace("\n2\t", "\n1\t"))
        with self.assertRaisesRegex(ValueError, "LOCO"):
            preflight(replace(self.opt, genotypes=source))
        args = ["polyploid.py", "preflight", "--ploidy", 4, "--inheritance", "autopolyploid",
                "--genotypes", self.opt.genotypes, "--pheno", self.opt.pheno, "--trait", "y",
                "--dosage-kind", "hard", "--out", self.opt.out]
        self.assertNotEqual(cli(*args, "--hwe", 0).returncode, 0)
        result = cli(*args)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)["planned_tests"], 4)

    def test_unestimable_design(self):
        path = self.root/"traits.tsv"
        for values in ([1]*8, [1, 2]*4, [1, 2, 3]):
            path.write_text("sample_id\ty\n" + "".join(
                f"{key}\t{v}\n" for key, v in zip("abcdefgh", values)))
            with self.assertRaises(ValueError):
                preflight(replace(self.opt, pheno=path, allow_intersection=True))
        path.write_text("sample_id\tx\n" + "".join(f"{key}\t1\n" for key in "abcdefgh"))
        with self.assertRaisesRegex(ValueError, "Rank"):
            preflight(replace(self.opt, covar=path))

    def test_truncated_backend_cannot_publish(self):
        def incomplete(command, cwd, **kwargs):
            (cwd/"scores.tsv").write_text("marker\tscore\tbeta\tn\nm1\t1\t1\t8\n")
            return subprocess.CompletedProcess(command, 0)

        with patch("gwaspoly_backend.subprocess.run", side_effect=incomplete):
            with self.assertRaisesRegex(RuntimeError, "Incomplete"):
                execute(self.opt)
        report = json.loads((self.opt.out/"report.json").read_text())
        self.assertEqual(report["failed_stage"], "results")
        self.assertFalse(report["published"])
        self.assertFalse((self.opt.out/"association.tsv").exists())

    def test_backend_errors(self):
        for token in ("-1", "Inf", "NaN", "junk"):
            with self.assertRaises(ValueError):
                score_to_p(token)
        with self.assertRaises(RuntimeError):
            execute(replace(self.opt, rscript=str(self.root/"absent")))
        self.assertEqual(json.loads((self.opt.out/"report.json").read_text())["failed_stage"], "backend")
        self.assertFalse((self.opt.out/"association.tsv").exists())

    def test_mocked_r_and_real_consumers(self):
        def adapter(command, cwd, **kwargs):
            self.assertIsInstance(command, list)
            self.assertFalse(kwargs.get("shell"))
            self.assertTrue(Path(command[2]).is_file())
            self.assertIn("1.25", (cwd/"markers.tsv").read_text())
            self.assertEqual((cwd/"traits.tsv").read_text().splitlines()[1], "s1\t0.0\t0.0")
            (cwd/"scores.tsv").write_text("marker\tscore\tbeta\tn\nm2\t1\t-2\t8\nm1\t500\t2\t8\n"
                                          "m3\tNA\tNA\t8\nm4\t0.5\t1\t8\n")
            return subprocess.CompletedProcess(command, 0)

        opt = replace(self.opt, genotypes=FIX/"expected.tsv", dosage_kind="expected")
        with patch("gwaspoly_backend.subprocess.run", side_effect=adapter):
            report = execute(opt)
        self.assertEqual((report["valid_tests"], report["failed_tests"]), (3, 1))
        with self.assertRaises(ValueError):
            execute(opt)
        path = opt.out/"association.tsv"
        with path.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(Decimal(rows[0]["P"]), Decimal("1e-500"))
        self.assertEqual(rows[2]["P"], "NA")
        audit = cli("audit.py", "results", path)
        self.assertEqual(audit.returncode, 0, audit.stderr)
        self.assertEqual(json.loads(audit.stdout)["valid_tests"], 3)
        self.assertEqual(multiple_testing.adjust(path, self.root/"adj.tsv")["valid_tests"], 3)
        for kind in ("manhattan", "qq"):
            flags = ["--threshold", ".05"] if kind == "manhattan" else []
            result = cli("plot.py", kind, "--input", path, "--out", self.root/f"{kind}.svg", *flags)
            self.assertEqual(result.returncode, 0, result.stderr)

    def test_genotype_axis(self):
        path = self.root/"g.csv"
        path.write_text("sample_id,group,trait,v1\n" + "".join(f"s{i},A,{i},{i}\n" for i in range(5)))
        args = SimpleNamespace(input=path, marker="v1", title=None, trait_label="y", ploidy=4)
        fig = genotype_plot(args)
        self.addCleanup(plt.close, fig)
        self.assertEqual(list(fig.axes[0].get_xticks()), list(range(5)))
        args.ploidy = 2
        with self.assertRaises(ValueError):
            genotype_plot(args)

    def test_real_backend(self):
        if not shutil.which("Rscript"):
            self.skipTest("Rscript unavailable")
        check = subprocess.run(["Rscript", "--vanilla", "-e",
                                'cat(as.character(packageVersion("GWASpoly")))'], capture_output=True, text=True)
        if check.stdout.strip() != VERSION:
            self.skipTest(f"GWASpoly {VERSION} unavailable")
        report = execute(self.opt)
        self.assertGreater(report["valid_tests"], 0)
        with (self.opt.out/"association.tsv").open() as stream:
            self.assertGreater(float(next(csv.DictReader(stream, delimiter="\t"))["BETA"]), 0)
