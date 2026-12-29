import csv
import json
import os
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

    def test_real_pyseer(self):
        required = os.environ.get("REQUIRE_PYSEER") == "1"
        if not shutil.which("pyseer"):
            if required:
                self.fail("REQUIRE_PYSEER=1 requires pyseer on PATH")
            self.skipTest("pyseer unavailable")
        probe = subprocess.run(["pyseer", "--version"], capture_output=True, text=True)
        version = (probe.stdout + probe.stderr).strip()
        if probe.returncode or version.split()[-1:] != [VERSION]:
            if required:
                self.fail(f"Expected pyseer {VERSION}, got {version!r}")
            self.skipTest("Pinned pyseer unavailable")

        def table(path):
            with path.open() as stream:
                return list(csv.reader(stream, delimiter="\t"))

        ids = table(self.opt.features)[0][1:]
        traits = dict(table(self.opt.phenotypes)[1:])
        calls = {name: values for name, *values in table(self.opt.features)[1:]}
        structure = table(self.opt.structure)
        columns = structure[0][1:]
        kin = {name: dict(zip(columns, values)) for name, *values in structure[1:]}
        # Permute the two axes independently. Neither axis matches the trait order.
        permuted = self.root/"permuted.tsv"
        identity = self.root/"identity.tsv"
        for path in (permuted, identity):
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream, delimiter="\t")
                order = ids[3:] + ids[:3]
                writer.writerow(["sample_id", *order])
                for name in ids[1:] + ids[:1]:
                    writer.writerow([name, *[kin[name][j] if path == permuted else int(name == j)
                                             for j in order]])

        # Independent GLS estimates for the balanced 4 x 3 fixture. The null REML
        # variance fraction reaches the upper boundary for K. With I this is OLS.
        # P values use F(1,10) on the squared coefficient / standard error ratio.
        expected = {
            "kinship": [(0.822889, 0.748839), (0.822889, 0.748839), (3.508889, 0.147855)],
            "identity": [(-0.12, 0.968076), (-0.12, 0.968076), (2.433333, 0.401803)],
        }
        for mode, path in (("kinship", permuted), ("identity", identity)):
            with self.subTest(mode=mode):
                out = self.root/mode
                try:
                    execute(replace(self.opt, structure=path, out=out))
                except RuntimeError:
                    if (out/"backend.log").exists():
                        print((out/"backend.log").read_text(errors="replace"))
                    raise
                report = json.loads((out/"report.json").read_text())
                self.assertEqual(report["pyseer"], VERSION)
                self.assertTrue(report["published"])
                self.assertEqual(report["sample_ids"], ids)
                for key in ("phenotypes", "structure_rows", "structure_columns"):
                    self.assertTrue(report["reordered"][key])
                command = report["command"]
                self.assertIn("--lmm", command)
                self.assertEqual(command[command.index("--similarity")+1], "kinship.tsv")
                self.assertIn("Analysing 12 samples", (out/"backend.log").read_text())
                encoded = [f"s{i}" for i in range(len(ids))]
                self.assertEqual(table(out/"traits.tsv")[1:],
                                 [[sid, str(float(traits[name]))] for sid, name in zip(encoded, ids)])
                header, *matrix = table(out/"kinship.tsv")
                self.assertEqual(header, ["id", *encoded])
                self.assertEqual(len(matrix), len(ids))
                for (sid, *values), code, name in zip(matrix, encoded, ids):
                    self.assertEqual(sid, code)
                    self.assertEqual(list(map(float, values)), [
                        float(kin[name][j]) if mode == "kinship" else float(name == j) for j in ids])
                mapping = {"f0": "p1", "f1": "p2", "f2": "p3"}
                self.assertEqual(report["feature_map"], mapping)
                self.assertEqual(table(out/"calls.Rtab"), [["Gene", *encoded]] +
                                 [[key, *calls[name]] for key, name in mapping.items()])
                self.assertEqual((report["valid_tests"], report["failed_tests"]), (3, 0))
                with (out/"pyseer.tsv").open() as stream:
                    raw = {r["variant"]: r for r in csv.DictReader(stream, delimiter="\t")}
                self.assertEqual(set(raw), set(mapping))
                header, *rows = table(out/"isolate.tsv")
                self.assertEqual(header, ["FEATURE_ID", "P", "BETA", "N", "STATUS"])
                self.assertEqual(len(rows), 3)
                for row, (key, name), (beta, p) in zip(rows, mapping.items(), expected[mode]):
                    result = raw[key]
                    self.assertEqual(row, [name, result["lrt-pvalue"], str(float(result["beta"])), "12", "ok"])
                    # pyseer prints three significant digits.
                    self.assertAlmostEqual(float(row[2]), beta, delta=0.005 * abs(beta))
                    self.assertAlmostEqual(float(row[1]), p, delta=0.005 * p)
