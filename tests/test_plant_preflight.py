import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from types import SimpleNamespace

from test_regressions import cli
from plot import association_plot
import matplotlib.pyplot as plt


class PlantTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.prefix = self.root / "crop"
        self.prefix.with_suffix(".fam").write_text("".join(
            "F i%d 0 0 0 %d\n" % (i, i+10) for i in range(8)))
        self.prefix.with_suffix(".bim").write_text("1 a 0 1 A G\n25 b 0 2 A G\n")
        self.prefix.with_suffix(".bed").write_bytes(bytes([108, 27, 1, 0, 0, 0, 0]))
        self.pheno = self.root / "traits.tsv"
        self.pheno.write_text("FID IID height\n" + "".join(
            "F i%d %d\n" % (i, i+10) for i in reversed(range(8))))

    def check(self, code, *args):
        before = {p.name: p.read_bytes() for p in self.root.iterdir()}
        result = cli("plant_preflight.py", "--bfile", self.prefix, "--json", *args)
        self.assertEqual(result.returncode, code, result.stderr + result.stdout)
        self.assertEqual(result.stderr, "")
        report = json.loads(result.stdout)
        self.assertEqual(report["exit_code"], code)
        self.assertEqual(report["status"], "success" if code == 0 else "error")
        self.assertEqual(before, {p.name: p.read_bytes() for p in self.root.iterdir()})
        return report

    def test_diploid_above_22_and_declarations(self):
        r = self.check(0, "--chr-count", 25, "--ploidy", 2, "--species", "synthetic",
                       "--reference", "synthetic-v1", "--pheno", self.pheno, "--trait", "height")
        self.assertEqual(r["observed"]["variants_per_chromosome"], {"1": 1, "25": 1})
        self.assertEqual(r["sample_audit"]["complete_samples"], 8)
        self.assertEqual(len(r["chromosome_check"]["absent_labels"]), 23)
        self.assertTrue(any("user-declared" in x for x in r["unverified"]))

    def test_nonstandard_labels_and_unexpected_label(self):
        self.prefix.with_suffix(".bim").write_text("ChrA a 0 1 A G\nscaffold7 b 0 2 A G\n")
        r = self.check(0, "--chr-count", 2, "--chr-labels", "ChrA", "scaffold7")
        self.assertEqual(r["chromosome_check"]["unexpected_labels"], [])
        self.assertIn("Unexpected BIM", self.check(1, "--chr-count", 2)["input_errors"][0])

    def test_polyploid_and_population_warnings(self):
        r = self.check(1, "--ploidy", 4, "--population", "selfing", "--population", "related")
        self.assertIn("polyploid.py", r["input_errors"][0])
        self.assertNotIn("observed", r)
        self.assertEqual(r["declared"]["ploidy"], 4)
        self.assertTrue(any("ploidy is 4" in x for x in r["method_warnings"]))
        self.assertTrue(any("HWE" in x for x in r["method_warnings"]))
        self.assertTrue(any("kinship" in x for x in r["method_warnings"]))

    def test_subgenome_requires_documented_diploid_calls(self):
        flags = ("--ploidy", 4, "--representation", "diploid-subgenome")
        self.check(1, *flags)
        evidence = self.root / "subgenome.json"
        evidence.write_text(json.dumps(dict(subgenome="A", reference="v1",
                                            calling_basis="specific reads", ambiguity_exclusions="multi-maps")))
        report = self.check(0, *flags, "--subgenome-info", evidence)
        self.assertEqual(report["declared"]["input_ploidy"], 2)
        self.assertEqual(report["declared"]["subgenome_info"]["reference"], "v1")
        self.check(1, *flags, "--subgenome-info", evidence, "--reference", "v2")
        self.check(1, "--representation", "unsplit")

    def test_duplicate_snp(self):
        self.prefix.with_suffix(".bim").write_text("1 a 0 1 A G\n25 a 0 2 A G\n")
        self.assertIn("duplicate variant ID", self.check(1)["input_errors"][0])

    def test_no_matching_phenotypes(self):
        self.pheno.write_text("FID IID height\nX absent 12\n")
        r = self.check(1, "--pheno", self.pheno, "--trait", "height")
        self.assertEqual(r["sample_audit"]["matched"], 0)

    def test_missing_values_and_collinearity(self):
        self.pheno.write_text("FID IID height\n" + "".join(
            "F i%d %s\n" % (i, "NA" if i == 0 else i+10) for i in range(8)))
        covar = self.root / "covar.tsv"
        covar.write_text("FID IID a b\n" + "".join(
            "F i%d %d %d\n" % (i, i, 2*i) for i in range(8)))
        r = self.check(1, "--pheno", self.pheno, "--trait", "height",
                       "--covar", covar, "--covar-cols", "a", "b")
        self.assertEqual(r["sample_audit"]["complete_samples"], 7)
        self.assertIn("linearly dependent", r["input_errors"][0])

    def test_usage_and_invalid_metadata(self):
        for args in (("--ploidy", "0"), ("--chr-count", "-1"),
                     ("--chr-labels", "1", "1"), ("--species", " ")):
            with self.subTest(args=args):
                self.check(1, *args)
        self.check(2, "--pheno", self.pheno)
        self.check(2, "--ploidy", "not-an-integer")

    def test_extreme_chromosome_count_and_partial_missingness(self):
        self.check(1, "--chr-count", "1000000000")
        self.pheno.write_text("FID IID height\n" + "".join(
            "F i%d %s\n" % (i, "NA" if i == 0 else i+10) for i in range(8)))
        r = self.check(0, "--pheno", self.pheno, "--trait", "height")
        self.assertEqual(r["sample_audit"]["complete_samples"], 7)
        self.assertTrue(any("Incomplete phenotype" in x for x in r["method_warnings"]))

    def test_manhattan_numeric_and_literal_label_order(self):
        source = self.root / "assoc"
        source.write_text("CHR SNP BP TEST P\n25 a 1 ADD .1\n2 b 1 ADD .2\n"
                          "10 c 1 ADD .3\nChrB d 1 ADD .4\nChrA e 1 ADD .5\n")
        fig = association_plot(SimpleNamespace(input=source, kind="manhattan", threshold=.01, title=None))
        self.addCleanup(plt.close, fig)
        self.assertEqual([x.get_text() for x in fig.axes[0].get_xticklabels()],
                         ["2", "10", "25", "ChrA", "ChrB"])


class PlantPlinkTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plink = os.environ.get("PLINK") or shutil.which("plink1.9") or shutil.which("plink")
        if not cls.plink:
            if os.environ.get("REQUIRE_PLINK") == "1":
                raise RuntimeError("PLINK integration tests are mandatory in CI")
            raise unittest.SkipTest("PLINK executable unavailable")
        version = subprocess.run([cls.plink, "--version"], check=True, capture_output=True, text=True)
        if "PLINK v1.9" not in version.stdout:
            raise RuntimeError("PLINK 1.9 required: " + version.stdout)

    def test_real_plink_preserves_minus_nine_covariates(self):
        import covariates
        with tempfile.TemporaryDirectory(prefix="PLINK covariates ") as directory:
            root = Path(directory)
            for model in ("linear", "logistic"):
                dummy = ["--dummy", "240", "50"]
                if model == "linear":
                    dummy.append("scalar-pheno")
                subprocess.run([self.plink, *dummy, "--seed", "251", "--make-bed", "--out", model],
                               check=True, capture_output=True, cwd=root)
                fam = root/(model+".fam")
                ids = [tuple(line.split()[:2]) for line in fam.read_text().splitlines()]
                pcs = root/"pcs"
                pcs.write_text("".join(f"{a} {b}\n" for a, b in reversed(ids)))
                reference = []
                for shift in (0, 10):
                    folder = root/f"{model}-{shift}"
                    folder.mkdir()
                    table = {key: [float((-9 if i == 0 else i % 7)+shift)] for i, key in enumerate(ids)}
                    args = SimpleNamespace(pcs=0, model=model, covar_cols=["temp"])
                    report = {}
                    path = covariates.write_plink(args, fam, pcs, table, folder, report)
                    self.assertEqual(report["plink_covariate_multipliers"], {} if shift else {"temp": 2.})
                    self.assertEqual(table[ids[0]][0], -9+shift)
                    subprocess.run([self.plink, "--bfile", model, "--covar", str(path),
                                    "--allow-no-sex", "--"+model, "hide-covar", "--out", str(folder/"fit")],
                                   cwd=root, capture_output=True, check=True)
                    rows = (folder/("fit.assoc."+model)).read_text().splitlines()[1:]
                    self.assertEqual(len(rows), 50)
                    self.assertEqual({r.split()[5] for r in rows}, {"240"})
                    estimates = [(float(r.split()[6]), float(r.split()[8])) for r in rows]
                    if shift:
                        for pair, expected in zip(estimates, reference):
                            for value, ref in zip(pair, expected):
                                self.assertAlmostEqual(value, ref, delta=abs(ref)*.001)
                    else:
                        reference = estimates

    def test_real_plink_25_chromosomes_and_original_demos(self):
        with tempfile.TemporaryDirectory(prefix="GWAS plant ") as directory:
            root = Path(directory)
            prefix = root / "plant"
            command = [self.plink, "--chr-set", "25", "no-x", "no-y", "no-xy", "no-mt"]
            subprocess.run(command + ["--dummy", "120", "1000", "scalar-pheno", "--seed", "251",
                           "--make-bed", "--out", str(prefix)], check=True, capture_output=True)
            # Put a real marker on chromosome 25 while preserving binary row alignment.
            bim = prefix.with_suffix(".bim")
            rows = bim.read_text().splitlines()
            fields = rows[-1].split()
            fields[0] = "25"
            rows[-1] = "\t".join(fields)
            bim.write_text("\n".join(rows)+"\n")
            result = cli("plant_preflight.py", "--bfile", prefix, "--chr-count", 25, "--ploidy", 2, "--json")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("25", json.loads(result.stdout)["observed"]["variants_per_chromosome"])
            filtered = root / "qc"
            subprocess.run(command + ["--bfile", str(prefix), "--maf", ".05", "--make-bed",
                           "--out", str(filtered)], check=True, capture_output=True)
            self.assertTrue(any(row.split()[0] == "25" for row in filtered.with_suffix(".bim").read_text().splitlines()))
            for model in ("linear", "logistic"):
                result = cli("gwas.py", "--plink", self.plink, "demo", "--model", model,
                             "--out", root/model, "--threshold", ".01", "--json")
                self.assertEqual(result.returncode, 0, result.stderr + result.stdout)
                report = json.loads(result.stdout)
                self.assertGreater(report["genome_wide_sig_hits"], 0)
                audited = cli("audit.py", "results", report["artifacts"]["association"], "--threshold", ".01")
                self.assertEqual(audited.returncode, 0, audited.stderr)
                self.assertEqual(json.loads(audited.stdout)["significant_rows"], report["genome_wide_sig_hits"])
                for kind, source in (("manhattan", report["artifacts"]["association"]),
                                     ("qq", report["artifacts"]["association"])):
                    image = root / f"{model} {kind}.png"
                    extra = ("--threshold", ".01") if kind == "manhattan" else ()
                    plotted = cli("plot.py", kind, "--input", source, "--out", image, *extra)
                    self.assertEqual(plotted.returncode, 0, plotted.stderr)
                    self.assertTrue(image.read_bytes().startswith(b"\x89PNG"))
