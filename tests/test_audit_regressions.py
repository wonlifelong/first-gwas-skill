"""Regression cases from the statistical audit, using synthetic inputs only."""
from decimal import Decimal
from pathlib import Path
import tempfile
from types import SimpleNamespace as NS
import unittest

import numpy as np

import agricultural
import audit
import covariates
import io_utils
import microbe_isolate as isolate
import multiple_testing
import plot
import regional
import stress
from phenotype import fam_phenotypes
from polyploid_results import score_to_p


class AuditRegressionTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(plot.plt.close, "all")
        self.root = Path(tmp.name)
        self.fam = self.root/"x.fam"
        self.fam.write_text("".join(f"F i{i} 0 0 1 {i+10}\n" for i in range(8)))
        (self.root/"x.bim").write_text("1 v 0 1 A G\n")
        (self.root/"x.bed").write_bytes(bytes([108, 27, 1, 56, 56]))
        y = self.root/"y.tsv"
        y.write_text("FID IID y\n"+"".join(f"F i{i} {i+10}\n" for i in reversed(range(8))))
        self.args = NS(bfile=str(self.root/"x"), pheno=y, model="linear", pcs=0,
                       trait="y", covar=None, covar_cols=None)

    def test_bom_and_duplicate_ids(self):
        self.assertEqual(audit.inputs(self.args)["complete_samples"], 8)
        self.assertEqual(agricultural.external_phenotypes(self.args)[0], (("F", "i0"), 10))
        body = self.fam.read_text()
        for prefix, suffix in [("\ufeff", ""), ("\ufeff", body.splitlines()[0]), ("", body.splitlines()[0])]:
            self.fam.write_text(prefix+body+suffix, encoding="utf8")
            for fn in (lambda: io_utils.inspect(self.args.bfile), lambda: audit.inputs(self.args),
                       lambda: agricultural.external_phenotypes(self.args), lambda: fam_phenotypes(self.fam),
                       lambda: covariates.keep_samples({}, self.fam, self.root, {})):
                with self.assertRaisesRegex(ValueError, "BOM" if prefix else "duplicate"):
                    fn()

    def test_nonfinite_preflight_and_execution(self):
        a = self.args
        a.covar = self.root/"cov"
        a.covar_cols = ["z"]
        for bad in ("Inf", "-Inf", "1e999"):
            a.covar.write_text(f"FID IID z\nF i0 {bad}\n"+"".join(f"F i{i} {i%2}\n" for i in range(1, 8)))
            for fn in (audit.inputs, covariates.load):
                with self.assertRaisesRegex(ValueError, "z.*i0"):
                    fn(a)

    def test_exact_fit_and_nonzero_noise(self):
        for n in (10, 12, 20):
            g = np.repeat(["a", "b"], n)
            x = np.tile(np.arange(n) % 3, 2)
            y = 3*x+5+2*(g == "a")
            for scale in (1., 1e-10, 1e8):
                f = stress.fit(g, 2-x, y*scale)
                self.assertEqual(f["status"], "zero_standard_error")
                self.assertAlmostEqual(f["beta"]/scale, -3)
                self.assertIsNone(f["p"])
                self.assertIsNone(f["ci95"])
                noisy = (y + 1e-5*np.sin(np.arange(2*n)))*scale
                self.assertEqual(stress.fit(g, x, noisy)["status"], "ok")

    def test_kinship_scale(self):
        m = Path(__file__).parent/"fixtures"/"microbe"
        path = self.root/"k.tsv"
        opt = isolate.IsolateOptions(m/"pav.tsv", "pav", m/"traits.tsv", "height",
                                     "quantitative", "lmm", path, "kinship", self.root/"out")
        ids = [f"s{i}" for i in range(12)]
        for factor in (1e-10, 1., 1e12):
            for kind in ("identity", "singular", "negative", "asymmetric"):
                k = np.eye(12)
                if kind == "singular":
                    k[0, 0] = 0
                if kind == "negative":
                    k[0, 0] = -1
                if kind == "asymmetric":
                    k[0, 1] = .25
                path.write_text("sample_id\t"+"\t".join(ids)+"\n"+"".join(
                    ids[i]+"\t"+"\t".join(map(str, k[i]*factor))+"\n" for i in reversed(range(12))))
                if kind in ("identity", "singular"):
                    self.assertEqual(isolate.preflight(opt)["analysis_n"], 12)
                else:
                    with self.assertRaisesRegex(ValueError, "symmetric|semidefinite"):
                        isolate.preflight(opt)

    def test_zero_p_coordinates_and_decimal_rank(self):
        path = self.root/"a"
        path.write_text("CHR BP SNP TEST P\n1 1 a ADD 1e-400\n1 2 b ADD 0\n1 3 c ADD NA\n")
        ld = self.root/"a.ld"
        ld.write_text("CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n1 1 a 1 2 b .5\n")
        for kind in ("qq", "manhattan", "regional"):
            a = NS(input=path, kind=kind, threshold=.05, title=None, ld=ld,
                   lead="a", window_bp=10, annotation=None, build="synthetic")
            fig = regional.plot_region(a) if kind == "regional" else plot.association_plot(a)
            fig.canvas.draw()
            ax = fig.axes[0]
            points = ax.collections[0].get_offsets()
            first, second = points[:, 1]
            if kind == "qq":
                self.assertGreater(first, second)
                self.assertEqual(second, 400)
                self.assertLess(ax.get_xlim()[1], 1)
            else:
                self.assertEqual(first, 400)
                self.assertGreater(second, first)
            self.assertIn("triangles", fig.texts[0].get_text())
            self.assertTrue(np.isfinite(points).all())

    def test_all_zero_and_tied_p(self):
        path = self.root/"tied"
        for p in ("0", "1e-500"):
            path.write_text(f"CHR BP SNP TEST P\n1 1 a ADD {p}\n1 2 b ADD {p}\n")
            fig = plot.association_plot(NS(input=path, kind="qq", title=None))
            fig.canvas.draw()
            y = fig.axes[0].collections[0].get_offsets()[:, 1]
            self.assertEqual(y[0], y[1])
            self.assertGreater(y[0], 0)
            if p != "0":
                self.assertEqual(y[0], 500)

    def test_extreme_score_adjustment(self):
        p = score_to_p("1000100")
        source, out = self.root/"raw", self.root/"adjusted"
        source.write_text(f"CHR BP SNP TEST P\n1 1 v ADD {p}\n")
        multiple_testing.adjust(source, out)
        corrected = out.read_text().splitlines()[1].split()[-2:]
        self.assertEqual([Decimal(x) for x in corrected], [Decimal(p)]*2)
        self.assertTrue(all(Decimal(x) > 0 for x in corrected))

    def test_safe_plink_encoding(self):
        values = [-9., -4.5, -18., 0., 1.25]
        factor = covariates._plink_scale(values)
        encoded = [v*factor for v in values]
        self.assertNotIn(-9., encoded)
        self.assertEqual([v/factor for v in encoded], values)
        self.assertEqual(covariates._plink_scale([-8.99, 0.]), 1.)
