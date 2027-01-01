import csv
import hashlib
import io
import json
import os
import shutil
import subprocess
import tempfile
import unittest
from contextlib import redirect_stderr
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

        self.assertIn("Batch checked but not adjusted", result.stderr)
        self.assertIn(result.stderr.strip(), json.loads(result.stdout)["warnings"])

    def test_batch_after_exclusions(self):
        path = self.root/"filtered.tsv"
        path.write_text("sample_id\ttemp\tbatch\n" + "".join(
            f"s{i}\t{i}\tA\n" for i in range(11)) + "s11\tNA\tB\n")
        with redirect_stderr(io.StringIO()) as err:
            report = preflight(replace(self.opt, metadata=path))
        self.assertEqual(report["excluded_samples"], ["s11"])
        self.assertEqual(report["batch_level_count"], 1)
        self.assertEqual(report["batch_status"], "single_level_no_adjustment_needed")
        self.assertEqual(err.getvalue(), "")
        path.write_text(path.read_text().replace("batch", "lot"))
        self.assertEqual(preflight(replace(self.opt, metadata=path))["batch_status"], "not_checked")

    def test_batch_design(self):
        partial = self.root/"partial.tsv"
        single = self.root/"single.tsv"
        for path in (partial, single):
            path.write_text("sample_id\ttemp\tsequencing_batch\n" + "".join(
                f"s{i}\t{i+1}\t{'B' if path == partial and i >= 6 else 'A'}\n" for i in range(12)))
        for case, metadata, batch, cov, ran, warn in [
            ("explicit", self.opt.metadata, "batch", (), (), True),
            ("auto", self.opt.metadata, None, (), (), True),
            ("fixed", self.opt.metadata, "batch", ("batch",), (), False),
            ("random", self.opt.metadata, "batch", (), ("batch",), False),
            ("single", single, None, (), (), False),
            ("partial", partial, None, (), (), True),
            ("categorical", partial, None, ("sequencing_batch",), (), False),
        ]:
            with self.subTest(case=case):
                opt = replace(self.opt, metadata=metadata, batch=batch, covariates=cov,
                              random_effects=ran, out=self.root/case)
                def fake(cmd, cwd, **kwargs):
                    with (cwd/"design.tsv").open() as stream:
                        header, *rows = csv.reader(stream, delimiter="\t")
                    self.assertEqual(header, ["id", "x0"] + (["x1"] if cov else ["r0"] if ran else []))
                    self.assertEqual(len(rows), 12)
                    for i, row in enumerate(rows):
                        self.assertEqual(row[:2], [f"s{i}", str(float(i+1))])
                        if cov:
                            self.assertEqual(float(row[2]), i % 2 if case == "fixed" else int(i >= 6))
                        if ran:
                            self.assertEqual(row[2], f"g{i % 2}")
                    (cwd/"maaslin").mkdir()
                    (cwd/"maaslin/all_results.tsv").write_text(
                        "feature\tmetadata\tcoef\tpval\tqval\tN\nf0\tx0\t1\t.1\t.2\t12\n")
                    return subprocess.CompletedProcess(cmd, 0)

                with patch("microbe_abundance.subprocess.run", side_effect=fake), redirect_stderr(io.StringIO()) as err:
                    execute(opt)
                report = json.loads((opt.out/"report.json").read_text())
                self.assertEqual(report["batch_checked"], "batch" if metadata == self.opt.metadata else "sequencing_batch")
                expected = "unadjusted" if warn else "fixed" if cov else "random" if ran else "single_level_no_adjustment_needed"
                self.assertEqual(report["batch_status"], expected)
                self.assertEqual(report["batch_level_count"], 1 if case == "single" else 2)
                self.assertIs(report["batch_adjusted"], bool(cov or ran))
                self.assertEqual(report["fixed_effects"], ["temp", *cov])
                self.assertEqual(report["random_effects"], list(ran))
                self.assertEqual(err.getvalue().count("Batch checked but not adjusted"), int(warn))
                self.assertEqual(sum("Batch checked but not adjusted" in w for w in report["warnings"]), int(warn))
                if cov:
                    self.assertEqual(report["encoding"]["x1"], {"term": cov[0], "contrast":
                                     "per_unit" if case == "fixed" else "B_vs_A"})
                if ran:
                    self.assertEqual(report["convergence_unassessed"], ["ASV1", "ASV2", "OTU3"])
                    self.assertEqual(report["failed_fit_features"], [])
                    self.assertEqual(report["encoding"]["r0"], {"term": "batch", "levels": {"g0": "0", "g1": "1"}})

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript unavailable")
    def test_adapter_model_terms(self):
        # Evaluate the actual adapter with only package loading/version checks
        # and the numerical fit replaced. Capture the arguments at the R call.
        from microbe_abundance import SCRIPT
        stub = self.root/"capture.R"
        stub.write_text("""
Maaslin2 <- function(fixed_effects, random_effects, ...) {
    writeLines(c(fixed_effects, "|", random_effects), "terms.txt")
    dir.create("maaslin")
    write.table(data.frame(feature="f0", metadata="x0", coef=1, pval=.1, qval=.2, N=12),
                "maaslin/all_results.tsv", sep="\t", quote=FALSE, row.names=FALSE)
}
for (expr in parse(file=commandArgs(TRUE)[4])) {
    if (is.call(expr) && identical(expr[[1]], quote(library))) next
    if ("packageVersion" %in% all.names(expr)) next
    eval(expr)
}
""")
        run = subprocess.run

        def capture(cmd, **kwargs):
            self.assertEqual(cmd[2], str(SCRIPT))
            return run([*cmd[:2], str(stub), *cmd[3:], cmd[2]], **kwargs)

        for i, (cov, ran, expected) in enumerate([
            ((), (), ["x0", "|"]),
            (("batch",), ("site",), ["x0", "x1", "|", "r0"]),
            ((), ("batch",), ["x0", "|", "r0"]),
        ]):
            opt = replace(self.opt, batch="batch", covariates=cov, random_effects=ran, out=self.root/str(i))
            with self.subTest(i=i), patch("microbe_abundance.subprocess.run", side_effect=capture):
                execute(opt)
                self.assertEqual((opt.out/"terms.txt").read_text().splitlines(), expected)

    def test_singularity_diagnostics_preserve_results(self):
        for case, data, status, affected, unknown in [
            ("mixed", "f2\tNA\nf1\tFALSE\nf0\tTRUE\n", "partial", ["ASV1"], ["OTU3"]),
            ("clean", "f0\tFALSE\nf1\tFALSE\nf2\tFALSE\n", "complete", [], []),
            ("incomplete", "f0\tTRUE\nf1\tFALSE\n", "partial", ["ASV1"], ["OTU3"]),
            ("missing", None, "unavailable", [], ["ASV1", "ASV2", "OTU3"]),
            ("duplicate", "f0\tTRUE\nf0\tFALSE\n", "unavailable", [], ["ASV1", "ASV2", "OTU3"]),
        ]:
            with self.subTest(case=case):
                opt = replace(self.opt, random_effects=("batch",), out=self.root/case)
                raw = "feature\tmetadata\tcoef\tpval\tqval\tN\nf0\tx0\t1\t.01\t.047\t12\n"

                def fake(cmd, cwd, **kwargs):
                    (cwd/"maaslin").mkdir()
                    (cwd/"maaslin/all_results.tsv").write_text(raw)
                    (cwd/"convergence.tsv").write_text(
                        "feature\tconvergence\toptimizer_code\tlme4_code\tdetail\n" +
                        "".join(f"f{i}\tconverged\t0\t\t\n" for i in range(3)))
                    if data is not None:
                        (cwd/"singularity.tsv").write_text("feature\tsingular\n" + data)
                    return subprocess.CompletedProcess(cmd, 0)

                self.assertEqual(preflight(opt)["singular_fit_status"], "pending")
                with patch("microbe_abundance.subprocess.run", side_effect=fake) as run, redirect_stderr(io.StringIO()) as err:
                    execute(opt)
                run.assert_called_once()
                report = json.loads((opt.out/"report.json").read_text())
                self.assertEqual(report["singular_fit_status"], status)
                self.assertEqual(report["singular_features"], affected)
                self.assertEqual(report["singular_unassessed"], unknown)
                self.assertEqual(bool(err.getvalue()), bool(affected or unknown))
                for warning in err.getvalue().splitlines():
                    self.assertIn(warning, report["warnings"])
                for name in affected + unknown:
                    self.assertIn(name, err.getvalue())
                self.assertEqual((opt.out/"maaslin/all_results.tsv").read_text(), raw)
                self.assertIn("ASV1\ttemp\tper_unit\t1.0\t.01\t.047\t12\tok", (opt.out/"abundance.tsv").read_text())

    def test_model_columns_shared_across_contrasts(self):
        metadata = self.root/"groups.tsv"
        metadata.write_text("sample_id\tgroup\tbatch\n" + "".join(
            f"s{i}\t{'ABC'[i % 3]}\t{i % 2}\n" for i in range(12)))
        opt = replace(self.opt, metadata=metadata, exposure="group", random_effects=("batch",))

        def fake(cmd, cwd, **kwargs):
            (cwd/"maaslin").mkdir()
            (cwd/"maaslin/all_results.tsv").write_text(
                "feature\tmetadata\tcoef\tpval\tqval\tN\nf0\tx1\t2\t.01\t.05\t12\n")
            return subprocess.CompletedProcess(cmd, 0)

        with patch("microbe_abundance.subprocess.run", side_effect=fake) as run, redirect_stderr(io.StringIO()):
            execute(opt)
        run.assert_called_once()
        with (opt.out/"abundance.tsv").open() as stream:
            header, *rows = csv.reader(stream, delimiter="\t")
        self.assertEqual(header[:8], "FEATURE EXPOSURE CONTRAST BETA P Q N STATUS".split())
        self.assertEqual(header[8:], ["FIT_STATUS", "CONVERGENCE_STATUS", "SINGULAR"])
        self.assertEqual(len(rows), 6)
        self.assertEqual([row[7] for row in rows[:2]], ["failed", "ok"])
        self.assertEqual([row[8:] for row in rows[:2]], [["fitted", "unassessed", "NA"]] * 2)
        self.assertEqual([row[8:] for row in rows[2:]], [["unassessed", "unassessed", "NA"]] * 4)

    def test_convergence_preserves_nonconverged_estimates(self):
        opt = replace(self.opt, random_effects=("batch",))
        raw = ("feature\tmetadata\tcoef\tpval\tqval\tN\n"
               "f0\tx0\t2\t.01\t.05\t12\nf1\tx0\t1\t.1\t.2\t12\n")

        def fake(cmd, cwd, **kwargs):
            (cwd/"maaslin").mkdir()
            (cwd/"maaslin/all_results.tsv").write_text(raw)
            (cwd/"singularity.tsv").write_text("feature\tsingular\nf0\tTRUE\nf1\tFALSE\nf2\tNA\n")
            (cwd/"convergence.tsv").write_text(
                "feature\tconvergence\toptimizer_code\tlme4_code\tdetail\n"
                "f2\tfit_failed\t\t\tfit failed\nf1\tnonconverged\t0\t-1\tgradient\n"
                "f0\tnonconverged\t1\t\tevaluation limit\n")
            return subprocess.CompletedProcess(cmd, 0)

        with patch("microbe_abundance.subprocess.run", side_effect=fake) as run, redirect_stderr(io.StringIO()) as err:
            execute(opt)
        run.assert_called_once()
        report = json.loads((opt.out/"report.json").read_text())
        self.assertEqual(report["nonconverged_features"], ["ASV1", "ASV2"])
        self.assertEqual(report["failed_fit_features"], ["OTU3"])
        self.assertEqual(report["singular_features"], ["ASV1"])
        self.assertEqual(report["fit_diagnostics"]["ASV2"]["lme4_code"], "-1")
        self.assertEqual(report["valid_tests"], 2)
        self.assertEqual((opt.out/"maaslin/all_results.tsv").read_text(), raw)
        self.assertIn("ASV1\ttemp\tper_unit\t2.0\t.01\t.05\t12\tok", (opt.out/"abundance.tsv").read_text())
        with (opt.out/"abundance.tsv").open() as stream:
            header, *rows = csv.reader(stream, delimiter="\t")
        self.assertEqual([row[7:] for row in rows], [
            ["ok", "fitted", "nonconverged", "TRUE"],
            ["ok", "fitted", "nonconverged", "FALSE"],
            ["failed", "fit_failed", "not_applicable", "NA"],
        ])
        lines = err.getvalue().splitlines()
        self.assertEqual(len(lines), 3)
        for line, name, issue in zip(lines, ["ASV1", "ASV2", "OTU3"],
                                     ["Nonconverged", "Nonconverged", "Fit failed"]):
            self.assertIn(line, report["warnings"])
            self.assertTrue(line.startswith(name))
            self.assertIn(issue, line)

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript unavailable")
    def test_r_convergence_classification(self):
        from microbe_abundance import SCRIPT
        # Exercise the adapter function with controlled optimizer metadata.
        script = self.root/"diagnose.R"
        script.write_text(r"""
for (expr in parse(file=commandArgs(TRUE)[1])) {
    if (is.call(expr) && identical(expr[[1]], quote(`<-`)) &&
        identical(expr[[2]], quote(diagnose))) eval(expr)
}
setClass("merMod", slots=c(optinfo="list"))
check <- function(opt, code=NULL, msg=NULL) {
    info <- list(conv=list(opt=opt, lme4=list(code=code, messages=msg)))
    diagnose("f0", new("merMod", optinfo=info))$convergence
}
stopifnot(check(0, msg="boundary (singular) fit: see help('isSingular')") == "converged",
          check(1) == "nonconverged", check(0, -1) == "nonconverged",
          check(0, msg="failed to converge") == "nonconverged",
          check(NULL) == "unassessed", diagnose("f0", NA)$convergence == "fit_failed",
          diagnose("f0", NULL)$convergence == "unassessed")
""")
        subprocess.run(["Rscript", "--vanilla", str(script), str(SCRIPT)], check=True)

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

    def test_abundance_plot_diagnostics(self):
        from argparse import Namespace
        from heatmap import heatmap_plot
        from plot import association_plot, file_digest, plt
        path = self.root/"abundance.tsv"
        args = Namespace(input=path, kind="qq", title=None, labels="none", scale="auto", triangle="full")
        records = [
            "FEATURE EXPOSURE CONTRAST BETA P Q N STATUS FIT_STATUS CONVERGENCE_STATUS SINGULAR",
            "A x b 1 .1 .2 12 ok fitted nonconverged TRUE",
            "A x c 2 .01 .1 12 ok fitted nonconverged TRUE",
            "B x b NA NA NA 12 failed fit_failed not_applicable NA",
            "C x b 3 .001 .01 12 ok fitted converged FALSE",
            "D x b 4 .5 .6 12 ok fitted unassessed NA",
        ]
        for legacy in (False, True):
            path.write_text("".join("\t".join(r.split()[:8 if legacy else 11])+"\n" for r in records))
            original = path.read_bytes()
            (self.root/"report.json").write_text(json.dumps(dict(
                published=True, result_sha256=file_digest(path), planned_tests=5, valid_tests=4,
                fit_diagnostics={
                    "A": dict(convergence="nonconverged", singular=True, fit_status="fitted"),
                    "B": dict(convergence="fit_failed", singular=None, fit_status="fit_failed"),
                    "C": dict(convergence="converged", singular=False, fit_status="fitted"),
                    "D": dict(convergence="unassessed", singular=None, fit_status="fitted"),
                })))
            for args.input_format, draw in [("effects", heatmap_plot), ("microbe", association_plot)]:
                with self.subTest(legacy=legacy, kind=args.input_format):
                    meta = {}
                    with redirect_stderr(io.StringIO()) as err:
                        fig = draw(args, meta)
                    self.addCleanup(plt.close, fig)
                    ax = fig.axes[0]
                    diagnostics = meta["model_diagnostics"]
                    self.assertEqual(diagnostics["available"], not legacy)
                    self.assertEqual(diagnostics["report_check"], "legacy_table" if legacy else "matched")
                    if legacy:
                        self.assertIn("unavailable", fig.texts[-1].get_text())
                        self.assertNotIn("Nonconverged", err.getvalue())
                    else:
                        self.assertEqual(diagnostics["features"], dict(
                            singular=["A"], nonconverged=["A"], fit_failed=["B"], unassessed=["D"]))
                        for label in ("Singular", "Nonconverged", "Fit failed", "Unassessed"):
                            self.assertEqual(err.getvalue().count(label), 1)
                            self.assertIn(label, fig.texts[-1].get_text())
                            self.assertTrue(any(label in w for w in meta["warnings"]))
                    if draw is association_plot:
                        self.assertEqual(meta["association_counts"]["missing_p"], 1)
                        self.assertEqual(len(ax.collections[0].get_offsets()), 4)
                        self.assertTrue(any("QQ calibration" in w for w in meta["warnings"]))
                        if not legacy:
                            marked = ax.collections[1].get_offsets()
                            self.assertEqual(list(marked[:, 1].round(3)), [2., 1., .301])
                    else:
                        self.assertEqual(meta["heatmap"]["missing_cells"], 4)
                        labels = [tick.get_text() for tick in ax.get_yticklabels()]
                        self.assertEqual(labels[:2], ["A", "B"] if legacy else ["A [SN]", "B [F]"])
                    self.assertEqual(path.read_bytes(), original)
            path.write_bytes(original + b"\n")
            with self.assertRaisesRegex(ValueError, "complete published"):
                association_plot(args, {})

    def test_plot_report_mismatches(self):
        from argparse import Namespace
        from heatmap import heatmap_plot
        from plot import association_plot, file_digest
        path = self.root/"abundance.tsv"
        path.write_text("FEATURE\tEXPOSURE\tCONTRAST\tBETA\tP\tQ\tN\tSTATUS\tFIT_STATUS\tCONVERGENCE_STATUS\tSINGULAR\n"
                        "A\tx\tb\t1\t.1\t.2\t12\tok\tfitted\tconverged\tTRUE\n")
        args = Namespace(input=path, kind="qq", title=None, labels="none", scale="auto", triangle="full")
        item = dict(convergence="converged", singular=True, fit_status="fitted")
        base = dict(published=True, result_sha256=file_digest(path), planned_tests=1, valid_tests=1,
                    random_effects=["batch"], fit_diagnostics_version=2, fit_diagnostics={"A": item})
        for update, expected in [
            (dict(fit_diagnostics={"A": dict(item, fit_status="fit_failed")}), "FIT_STATUS"),
            (dict(fit_diagnostics={"A": dict(item, convergence="nonconverged")}), "CONVERGENCE_STATUS"),
            (dict(fit_diagnostics={"A": dict(item, singular=False)}), "SINGULAR"),
            (dict(fit_diagnostics={"A": dict(item, singular="TRUE")}), "Invalid"),
            (dict(fit_diagnostics={"A": dict(convergence="converged", singular=True)}), "FIT_STATUS"),
            (dict(fit_diagnostics={"B": item}), "Feature set"),
            (dict(fit_diagnostics={}), "fit_diagnostics"),
            (dict(singular_features=[]), "singular_features"),
            (dict(result_sha256="wrong"), "published"),
        ]:
            (self.root/"report.json").write_text(json.dumps(dict(base, **update)))
            for args.input_format, draw in [("effects", heatmap_plot), ("microbe", association_plot)]:
                with self.subTest(kind=args.input_format, update=update), self.assertRaisesRegex(ValueError, expected):
                    draw(args, {})

    def test_backend_diagnostic_provenance(self):
        from argparse import Namespace
        from heatmap import heatmap_plot
        from microbe_io import hashes
        from plot import association_plot, file_digest, plt
        path = self.root/"abundance.tsv"
        header = "FEATURE EXPOSURE CONTRAST BETA P Q N STATUS FIT_STATUS CONVERGENCE_STATUS SINGULAR"
        entry = "ASV x b 1 .1 .2 12 ok fitted converged FALSE"
        path.write_text((header+"\n"+entry+"\n").replace(" ", "\t"))
        args = Namespace(input=path, kind="qq", title=None, labels="none", scale="auto", triangle="full")
        args.input_format = "microbe"
        side = self.root/"report.json"
        singular = self.root/"singularity.tsv"
        convergence = self.root/"convergence.tsv"
        paths = {f.name: f for f in (singular, convergence)}
        item = dict(convergence="converged", singular=False, fit_status="fitted",
                    optimizer_code="0", lme4_code=None, detail=None)
        report = dict(published=True, result_sha256=file_digest(path), planned_tests=1, valid_tests=1,
                      retained=["ASV"], random_effects=["batch"], fit_diagnostics_version=3,
                      fit_diagnostics={"ASV": item})
        columns = "feature\tsingular\tconvergence\toptimizer_code\tlme4_code\tdetail\n"
        singular.write_text("feature\tsingular\nf0\tFALSE\n")
        report["backend_diagnostic_sha256"] = hashes({singular.name: singular})
        side.write_text(json.dumps(report))
        with self.assertRaisesRegex(ValueError, "Missing backend diagnostics"):
            association_plot(args, {})
        for flag, data, error in [
            ("TRUE", "f0\tTRUE\tconverged\t0\t\t\n", "SINGULAR"),
            ("FALSE", "f0\tTRUE\tconverged\t0\t\t\n", "inconsistent backend"),
            ("FALSE", "f0\tFALSE\tnonconverged\t5\t\t\n", "CONVERGENCE_STATUS"),
            ("FALSE", "f0\tFALSE\tfit_failed\t\t\t\n", "FIT_STATUS"),
            ("FALSE", "f0\tFALSE\tconverged\t1\t\t\n", "optimizer_code"),
            ("FALSE", "f0\tFALSE\tconverged\t0\t\t\n"*2, "duplicate"),
            ("FALSE", "f1\tFALSE\tconverged\t0\t\t\n", "unexpected"),
            ("FALSE", "", "missing features"),
            ("FALSE", "f0\tFALSE\tconverged\t0\t\t\n", None),
        ]:
            singular.write_text("feature\tsingular\nf0\t"+flag+"\n")
            convergence.write_text(columns+data)
            # Recompute all hashes so only semantic checks can reject the mismatch.
            report["backend_diagnostic_sha256"] = hashes(paths)
            side.write_text(json.dumps(report))
            for args.input_format, draw in [("effects", heatmap_plot), ("microbe", association_plot)]:
                with self.subTest(kind=args.input_format, error=error):
                    if error:
                        with self.assertRaisesRegex(ValueError, error):
                            draw(args, {})
                    else:
                        meta = {}
                        self.addCleanup(plt.close, draw(args, meta))
                        self.assertEqual(meta["model_diagnostics"]["backend_check"], "matched")
        for omitted in ("optimizer_code", "lme4_code", "detail", "retained",
                        "random_effects", "backend_diagnostic_sha256", "fit_diagnostics_version"):
            changed = json.loads(json.dumps(report))
            if omitted in item:
                del changed["fit_diagnostics"]["ASV"][omitted]
            elif omitted == "fit_diagnostics_version":
                changed[omitted] = "3"
                del changed["backend_diagnostic_sha256"]
            else:
                del changed[omitted]
            side.write_text(json.dumps(changed))
            for args.input_format, draw in [("effects", heatmap_plot), ("microbe", association_plot)]:
                with self.subTest(omitted=omitted, kind=args.input_format), self.assertRaisesRegex(
                        ValueError, "SHA-256" if omitted == "backend_diagnostic_sha256" else omitted):
                    draw(args, {})
        side.write_text(json.dumps(report))
        convergence.write_text(columns+data+"\n")
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            association_plot(args, {})

    def test_earlier_report_diagnostics(self):
        from microbe_io import plot_diagnostics
        row = dict(FEATURE="A", STATUS="ok", FIT_STATUS="fitted", CONVERGENCE_STATUS="converged",
                   SINGULAR="FALSE")
        meta = {}
        plot_diagnostics([row], meta, dict(fit_diagnostics={"A": dict(convergence="converged", singular=False)}))
        self.assertEqual(meta["model_diagnostics"]["report_check"], "derived")
        with redirect_stderr(io.StringIO()) as err:
            plot_diagnostics([row], meta)
        self.assertIn("No report.json", err.getvalue())
        self.assertEqual(meta["model_diagnostics"]["report_check"], "no_report")

    def test_invalid_plot_diagnostics(self):
        from microbe_io import plot_diagnostics
        row = dict(FEATURE="A", FIT_STATUS="fitted", CONVERGENCE_STATUS="converged", SINGULAR="TRUE")
        for rows in [[dict(FEATURE="A", SINGULAR="FALSE")], [dict(row, SINGULAR="maybe")],
                     [row, dict(row, SINGULAR="FALSE")]]:
            with self.assertRaises(ValueError):
                plot_diagnostics(rows, {})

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

    def test_real_maaslin(self):
        required = os.environ.get("REQUIRE_MAASLIN2") == "1"
        if not shutil.which("Rscript"):
            if required:
                self.fail("REQUIRE_MAASLIN2=1 requires Rscript")
            self.skipTest("Rscript unavailable")
        check = subprocess.run(
            ["Rscript", "--vanilla", "-e", 'library(Maaslin2); cat(as.character(packageVersion("Maaslin2")))'],
            capture_output=True, text=True)
        if check.returncode or check.stdout.strip() != VERSION:
            if required:
                self.fail(f"Expected Maaslin2 {VERSION}, got {check.stdout!r}: {check.stderr}")
            self.skipTest("Pinned Maaslin2 unavailable")
        for mode, cov, ran, fixed in [
            ("check", (), (), "x0"),
            ("fixed", ("batch",), (), "x0 + x1"),
            ("random", (), ("batch",), "x0"),
        ]:
            with self.subTest(mode=mode):
                opt = replace(self.opt, out=self.root/mode, batch="batch",
                              covariates=cov, random_effects=ran)
                with redirect_stderr(io.StringIO()) as err:
                    report = execute(opt)
                self.assertEqual(report["batch_status"], "unadjusted" if mode == "check" else mode)
                self.assertEqual(report["batch_adjusted"], bool(cov or ran))
                self.assertEqual("Batch checked but not adjusted" in err.getvalue(), mode == "check")
                with (opt.out/"design.tsv").open() as stream:
                    header, *design = csv.reader(stream, delimiter="\t")
                self.assertEqual(header, ["id", "x0"] + (["x1"] if cov else ["r0"] if ran else []))
                self.assertEqual(len(design), 12)
                with self.opt.metadata.open() as stream:
                    samples = {r["sample_id"]: r for r in csv.DictReader(stream, delimiter="\t")}
                self.assertEqual(report["sample_ids"], [f"s{i}" for i in range(12)])
                for i, row in enumerate(design):
                    sample = samples[report["sample_ids"][i]]
                    self.assertEqual(row[0], f"s{i}")
                    self.assertEqual(float(row[1]), float(sample["temp"]))
                    if cov:
                        self.assertEqual(float(row[2]), float(sample["batch"]))
                    if ran:
                        self.assertEqual(report["encoding"]["r0"]["levels"][row[2]], sample["batch"])
                with (opt.out/"abundance.tsv").open() as stream:
                    rows = list(csv.DictReader(stream, delimiter="\t"))
                self.assertEqual(len(rows), 3)
                if not ran:
                    # Independently fit the positive-count fixture with base R.
                    # All retained features are positive, so zero handling is irrelevant.
                    reference = subprocess.run([
                        "Rscript", "--vanilla", "-e",
                        'a <- read.delim("community.tsv", row.names=1); '
                        'd <- read.delim("design.tsv", row.names=1); '
                        'stopifnot(identical(rownames(a), rownames(d)), all(a > 0)); '
                        'y <- log2(a / rowSums(a)); '
                        'for (i in seq_len(ncol(y))) { '
                        'd$y <- y[, i]; fit <- lm(y ~ ., data=d); '
                        's <- coef(summary(fit))["x0", ]; '
                        'cat(s[1], s[4], "\\n", sep="\\t") }',
                    ], cwd=opt.out, text=True, capture_output=True, check=True)
                    estimates = [tuple(map(float, line.split()))
                                 for line in reference.stdout.splitlines() if line.strip()]
                    self.assertEqual(len(estimates), len(rows))
                    for row, (beta, p) in zip(rows, estimates):
                        self.assertAlmostEqual(float(row["BETA"]), beta, delta=1e-6)
                        self.assertAlmostEqual(float(row["P"]), p, delta=1e-6)
                for row in rows:
                    self.assertEqual(row["STATUS"], "ok")
                    self.assertEqual(row["FIT_STATUS"], "fitted")
                    self.assertEqual(row["CONVERGENCE_STATUS"], "converged" if ran else "not_applicable")
                    flag = row["FEATURE"] in report["singular_features"]
                    self.assertEqual(row["SINGULAR"], str(flag).upper() if ran else "NA")
                if ran:
                    for kind, fmt in [("qq", "microbe"), ("heatmap", "effects")]:
                        image = opt.out/f"{kind}.svg"
                        plotted = cli("plot.py", kind, "--input", opt.out/"abundance.tsv",
                                      "--input-format", fmt, "--out", image)
                        self.assertEqual(plotted.returncode, 0, plotted.stderr)
                        self.assertIn("ASV1, ASV2", plotted.stderr)
                        sidecar = json.loads(Path(str(image)+".json").read_text())
                        self.assertEqual(sidecar["model_diagnostics"]["backend_check"], "matched")
                        for filename, digest in report["backend_diagnostic_sha256"].items():
                            self.assertEqual(sidecar["sources"][filename]["sha256"], digest)
                        self.assertEqual(sidecar["model_diagnostics"]["features"]["singular"],
                                         report["singular_features"])
                self.assertEqual(report["valid_tests"], 3)
                self.assertEqual(report["nonconverged_features"], [])
                self.assertEqual(report["failed_fit_features"], [])
                self.assertEqual(report["convergence_unassessed"], [])
                self.assertEqual(len(report["fit_diagnostics"]), 3)
                for item in report["fit_diagnostics"].values():
                    self.assertEqual(item["fit_status"], "fitted")
                    self.assertEqual(item["convergence"], "converged" if ran else "not_applicable")
                    if ran:
                        self.assertEqual(item["optimizer_code"], "0")
                self.assertEqual(report["singular_fit_status"], "complete" if ran else "not_applicable")
                self.assertEqual(report["singular_features"], ["ASV1", "ASV2"] if ran else [])
                self.assertEqual(report["singular_unassessed"], [])
                self.assertEqual("Singular random-effect fit" in err.getvalue(), bool(ran))
                self.assertEqual((opt.out/"maaslin/fits/models.rds").exists(), bool(ran))
                log = (opt.out/"backend.log").read_text(errors="replace")
                formulas = [line.split("expr ~", 1)[1].strip() for line in log.splitlines()
                            if "Formula for fixed effects: expr ~" in line]
                self.assertEqual(formulas, [fixed])
                self.assertEqual("Formula for random effects: expr ~ (1 | r0)" in log, bool(ran))

                if ran:
                    for field in ("SINGULAR", "CONVERGENCE_STATUS"):
                        with self.subTest(field=field):
                            self._reject_conflicting_plots(opt.out, field)

    def _reject_conflicting_plots(self, out, field):
        # Copy the real outputs and change both summaries, leaving R diagnostics intact.
        folder = self.root/("conflict-" + field)
        folder.mkdir()
        for name in ("singularity.tsv", "convergence.tsv"):
            shutil.copyfile(out/name, folder/name)
        table = folder/"abundance.tsv"
        with (out/table.name).open() as stream:
            header, *rows = csv.reader(stream, delimiter="\t")
        report = json.loads((out/"report.json").read_text())
        item = report["fit_diagnostics"]["ASV1"]
        if field == "SINGULAR":
            value = "FALSE"
            item["singular"] = False
            report["singular_features"].remove("ASV1")
            expected = "singularity.tsv: ASV1 SINGULAR mismatch"
        else:
            value = "nonconverged"
            item["convergence"] = value
            report["nonconverged_features"].append("ASV1")
            expected = "convergence.tsv: ASV1 FIT_STATUS or CONVERGENCE_STATUS mismatch"
        for row in rows:
            if row[0] == "ASV1":
                row[header.index(field)] = value
        with table.open("w", newline="") as stream:
            csv.writer(stream, delimiter="\t").writerows([header, *rows])
        report["result_sha256"] = hashlib.sha256(table.read_bytes()).hexdigest()
        (folder/"report.json").write_text(json.dumps(report))
        for kind, fmt in [("qq", "microbe"), ("heatmap", "effects")]:
            image = folder/f"{kind}.svg"
            proc = cli("plot.py", kind, "--input", table, "--input-format", fmt, "--out", image)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn(expected, proc.stderr)
            self.assertFalse(image.exists())
            self.assertFalse(Path(str(image)+".json").exists())
