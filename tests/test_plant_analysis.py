import argparse
import csv
from decimal import Decimal
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import covariates
import multiple_testing
import plot
import regional
from test_regressions import cli


class PlantAnalysisTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.addCleanup(plot.plt.close, "all")

    def test_bh_bonferroni_ties_missing_and_extreme_values(self):
        source = self.root/"assoc"
        source.write_text("SNP TEST P\na ADD .01\nb ADD .04\nc ADD .04\nd ADD NA\ne DOM .001\n")
        output = self.root/"corrected.tsv"
        report = multiple_testing.adjust(source, output)
        with output.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(report["valid_tests"], 3)
        self.assertEqual(report["missing_tests"], 1)
        self.assertEqual([Decimal(row["P_BH"]) for row in rows[:3]],
                         [Decimal(".03"), Decimal(".04"), Decimal(".04")])
        self.assertEqual(Decimal(rows[1]["P_BONFERRONI"]), Decimal(".12"))
        self.assertEqual(rows[3]["P_BH"], "NA")
        self.assertEqual((report["bonferroni_hits"], report["bh_hits"]), (1, 3))
        with self.assertRaises(ValueError):
            multiple_testing.adjust(source, output)
        source.write_text("SNP TEST P\na ADD 1e-500\nb ADD 1e-400\n")
        extreme = self.root/"extreme.tsv"
        multiple_testing.adjust(source, extreme)
        self.assertIn("2E-500", extreme.read_text())

    def test_correction_cli_rejects_invalid_input_without_output(self):
        source = self.root/"invalid"
        source.write_text("SNP TEST P\na ADD NaN\n")
        output = self.root/"out.tsv"
        result = cli("audit.py", "results", source, "--adjust-out", output)
        self.assertEqual(result.returncode, 1)
        self.assertFalse(output.exists())

    def test_covariate_alignment_missing_and_rank(self):
        fam, eigenvec, covar = [self.root/name for name in ("x.fam", "x.eigenvec", "covar.tsv")]
        fam.write_text("".join(f"F i{i} 0 0 0 {i+10}\n" for i in range(8)))
        eigenvec.write_text("".join(f"F i{i} {i}\n" for i in reversed(range(8))))
        covar.write_text("FID IID batch\n"+"".join(f"F i{i} {i*i}\n" for i in reversed(range(8))))
        args = argparse.Namespace(covar=covar, covar_cols=["batch"], pcs=1, model="linear")
        table = covariates.load(args)
        path = covariates.write_plink(args, fam, eigenvec, table, self.root)
        self.assertEqual(path.read_text().splitlines()[2], "F\ti1\t1.0\t1.0")
        self.assertEqual(covariates.design(args, fam, eigenvec, table)[1], ["PC1", "batch"])
        for key in table:
            table[key] = [1.]
        with self.assertRaisesRegex(ValueError, "Dependent"):
            covariates.design(args, fam, eigenvec, table)
        covar.write_text("FID IID batch\nF i0 NA\nF i1 2\n")
        table = covariates.load(args)
        report = {}
        covariates.keep_samples(table, fam, self.root, report)
        self.assertEqual(report["covariate_samples"]["excluded"], 7)
        self.assertEqual((self.root/"covariates.keep.tsv").read_text(), "F\ti1\n")

    def test_negative_covariate_and_missing_tokens(self):
        path = self.root / "covar.tsv"
        path.write_text("FID\tIID\tx\n" + "".join(
            f"F\t{i}\t{x}\n" for i, x in enumerate(["-9", "", ".", "NA", "NAN"])))
        args = argparse.Namespace(covar=path, covar_cols=["x"], pcs=0)
        self.assertEqual(covariates.load(args), {("F", "0"): [-9.]})

    def test_covariate_nonfinite_duplicate_and_reserved_names(self):
        covar = self.root/"covar"
        args = argparse.Namespace(covar=covar, covar_cols=["x"], pcs=1)
        for text in ("FID IID x\nF a inf\n", "FID IID x\nF a 1\nF a 2\n"):
            covar.write_text(text)
            with self.assertRaises(ValueError):
                covariates.load(args)
        args.covar_cols = ["PC1"]
        with self.assertRaises(ValueError):
            covariates.load(args)

    def region_args(self):
        source, ld = self.root/"assoc", self.root/"region.ld"
        source.write_text("CHR SNP BP TEST P\n1 a 100 ADD 1e-500\n1 b 120 ADD .01\n1 c 130 ADD .1\n")
        ld.write_text("CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n1 100 a 1 120 b .8\n")
        return argparse.Namespace(input=source, ld=ld, lead="a", window_bp=50,
                                  annotation=None, build="test", title=None, threshold=.05)

    def test_regional_ld_coordinates_missing_and_extreme_p(self):
        args = self.region_args()
        region, ld, _, _, _ = regional.read_region(args)
        self.assertEqual(ld, {"a": 1., "b": .8})
        self.assertIn("c", region)
        fig = regional.plot_region(args)
        self.assertEqual(max(fig.axes[0].collections[1].get_offsets()[:, 1]), 500)
        args.ld.write_text(args.ld.read_text().replace("1 120 b", "1 121 b"))
        with self.assertRaisesRegex(ValueError, "coordinates"):
            regional.read_region(args)

    def test_regional_cli_writes_provenance_and_gene_track(self):
        args = self.region_args()
        genes = self.root/"genes.gff3"
        genes.write_text("1\tx\tgene\t80\t160\t.\t+\t.\tID=g;Name=Gene\n")
        output = self.root/"regional.png"
        result = cli("plot.py", "regional", "--input", args.input, "--ld", args.ld,
                     "--lead", "a", "--build", "test", "--threshold", ".05",
                     "--annotation", genes, "--out", output)
        self.assertEqual(result.returncode, 0, result.stderr)
        metadata = json.loads(Path(str(output)+".json").read_text())
        self.assertEqual(set(metadata["sources"]), {"input", "ld", "annotation"})
        self.assertGreater(output.stat().st_size, 1000)

    def test_failed_write_leaves_no_output_and_can_retry(self):
        source, output = self.root/"assoc", self.root/"adjusted"
        source.write_text("SNP TEST P\na ADD .01\nb ADD .2\n")
        real_writer = csv.writer
        class FailingWriter:
            def __init__(self, *args, **kwargs):
                self.writer = real_writer(*args, **kwargs)
                self.count = 0
            def writerow(self, row):
                self.count += 1
                if self.count == 2:
                    raise OSError("simulated disk failure")
                self.writer.writerow(row)
        with patch.object(multiple_testing.csv, "writer", FailingWriter):
            with self.assertRaises(OSError):
                multiple_testing.adjust(source, output)
        self.assertFalse(output.exists())
        self.assertFalse(list(self.root.glob(".correction-*")))
        self.assertEqual(multiple_testing.adjust(source, output)["valid_tests"], 2)

    def test_nested_correction_output_is_exclusive(self):
        source = self.root / "assoc"
        source.write_text("SNP TEST P\na ADD .1\n")
        output = self.root / "new" / "nested" / "adjusted.tsv"
        multiple_testing.adjust(source, output)
        self.assertIn("P_BH", output.read_text())
        with self.assertRaisesRegex(ValueError, "already exists"):
            multiple_testing.adjust(source, output)

    def test_correction_disk_duplicates_and_numeric_order(self):
        source, output = self.root/"assoc", self.root/"adjusted"
        source.write_text("SNP TEST P\na ADD .1\nb ADD .09\nc ADD 0\nd ADD 1e-500\ne ADD .10\n")
        multiple_testing.adjust(source, output)
        with output.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual([Decimal(row["P_BH"]) for row in rows],
                         [Decimal(".1"), Decimal(".1"), Decimal(0), Decimal("2.5e-500"), Decimal(".1")])
        source.write_text("SNP TEST P\na ADD .1\na ADD .2\n")
        with self.assertRaisesRegex(ValueError, "[Dd]uplicate"):
            multiple_testing.adjust(source, self.root/"duplicate")

    def test_keep_covariates_ignores_replaced_fam_phenotype(self):
        fam = self.root/"input.fam"
        fam.write_text("F a 0 0 0 inf\nF b 0 0 0 invalid\n")
        report = {}
        covariates.keep_samples({("F", "a"): [1.]}, fam, self.root, report)
        self.assertEqual(report["covariate_samples"]["retained"], 1)
        fam.write_text("F a 0 0 0 1\nF a 0 0 0 2\n")
        with self.assertRaises(ValueError):
            covariates.keep_samples({("F", "a"): [1.]}, fam, self.root, {})

    def test_regional_rejects_unrelated_or_empty_ld(self):
        args = self.region_args()
        header = "CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n"
        for body in ("", "2 50 x 2 60 y .8\n"):
            args.ld.write_text(header + body)
            with self.assertRaisesRegex(ValueError, "no pairs"):
                regional.read_region(args)

    def test_correction_publication_race_preserves_existing_file(self):
        source, output = self.root/"assoc", self.root/"adjusted"
        source.write_text("SNP TEST P\na ADD .01\n")
        real_link = multiple_testing.os.link
        def competing_output(staged, target):
            target.write_text("another run")
            return real_link(staged, target)
        with patch.object(multiple_testing.os, "link", competing_output):
            with self.assertRaises(FileExistsError):
                multiple_testing.adjust(source, output)
        self.assertEqual(output.read_text(), "another run")
        self.assertFalse(list(self.root.glob(".correction-*")))
