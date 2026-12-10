import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import agricultural
import annotate
import audit
import gwas
import plot
import stress


class AgricultureTests(unittest.TestCase):
    def test_plink_agricultural_pipeline_commands(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            prefix = root / "crop"
            prefix.with_suffix(".bed").write_bytes(bytes([108, 27, 1, 0, 0]))
            prefix.with_suffix(".bim").write_text("10 rs1 0 1 A G\n")
            prefix.with_suffix(".fam").write_text(
                "".join(f"F i{i} 0 0 0 {i+10}\n" for i in range(8)))
            output = root / "out"
            commands = []

            def external(command, **kwargs):
                commands.append(command)
                stage = command[command.index("--out")+1]
                if "--make-bed" in command:
                    for ext in (".bed", ".bim", ".fam"):
                        (output / (stage+ext)).write_bytes(prefix.with_suffix(ext).read_bytes())
                if "--indep-pairwise" in command:
                    (output / "ld.prune.in").write_text("rs1\n")
                if "--pca" in command:
                    (output / "structure.eigenvec").write_text(
                        "".join(f"F i{i} {i}\n" for i in range(8)))
                if "--linear" in command:
                    (output / "association.log").write_text("")
                    (output / "association.assoc.linear").write_text(
                        "CHR SNP BP TEST P\n10 rs1 1 ADD .001\n")
                return subprocess.CompletedProcess(command, 0)

            argv = ["gwas.py", "run", "--bfile", str(prefix), "--out", str(output),
                    "--profile", "agriculture", "--chr-set", "10", "--pcs", "1",
                    "--geno", ".4", "--threshold", ".01"]
            report = dict(counts={}, artifacts={})
            with patch.object(sys, "argv", argv), patch("gwas.shutil.which", return_value=sys.executable), \
                 patch("gwas.subprocess.check_output", return_value="PLINK v1.90"), \
                 patch("gwas.subprocess.run", side_effect=external):
                gwas.main(report)
            self.assertEqual(report["genome_wide_sig_hits"], 1)
            self.assertIn("retained", report["counts"])
            self.assertNotIn("unrelated", report["counts"])
            self.assertTrue(all("--chr-set" in command for command in commands))
            self.assertTrue(all("--autosome" not in command and "--hwe" not in command
                                and "--genome" not in command for command in commands))
            loose = next(command for command in commands if command[-1] == "loose")
            self.assertEqual(loose[loose.index("--geno")+1], "0.4")

    def test_profile_defaults_and_explicit_model(self):
        argv = ["gwas.py", "run", "--bfile", "crop", "--out", "out",
                "--profile", "agriculture", "--chr-set", "10"]
        with patch.object(sys, "argv", argv):
            args = gwas.parse_args()
        self.assertEqual(args.model, "linear")
        settings = agricultural.configure(args)
        self.assertEqual(settings["relatedness"], "keep")
        self.assertNotIn("--hwe", settings["qc_args"])
        self.assertEqual(settings["filter_args"], [])
        self.assertIn("no-x", settings["chromosome_args"])
        with patch.object(sys, "argv", argv + ["--model=logistic"]):
            self.assertEqual(gwas.parse_args().model, "logistic")
        with patch.object(sys, "argv", argv + ["--mod", "logistic"]):
            self.assertEqual(gwas.parse_args().model, "logistic")

    def test_invalid_settings_and_explicit_hwe(self):
        args = argparse.Namespace(profile="agriculture", chr_set=10, hwe=.001)
        self.assertIn("--hwe", agricultural.configure(args)["qc_args"])
        for name, value in (("chr_set", 0), ("maf", .6), ("geno", float("nan")),
                            ("ld_window", 1), ("ld_step", 51), ("ld_r2", 1)):
            with self.subTest(name=name):
                bad = argparse.Namespace(profile="agriculture", chr_set=10)
                setattr(bad, name, value)
                with self.assertRaises(ValueError):
                    agricultural.configure(bad)

    def test_extreme_p_values_across_consumers(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "assoc.txt"
            path.write_text("CHR SNP BP TEST P\n1 a 1 ADD 1e-400\n1 b 2 ADD 1e-500\n")
            _, ranked, _ = gwas.summarize_association(path, .05)
            self.assertEqual(ranked[0][1], "b")
            result = audit.results(argparse.Namespace(file=path, threshold=.05))
            self.assertEqual(result["top_hit"]["SNP"], "b")
            self.assertEqual(Decimal(result["top_hit"]["P"]), Decimal("1e-500"))
            json.dumps(result, allow_nan=False)
            evidence = stress.association_evidence(path)
            json.dumps(evidence, allow_nan=False)
            regions = annotate.lead_regions(path, .05, 10)
            self.assertEqual(regions[0]["lead"]["snp"], "b")
            json.dumps(regions, allow_nan=False)
            fig = plot.association_plot(argparse.Namespace(input=path, kind="qq", title=None))
            self.assertEqual(max(fig.axes[0].collections[0].get_offsets()[:, 1]), 500)
            plot.plt.close(fig)

    def test_phenotype_preflight(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "data.fam"
            path.write_text("".join(f"F i{i} 0 0 0 {i+10}\n" for i in range(8)))
            self.assertEqual(agricultural.check_phenotype(path, "linear", 1)["complete_samples"], 8)
            with self.assertRaises(ValueError):
                agricultural.check_phenotype(path, "logistic", 1)

    def test_external_traits_align_ids_and_preserve_missing(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            prefix = root / "crop"
            prefix.with_suffix(".fam").write_text("F a 0 0 0 -9\nF b 0 0 0 -9\nF c 0 0 0 -9\n")
            pheno = root / "traits.tsv"
            args = argparse.Namespace(bfile=prefix, pheno=pheno, trait="yield")
            pheno.write_text("FID\tIID\theight\tyield\nF\tb\t20\t3\nF\ta\t10\t2\n")
            rows = agricultural.external_phenotypes(args)
            self.assertEqual(rows, [(("F", "a"), 2), (("F", "b"), 3), (("F", "c"), None)])
            flags = agricultural.write_external_phenotypes(rows, root)
            self.assertIn("--pheno-name", flags)
            self.assertIn("F\tc\t-9", (root/"phenotype.input.tsv").read_text())
            pheno.write_text("FID\tIID\tyield\nF\ta\tinf\n")
            with self.assertRaises(ValueError):
                agricultural.external_phenotypes(args)
            args.trait = None
            with self.assertRaises(ValueError):
                agricultural.external_phenotypes(args)
