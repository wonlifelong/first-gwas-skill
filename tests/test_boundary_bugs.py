import contextlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import matplotlib.pyplot as plt
import numpy as np
import annotate
import audit
import cluster
import gwas
import phenotype
import plot
import stress


class BoundaryBugTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.addCleanup(plt.close, 'all')

    def test_covariate_rank_is_invariant_to_offset_and_scale(self):
        for offset, scale in ((0., 1.), (1e12, 1.), (0., 1e-200), (0., 1e200)):
            with self.subTest(offset=offset, scale=scale):
                rows = [[offset+scale*i, offset+scale*i*i,
                         offset+scale*(i+i*i), 5.] for i in range(8)]
                self.assertEqual(audit.dependent_covariates(['x', 'y', 'sum', 'constant'], rows),
                                 ['sum', 'constant'])

    def test_gtf_gene_name_does_not_depend_on_feature_order(self):
        path = self.root/'genes.gtf'
        exon = '1\tx\texon\t10\t20\t.\t+\t.\tgene_id "g1";\n'
        gene = '1\tx\tgene\t1\t30\t.\t+\t.\tgene_id "g1"; gene_name "ABC";\n'
        for content in (exon+gene, gene+exon):
            path.write_text(content)
            row = annotate.read_genes(path)['1'][0]
            self.assertEqual(row['gene_name'], 'ABC')
            self.assertEqual((row['start'], row['end']), (1, 30))

    def test_distribution_moments_are_invariant_to_measurement_scale(self):
        for scale in (1., 1e-200, 1e200):
            with self.subTest(scale=scale):
                report = phenotype.distribution([(('F', str(i)), v*scale)
                                                  for i, v in enumerate([1., 2., 3., 4.])])
                self.assertAlmostEqual(report['skewness'], 0.)
                self.assertAlmostEqual(report['kurtosis'], 1.64)
                self.assertAlmostEqual(report['sd']/scale, np.std([1., 2., 3., 4.], ddof=1))

    def test_unrepresentable_sd_is_reported_without_invalid_json(self):
        report = phenotype.distribution([(('F', str(i)), v) for i, v in enumerate([-1.7e308, 1.7e308])])
        json.dumps(report, allow_nan=False)
        self.assertIsNone(report['sd'])
        self.assertTrue(any('range' in message for message in report['warnings']))

    def test_overflow_is_suppressed_before_allele_support_return(self):
        with np.errstate(over='ignore', invalid='ignore'):
            model = stress.fit(np.array(['A']*10), np.array([1.]+[0.]*9), np.array([1e308]*10))
        self.assertEqual(model['status'], 'non_finite_fit')
        self.assertIsNone(model['beta'])
        json.dumps(model, allow_nan=False)

    def slurm_args(self, output, logdir):
        with patch.object(sys, 'argv', ['gwas.py', 'slurm', '--bfile', '/data/a',
             '--workdir', '/tools', '--run-out', output, '--log-dir', logdir,
             '--samples', '100', '--snps', '100', '--out', str(self.root/'job.sbatch')]):
            return gwas.parse_args()

    def test_slurm_rejects_log_paths_inside_output_after_normalization(self):
        for output, logs in (('/result/run', '/result/other/../run/logs'),
                             ('/result/other/../run', '/result/run')):
            with self.subTest(output=output, logs=logs), self.assertRaisesRegex(ValueError, 'outside'):
                cluster.generate_slurm(self.slurm_args(output, logs))
        self.assertFalse((self.root/'job.sbatch').exists())

    @unittest.skipUnless(os.name == 'posix' and shutil.which('bash'), 'Linux runtime path test')
    def test_slurm_runtime_rejects_symlink_alias_before_creating_output(self):
        real = self.root/'real directory'
        real.mkdir()
        alias = self.root/'alias directory'
        alias.symlink_to(real, target_is_directory=True)
        root_alias = self.root / "root alias"
        root_alias.symlink_to("/", target_is_directory=True)
        for i, (output, logs) in enumerate((
            (real / "new", alias / "new" / "logs"),
            (root_alias, self.root / "logs under root"),
        )):
            with self.subTest(output=output, logs=logs):
                args = self.slurm_args(str(output), str(logs))
                args.out = self.root / f"job {i}.sbatch"
                args.workdir = str(self.root)
                args.python = sys.executable
                cluster.generate_slurm(args)
                result = subprocess.run(["bash", str(args.out)], capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("outside", result.stderr)
                self.assertFalse(logs.exists())
        self.assertFalse((real / "new").exists())

        # A sibling with the same textual prefix is a valid log directory.
        output, logs = real / "new", alias / "new logs"
        args = self.slurm_args(str(output), str(logs))
        args.workdir = str(self.root)
        args.python = sys.executable
        args.bfile = str(self.root / "missing input")
        cluster.generate_slurm(args)
        result = subprocess.run(["bash", str(args.out)], capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertTrue(logs.is_dir())
        self.assertIn("Missing input", (logs / "manual.err").read_text())
        self.assertFalse(output.exists())

    def test_plot_closes_figure_when_input_changes(self):
        source = self.root/'association.txt'
        source.write_text('CHR SNP BP TEST P\n1 a 1 ADD .1\n')
        before = set(plt.get_fignums())
        argv = ['plot.py', 'manhattan', '--input', str(source), '--out', str(self.root/'out.png'),
                '--threshold', '.05']
        metadata = [{'sources': {'input': 'before'}}, {'sources': {'input': 'after'}}]
        with patch.object(sys, 'argv', argv), patch('plot.provenance', side_effect=metadata), \
             contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit):
                plot.main()
        self.assertEqual(set(plt.get_fignums()), before)
        self.assertFalse((self.root/'out.png').exists())


if __name__ == '__main__':
    unittest.main()
