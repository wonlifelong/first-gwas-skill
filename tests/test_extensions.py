import argparse
import io
import json
import math
import os
from pathlib import Path
import shutil
from statistics import NormalDist
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import annotate
import audit
import cluster
import gemma_backend
import gwas
import phenotype
import stress
from test_regressions import cli


GEMMA = ('chr rs ps n_miss allele1 allele0 af beta se l_remle p_wald\n'
         '1 rs1 100 0 A G .3 .5 .1 2 1e-9\n'
         '1 rs2 120 0 T C .4 .3 .2 2 1e-7\n'
         '1 rs3 600 0 A C .2 -.4 .1 2 NA\n'
         '2 rs4 10 0 A C .2 .1 .1 2 .5\n')


class ExtensionTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_moments_and_small_constant_samples(self):
        result = phenotype.distribution([(('F', str(i)), v) for i, v in enumerate([1., 2., 3., 4.])])
        self.assertAlmostEqual(result['skewness'], 0)
        self.assertAlmostEqual(result['kurtosis'], 1.64)
        self.assertAlmostEqual(result['excess_kurtosis'], -1.36)
        self.assertAlmostEqual(result['sd'], math.sqrt(5/3))
        for values in ([], [1.], [1., 1.], [None]):
            result = phenotype.distribution([(('F', str(i)), v) for i, v in enumerate(values)])
            self.assertIsNone(result['skewness'])
            json.dumps(result, allow_nan=False)

    def test_outlier_ids_and_no_automatic_deletion(self):
        rows = [(('F', str(i)), float(i % 5)) for i in range(100)] + [(('X', 'extreme'), 1000.)]
        result = phenotype.distribution(rows)
        self.assertEqual(result['n'], 101)
        self.assertEqual(result['outliers'][0]['IID'], 'extreme')
        self.assertEqual(result['outliers'][0]['rules'], ['3*IQR', '4*SD'])
        self.assertTrue(result['warnings'])

    def test_int_ties_missing_order_and_formula(self):
        result = phenotype.rank_int([4., 1., None, 1., 2.])
        self.assertIsNone(result[2])
        self.assertEqual(result[1], result[3])
        self.assertAlmostEqual(result[1], NormalDist().inv_cdf((1.5-.375)/4.25))
        self.assertLess(result[1], result[4])
        self.assertLess(result[4], result[0])
        for values in ([None], [1., 1.], [1., float('inf')]):
            with self.assertRaises(ValueError):
                phenotype.rank_int(values)

    def test_write_int_preserves_source_and_ids(self):
        fam = self.root/'input.fam'
        original = 'F a 0 0 0 1\n\nF b 0 0 0 -9\nF c 0 0 0 3\n'
        fam.write_text(original)
        output = self.root/'int.tsv'
        result = phenotype.write_int(fam, output)
        self.assertEqual(fam.read_text(), original)
        self.assertIn('F\tb\tNA', output.read_text())
        self.assertEqual(result['valid_n'], 2)
        with self.assertRaises(FileExistsError):
            phenotype.write_int(fam, output)

    def test_int_and_gemma_reject_logistic_before_executable(self):
        for flags in (['--transform', 'int'], ['--backend', 'gemma']):
            result = cli('gwas.py', 'run', '--bfile', 'missing', '--out', self.root/'run', *flags, '--json')
            self.assertEqual(result.returncode, 1)
            self.assertIn('linear', json.loads(result.stdout)['error_detail'])
            self.assertFalse((self.root/'run').exists())

    def test_plink_defaults_stay_opt_in(self):
        with patch.object(sys, 'argv', ['gwas.py', 'run', '--bfile', 'a', '--out', 'b']):
            args = gwas.parse_args()
        self.assertEqual((args.backend, args.transform, args.model), ('plink', 'none', 'logistic'))
        self.assertIsNone(args.threads)

    def test_gemma_native_audit_stress_plot_chain(self):
        path = self.root/'gemma.assoc.txt'
        path.write_text(GEMMA)
        report = audit.results(argparse.Namespace(file=path, threshold=5e-8))
        self.assertEqual(report['source_format'], 'gemma_wald')
        self.assertEqual((report['valid_tests'], report['missing_tests'], report['significant_rows']), (3, 1, 1))
        self.assertEqual(report['top_hit']['SNP'], 'rs1')
        evidence = stress.association_evidence(path, ['rs1'])
        self.assertEqual(evidence['records']['rs1']['BETA'], '.5')
        with self.assertRaisesRegex(ValueError, 'missing'):
            stress.association_evidence(path, ['unknown'])
        result = cli('stress.py', '--association', path, '--out', self.root/'evidence.json')
        self.assertEqual(result.returncode, 0, result.stderr)
        for kind in ('manhattan', 'qq'):
            output = self.root/(kind+'.png')
            flags = ['--threshold', '5e-8'] if kind == 'manhattan' else []
            result = cli('plot.py', kind, '--input', path, '--out', output, *flags)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(json.loads(Path(str(output)+'.json').read_text())['association_counts']['valid_additive_tests'], 3)

    def test_gemma_invalid_and_duplicate_records_fail(self):
        for text in (GEMMA+GEMMA.splitlines()[1]+'\n', GEMMA.replace('1e-9', '-.1'),
                     GEMMA.replace('1e-9', 'inf'), GEMMA.replace('rs1 100', 'rs1 bad'),
                     GEMMA.replace('.5 .1 2', '.5 -.1 2'), GEMMA.replace('.5 .1 2', 'nan .1 2')):
            with self.subTest(text=text):
                stream = io.StringIO(text)
                header = gwas.association_header(stream)
                with self.assertRaises(ValueError):
                    list(gwas.additive_records(stream, header))

    def test_gemma_backend_commands_align_covariates_and_transform(self):
        prefix = self.root/'input'
        fam = ''.join(f'F i{i} 0 0 0 {i+1}\n' for i in range(8))
        prefix.with_suffix('.fam').write_text(fam)
        prefix.with_suffix('.bim').write_text('1 rs1 0 100 A G\n')
        prefix.with_suffix('.bed').write_bytes(bytes([108, 27, 1, 0, 0]))
        output = self.root/'run'
        args = argparse.Namespace(bfile=str(prefix), out=output, gemma='gemma', threads=3,
                                  pcs=1, transform='int', threshold=5e-8)
        calls = []
        def external(command, **kwargs):
            calls.append(command)
            if '--make-bed' in command:
                for ext in ('.bed', '.bim', '.fam'):
                    (output/('qc'+ext)).write_bytes(prefix.with_suffix(ext).read_bytes())
            if '--pca' in command:
                (output/'structure.eigenvec').write_text(''.join(f'F i{i} {i}\n' for i in reversed(range(8))))
            if '-gk' in command:
                (output/'kinship.cXX.txt').write_text('1\n')
            if '-lmm' in command:
                (output/'association.assoc.txt').write_text(GEMMA)
            return subprocess.CompletedProcess(command, 0)
        report = dict(counts={}, artifacts={}, transform={'method': 'int', 'enabled': True})
        with patch('gemma_backend.shutil.which', return_value='/bin/gemma'), \
             patch('gemma_backend.subprocess.run', side_effect=external):
            gemma_backend.run_gemma(args, report, '/bin/plink', 'PLINK v1.90')
        self.assertEqual(prefix.with_suffix('.fam').read_text(), fam)
        self.assertEqual((output/'gemma.covariates.txt').read_text().splitlines()[0], '1.0 0.0')
        plink_calls = [cmd for cmd in calls if cmd[0] == '/bin/plink' and '--bfile' in cmd]
        self.assertEqual(len(plink_calls), 3)
        for cmd in plink_calls:
            self.assertEqual(cmd[cmd.index('--threads') + 1], '3')
        self.assertTrue(any('-gk' in c for c in calls))
        self.assertTrue(any('-lmm' in c and '-c' in c and '-k' in c for c in calls))
        self.assertTrue(all('--genome' not in c for c in calls))
        self.assertEqual(report['genome_wide_sig_hits'], 1)

    def test_gemma_failure_has_stage_and_log(self):
        args = argparse.Namespace(out=self.root/'fail', gemma='gemma', threads=1, bfile='missing')
        report = dict(artifacts={})
        with patch('gemma_backend.shutil.which', return_value='/bin/gemma'), \
             patch('gemma_backend.subprocess.run', return_value=subprocess.CompletedProcess([], 2)):
            with self.assertRaisesRegex(ValueError, 'gemma-version exited 2'):
                gemma_backend.run_gemma(args, report, 'plink', 'PLINK v1.9')
        self.assertEqual(report['failed_step'], 'gemma-version')

    def test_gene_strands_nearest_ties_and_gtf_aggregation(self):
        gff = self.root/'genes.gff3'
        gff.write_text('1\tx\tgene\t110\t150\t.\t+\t.\tID=plus;Name=Plus\n'
                       '1\tx\tgene\t50\t90\t.\t-\t.\tID=minus\n')
        genes = annotate.read_genes(gff)
        regions = [dict(chrom='1', lead=dict(snp='s', bp=100, p=1e-9), start=100, end=100, members=[{}])]
        rows = annotate.candidates(regions, genes, 5)
        self.assertEqual(len(rows), 2)
        self.assertTrue(all(r['nearest'] and r['relation'] == 'upstream' for r in rows))
        self.assertTrue(all(not r['within_flank'] for r in rows))
        regions[0]['lead']['bp'] = 120
        self.assertEqual(annotate.candidates(regions, genes, 0)[0]['relation'], 'genic')
        gtf = self.root/'genes.gtf'
        gtf.write_text('1\tx\texon\t10\t20\t.\t+\t.\tgene_id "g";\n'
                       '1\tx\texon\t30\t40\t.\t+\t.\tgene_id "g";\n')
        gene = annotate.read_genes(gtf)['1'][0]
        self.assertEqual((gene['start'], gene['end']), (10, 40))

    def test_clustering_chains_chromosomes_and_lead_ties(self):
        path = self.root/'assoc.txt'
        path.write_text('CHR SNP BP TEST P\n1 z 100 ADD 1e-9\n1 a 110 ADD 1e-10\n'
                        '1 b 120 ADD 1e-10\n2 c 100 ADD 1e-9\n1 d 999 ADD .5\n')
        regions = annotate.lead_regions(path, 5e-8, 10)
        self.assertEqual(len(regions), 2)
        self.assertEqual(regions[0]['lead']['snp'], 'a')
        self.assertEqual((regions[0]['start'], regions[0]['end']), (100, 120))

    def test_annotation_rejects_zero_coordinates(self):
        path = self.root/'zero.txt'
        path.write_text('CHR SNP BP TEST P\n1 s 0 ADD .01\n')
        with self.assertRaisesRegex(ValueError, '1-based'):
            annotate.lead_regions(path, .05, 10)

    def test_annotation_cli_native_gemma_and_empty_hits(self):
        path, gff = self.root/'assoc.txt', self.root/'genes.gff3'
        path.write_text(GEMMA)
        gff.write_text('1\tx\tgene\t90\t150\t.\t+\t.\tID=g\n')
        for threshold, name, count in (('5e-8', 'hits', 1), ('1e-20', 'empty', 0)):
            out = self.root/name
            result = cli('annotate.py', '--input', path, '--annotation', gff, '--out', out,
                         '--threshold', threshold, '--build', 'synthetic')
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(json.loads((out/'annotation.json').read_text())['region_count'], count)
            repeat = cli('annotate.py', '--input', path, '--annotation', gff, '--out', out,
                         '--threshold', threshold, '--build', 'synthetic')
            self.assertNotEqual(repeat.returncode, 0)

    def slurm_args(self, *extra):
        argv = ['gwas.py', 'slurm', '--bfile', "/data/cohort 'one'", '--workdir', '/analysis toolkit',
                '--run-out', '/results/run one', '--samples', '100', '--snps', '1000',
                '--out', str(self.root/'job.sbatch'), *extra]
        with patch.object(sys, 'argv', argv):
            return gwas.parse_args()

    def test_slurm_profile_model_defaults_and_override(self):
        self.assertEqual(self.slurm_args().model, 'logistic')
        self.assertEqual(self.slurm_args('--profile', 'agriculture').model, 'linear')
        self.assertEqual(self.slurm_args('--profile', 'agriculture', '--model', 'logistic').model,
                         'logistic')

    def test_slurm_resources_quoting_and_no_submission(self):
        result = cluster.generate_slurm(self.slurm_args('--cpus', '4', '--mem-gb', '12', '--model', 'linear', '--backend', 'gemma'))
        text = (self.root/'job.sbatch').read_text()
        self.assertIn('set -euo pipefail', text)
        self.assertIn('#SBATCH --mem=12G', text)
        self.assertIn('#SBATCH --cpus-per-task=4', text)
        self.assertIn('--threads 4', text)
        self.assertIn('mkdir -p -- "$log_dir"', text)
        self.assertFalse(result['submitted'])
        with self.assertRaises(FileExistsError):
            cluster.generate_slurm(self.slurm_args())

    @unittest.skipUnless(os.name == 'posix' and shutil.which('bash'), 'bash syntax check runs in Linux CI')
    def test_slurm_bash_syntax(self):
        cluster.generate_slurm(self.slurm_args())
        proc = subprocess.run(['bash', '-n', str(self.root/'job.sbatch')], capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)

    def test_slurm_rejects_directive_injection_and_bad_resources(self):
        for flags in (['--partition', 'normal\n#SBATCH --exclusive'], ['--cpus', '0'],
                      ['--mem-gb', '-1'], ['--time', '00:00:00'], ['--samples', '2'],
                      ['--log-dir', '/results/run one/logs'], ['--workdir', 'relative']):
            with self.subTest(flags=flags), self.assertRaises(ValueError):
                cluster.generate_slurm(self.slurm_args(*flags))


if __name__ == '__main__':
    unittest.main()
