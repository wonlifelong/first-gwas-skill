import contextlib
import io
import json
import math
from pathlib import Path
import runpy
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import argparse
import audit
import diagnose
import gwas
import plot
import stress
import validate
from test_regressions import cli


class MainFixTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def test_fam_blank_lines_and_invalid_rows(self):
        prefix = self.root / 'data'
        prefix.with_suffix('.bed').write_bytes(bytes([108, 27, 1, 0]))
        prefix.with_suffix('.bim').write_text('1 rs1 0 1 A G\n')
        fam = prefix.with_suffix('.fam')
        fam.write_text('\n  \nF I 0 0 1 2\n\n')
        self.assertEqual(gwas.inspect(prefix), (1, 1))
        for content in ('F I 0 0 1\n', 'F I 0 0 1 2\nF I 0 0 1 2\n', '\n'):
            fam.write_text(content)
            with self.assertRaises(ValueError):
                gwas.inspect(prefix)

    def test_input_audit_ignores_blank_fam_rows(self):
        prefix = self.root / 'data'
        prefix.with_suffix('.bed').write_bytes(bytes([108, 27, 1, 0]))
        prefix.with_suffix('.bim').write_text('1 rs1 0 1 A G\n')
        prefix.with_suffix('.fam').write_text('\nF I 0 0 1 2\n \n')
        pheno = self.root / 'pheno.txt'
        pheno.write_text('FID IID trait\nF I 2\n')
        report = audit.inputs(argparse.Namespace(bfile=str(prefix), pheno=pheno,
                              trait='trait', covar=None, covar_cols=None, model='linear'))
        self.assertEqual(report['missing_in_pheno'], 0)
        self.assertEqual(report['matched'], 1)

    def test_nonfinite_fit_and_unstable_interaction_are_suppressed(self):
        groups = np.repeat(['A', 'B'], 30)
        x = np.tile([0., 1., 2.], 20)
        with np.errstate(over='ignore', invalid='ignore'):
            model = stress.fit(groups, x, x * 1e307)
        self.assertEqual(model['status'], 'non_finite_fit')
        self.assertIsNone(model['p'])
        self.assertIsNone(model['beta'])
        json.dumps(model, allow_nan=False)
        y = .3 * x + np.random.default_rng(42).normal(size=60)
        with patch('stress.np.linalg.solve', side_effect=np.linalg.LinAlgError('singular')):
            result = stress.test_interaction(groups, x, y)
        self.assertEqual(result['status'], 'unstable_covariance')
        self.assertIsNone(result['p'])

    def test_json_argument_positions_and_errors(self):
        for command in ('check', 'demo', 'run'):
            required = ['--bfile', 'missing'] if command == 'check' else ['--out', 'unused']
            if command == 'run':
                required += ['--bfile', 'missing']
            for args in (['--json', command, *required], [command, *required, '--json'],
                         ['--json', command, *required, '--json']):
                with patch.object(sys, 'argv', ['gwas.py', *args]):
                    self.assertTrue(gwas.parse_args().json)
        result = cli('gwas.py', 'check', '--bfile', self.root / 'missing', '--json')
        self.assertEqual(result.returncode, 1)
        self.assertEqual(json.loads(result.stdout)['status'], 'error')
        result = cli('gwas.py', 'check', '--bfile', 'missing', '--json=bad')
        self.assertEqual(result.returncode, 2)
        self.assertNotIn('Traceback', result.stderr)
        self.assertIn('--json', cli('gwas.py', '--help').stdout)

    def test_demo_creates_nested_directory_before_plink(self):
        output = self.root / 'nested' / 'demo'
        report = {'counts': {}, 'artifacts': {}}
        def run(*args, **kwargs):
            self.assertTrue(output.is_dir())
            self.assertTrue((output / 'version.txt').is_file())
            self.assertEqual(kwargs['cwd'], output)
            raise RuntimeError('reached demo')
        with patch.object(sys, 'argv', ['gwas.py', 'demo', '--out', str(output)]), \
             patch('gwas.shutil.which', return_value=sys.executable), \
             patch('gwas.subprocess.check_output', return_value='PLINK v1.90'), \
             patch('gwas.subprocess.run', side_effect=run) as child:
            with self.assertRaisesRegex(RuntimeError, 'reached demo'):
                gwas.main(report)
            child.assert_called_once()
            with self.assertRaises(FileExistsError):
                gwas.main(report)
            self.assertEqual(child.call_count, 1)

    def test_benchmark_rejects_unsupported_target_and_reference(self):
        for models, message in (([{'status': 'insufficient_n'}], 'target'),
                                ([{'status': 'ok', 'beta': .4},
                                  {'status': 'high_partial_leverage', 'beta': None}], 'reference')):
            with patch('validate.fit', side_effect=models):
                with self.assertRaisesRegex(ValueError, f'{message} fit failed'):
                    validate.benchmark(1, 1, self.root / 'result.csv')
            self.assertFalse((self.root / 'result.csv').exists())

    def test_validate_cli_catches_key_error(self):
        stderr = io.StringIO()
        with patch.object(sys, 'argv', ['validate.py', '--out', str(self.root / 'result.csv')]), \
             patch('stress.read_input', side_effect=KeyError('beta')), \
             contextlib.redirect_stderr(stderr):
            with self.assertRaises(SystemExit) as error:
                runpy.run_path(str(Path(validate.__file__)), run_name='__main__')
        self.assertEqual(error.exception.code, 1)
        self.assertEqual(stderr.getvalue(), "Error: 'beta'\n")

    def test_diagnose_normalizes_io_and_value_errors(self):
        for exception in (OSError('unreadable'), ValueError('bad log')):
            stderr = io.StringIO()
            with patch.object(sys, 'argv', ['diagnose.py', 'test.log']), \
                 patch('diagnose.scan_log', side_effect=exception), contextlib.redirect_stderr(stderr):
                with self.assertRaises(SystemExit) as error:
                    diagnose.main()
            self.assertEqual(error.exception.code, 1)
            self.assertEqual(stderr.getvalue(), f'Error: {exception}\n')
        result = cli('diagnose.py', self.root / 'missing.log')
        self.assertEqual(result.returncode, 1)
        self.assertTrue(result.stderr.startswith('Error: '))
        self.assertNotIn('Traceback', result.stderr)

    def test_group_streams_are_distinct_reproducible_and_seeded(self):
        groups = np.repeat(['A', 'B', 'C'], 30)
        x = np.tile([0., 1., 2.], 30)
        y = np.random.default_rng(15).normal(size=90) + .4 * x
        def run(seed):
            with patch("stress.fit", wraps=stress.fit) as fitted:
                report = stress.audit(groups, y, x, 5, seed)
            self.assertEqual(report["full"]["status"], "ok")
            for item in report["groups"].values():
                self.assertEqual(item["random_estimable"], 5)
                self.assertTrue(all(fit["status"] == "ok" for fit in item["random_runs"]))
            # Each group has five random 60-sample fits and one leave-out fit.
            draws = [call.args for call in fitted.call_args_list if len(call.args[0]) == 60]
            self.assertEqual(len(draws), 18)
            return report, [draws[i:i+5] for i in range(0, 18, 6)]

        def compare(left, right):
            if isinstance(left, dict):
                self.assertEqual(left.keys(), right.keys())
                for key in left:
                    compare(left[key], right[key])
            elif isinstance(left, list):
                self.assertEqual(len(left), len(right))
                for a, b in zip(left, right):
                    compare(a, b)
            elif isinstance(left, (float, np.floating)):
                # BLAS/LAPACK may differ at the last few bits even on one host.
                np.testing.assert_allclose(left, right, rtol=1e-12, atol=1e-14, equal_nan=False)
            else:
                self.assertEqual(left, right)

        first, draws = run(19)
        repeated, repeated_draws = run(19)
        compare(first, repeated)
        for group, repeated_group in zip(draws, repeated_draws):
            for draw, repeated_draw in zip(group, repeated_group):
                for values, repeated_values in zip(draw, repeated_draw):
                    np.testing.assert_array_equal(values, repeated_values)

        _, other_draws = run(20)
        for a, b in ((draws[0], draws[1]), (draws[1], draws[2]),
                     (draws[0], other_draws[0])):
            self.assertTrue(any(not np.array_equal(x[2], y[2]) for x, y in zip(a, b)))

    def test_fit_retains_hc1_normal_inference(self):
        groups = np.repeat(['A', 'B'], 30)
        x = np.tile([0., 1., 2.], 20)
        y = .3 * x + np.random.default_rng(42).normal(size=60)
        model = stress.fit(groups, x, y)
        self.assertEqual(model['status'], 'ok')
        self.assertAlmostEqual(model['p'], math.erfc(abs(model['beta']/model['se'])/math.sqrt(2)))

    def test_plot_parses_association_once_and_reuses_counts(self):
        source = self.root / 'association.txt'
        source.write_text('CHR SNP BP TEST P\n1 a 10 ADD .01\n1 b 20 ADD NA\n2 c 30 ADD 0\n')
        for kind in ('qq', 'manhattan'):
            output = self.root / (kind + '.png')
            args = ['plot.py', kind, '--input', str(source), '--out', str(output)]
            if kind == 'manhattan':
                args += ['--threshold', '.05']
            with patch.object(sys, 'argv', args), patch('plot.association', wraps=plot.association) as parse:
                plot.main()
                parse.assert_called_once_with(source)
            metadata = json.loads(Path(str(output) + '.json').read_text())
            self.assertEqual(metadata['association_counts'],
                             {'valid_additive_tests': 2, 'missing_p': 1, 'zero_p': 1})
            if kind == 'qq':
                self.assertEqual(metadata['warnings'], plot.qq_messages(2))


if __name__ == '__main__':
    unittest.main()
