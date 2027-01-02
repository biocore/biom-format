# ----------------------------------------------------------------------------
# Copyright (c) 2011-2026, The BIOM Format Development Team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file COPYING.txt, distributed with this software.
# ----------------------------------------------------------------------------
"""The command line itself, rather than the functions which do the work"""

import os
import subprocess
import sys
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from tempfile import TemporaryDirectory
from unittest import TestCase, main, skipIf

import numpy as np

import biom
from biom import Table, example_table, load_table, save_table
from biom.cli import cli

COMMANDS = ['add-metadata', 'convert', 'export-metadata', 'from-uc', 'head',
            'normalize-table', 'show-install-info', 'subset-table',
            'summarize-table', 'table-ids', 'validate-table']


def _run(*args):
    """The exit code, stdout and stderr of a command"""
    out, err = StringIO(), StringIO()
    code = 0
    with redirect_stdout(out), redirect_stderr(err):
        try:
            cli(list(args))
        except SystemExit as e:
            code = e.code or 0
    return code, out.getvalue(), err.getvalue()


class CommandLineTests(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = tmp.name
        self.table = os.path.join(self.tmp, 'table.biom')
        self.out = os.path.join(self.tmp, 'out.biom')
        save_table(example_table, self.table)

    def test_version(self):
        self.assertEqual(
            _run('--version'),
            (0, f'biom, version {biom.__version__}\n', ''))

    def test_help(self):
        for flag in ('-h', '--help'):
            code, out, _ = _run(flag)
            self.assertEqual(code, 0)
            for name in COMMANDS:
                self.assertIn(name, out)
                code, command_out, _ = _run(name, flag)
                self.assertEqual(code, 0)
                self.assertIn(f'$ biom {name}', command_out)

    def test_no_command(self):
        code, out, err = _run()
        self.assertEqual((code, out), (2, ''))
        self.assertIn('table-ids', err)

    def test_usage_errors(self):
        # scripts rely on the exit code, and people on the message
        for args, message in (
                (['nope'], 'nope'),
                (['head'], '--input-fp'),
                (['head', '-i', 'missing'], "'missing' does not exist"),
                (['head', '-i', self.tmp], 'is a directory'),
                (['head', '-i', self.table, '-o', self.tmp],
                 'is a directory'),
                (['head', '-i', self.table, '-n', 'x'], '--n-obs'),
                (['normalize-table', '-i', self.table, '-o', self.out, '-r',
                  '--axis', 'x'], '--axis'),
                # an abbreviation would break once there's a similar option
                (['table-ids', '-i', self.table, '--obs'], '--obs')):
            code, out, err = _run(*args)
            self.assertEqual((code, out), (2, ''), args)
            self.assertIn(message, err)
        self.assertFalse(os.path.exists(self.out))

    @skipIf(os.name == 'nt' or os.geteuid() == 0, 'needs file permissions')
    def test_output_is_not_writable(self):
        with open(self.out, 'w'):
            os.chmod(self.out, 0o444)
        code, _, err = _run('normalize-table', '-i', self.table, '-o',
                            self.out, '-r')
        self.assertEqual(code, 2)
        self.assertIn('is not writable', err)

    def test_ways_to_give_an_option(self):
        for args in (['-i', self.table, '-n', '1', '-m', '2'],
                     [f'-i{self.table}', '-n1', '-m2'],
                     [f'--input-fp={self.table}', '--n-obs=1', '--n-samp=2'],
                     ['--n-samp', '2', '--n-obs', '1', '--input-fp',
                      self.table]):
            self.assertEqual(_run('head', *args), (
                0, '# Constructed from biom file\n#OTU ID\tS1\tS2\n'
                   'O1\t0.0\t1.0\n', ''))

    def test_result_is_written(self):
        code, out, err = _run('normalize-table', '-i', self.table, '-o',
                              self.out, '-p')
        self.assertEqual((code, out, err), (0, '', ''))
        self.assertEqual(load_table(self.out),
                         example_table.pa(inplace=False))

    def test_exit_code_of_validation(self):
        # a table is only valid if it has a type
        self.assertEqual(_run('validate-table', '-i', self.table)[0], 1)
        table = example_table.copy()
        table.type = 'Gene table'
        save_table(table, self.table)
        self.assertEqual(_run('validate-table', '-i', self.table)[0], 0)

    @skipIf(os.name == 'nt', 'there are no such pipes')
    def test_reader_stops_early(self):
        # as in: biom table-ids -i table.biom | head -n 1
        ids = [f'sample{i}' for i in range(100_000)]
        save_table(Table(np.ones((1, len(ids))), ['a'], ids), self.table)
        with subprocess.Popen(
                [sys.executable, '-c', 'from biom.cli import cli; cli()',
                 'table-ids', '-i', self.table], stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                cwd=os.path.dirname(os.path.dirname(biom.__file__))) as proc:
            self.assertEqual(proc.stdout.readline(), b'sample0\n')
            proc.stdout.close()
            self.assertEqual(proc.stderr.read(), b'')


if __name__ == '__main__':
    main()
