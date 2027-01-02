# ----------------------------------------------------------------------------
# Copyright (c) 2011-2026, The BIOM Format Development Team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file COPYING.txt, distributed with this software.
# ----------------------------------------------------------------------------
"""What works, and what fails loudly, without the optional dependencies

These need only the required dependencies, so they can run in an environment
with nothing else. There, the blocking of imports changes nothing.
"""

import os
import sys
import warnings
from datetime import datetime
from tempfile import TemporaryDirectory
from types import ModuleType
from unittest import TestCase, main, mock, skipIf

import duckdb
import numpy as np
import numpy.testing as npt

from biom import Table, _miint, example_table, load_table, save_table
from biom.util import biom_open, is_h5py_group

OPTIONAL = ('h5py', 'scipy', 'pandas', 'anndata')


def _have_miint():
    try:
        _miint._connect().close()
    except ImportError:
        return False
    return True


HAVE_MIINT = _have_miint()


class WithoutOptionalTests(TestCase):
    def setUp(self):
        blocked = mock.patch.dict(sys.modules)
        blocked.start()
        self.addCleanup(blocked.stop)
        for name in list(sys.modules):
            if name.split('.')[0] in OPTIONAL:
                del sys.modules[name]
        # None makes an import raise ModuleNotFoundError
        sys.modules.update(dict.fromkeys(OPTIONAL))

        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = os.path.join(tmp.name, 'table.biom')

        # neither axis is sorted, and both have an ID without counts
        self.table = Table(
            np.array([[0, 2, 5, 0], [0, 0, 0, 0], [1, 0, 3, 0]]),
            ['z', 'none', 'a'], ['s9', 's1', 's5', 'empty'])

    def test_table_operations(self):
        t = self.table
        t.filter(['s1', 's5'], inplace=False).remove_empty()
        t.filter(lambda v, i, m: v.sum() > 1, inplace=False)
        t.norm(inplace=False).rankdata().pa()
        t.transform(lambda v, i, m: v + 1, inplace=False)
        t.subsample(2)
        t.merge(example_table).sort().transpose()
        t.concat([example_table])
        t.collapse(lambda i, m: i[0])
        self.assertEqual(t, t.copy())
        self.assertIn('z\t0.0\t2.0', str(t))

    def test_error_names_the_extra(self):
        for extra, f in (('scipy', lambda: self.table.matrix_data),
                         ('scipy', lambda: self.table.data('s1', dense=False)),
                         ('pandas', lambda: self.table.to_dataframe()),
                         ('pandas', lambda: example_table
                          .metadata_to_dataframe('sample')),
                         ('anndata', lambda: self.table.to_anndata()),
                         ('hdf5', lambda: biom_open(self.path,
                                                    'w').__enter__())):
            with self.assertRaisesRegex(ImportError,
                                        rf'biom-format\[{extra}\]'):
                f()

    def test_h5py_is_being_imported(self):
        # by another thread, so that h5py doesn't have its contents yet
        sys.modules['h5py'] = ModuleType('h5py')
        self.assertFalse(is_h5py_group(self.path))

    def test_metadata_needs_h5py(self):
        # dropping the metadata silently would lose data
        with self.assertRaisesRegex(ImportError, r'biom-format\[hdf5\]'):
            save_table(example_table, self.path)
        self.assertFalse(os.path.exists(self.path))

    def test_unrepresentable_values_need_h5py(self):
        # releases of the extension up to 1.2.1 silently drop these
        for value in (-1, 1e-12, np.nan):
            t = Table(np.array([[1, value]]), ['a'], ['b', 'c'])
            with self.assertRaisesRegex(ImportError, r'biom-format\[hdf5\]'):
                save_table(t, self.path)

    def test_creation_date_needs_h5py(self):
        # the extension always writes the current time
        with self.assertRaisesRegex(ImportError, r'biom-format\[hdf5\]'):
            save_table(self.table, self.path, generated_by='x',
                       creation_date=datetime(2020, 1, 1))

    def test_no_extension(self):
        with mock.patch.object(duckdb.DuckDBPyConnection, 'execute',
                               side_effect=duckdb.IOException('offline')):
            with self.assertRaisesRegex(ImportError, r'biom-format\[hdf5\]'):
                save_table(self.table, self.path)

    def test_installed_extension_is_not_installed_again(self):
        # DuckDB refuses to, if it is from a repository of one's own
        con = mock.Mock()
        with mock.patch('biom._miint.connect', return_value=con):
            _miint._connect()
        con.execute.assert_called_once_with('LOAD miint')

    @skipIf(not HAVE_MIINT, "the miint extension isn't available")
    def test_round_trip(self):
        save_table(self.table, self.path)
        with self.assertWarnsRegex(UserWarning, 'h5py is not installed'):
            obs = load_table(self.path)
        # the extension provides neither the order of IDs, nor empty ones
        exp = self.table.remove_empty(inplace=False)
        exp = exp.sort(sorted).sort(sorted, axis='observation')
        self.assertEqual(obs, exp)

    @skipIf(not HAVE_MIINT, "the miint extension isn't available")
    def test_path_is_not_a_pattern(self):
        # DuckDB would read, and add up, every file that matches
        folder = os.path.dirname(self.path)
        paths = [os.path.join(folder, name)
                 for name in ('run1.biom', 'run[1].biom', 'run?.biom')]
        for i, path in enumerate(paths, 1):
            save_table(Table(np.array([[i]]), ['a'], ['b']), path,
                       generated_by='x', format_fs={})
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            self.assertEqual([load_table(p).sum() for p in paths], [1, 2, 3])

    @skipIf(not HAVE_MIINT, "the miint extension isn't available")
    def test_save_replaces_a_file(self):
        for t in (example_table, self.table):
            t = t.copy()
            t.del_metadata()
            save_table(t, self.path)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            self.assertEqual(set(load_table(self.path).ids()),
                             {'s9', 's1', 's5'})
        self.assertEqual(os.listdir(os.path.dirname(self.path)),
                         ['table.biom'])


@skipIf(not HAVE_MIINT, "the miint extension isn't available")
class FilesWithoutH5pyTests(TestCase):
    def test_written_file_is_complete(self):
        """h5py, where installed, reads back all of what miint wrote"""
        try:
            import h5py  # noqa
        except ImportError:
            self.skipTest("h5py isn't installed")
        t = Table(np.array([[0, .25, 5, 0], [0, 0, 0, 0], [1, 0, 3, 0]]),
                  ['z', 'it\'s', 'a'], ['s9', 's1', 's5', 'empty'],
                  table_id="it's an id")
        with TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "it's.biom")
            with mock.patch('biom.parse.have_h5py', return_value=False):
                save_table(t, path)
            obs = load_table(path)
        npt.assert_array_equal(obs.ids(), t.ids())
        npt.assert_array_equal(obs.ids(axis='observation'),
                               t.ids(axis='observation'))
        self.assertEqual(obs, t)
        self.assertEqual(obs.table_id, "it's an id")


if __name__ == '__main__':
    main()
