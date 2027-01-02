# ----------------------------------------------------------------------------
# Copyright (c) 2011-2026, The BIOM Format Development Team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file COPYING.txt, distributed with this software.
# ----------------------------------------------------------------------------
"""Problems with biom-format 2.1.18, and the contracts of its replacement"""

import copy
import gc
import json
import os
import pickle
import subprocess
import sys
import warnings
from tempfile import TemporaryDirectory
from unittest import TestCase, main

import h5py
import numpy as np
import numpy.testing as npt
import scipy.sparse

from biom import Table, example_table, load_table, save_table, subsample
from biom.exception import UnknownAxisError
from biom.parse import parse_biom_table
from biom.util import biom_open

HERE = os.path.dirname(os.path.abspath(__file__))


class FormatTests(TestCase):
    def setUp(self):
        warnings.simplefilter('ignore', DeprecationWarning)
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = tmp.name

    def test_json_keeps_all_digits(self):
        t = Table(np.array([[1e-7, 0.123456789]]), ['a'], ['b', 'c'])
        obs = parse_biom_table(t.to_json('x'))
        npt.assert_array_equal(obs.data('a', 'observation'),
                               [1e-7, 0.123456789])

    def test_json_is_escaped(self):
        t = example_table.copy()
        t.table_id = t.type = 'a "quote"'
        obs = json.loads(t.to_json('"me"'))
        self.assertEqual((obs['id'], obs['type'], obs['generated_by']),
                         ('a "quote"', 'a "quote"', '"me"'))

    def test_group_metadata_can_be_saved_again(self):
        t = load_table(os.path.join(HERE, 'test_data',
                                    'test_grp_metadata.biom'))
        path = os.path.join(self.tmp, 'x.biom')
        save_table(t, path)
        self.assertEqual(load_table(path).group_metadata('observation'),
                         t.group_metadata('observation'))

    def test_write_gzip(self):
        path = os.path.join(self.tmp, 'x.txt.gz')
        with biom_open(path, 'w') as fp:
            fp.write(str(example_table))
        obs = load_table(path)
        npt.assert_array_equal(obs.matrix_data.toarray(),
                               example_table.matrix_data.toarray())

    def test_unknown_axis(self):
        with self.assertRaises(UnknownAxisError):
            parse_biom_table(str(example_table).splitlines(), axis='bogus')
        with self.assertRaises(UnknownAxisError):
            example_table._invert_axis('bogus')

    def test_biom_20(self):
        path = os.path.join(self.tmp, 'x.biom')
        save_table(example_table, path)
        with h5py.File(path, 'a') as fp:
            # 2.0 has an optional dataset of JSON, where 2.1 has a group
            del fp['observation/metadata']
        with self.assertRaisesRegex(ValueError, 'BIOM-Format 2.0 is not'):
            load_table(path)

    def test_trailing_blank_line_in_tsv(self):
        # which was mistaken for a last column that isn't numeric
        obs = parse_biom_table(['#OTU ID\ta\tb', '1\t2\t3', ''])
        npt.assert_array_equal(obs.ids(), ['a', 'b'])

    def test_comment_above_plain_header_in_tsv(self):
        lines = ['# Constructed from biom file\n', 'OTU\ta\tb\n',
                 'o1\t1\t2\n', 'o2\t3\t4\n']
        obs = parse_biom_table(lines)
        self.assertEqual(obs, Table(np.array([[1, 2], [3, 4]]),
                                    ['o1', 'o2'], ['a', 'b']))

    def test_bytes_ids_in_tsv(self):
        t = Table(np.array([[1., 2.]]), [b'o1'], [b'a', b'b'])
        self.assertEqual(t.to_tsv().splitlines()[1:],
                         ['#OTU ID\ta\tb', 'o1\t1.0\t2.0'])

    def test_save_hdf5_whatever_the_suffix(self):
        path = os.path.join(self.tmp, 'x.biom.gz')
        save_table(example_table, path)
        self.assertEqual(load_table(path), example_table)

    def test_malformed_json(self):
        path = os.path.join(self.tmp, 'x.json')
        with open(path, 'w') as fp:
            fp.write('{"rows": []}')
        with self.assertRaisesRegex(TypeError, 'not appear to be a BIOM'):
            load_table(path)

    def test_hdf5_layout(self):
        # other implementations read these files
        path = os.path.join(self.tmp, 'x.biom')
        save_table(example_table, path)
        with h5py.File(path) as fp:
            for axis, mat in (
                    ('observation', example_table.matrix_data.tocsr()),
                    ('sample', example_table.matrix_data.tocsc())):
                grp = fp[axis]['matrix']
                for name, dtype in (('data', np.float64),
                                    ('indices', np.int32),
                                    ('indptr', np.int32)):
                    self.assertEqual(grp[name].dtype, dtype)
                    npt.assert_array_equal(grp[name][:], getattr(mat, name))


class DeprecationTests(TestCase):
    def test_text_formats_warn(self):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            as_json, as_tsv = example_table.to_json('x'), str(example_table)
        for name, f in (
                ('JSON', lambda: example_table.to_json('x')),
                ('JSON', lambda: parse_biom_table(as_json)),
                ('TSV', lambda: example_table.to_tsv()),
                ('TSV', lambda: parse_biom_table(as_tsv.splitlines()))):
            with self.assertWarnsRegex(DeprecationWarning, name) as caught:
                f()
            self.assertEqual(len(caught.warnings), 1)

    def test_supported_use_does_not_warn(self):
        with warnings.catch_warnings(), TemporaryDirectory() as tmp:
            warnings.simplefilter('error')
            str(example_table)
            save_table(example_table, os.path.join(tmp, 'x.biom'))
            load_table(os.path.join(tmp, 'x.biom'))

    def test_cli_shows_the_warning(self):
        with TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 'x.biom')
            save_table(example_table, path)
            res = subprocess.run(
                [sys.executable, '-c', 'from biom.cli import cli; cli()',
                 'convert', '-i', path, '-o', os.path.join(tmp, 'x.tsv'),
                 '--to-tsv'], capture_output=True, text=True, check=True,
                cwd=os.path.dirname(os.path.dirname(HERE)))
        self.assertIn('Support for TSV is deprecated', res.stderr)


class TableContractTests(TestCase):
    def test_sparse_array_input(self):
        mat = np.array([[1, 0], [2, 3]])
        for cls in (scipy.sparse.csr_array, scipy.sparse.coo_array,
                    scipy.sparse.csc_matrix):
            t = Table(cls(mat), ['a', 'b'], ['c', 'd'])
            npt.assert_array_equal(t.matrix_data.toarray(), mat)

    def test_filter_leaves_the_original(self):
        t = example_table.copy()
        for kwargs in ({'ids_to_keep': ['S1']},
                       {'ids_to_keep': ['S2', 'S3'], 'invert': True},
                       {'ids_to_keep': lambda v, i, m: i == 'S1'}):
            obs = t.filter(inplace=False, **kwargs)
            self.assertEqual(obs.ids().tolist(), ['S1'])
            self.assertEqual(obs.metadata('S1'), t.metadata('S1'))
            self.assertEqual(t, example_table)
            self.assertEqual(t.index('S3', 'sample'), 2)

    def test_metadata_is_shared_except_by_copies(self):
        # copying it takes longer than the operations themselves
        t = example_table.copy()
        md = t.metadata('O1', 'observation')
        for obs in (t.filter(['S1'], inplace=False),
                    t.remove_empty(inplace=False), t.norm(inplace=False),
                    t.pa(inplace=False), t.rankdata(inplace=False),
                    t.transform(lambda v, i, m: v, inplace=False),
                    t.update_ids({'S1': 'X'}, strict=False, inplace=False),
                    t.subsample(1, seed=0)):
            if obs.exists('O1', 'observation'):
                self.assertIs(obs.metadata('O1', 'observation'), md)
            # what changes a table in place still changes only that table
            obs.add_metadata({'O1': {'x': 1}, 'O2': {'x': 1}}, 'observation')
            obs.add_group_metadata({'tree': ('newick', '(a);')})
            obs.del_metadata()
            obs.ids()[0] = 'Z'
            self.assertEqual(t, example_table)
            self.assertIsNone(t.group_metadata())
        for obs, axis in ((t.copy(), 'observation'),
                          (t.transpose(), 'sample')):
            obs.metadata('O1', axis)['taxonomy'].append('x')
            self.assertEqual(t, example_table)

    def test_group_metadata_is_not_shared(self):
        t = Table(np.array([[1, 2]]), ['a'], ['b', 'c'],
                  sample_group_metadata={'tree': ('newick', '(b,c);')})
        for obs in (t.filter(['b'], inplace=False), t.norm(inplace=False)):
            obs.add_group_metadata({'graph': ('edges', 'b-c')})
            self.assertEqual(list(t.group_metadata()), ['tree'])

    def test_metadata_after_filtering_everything(self):
        for inplace in (False, True):
            t = example_table.copy().filter([], inplace=inplace)
            self.assertEqual(t.metadata(), ())

    def test_remove_empty_goes_by_axis(self):
        # O2 is only empty once S2, whose sum isn't positive, is removed
        t = Table(np.array([[1, -5], [0, 2]]), ['O1', 'O2'], ['S1', 'S2'])
        obs = t.remove_empty(inplace=False)
        self.assertEqual(obs, Table(np.array([[1]]), ['O1'], ['S1']))
        self.assertEqual(t.shape, (2, 2))
        self.assertEqual(t.remove_empty(), obs)

    def test_copy_leaves_the_garbage_collector_alone(self):
        for switch, state in ((gc.disable, False), (gc.enable, True)):
            switch()
            example_table.copy()
            self.assertEqual(gc.isenabled(), state)

    def test_metadata_of_different_lengths_to_dataframe(self):
        # what follows a shorter list was put in the wrong column
        t = Table(np.array([[1], [2], [3]]), ['a', 'b', 'c'], ['s'],
                  [{'taxonomy': ['k', 'p'], 'x': 'xa'},
                   {'taxonomy': ['k'], 'x': 'xb'}, {'y': 'yc'}])
        with warnings.catch_warnings():
            warnings.simplefilter('error')  # pandas 4 requires equal lengths
            obs = t.metadata_to_dataframe('observation')
        self.assertEqual(obs.columns.tolist(),
                         ['taxonomy_0', 'taxonomy_1', 'x', 'y'])
        self.assertEqual(obs.fillna('-').to_numpy().tolist(),
                         [['k', 'p', 'xa', '-'], ['k', '-', 'xb', '-'],
                          ['-', '-', '-', 'yc']])

    def test_collapse_by_mapping(self):
        t = Table(np.array([[1, 2, 4]]), ['o'], ['a', 'b', 'c'])
        exp = t.collapse(lambda i, m: 'y' if i == 'c' else 'x', norm=False)
        npt.assert_array_equal(exp.data('o', 'observation'), [3, 4])
        for f in ({'a': 'x', 'b': 'x', 'c': 'y'},
                  {'x': ['a', 'b'], 'y': ['c']}):
            self.assertEqual(t.collapse(f, norm=False), exp)

    def test_min_max_without_counts(self):
        t = Table(np.array([[0, 3], [0, -2]]), ['a', 'b'], ['c', 'd'])
        npt.assert_array_equal(t.min(), [0, -2])
        npt.assert_array_equal(t.max(), [0, 3])
        empty = Table(np.zeros((1, 1)), ['a'], ['b'])
        self.assertEqual((empty.min('whole'), empty.max('whole')), (0, 0))

    def test_copies_are_complete(self):
        t = Table(np.array([[1, 2]]), ['a'], ['b', 'c'], table_id='id',
                  type='Gene table', create_date='now', generated_by='me',
                  observation_group_metadata={'tree': ('newick', '(a);')})
        for obs, axis in ((t.copy(), 'observation'),
                          (t.transpose(), 'sample')):
            self.assertEqual((obs.table_id, obs.type, obs.create_date,
                              obs.generated_by),
                             ('id', 'Gene table', 'now', 'me'))
            self.assertEqual(obs.group_metadata(axis),
                             {'tree': ('newick', '(a);')})

    def test_metadata_is_read_only(self):
        t = example_table.copy()
        md = t.metadata('S1')
        for change in (lambda: md.update(environment='Z'),
                       lambda: md.__setitem__('environment', 'Z'),
                       lambda: md.pop('environment'), md.clear):
            with self.assertRaisesRegex(TypeError, 'add_metadata'):
                change()
        self.assertEqual(t, example_table)

        # but it otherwise is a dictionary, which is None for unknown keys
        self.assertIsNone(md['foo'])
        self.assertEqual(json.dumps(md), '{"environment": "A"}')
        editable = md.copy()
        editable['environment'] = 'Z'
        self.assertEqual(t.metadata('S1'), {'environment': 'A'})
        self.assertEqual(copy.deepcopy(md), md)

    def test_matrix_data_is_a_snapshot(self):
        t = example_table.copy()
        mat = t.matrix_data
        self.assertIsInstance(mat, scipy.sparse.csr_matrix)
        self.assertTrue(np.shares_memory(mat.data, t.matrix_data.data))
        # an edit that the table doesn't see must not go unnoticed
        for edit in (lambda: mat.data.fill(42),
                     lambda: mat.__setitem__((0, 1), 42),
                     lambda: mat.__imul__(2)):
            with self.assertRaisesRegex(ValueError, 'read-only'):
                edit()
        mat.data = mat.data * 2
        self.assertEqual(t.to_dataframe().to_numpy().sum(), t.sum())
        self.assertEqual(t, example_table)
        editable = mat.copy()
        editable.data[:] = 42
        t.norm()
        npt.assert_allclose(t.matrix_data.sum(0), 1)

    def test_tables_are_independent(self):
        # copies share their matrix until one of them changes
        original = example_table.copy()
        other = original.copy()
        other.norm()
        other.add_metadata({'S1': {'environment': 'Z'}})
        other.update_ids({'S1': 'X'}, strict=False)
        self.assertEqual(original, example_table)

    def test_transform_receives_only_nonzero_values(self):
        seen = {}
        t = Table(np.array([[0, 1], [2, 3]]), ['a', 'b'], ['c', 'd'])
        t.transform(lambda v, i, m: seen.setdefault(str(i), v.tolist()))
        self.assertEqual(seen, {'c': [2], 'd': [1, 3]})

    def test_dense_vectors_are_not_reused(self):
        kept = []
        example_table.filter(lambda v, i, m: kept.append(v) is None,
                             inplace=False)
        npt.assert_array_equal(kept, example_table.matrix_data.toarray().T)

    def test_pickle(self):
        self.assertEqual(pickle.loads(pickle.dumps(example_table)),
                         example_table)

    def test_subsample_in_place(self):
        # scikit-bio passes its own csr_array to this
        mat = scipy.sparse.csr_array(np.array([[5., 0, 5], [1, 1, 0]]))
        subsample(mat, 4, False, np.random.default_rng(0))
        npt.assert_array_equal(mat.sum(1), [4, 0])
        self.assertTrue((mat.toarray()[0] <= [5, 0, 5]).all())

    def test_seeded_subsample_is_stable(self):
        # the draws of biom-format 2.1.18, which published analyses rely on
        t = Table(np.arange(12).reshape(4, 3), list('abcd'), list('xyz'))
        obs = t.subsample(10, seed=42)
        npt.assert_array_equal(obs.ids(axis='observation'), ['b', 'c', 'd'])
        npt.assert_array_equal(obs.matrix_data.toarray(),
                               [[2, 1, 2], [3, 3, 5], [5, 6, 3]])


if __name__ == '__main__':
    main()
