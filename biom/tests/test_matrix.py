# ----------------------------------------------------------------------------
# Copyright (c) 2011-2026, The BIOM Format Development Team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file COPYING.txt, distributed with this software.
# ----------------------------------------------------------------------------

import multiprocessing
import os
import pickle
import subprocess
import sys
from unittest import TestCase, main, skipUnless

import numpy as np
import numpy.testing as npt

import biom
from biom._matrix import Coo

REPO = os.path.dirname(os.path.dirname(os.path.abspath(biom.__file__)))


def _sum_in_child(coo, queue):
    queue.put(coo.regroup(0, [0, 1, 2], [0, 0, 1], 2).val.tolist())


class CooTests(TestCase):
    def setUp(self):
        # 1 0 2
        # 0 0 0
        # 3 4 0
        self.dense = np.array([[1., 0, 2], [0, 0, 0], [3, 4, 0]])
        self.coo = Coo.from_dense(self.dense)

    def assertCoo(self, coo, dense):
        """Check the values and the invariants every operation relies on"""
        dense = np.asarray(dense, dtype=float)
        self.assertEqual(coo.shape, dense.shape)
        npt.assert_array_equal(coo.toarray(), dense)
        self.assertEqual((coo.row.dtype, coo.col.dtype, coo.val.dtype),
                         (np.int32, np.int32, np.float64))
        key = coo.row.astype(np.int64) * max(coo.shape[1], 1) + coo.col
        self.assertTrue((np.diff(key) > 0).all(), "sorted, without repeats")
        self.assertFalse((coo.val == 0).any(), "zeros are never stored")

    def test_from_triplets_sorts_sums_and_drops_zeros(self):
        obs = Coo.from_triplets([2, 0, 0, 2, 1, 0], [1, 2, 0, 0, 1, 2],
                                [4, 1, 1, 3, 0, 1], (3, 3))
        self.assertCoo(obs, self.dense)

    def test_from_triplets_drops_cells_which_cancel(self):
        obs = Coo.from_triplets([0, 0], [0, 0], [1, -1], (1, 1))
        self.assertCoo(obs, [[0]])

    def test_from_triplets_out_of_bounds(self):
        for row, col in (([3], [0]), ([0], [3]), ([-1], [0])):
            with self.assertRaises(ValueError):
                Coo.from_triplets(row, col, [1], (3, 3))

    def test_nan_and_inf_survive_grouping(self):
        # DuckDB reads NaN in a numpy array as NULL, which sum() skips. A NaN
        # cell must stay NaN rather than silently vanish.
        obs = Coo.from_triplets([1, 0, 0, 1], [0, 0, 0, 1],
                                [np.nan, 1, np.nan, np.inf], (2, 2))
        self.assertCoo(obs, [[np.nan, 0], [np.nan, np.inf]])

    def test_negative_and_tiny_values_are_kept(self):
        obs = Coo.from_triplets([1, 0], [0, 0], [-1e-300, 1e-12], (2, 1))
        self.assertCoo(obs, [[1e-12], [-1e-300]])

    def test_regroup(self):
        # rows 0 and 2 are combined
        self.assertCoo(self.coo.regroup(0, [0, 1, 2], [1, 0, 1], 2),
                       [[0, 0, 0], [4, 4, 2]])
        # the columns are reversed, and one is dropped
        self.assertCoo(self.coo.regroup(1, [2, 0], [0, 1], 2),
                       [[2, 1], [0, 0], [0, 3]])

    def test_regroup_one_to_many_with_divisor(self):
        obs = self.coo.regroup(1, [0, 0, 1], [0, 1, 1], 2, [2, 2, 1])
        self.assertCoo(obs, [[.5, .5], [0, 0], [1.5, 5.5]])

    def test_fractional_sums_are_reproducible(self):
        # A parallel sum adds in whichever order its threads finish, which
        # changes the last bits. The same input must give the same table.
        rng = np.random.default_rng(42)
        n = 600_000
        args = (rng.integers(0, 20, n), rng.integers(0, 20, n),
                rng.random(n), (20, 20))
        obs = {Coo.from_triplets(*args).val.tobytes() for _ in range(5)}
        self.assertEqual(len(obs), 1)

    def test_split(self):
        first, second = self.coo.split(1, [[0, 2], [1]])
        self.assertCoo(first, self.dense[:, [0, 2]])
        self.assertCoo(second, self.dense[:, [1]])
        first, second = self.coo.split(0, [[1], [0, 2]])
        self.assertCoo(first, self.dense[[1]])
        self.assertCoo(second, self.dense[[0, 2]])

    def test_rank(self):
        coo = Coo.from_dense([[5, 0, 2, 5, 1], [0, 0, 0, 0, 0],
                              [1, np.nan, 2, 0, 0]])
        nans = [np.nan, np.nan, np.nan, 0, 0]
        for method, exp in (('average', [3.5, 0, 2, 3.5, 1]),
                            ('min', [3, 0, 2, 3, 1]),
                            ('max', [4, 0, 2, 4, 1]),
                            ('dense', [3, 0, 2, 3, 1]),
                            ('ordinal', [3, 0, 2, 4, 1])):
            exp = np.array([exp, [0] * 5, nans])
            self.assertCoo(coo.rank(0, method), exp)
            self.assertCoo(coo.transpose().rank(1, method), exp.T)
        with self.assertRaises(ValueError):
            coo.rank(0, 'foo')

    def test_with_compressed_values(self):
        # 1 and 3 are in the first column, 4 and 2 in the others
        obs = self.coo.with_compressed_values(1, np.array([10., 0, 40, 20]))
        self.assertCoo(obs, [[10, 0, 20], [0, 0, 0], [0, 40, 0]])

    def test_take(self):
        keep = np.array([True, False, True])
        self.assertCoo(self.coo.take(keep, 0), self.dense[keep])
        self.assertCoo(self.coo.take(keep, 1), self.dense[:, keep])
        self.assertCoo(self.coo.take(np.zeros(3, bool), 1), np.zeros((3, 0)))

    def test_transpose(self):
        self.assertCoo(self.coo.transpose(), self.dense.T)

    def test_sum_and_counts(self):
        npt.assert_array_equal(self.coo.sum(0), [3, 0, 7])
        npt.assert_array_equal(self.coo.sum(1), [4, 4, 2])
        npt.assert_array_equal(self.coo.counts(0), [2, 0, 2])

    def test_compressed(self):
        for axis, dense in ((0, self.dense), (1, self.dense.T)):
            indptr, indices, data = self.coo.compressed(axis)
            obs = np.zeros((3, 3))
            for i in range(3):
                part = slice(indptr[i], indptr[i + 1])
                obs[i, indices[part]] = data[part]
            npt.assert_array_equal(obs, dense)

    def test_arrays_are_immutable(self):
        # tables share these arrays, so a write would change all of them
        for arr in (self.coo.row, self.coo.col, self.coo.val,
                    *self.coo.compressed(1)):
            with self.assertRaises(ValueError):
                arr[0] = 7

    def test_construction_does_not_alias_the_input(self):
        val = np.array([1., 2.])
        coo = Coo.from_triplets([0, 1], [0, 0], val, (2, 1))
        val[0] = 99
        self.assertCoo(coo, [[1], [2]])
        val[1] = 98  # the caller's array is still writable

    def test_empty(self):
        for shape in ((0, 0), (0, 3), (3, 0), (2, 2)):
            coo = Coo.from_dense(np.zeros(shape))
            self.assertCoo(coo, np.zeros(shape))
            self.assertCoo(coo.transpose(), np.zeros(shape[::-1]))
            self.assertEqual(len(coo.sum(0)), shape[0])

    def test_pickle(self):
        self.assertCoo(pickle.loads(pickle.dumps(self.coo)), self.dense)

    @skipUnless(hasattr(os, 'fork'), "needs fork")
    def test_usable_after_fork(self):
        # multiprocessing forks by default on Linux before Python 3.14, and
        # DuckDB's worker threads do not exist in the child
        self.coo.regroup(0, [0, 1, 2], [0, 0, 1], 2)
        ctx = multiprocessing.get_context('fork')
        queue = ctx.Queue()
        child = ctx.Process(target=_sum_in_child, args=(self.coo, queue))
        child.start()
        try:
            self.assertEqual(queue.get(timeout=30), [1, 2, 3, 4])
        finally:
            child.kill()
            child.join()

    @skipUnless(hasattr(os, 'fork'), "needs fork")
    def test_forked_child_exits_normally(self):
        # unlike multiprocessing, os.fork leaves it to the child to destroy
        # all it inherits, which crashes if that includes DuckDB's threads
        code = ("import os, sys\n"
                "from biom import example_table as t\n"
                "t.sort_order(t.ids()[::-1])\n"
                "pid = os.fork()\n"
                "t.sort_order(t.ids()[::-1])\n"
                "if pid:\n"
                "    sys.exit(os.waitpid(pid, 0)[1])\n")
        res = subprocess.run([sys.executable, '-c', code], timeout=60,
                             cwd=REPO)
        self.assertEqual(res.returncode, 0)


if __name__ == '__main__':
    main()
