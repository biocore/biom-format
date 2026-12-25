from unittest.mock import patch

from scipy.sparse import csr_matrix

from biom import Table
from biom.util import compute_counts_per_sample_stats


def test_sparse_sample_stats_without_dense_iteration():
    data = csr_matrix(([3, 0, 1, 2], [0, 1, 0, 2], [0, 2, 4]), shape=(2, 3))
    table = Table(data, ['x', 'y'], ['a', 'b', 'c'])
    with patch.object(Table, 'iter', side_effect=AssertionError):
        assert compute_counts_per_sample_stats(table) == (
            0, 4, 2, 2, {'a': 4, 'b': 0, 'c': 2})
        assert compute_counts_per_sample_stats(table, binary_counts=True) == (
            0, 2, 1, 1, {'a': 2, 'b': 0, 'c': 1})
