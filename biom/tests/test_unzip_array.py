import numpy as np

from biom.util import unzip


def test_unzip_array():
    rows = np.array([[1, 2], [3, 4]])
    assert unzip(rows) == [[1, 3], [2, 4]]
    assert unzip(iter([])) == []
