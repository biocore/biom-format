# ----------------------------------------------------------------------------
# Copyright (c) 2011-2026, The BIOM Format Development Team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file COPYING.txt, distributed with this software.
# ----------------------------------------------------------------------------

import numpy as np


def subsample_vectors(data, indptr, n, with_replacement, rng):
    """Subsample each vector of compressed sparse data, in place

    Parameters
    ----------
    data, indptr : np.ndarray
        The attributes of a csr_matrix, or csc_matrix. The values are counts.
    n : int
        Number of items to subsample from each vector. Without replacement,
        vectors with fewer items are zeroed.
    with_replacement : bool
        Whether to use multinomial sampling, or to permute
    rng : np.random.Generator
        A random generator
    """
    for start, end in zip(indptr[:-1], indptr[1:]):
        if with_replacement:
            counts = np.ceil(data[start:end])
            data[start:end] = rng.multinomial(n, counts / counts.sum())
            continue

        # integers, as rounding errors could otherwise add up in the sum
        last_item = data[start:end].astype(np.int64).cumsum()
        total = last_item[-1] if end > start else 0
        if total < n:
            data[start:end] = 0
            continue
        items = rng.choice(total, n, replace=False, shuffle=False)
        entries = np.searchsorted(last_item, items, side='right')
        data[start:end] = np.bincount(entries, minlength=end - start)


def subsample(arr, n, with_replacement, rng):
    """Subsample non-zero values of a sparse array

    Note: this method operates in place

    Parameters
    ----------
    arr : {csr_matrix, csc_matrix}
        A matrix whose rows or columns, respectively, are subsampled
    n : int
        Number of items to subsample from each row or column
    with_replacement : bool
        Whether to permute or use multinomial sampling
    rng : Generator instance
        A random generator. This will likely be an instance returned
        by np.random.default_rng
    """
    subsample_vectors(arr.data, arr.indptr, n, with_replacement, rng)
