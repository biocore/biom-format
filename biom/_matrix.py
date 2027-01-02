# ----------------------------------------------------------------------------
# Copyright (c) 2011-2026, The BIOM Format Development Team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file COPYING.txt, distributed with this software.
# ----------------------------------------------------------------------------
"""The sparse matrix behind a Table: coordinates in numpy, queried by DuckDB"""

import numpy as np

from biom._engine import query
from biom.exception import TableException

# DuckDB reads NaN in a numpy array as NULL, which sum() would skip
_VAL = "coalesce(val, 'nan'::DOUBLE)"


def _frozen(arr):
    arr.flags.writeable = False
    return arr


class Coo:
    """An immutable sparse matrix of float64, in coordinate form

    Entries are sorted by row and then column, a cell has at most one entry,
    and zeros are not stored. Tables share these, so the arrays are read-only.

    Axis 0 is the rows (observations), and axis 1 the columns (samples).
    """
    __slots__ = ('shape', 'row', 'col', 'val', '_compressed', '_order')

    def __init__(self, shape, row, col, val):
        # Internal: the arguments must already satisfy the invariants above.
        # Use from_triplets for anything else.
        self.shape = tuple(int(i) for i in shape)
        self.row = _frozen(row)
        self.col = _frozen(col)
        self.val = _frozen(val)
        self._compressed = [None, None]  # by axis, see compressed
        self._order = None  # the positions of the entries by column

    def __reduce__(self):
        return Coo, (self.shape, self.row, self.col, self.val)

    @classmethod
    def from_triplets(cls, row, col, val, shape):
        """Build from entries in any order; the values of a cell are summed"""
        n_row, n_col = shape
        row, col = np.asarray(row), np.asarray(col)
        for idx, n in ((row, n_row), (col, n_col)):
            if len(idx) and (idx.min() < 0 or idx.max() >= n):
                raise ValueError(
                    f"Matrix position out of bounds for shape {tuple(shape)}")
        # always copies, as the caller could write to its arrays later
        row, col = row.astype(np.int32), col.astype(np.int32)
        val = np.array(val, dtype=np.float64)
        keep = val != 0
        if not keep.all():
            row, col, val = row[keep], col[keep], val[keep]

        step = np.diff(row)
        if not ((step > 0) | ((step == 0) & (np.diff(col) > 0))).all():
            return cls._aggregate(
                f"SELECT row, col, {_VAL} AS val, seq FROM entries",
                {'entries': {'row': row, 'col': col, 'val': val,
                             'seq': np.arange(len(row))}}, val, shape)
        return cls(shape, row, col, val)

    @classmethod
    def from_compressed(cls, indptr, indices, data, shape, axis=0):
        """Build from CSR (axis=0) or CSC (axis=1) arrays"""
        major = np.repeat(np.arange(shape[axis], dtype=np.int32),
                          np.diff(indptr))
        if axis == 0:
            return cls.from_triplets(major, indices, data, shape)
        return cls.from_triplets(indices, major, data, shape)

    @classmethod
    def from_dense(cls, arr):
        arr = np.asarray(arr, dtype=np.float64)
        row, col = arr.nonzero()
        return cls(arr.shape, row.astype(np.int32), col.astype(np.int32),
                   arr[row, col])

    @classmethod
    def _aggregate(cls, entries, relations, val, shape):
        """Sum the (row, col, val, seq) a query selects, per cell

        val are the values that the sums consist of. seq is the order in which
        to add up those of a cell: floating point sums depend on it.
        """
        # sums of integers are exact in any order, so they can run in parallel
        exact = (np.floor(val) == val).all() and np.abs(val).sum() < 2**53
        # with few cells, adding on one thread is faster than sorting entries
        if exact or shape[0] * shape[1] < len(val):
            res = query(f"""SELECT row, col, sum(val) AS val FROM ({entries})
                            GROUP BY row, col HAVING sum(val) != 0
                            ORDER BY row, col""", relations, ordered=not exact)
            return cls(shape, res['row'], res['col'], res['val'])

        res = query(f"""SELECT row, col, val FROM ({entries})
                        ORDER BY row, col, seq""", relations)
        row, col, val = res['row'], res['col'], np.asarray(res['val'])
        starts = np.append(True, (np.diff(row) != 0) | (np.diff(col) != 0))
        if not starts.all():
            starts = np.flatnonzero(starts)
            row, col = row[starts], col[starts]
            val = np.add.reduceat(val, starts)
        return cls(shape, row, col, val)._without_zeros()

    @classmethod
    def combine(cls, parts, shape):
        """Add up matrices, after moving their rows and columns

        Parameters
        ----------
        parts : list of (Coo, np.ndarray, np.ndarray)
            The matrices, and the new position of each of their rows and
            columns, which is -1 for those to drop
        shape : tuple of (int, int)
            The shape of the result
        """
        relations, selects = {}, []
        for i, (coo, *targets) in enumerate(parts):
            relations[f'entries{i}'] = coo._columns()
            for name, target in zip(('rows', 'cols'), targets):
                source = np.flatnonzero(target >= 0)
                relations[f'{name}{i}'] = {
                    'source': source.astype(np.int32),
                    'target': target[source].astype(np.int32)}
            selects.append(f"""
                SELECT r.target AS row, c.target AS col, {_VAL} AS val,
                       {i} AS seq
                FROM entries{i} JOIN rows{i} r ON row = r.source
                                JOIN cols{i} c ON col = c.source""")
        entries = ' UNION ALL BY NAME '.join(selects)

        for axis in (1, 2):
            targets = np.concatenate([part[axis] for part in parts])
            targets = targets[targets >= 0]
            if len(np.unique(targets)) == len(targets):
                # no two entries end up in the same cell
                res = query(f"""SELECT row, col, val FROM ({entries})
                                ORDER BY row, col""", relations)
                return cls(shape, res['row'], res['col'], res['val'])
        return cls._aggregate(entries, relations,
                              np.concatenate([p[0].val for p in parts]), shape)

    def _without_zeros(self):
        keep = self.val != 0
        if keep.all():
            return self
        return Coo(self.shape, self.row[keep], self.col[keep], self.val[keep])

    @property
    def nnz(self):
        return len(self.val)

    def __eq__(self, other):
        return (self.shape == other.shape and
                np.array_equal(self.row, other.row) and
                np.array_equal(self.col, other.col) and
                np.array_equal(self.val, other.val))

    def index(self, axis):
        """The position of every entry on an axis"""
        return self.col if axis else self.row

    def with_values(self, val):
        """The same cells with other values; those which are 0 are dropped"""
        return Coo(self.shape, self.row, self.col, val)._without_zeros()

    def sum(self, axis):
        if axis == 0:
            return self.reduce(np.add, 0)
        # bincount returns integers if there is nothing to add
        return np.bincount(self.index(axis), self.val,
                           self.shape[axis]).astype(np.float64)

    def reduce(self, ufunc, axis):
        """Apply ufunc to the entries of each position, or 0 without any"""
        indptr, _, data = self.compressed(axis)
        res = np.zeros(self.shape[axis])
        some = indptr[1:] > indptr[:-1]
        if some.any():
            res[some] = ufunc.reduceat(data, indptr[:-1][some])
        return res

    def counts(self, axis):
        """The number of nonzero entries per position on an axis"""
        return np.bincount(self.index(axis), minlength=self.shape[axis])

    def take(self, keep, axis):
        """Keep the positions of an axis where a boolean array is true"""
        if self.nnz > 500_000 and np.count_nonzero(keep) < .9 * len(keep):
            # DuckDB is up to 5x faster here, and otherwise slower than numpy
            source = np.flatnonzero(keep)
            return self.regroup(axis, source, np.arange(len(source)),
                                len(source))
        entries = keep[self.index(axis)]
        renumber = np.cumsum(keep, dtype=np.int32) - np.int32(1)
        row, col = self.row[entries], self.col[entries]
        n_row, n_col = self.shape
        if axis == 0:
            row, n_row = renumber[row], np.count_nonzero(keep)
        else:
            col, n_col = renumber[col], np.count_nonzero(keep)
        return Coo((n_row, n_col), row, col, self.val[entries])

    def regroup(self, axis, source, target, n_target, divisor=None):
        """Move positions of an axis, summing those which land together

        Parameters
        ----------
        axis : int
            The axis to change
        source, target : sequence of int
            The entries at source[i] are added to target[i]. A position can
            occur several times in either; those not in source are dropped.
        n_target : int
            The new length of the axis
        divisor : sequence of float, optional
            What to divide the entries at source[i] by
        """
        moves = {'source': np.asarray(source, dtype=np.int32),
                 'target': np.asarray(target, dtype=np.int32)}
        summand, terms = _VAL, self.val
        if divisor is not None:
            moves['divisor'] = np.asarray(divisor, dtype=np.float64)
            summand = f'{_VAL} / divisor'
            terms = np.append(terms, 1 / moves['divisor'])
        moved, other = ('col', 'row') if axis else ('row', 'col')
        shape = list(self.shape)
        shape[axis] = n_target
        entries = f"""SELECT {other}, target AS {moved}, {summand} AS val,
                             source AS seq
                      FROM entries JOIN moves ON {moved} = source"""
        relations = {'entries': self._columns(), 'moves': moves}
        if len(np.unique(moves['target'])) < len(moves['target']):
            return self._aggregate(entries, relations, terms, shape)
        # nothing lands together, so this only reorders
        res = query(f"SELECT row, col, val FROM ({entries}) ORDER BY row, col",
                    relations)
        return Coo(shape, res['row'], res['col'], res['val'])._without_zeros()

    def _columns(self):
        return {'row': self.row, 'col': self.col, 'val': self.val}

    def split(self, axis, groups):
        """Divide the matrix along an axis

        Parameters
        ----------
        axis : int
            The axis to divide
        groups : list of list of int
            The positions which make up each part, in ascending order. They
            can't share positions.

        Returns
        -------
        list of Coo
            A part for each group
        """
        sizes = [len(g) for g in groups]
        moves = {'source': np.concatenate(groups).astype(np.int32),
                 'part': np.repeat(np.arange(len(groups)), sizes),
                 'target': np.concatenate([np.arange(n) for n in sizes])
                 .astype(np.int32)}
        moved, other = ('col', 'row') if axis else ('row', 'col')
        res = query(f"""SELECT part, {other}, target AS {moved}, {_VAL} AS val
                        FROM entries JOIN moves ON {moved} = source
                        ORDER BY part, row, col""",
                    {'entries': self._columns(), 'moves': moves})
        ends = np.bincount(res['part'], minlength=len(groups)).cumsum()
        parts = []
        for size, start, end in zip(sizes, [0, *ends], ends):
            shape = list(self.shape)
            shape[axis] = size
            parts.append(Coo(shape, *(res[c][start:end]
                                      for c in ('row', 'col', 'val'))))
        return parts

    def rank(self, axis, method):
        """Replace entries by their rank among those at the same position

        The methods are those of scipy.stats.rankdata.
        """
        first, last = "rank() OVER vector", "count(*) OVER vector"
        ranks = {'average': f"({first} + {last}) / 2", 'min': first,
                 'max': last, 'dense': "dense_rank() OVER vector",
                 'ordinal': "row_number() OVER vector"}
        if method not in ranks:
            raise ValueError(f"Unknown method {method!r}")
        index = self.index(axis)
        ties = ', seq' if method == 'ordinal' else ''
        res = query(f"""SELECT seq, {ranks[method]} AS rank FROM entries
                        WINDOW vector AS (PARTITION BY idx
                                          ORDER BY val{ties})""",
                    {'entries': {'idx': index, 'val': self.val,
                                 'seq': self._positions()}})
        val = np.empty(self.nnz)
        val[res['seq']] = res['rank']
        # as in scipy, a NaN makes every rank of its vector NaN
        missing = np.isnan(self.val)
        if missing.any():
            val[np.isin(index, index[missing])] = np.nan
        return self.with_values(val)

    def _positions(self):
        """The position of each entry, to restore the order after a query"""
        return np.arange(self.nnz, dtype=np.int32 if self.nnz < 2**31
                         else np.int64)

    def _by_column(self):
        """The positions of the entries when sorted by column and then row"""
        if self._order is None:
            self._order = _frozen(query(
                "SELECT seq FROM entries ORDER BY col, seq",
                {'entries': {'col': self.col, 'seq': self._positions()}}
            )['seq'])
        return self._order

    def compressed(self, axis):
        """(indptr, indices, data), as CSR for axis 0 or CSC for axis 1"""
        if self._compressed[axis] is None:
            if axis == 0:
                indices, data = self.col, self.val
            else:
                order = self._by_column()
                indices = _frozen(self.row[order])
                data = _frozen(self.val[order])
            indptr = np.zeros(self.shape[axis] + 1, dtype=np.int64)
            np.cumsum(self.counts(axis), out=indptr[1:])
            self._compressed[axis] = (_frozen(indptr), indices, data)
        return self._compressed[axis]

    def with_compressed_values(self, axis, data):
        """As with_values, for values in the order of compressed(axis)"""
        if axis == 1:
            by_row = np.empty(self.nnz)
            by_row[self._by_column()] = data
            data = by_row
        return self.with_values(data)

    def transpose(self):
        indptr, indices, data = self.compressed(1)
        major = np.repeat(np.arange(self.shape[1], dtype=np.int32),
                          np.diff(indptr))
        res = Coo(self.shape[::-1], major, indices, data)
        res._compressed = self._compressed[::-1]
        return res

    def toarray(self):
        res = np.zeros(self.shape)
        res[self.row, self.col] = self.val
        return res


def _stack_vectors(vectors):
    """Entries of a list of dicts or sparse matrices, one per row or column

    The vectors are taken to be columns if they have more rows than columns.
    """
    if isinstance(vectors[0], dict):
        keys = [k for v in vectors for k in v]
        n_row = max(r for r, _ in keys) + 1
        n_col = max(c for _, c in keys) + 1
        entries = [[(r, c, x) for (r, c), x in v.items()] for v in vectors]
    else:
        n_row, n_col = vectors[0].shape
        entries = [zip(m.row, m.col, m.data)
                   for m in (v.tocoo() for v in vectors)]

    if n_row > n_col:
        triplets = [(r, i, x) for i, v in enumerate(entries) for r, _, x in v]
        return triplets, (n_row, len(vectors))
    triplets = [(i, c, x) for i, v in enumerate(entries) for _, c, x in v]
    return triplets, (len(vectors), n_col)


def coo_from_input(data, shape, input_is_dense=False):
    """Interpret whatever a Table can be constructed from

    Parameters
    ----------
    data : array_like
        See the data argument of Table
    shape : tuple of (int, int)
        The number of observations and samples, for the types of data which
        don't have a shape of their own
    input_is_dense : bool, optional
        If False, a list of lists is taken to be [[row, column, value], ...]
    """
    if hasattr(data, 'tocoo'):  # scipy.sparse, which we needn't import
        coo = data.tocoo()
        return Coo.from_triplets(coo.row, coo.col, coo.data, data.shape)

    first = data[0] if isinstance(data, list) and data else None
    if isinstance(data, np.ndarray) or isinstance(first, np.ndarray) or \
            (input_is_dense and isinstance(first, list)):
        arr = np.atleast_2d(np.asarray(data, dtype=np.float64))
        if arr.ndim != 2:
            raise TableException("Unknown input type")
        if arr.shape in ((1, 0), (0, 1)):
            arr = np.empty((0, 0))  # nothing, rather than an ID without data
        return Coo.from_dense(arr)
    elif isinstance(data, list) and not data:
        return Coo.from_dense(np.empty((0, 0)))
    elif isinstance(data, dict):
        triplets = [(r, c, v) for (r, c), v in data.items()]
    elif isinstance(first, list):
        triplets = data
    elif isinstance(first, dict) or hasattr(first, 'tocoo'):
        triplets, shape = _stack_vectors(data)
    else:
        raise TableException("Unknown input type")
    row, col, val = zip(*triplets) if triplets else ((), (), ())
    return Coo.from_triplets(np.array(row, dtype=np.int64),
                             np.array(col, dtype=np.int64), val, shape)
