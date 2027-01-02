# ----------------------------------------------------------------------------
# Copyright (c) 2011-2026, The BIOM Format Development Team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file COPYING.txt, distributed with this software.
# ----------------------------------------------------------------------------
"""The DuckDB connections biom runs its queries on.

Tables keep their data in numpy arrays, which DuckDB scans without copying. No
data lives in DuckDB itself, so a connection is disposable. They are closed
before a fork, as DuckDB's threads would not exist in the child, and reopened
when next needed.
"""

import os
import tempfile
from functools import lru_cache

import duckdb


def _n_cpus():
    try:
        return len(os.sched_getaffinity(0))  # honors batch schedulers
    except AttributeError:  # macOS and Windows
        return os.cpu_count() or 1


@lru_cache(maxsize=None)
def _database(pid, threads):
    # DuckDB spills to .tmp in the working directory unless told otherwise
    spill = os.path.join(tempfile.gettempdir(), f'biom-duckdb-{pid}')
    return duckdb.connect(config={'threads': threads,
                                  'temp_directory': spill})


if hasattr(os, 'register_at_fork'):  # not on Windows
    os.register_at_fork(before=_database.cache_clear)


def connect(ordered=False):
    """A cursor on this process's database, which is safe to use in a thread

    Parameters
    ----------
    ordered : bool, optional
        Run on a single thread. Floating point addition depends on the order
        of its terms, so a parallel sum of fractions varies between runs.
    """
    return _database(os.getpid(), 1 if ordered else _n_cpus()).cursor()


def query(sql, relations, params=None, ordered=False):
    """Run sql over numpy arrays

    Parameters
    ----------
    sql : str
        The query
    relations : dict of {str: dict of {str: np.ndarray}}
        The relations the query can name, and their columns
    params : list, optional
        Values for the query's placeholders
    ordered : bool, optional
        See `connect`

    Returns
    -------
    dict of {str: np.ndarray}
        The columns of the result
    """
    with connect(ordered) as con:
        for name, columns in relations.items():
            con.register(name, columns)
        return con.execute(sql, params).fetchnumpy()
