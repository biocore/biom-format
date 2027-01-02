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

Two environment variables limit the resources of each process, for shared
machines and for running many processes at once: BIOM_THREADS, and
BIOM_MAX_MEMORY for the memory of DuckDB, such as 4GB. The latter does not
include the numpy arrays.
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
def _database(pid, threads, max_memory):
    config = {
        'threads': threads,
        # DuckDB spills to .tmp in the working directory unless told otherwise
        'temp_directory': os.path.join(tempfile.gettempdir(),
                                       f'biom-duckdb-{pid}')}
    if max_memory:
        config['max_memory'] = max_memory
    try:
        return duckdb.connect(config=config)
    except duckdb.Error as e:
        raise ValueError(f"Could not start DuckDB with BIOM_THREADS="
                         f"{threads!r} and BIOM_MAX_MEMORY={max_memory!r}: "
                         f"{e}") from e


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
    threads = 1 if ordered else os.environ.get('BIOM_THREADS') or _n_cpus()
    return _database(os.getpid(), threads,
                     os.environ.get('BIOM_MAX_MEMORY')).cursor()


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
