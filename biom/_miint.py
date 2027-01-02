# ----------------------------------------------------------------------------
# Copyright (c) 2011-2026, The BIOM Format Development Team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file COPYING.txt, distributed with this software.
# ----------------------------------------------------------------------------
"""HDF5 BIOM files without h5py, through the miint extension for DuckDB

The extension handles IDs and counts, but not metadata. Nor can it tell the
order of the IDs in a file, or which have no counts. See
https://github.com/the-miint/duckdb-miint/issues/302 and 303.
"""

import glob
import os
import tempfile
import warnings

import duckdb
import numpy as np

from biom._engine import connect
from biom._matrix import Coo
from biom.table import Table
from biom.util import import_optional


def _connect(ordered=False):
    con = connect(ordered)
    try:
        try:
            con.execute("LOAD miint")
        except duckdb.Error:
            con.execute("INSTALL miint FROM community")
            con.execute("LOAD miint")
    except duckdb.Error as e:
        raise ImportError(
            "Without h5py, HDF5 BIOM files need the miint extension for "
            "DuckDB, which could not be loaded. Please install h5py: "
            "pip install 'biom-format[hdf5]'") from e
    return con


def read_table(fp):
    """Read the IDs and counts of a BIOM 2.1 file"""
    warnings.warn("h5py is not installed, so any metadata, and IDs without "
                  f"counts, in {fp} are ignored, and its IDs are sorted. To "
                  "read all of it: pip install 'biom-format[hdf5]'",
                  stacklevel=3)
    with _connect() as con:
        con.execute("CREATE TEMP TABLE cells AS FROM read_biom(?)",
                    [glob.escape(os.fspath(fp))])  # it accepts patterns
        ids = {}
        for axis in ('feature', 'sample'):
            con.execute(f"""CREATE TEMP TABLE {axis} AS
                            SELECT id, (row_number() OVER (ORDER BY id) - 1)
                                       ::INTEGER AS idx
                            FROM (SELECT DISTINCT {axis}_id AS id
                                  FROM cells)""")
            res = con.execute(f"SELECT id FROM {axis} ORDER BY idx")
            ids[axis] = [id_ for id_, in res.fetchall()]
        cells = con.execute("""SELECT feature.idx AS row, sample.idx AS col,
                                      coalesce(value, 'nan'::DOUBLE) AS val
                               FROM cells
                               JOIN feature ON feature_id = feature.id
                               JOIN sample ON sample_id = sample.id
                               ORDER BY row, col""").fetchnumpy()
    shape = (len(ids['feature']), len(ids['sample']))
    coo = Coo.from_triplets(cells['row'], cells['col'], cells['val'], shape)
    return Table(coo, ids['feature'], ids['sample'])


def write_table(table, fp, generated_by, compress=True, format_fs=None,
                creation_date=None):
    """Write a BIOM 2.1 file, if it can hold all of the table

    The parameters are those of `Table.to_hdf5`. format_fs has no effect, as
    it is about metadata.
    """
    if creation_date is not None:
        import_optional('h5py', 'Setting the creation date')
    for axis in ('observation', 'sample'):
        if table.metadata(axis=axis) or table.group_metadata(axis=axis):
            import_optional('h5py', "Writing a table's metadata")
    if table.is_empty():
        import_optional('h5py', 'Writing an empty table')
    if not (table._coo.val > 1e-10).all():
        # https://github.com/the-miint/duckdb-miint/issues/324
        import_optional('h5py', 'Writing values which are not positive')
    if table.type is not None:
        warnings.warn(f"h5py is not installed, so the type of the table "
                      f"({table.type!r}) is not written", stacklevel=3)

    def strings(ids):
        return {'id': np.array([str(i) for i in ids], dtype=object),
                'idx': np.arange(len(ids))}

    def quote(text):
        return "'%s'" % str(text).replace("'", "''")

    target = os.path.abspath(os.fspath(fp))
    # the extension refuses to replace a file, so write next to it
    with tempfile.TemporaryDirectory(dir=os.path.dirname(target)) as tmp, \
            _connect(ordered=True) as con:
        con.register('feature', strings(table.ids(axis='observation')))
        con.register('sample', strings(table.ids()))
        con.register('entries', table._coo._columns())
        partial = os.path.join(tmp, 'table.biom')
        # IDs are written in the order they are first seen, and zeros aren't
        # stored, so start with a zero for each ID to define what the IDs are
        con.execute(f"""
            COPY (SELECT feature_id, sample_id, value FROM (
                      SELECT 0 AS part, f.idx AS i, 0 AS j,
                             f.id AS feature_id, s.id AS sample_id,
                             0::DOUBLE AS value
                      FROM feature f, sample s WHERE s.idx = 0
                      UNION ALL
                      SELECT 1, s.idx, 0, f.id, s.id, 0
                      FROM feature f, sample s WHERE f.idx = 0
                      UNION ALL
                      SELECT 2, row, col, f.id, s.id, val
                      FROM entries JOIN feature f ON row = f.idx
                                   JOIN sample s ON col = s.idx)
                  ORDER BY part, i, j)
            TO {quote(partial)}
            (FORMAT BIOM, GENERATED_BY {quote(generated_by)},
             ID {quote(table.table_id or 'No Table ID')},
             COMPRESSION {quote('gzip' if compress else 'none')})""")
        os.replace(partial, target)
