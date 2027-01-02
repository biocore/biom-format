# -----------------------------------------------------------------------------
# Copyright (c) 2011-2017, The BIOM Format Development Team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file COPYING.txt, distributed with this software.
# -----------------------------------------------------------------------------

from biom import load_table
from biom.cli.util import command, input_file, option


@command('table-ids')
@option('-i', '--input-fp', required=True,
        type=input_file,
        help='The input BIOM table')
@option('--observations', action='store_true',
        help="Grab observation IDs")
def summarize_table(input_fp, observations):
    """Dump IDs in a table.

    Dump out the IDs found within a table:

    Example usage:

    Get the sample IDs within a table:

    $ biom table-ids -i table.biom

    Get the observation IDs within a table:

    $ biom table-ids -i table.biom --observations
    """
    tab = load_table(input_fp)
    for id_ in tab.ids(axis='observation' if observations else 'sample'):
        print(id_)
