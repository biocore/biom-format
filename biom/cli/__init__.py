# ----------------------------------------------------------------------------
# Copyright (c) 2011-2017, The BIOM Format Development Team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file COPYING.txt, distributed with this software.
# ----------------------------------------------------------------------------

import os
import sys
import warnings
from argparse import ArgumentParser, RawDescriptionHelpFormatter
from importlib import import_module
from inspect import cleandoc

import biom
from biom.cli.util import COMMANDS


def _parser():
    # abbreviations would stop working once there is another similar option
    parser = ArgumentParser(prog='biom', allow_abbrev=False)
    parser.add_argument('--version', action='version',
                        version=f'%(prog)s, version {biom.__version__}')
    subparsers = parser.add_subparsers(title='commands', metavar='COMMAND',
                                       dest='command')
    for name, f in sorted(COMMANDS.items()):
        doc = cleandoc(f.__doc__)
        subparser = subparsers.add_parser(
            name, help=doc.splitlines()[0], description=doc,
            formatter_class=RawDescriptionHelpFormatter, allow_abbrev=False)
        for flags, kwargs in getattr(f, 'options', []):
            subparser.add_argument(*flags, **kwargs)
    return parser


def cli(args=None):
    """Run the biom command, with the arguments it is given by default"""
    # Python hides these by default, except from the code which causes them
    warnings.filterwarnings('default', 'Support for .* is deprecated',
                            DeprecationWarning)
    parser = _parser()
    options = vars(parser.parse_args(args))
    command = options.pop('command')
    if command is None:
        parser.print_help(sys.stderr)
        sys.exit(2)

    try:
        COMMANDS[command](**options)
        sys.stdout.flush()
    except BrokenPipeError:
        # What reads the output, such as head, has stopped. Python would fail
        # again when it flushes stdout as it exits.
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        sys.exit(1)
    except KeyboardInterrupt:
        sys.exit('Aborted!')


import_module('biom.cli.table_summarizer')
import_module('biom.cli.metadata_adder')
import_module('biom.cli.metadata_exporter')
import_module('biom.cli.table_converter')
import_module('biom.cli.installation_informer')
import_module('biom.cli.table_subsetter')
import_module('biom.cli.table_normalizer')
import_module('biom.cli.table_head')
import_module('biom.cli.table_ids')
import_module('biom.cli.table_validator')
import_module('biom.cli.uc_processor')
