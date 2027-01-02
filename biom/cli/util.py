# ----------------------------------------------------------------------------
# Copyright (c) 2011-2017, The BIOM Format Development Team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file COPYING.txt, distributed with this software.
# ----------------------------------------------------------------------------

import os
from argparse import ArgumentTypeError

import biom.util
import biom.parse

COMMANDS = {}


def command(name):
    """Make a function a command of biom, which its docstring describes"""
    def decorate(f):
        COMMANDS[name] = f
        return f
    return decorate


def option(*flags, **kwargs):
    """Give a command an option, as ArgumentParser.add_argument does"""
    def decorate(f):
        # decorators are applied from the last to the first
        f.options = [(flags, kwargs), *getattr(f, 'options', [])]
        return f
    return decorate


def input_file(path):
    """The type of an option for a file to read"""
    if not os.path.exists(path):
        raise ArgumentTypeError(f"File '{path}' does not exist.")
    if os.path.isdir(path):
        raise ArgumentTypeError(f"File '{path}' is a directory.")
    if not os.access(path, os.R_OK):
        raise ArgumentTypeError(f"File '{path}' is not readable.")
    return path


def output_file(path):
    """The type of an option for a file to write, which can exist already"""
    if os.path.isdir(path):
        raise ArgumentTypeError(f"File '{path}' is a directory.")
    if os.path.exists(path) and not os.access(path, os.W_OK):
        raise ArgumentTypeError(f"File '{path}' is not writable.")
    return path


def write_biom_table(table, fmt, filepath):
    """Write table in specified format to filepath"""

    if fmt not in ['hdf5', 'json', 'tsv']:
        raise ValueError("Unknown file format")

    if fmt == 'json':
        with open(filepath, 'w') as f:
            f.write(table.to_json(biom.parse.generatedby()))
    elif fmt == 'tsv':
        with open(filepath, 'w') as f:
            f.write(table)
            f.write('\n')
    else:
        biom.parse.save_table(table, filepath)
