# ----------------------------------------------------------------------------
# Copyright (c) 2011-2026, The BIOM Format Development Team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file COPYING.txt, distributed with this software.
# ----------------------------------------------------------------------------

import os
from unittest import TestCase, main, mock

from biom._engine import _n_cpus, connect


def _settings(ordered=False):
    with connect(ordered) as con:
        return con.execute("SELECT current_setting('threads'), "
                           "current_setting('max_memory')").fetchone()


class LimitTests(TestCase):
    def setUp(self):
        env = mock.patch.dict(os.environ)
        env.start()
        self.addCleanup(env.stop)
        for name in ('BIOM_THREADS', 'BIOM_MAX_MEMORY'):
            os.environ.pop(name, None)

    def test_threads(self):
        self.assertEqual(_settings()[0], _n_cpus())
        os.environ['BIOM_THREADS'] = '3'  # also once a connection is open
        self.assertEqual(_settings()[0], 3)

    def test_sums_of_fractions_stay_single_threaded(self):
        # otherwise the variable would make results vary between runs
        os.environ['BIOM_THREADS'] = '3'
        self.assertEqual(_settings(ordered=True)[0], 1)

    def test_max_memory(self):
        os.environ['BIOM_MAX_MEMORY'] = '1GiB'
        for ordered in (False, True):
            self.assertEqual(_settings(ordered)[1], '1.0 GiB')

    def test_empty_is_unset(self):
        exp = _settings()
        os.environ.update(BIOM_THREADS='', BIOM_MAX_MEMORY='')
        self.assertEqual(_settings(), exp)

    def test_invalid(self):
        for name, value in (('BIOM_THREADS', 'many'), ('BIOM_THREADS', '0'),
                            ('BIOM_MAX_MEMORY', 'lots')):
            with mock.patch.dict(os.environ, {name: value}):
                with self.assertRaisesRegex(ValueError, f"{name}='{value}'"):
                    connect()


if __name__ == '__main__':
    main()
