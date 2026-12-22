"""Reject incomplete or mismatched output and ignore unrelated old profiles."""
from pathlib import Path
import tempfile
import sys
import unittest
from unittest.mock import patch

import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
import analyze


class ProfileReached(Exception):
    pass


class AnalysisGuards(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        (self.root / 'results').mkdir()
        self.history = np.array([(0.,), (analyze.END_TIME,)], dtype=[('time', float)])
        root_patch = patch.object(analyze, 'ROOT', self.root)
        root_patch.start()
        self.addCleanup(root_patch.stop)

    def test_rejects_incomplete_history(self):
        self.history['time'][-1] -= 86400
        with patch.object(analyze, 'read', return_value=self.history):
            with self.assertRaisesRegex(RuntimeError, 'Incomplete run'):
                analyze.main()

    def test_rejects_missing_matching_profile(self):
        (self.root / 'results/prescribed_T_profile_9999.csv').touch()
        with patch.object(analyze, 'read', return_value=self.history):
            with self.assertRaisesRegex(RuntimeError, 'Missing final profile'):
                analyze.main()

    def test_newer_unrelated_profile_is_ignored(self):
        expected = self.root / 'results/prescribed_T_profile_0002.csv'
        expected.touch()
        (self.root / 'results/prescribed_T_profile_9999.csv').touch()
        with patch.object(analyze, 'read', side_effect=[self.history, ProfileReached]) as reader:
            with self.assertRaises(ProfileReached):
                analyze.main()
            self.assertEqual(reader.call_args.args[0], expected)

    def test_rejects_different_initial_mesh(self):
        (self.root / 'results/prescribed_T_profile_0002.csv').touch()
        profile = np.array([(0., 950., .22, .5), (.00217, 900.15, .22, .4)],
                           dtype=[(key, float) for key in ('x', 'T', 'c', 'phi')])
        initial = np.array([(0.,), (.001,)], dtype=[('r_m', float)])
        with patch.object(analyze, 'read', side_effect=[self.history, profile, initial]):
            with self.assertRaisesRegex(RuntimeError, 'different meshes'):
                analyze.main()


if __name__ == '__main__':
    unittest.main()
