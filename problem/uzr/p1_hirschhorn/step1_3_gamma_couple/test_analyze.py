"""Regression checks for run-duration and stale-output validation errors."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import analyze


class ProfileReached(Exception):
    pass


class AnalysisGuards(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        (self.root / 'results').mkdir()
        self.history = np.array([(0.,), (432000.,)], dtype=[('time', float)])
        root_patch = patch.object(analyze, 'ROOT', self.root)
        root_patch.start()
        self.addCleanup(root_patch.stop)

    def test_rejects_180_hours(self):
        self.history['time'][-1] = 648000
        with patch.object(analyze, 'load_csv', return_value=self.history):
            with self.assertRaisesRegex(RuntimeError, 'requires 120 h'):
                analyze.main()

    def test_rejects_missing_matching_profile(self):
        (self.root / 'results/gamma_couple_profile_9999.csv').touch()
        with patch.object(analyze, 'load_csv', return_value=self.history):
            with self.assertRaisesRegex(RuntimeError, 'Missing final profile'):
                analyze.main()

    def test_newer_unrelated_profile_is_ignored(self):
        expected = self.root / 'results/gamma_couple_profile_0002.csv'
        expected.touch()
        (self.root / 'results/gamma_couple_profile_9999.csv').touch()
        with patch.object(analyze, 'load_csv', side_effect=[self.history, ProfileReached]) as reader:
            with self.assertRaises(ProfileReached):
                analyze.main()
            self.assertEqual(reader.call_args.args[0], expected)


if __name__ == '__main__':
    unittest.main()
