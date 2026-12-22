"""Regression checks for run-duration and stale-output validation errors."""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import analyze


class ProfileReached(Exception):
    pass


class AnalysisGuards(unittest.TestCase):
    def setUp(self):
        cache = ROOT / '.cache'
        cache.mkdir(exist_ok=True)
        self.temporary = tempfile.TemporaryDirectory(dir=cache)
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

    def test_exploratory_mode_allows_180_hours(self):
        self.history['time'][-1] = 648000
        expected = self.root / 'results/gamma_couple_profile_0002.csv'
        expected.touch()
        with patch.object(analyze, 'load_csv', side_effect=[self.history, ProfileReached]) as reader:
            with self.assertRaises(ProfileReached):
                analyze.main(exploratory=True)
            self.assertEqual(reader.call_args.args[0], expected)

    def test_newer_unrelated_profile_is_ignored(self):
        expected = self.root / 'results/gamma_couple_profile_0002.csv'
        expected.touch()
        (self.root / 'results/gamma_couple_profile_9999.csv').touch()
        with patch.object(analyze, 'load_csv', side_effect=[self.history, ProfileReached]) as reader:
            with self.assertRaises(ProfileReached):
                analyze.main()
            self.assertEqual(reader.call_args.args[0], expected)


class PositionComparisons(unittest.TestCase):
    def setUp(self):
        self.targets = np.array([(0.1, -184.96752573685558),
                                 (0.5, -6.912032178521514),
                                 (0.8, 279.83488422532076)],
                                dtype=[('x_U', float), ('paper_x_um', float)])
        self.x_m = np.array([-145.12945581450631, 7.609794718166346,
                             219.60900414694058])*1e-6

    def test_reports_absolute_errors_without_unjustified_pass_labels(self):
        rows = analyze.compare_positions(self.targets, self.x_m, self.targets['x_U'])
        np.testing.assert_allclose([row['error_um'] for row in rows],
                                   [39.83806992234926, 14.521826896687859, 60.225880078380186])
        self.assertLess(rows[1]['error_percent_paper_width'], rows[0]['error_percent_paper_width'])
        self.assertLess(rows[0]['error_percent_paper_width'], rows[2]['error_percent_paper_width'])
        for row in rows:
            self.assertNotIn('passed', row)
            self.assertNotIn('tolerance_um', row)

    def test_common_normalization_is_invariant_to_coordinate_origin(self):
        original = analyze.compare_positions(self.targets, self.x_m, self.targets['x_U'])
        shifted = self.targets.copy()
        shifted['paper_x_um'] += 1000
        translated = analyze.compare_positions(shifted, self.x_m+1e-3, shifted['x_U'])
        for before, after in zip(original, translated):
            self.assertAlmostEqual(before['error_um'], after['error_um'])
            self.assertAlmostEqual(before['error_percent_paper_width'], after['error_percent_paper_width'])


if __name__ == '__main__':
    unittest.main()
