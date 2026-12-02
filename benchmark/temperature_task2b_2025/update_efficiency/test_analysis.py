import unittest
import numpy as np
from analyze import daily_metrics, estimates, replay, rounded


class EfficiencySemanticsTests(unittest.TestCase):
    def test_rounding_does_not_use_bankers_ties(self):
        np.testing.assert_array_equal(rounded([20.5, 21.5, -20.5, -21.5]), [21, 22, -21, -22])

    def test_threshold_accumulates_against_last_display(self):
        path = np.array([[20, 20.4, 20.8, 21.2, 21.6, 22, 22.4]])
        # A previous-candidate comparison would incorrectly suppress every step.
        np.testing.assert_allclose(replay(path, 1), [[20, 20, 20, 21.2, 21.2, 21.2, 22.4]])

    def test_no_forced_final_update_and_no_observation_in_decision(self):
        path = np.array([[20, 20.1, 20.2, 20.3, 20.4, 20.5, 20.9]])
        np.testing.assert_allclose(replay(path, 1), [[20]*7])
        np.testing.assert_array_equal(replay(path, 0), path)
        np.testing.assert_allclose(replay(path, None), [[20]*7])

    def test_gains_telescope_but_positive_mean_does_not_require_majority(self):
        path = np.array([[15, 20, 19, 18, 17, 16, 16]])
        daily = daily_metrics(path, np.array([20]))
        self.assertEqual(daily['updates'][0], 5)
        self.assertEqual(daily['net_gain'][0], 1)
        self.assertEqual(daily['improved'][0], 1)
        self.assertEqual(daily['worsened'][0], 4)
        self.assertEqual(daily['gain_ge1c'][0] + daily['gain_sub1c'][0], 1)

    def test_zero_updates_do_not_create_infinite_efficiency(self):
        daily = daily_metrics(np.full((1, 7), 20.), np.array([19.]))
        point = estimates(daily, np.ones(1))
        self.assertTrue(np.isnan(point['gain_per_changed_update_c']))
        self.assertEqual(point['final_mae_c'], 1)

    def test_rounding_is_not_a_native_one_degree_change(self):
        path = np.array([[20.49, 20.51, 20.51, 20.51, 20.51, 20.51, 20.51]])
        self.assertEqual(daily_metrics(path, [20])['changes_ge1c'][0], 0)
        self.assertEqual(daily_metrics(rounded(path), [20])['updates'][0], 1)


if __name__ == '__main__':
    unittest.main()
