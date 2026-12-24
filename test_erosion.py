import math
import unittest

from erosion import (Transect, backtest, end_point_rate, forecast, ols,
                     rank, theil_sen_slope)


class TestErosion(unittest.TestCase):
    def test_perfect_linear_trend(self):
        years = [2015, 2017, 2019, 2021, 2023, 2025]
        dist = [400, 380, 360, 340, 320, 300]          # exactly -10 m/yr
        slope, _, r2, resid = ols(years, dist)
        self.assertAlmostEqual(slope, -10.0)
        self.assertAlmostEqual(r2, 1.0)
        self.assertAlmostEqual(resid, 0.0)
        self.assertAlmostEqual(theil_sen_slope(years, dist), -10.0)
        self.assertAlmostEqual(end_point_rate(years, dist), -10.0)

    def test_forecast_and_years_to_buffer(self):
        t = Transect("A", [2015, 2017, 2019, 2021, 2023, 2025],
                     [400, 380, 360, 340, 320, 300], households=100)
        r = forecast(t, horizon_years=10, buffer_m=30)
        self.assertAlmostEqual(r["forecast_distance_m"], 200.0)
        self.assertAlmostEqual(r["years_to_buffer"], 27.0)   # (300-30)/10
        self.assertEqual(r["p_within_buffer"], 0.0)          # noiseless fit
        self.assertEqual(r["risk"], "MODERATE")              # eroding >2 m/yr

    def test_theil_sen_resists_outlier(self):
        years = [2016, 2018, 2020, 2022, 2024]
        dist = [300, 280, 260, 999, 220]       # one bad digitised survey
        self.assertAlmostEqual(theil_sen_slope(years, dist), -10.0, delta=1)
        slope, _, _, _ = ols(years, dist)
        self.assertGreater(abs(slope - (-10)), 5)   # OLS is pulled away

    def test_imminent_transect_is_critical(self):
        t = Transect("B", [2018, 2020, 2022, 2024, 2026],
                     [180, 150, 118, 86, 55], households=250)
        r = forecast(t, horizon_years=5, buffer_m=30)
        self.assertLess(r["lrr_m_per_yr"], -14)
        self.assertGreater(r["p_within_buffer"], 0.9)
        self.assertEqual(r["risk"], "CRITICAL")

    def test_accreting_bank_low_risk(self):
        t = Transect("C", [2016, 2019, 2022, 2025],
                     [200, 215, 228, 245], households=40)
        r = forecast(t, horizon_years=10, buffer_m=30)
        self.assertGreater(r["lrr_m_per_yr"], 0)
        self.assertTrue(math.isinf(r["years_to_buffer"]))
        self.assertEqual(r["risk"], "LOW")

    def test_backtest_on_linear_data_is_exact(self):
        mae, errors = backtest([2015, 2017, 2019, 2021, 2023, 2025],
                               [400, 380, 360, 340, 320, 300])
        self.assertAlmostEqual(mae, 0.0)
        self.assertEqual(len(errors), 2)

    def test_ranking_by_expected_households(self):
        fast = Transect("fast", [2018, 2020, 2022, 2024, 2026],
                        [180, 150, 118, 86, 55], households=250)
        slow = Transect("slow", [2016, 2019, 2022, 2025],
                        [500, 495, 488, 484], households=900)
        ranked = rank([slow, fast], horizon_years=5, buffer_m=30)
        self.assertEqual(ranked[0]["name"], "fast")
        self.assertGreater(ranked[0]["expected_households_at_risk"], 200)

    def test_bad_input_rejected(self):
        with self.assertRaises(ValueError):
            ols([2020, 2020, 2021], [10, 9, 8])
        with self.assertRaises(ValueError):
            ols([2020, 2021], [10, 9])


if __name__ == "__main__":
    unittest.main()
