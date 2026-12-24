"""Riverbank-erosion forecasting from repeated bankline transects.

Input convention
----------------
For one transect (a line perpendicular to the bank), record in each survey
year the *distance from the bankline to the asset* in metres: a house,
school, road, embankment toe, etc.  Erosion toward the asset makes this
distance shrink, so a negative trend means the bank is approaching.

Methods
-------
* End-point rate (EPR) and ordinary-least-squares linear regression rate
  (LRR) -- the two rates reported by USGS DSAS-style shoreline analysis.
* Theil-Sen robust slope (median of pairwise slopes), which resists one
  bad survey year (cloudy image, digitising slip, a single avulsion).
* Residual bootstrap: residuals of the OLS fit are resampled, the line is
  refitted, and the forecast distribution gives P(distance <= buffer)
  within the horizon instead of one fragile point estimate.
* Leave-future-out backtest: fit on all but the last two surveys and
  predict them, so the user sees how well this transect's own history
  would have been predicted before trusting the forecast.
* Priority ranking across transects by probability-weighted exposure.

This is a screening / planning tool.  River migration is episodic --
avulsion, a single monsoon, or upstream works can break any trend.
It does not replace a site study by BWDB / a river engineer.
"""
from __future__ import annotations

import csv
import math
import random
import statistics
from dataclasses import dataclass


@dataclass
class Transect:
    name: str
    years: list[float]
    distances: list[float]          # metres from bankline to asset
    households: float = 0.0         # exposure behind the asset (optional)
    asset_value_lakh: float = 0.0   # optional, lakh BDT


def _check(years, distances):
    if len(years) != len(distances) or len(years) < 3:
        raise ValueError("need at least 3 paired (year, distance) surveys")
    if any(b <= a for a, b in zip(years, years[1:])):
        raise ValueError("years must be strictly increasing")
    if any(d < 0 for d in distances):
        raise ValueError("distances cannot be negative")


def ols(years, distances):
    """Return (slope m/yr, intercept at year 0, r2, residual_std)."""
    _check(years, distances)
    n = len(years)
    mx, my = statistics.fmean(years), statistics.fmean(distances)
    sxx = sum((x - mx) ** 2 for x in years)
    slope = sum((x - mx) * (y - my) for x, y in zip(years, distances)) / sxx
    intercept = my - slope * mx
    resid = [y - (intercept + slope * x) for x, y in zip(years, distances)]
    ss_res = sum(r * r for r in resid)
    ss_tot = sum((y - my) ** 2 for y in distances)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    resid_std = math.sqrt(ss_res / (n - 2)) if n > 2 else 0.0
    return slope, intercept, r2, resid_std


def theil_sen_slope(years, distances):
    """Median pairwise slope -- robust to a single outlying survey."""
    _check(years, distances)
    slopes = [
        (distances[j] - distances[i]) / (years[j] - years[i])
        for i in range(len(years)) for j in range(i + 1, len(years))
    ]
    return statistics.median(slopes)


def end_point_rate(years, distances):
    _check(years, distances)
    return (distances[-1] - distances[0]) / (years[-1] - years[0])


def backtest(years, distances, holdout=2):
    """Fit on all but the last `holdout` surveys; return (mae_m, errors)."""
    if len(years) < holdout + 3:
        return None, []
    slope, intercept, _, _ = ols(years[:-holdout], distances[:-holdout])
    errors = [
        (intercept + slope * x) - y
        for x, y in zip(years[-holdout:], distances[-holdout:])
    ]
    return statistics.fmean(abs(e) for e in errors), errors


def forecast(transect: Transect, horizon_years=10, buffer_m=30.0,
             n_boot=4000, seed=42):
    """Full screening result for one transect."""
    years, dist = transect.years, transect.distances
    slope, intercept, r2, resid_std = ols(years, dist)
    ts = theil_sen_slope(years, dist)
    epr = end_point_rate(years, dist)
    last_year, last_dist = years[-1], dist[-1]
    target_year = last_year + horizon_years
    point = intercept + slope * target_year

    # Residual bootstrap around the OLS line.
    fitted = [intercept + slope * x for x in years]
    resid = [y - f for y, f in zip(dist, fitted)]
    rng = random.Random(seed)
    boot_target, boot_hit_year = [], []
    for _ in range(n_boot):
        synth = [f + rng.choice(resid) for f in fitted]
        try:
            b_slope, b_int, _, _ = ols(years, synth)
        except ValueError:
            continue
        boot_target.append(b_int + b_slope * target_year)
        if b_slope < -1e-9:
            hit = (buffer_m - b_int) / b_slope   # year distance = buffer
            if last_year < hit <= last_year + 100:
                boot_hit_year.append(hit)
    boot_target.sort()
    def pct(p):
        return boot_target[min(len(boot_target) - 1,
                                max(0, int(p * len(boot_target))))]
    p_buffer = sum(1 for v in boot_target if v <= buffer_m) / len(boot_target)
    p_zero = sum(1 for v in boot_target if v <= 0) / len(boot_target)

    # Deterministic years until the buffer is reached at the OLS rate,
    # measured from the last observed distance.
    if slope < -1e-9 and last_dist > buffer_m:
        years_to_buffer = (last_dist - buffer_m) / (-slope)
    elif last_dist <= buffer_m:
        years_to_buffer = 0.0
    else:
        years_to_buffer = math.inf

    mae, _ = backtest(years, dist)

    if last_dist <= buffer_m or p_buffer >= 0.7:
        risk = "CRITICAL"
    elif p_buffer >= 0.4 or years_to_buffer <= horizon_years:
        risk = "HIGH"
    elif p_buffer >= 0.15 or slope < -2:
        risk = "MODERATE"
    else:
        risk = "LOW"

    return {
        "name": transect.name,
        "n_surveys": len(years),
        "last_year": last_year,
        "last_distance_m": last_dist,
        "lrr_m_per_yr": slope,               # negative = eroding toward asset
        "theil_sen_m_per_yr": ts,
        "epr_m_per_yr": epr,
        "r2": r2,
        "residual_std_m": resid_std,
        "backtest_mae_m": mae,
        "horizon_years": horizon_years,
        "forecast_distance_m": point,
        "forecast_p10_m": pct(0.10),
        "forecast_p90_m": pct(0.90),
        "buffer_m": buffer_m,
        "p_within_buffer": p_buffer,
        "p_reach_asset": p_zero,
        "years_to_buffer": years_to_buffer,
        "median_hit_year": (statistics.median(boot_hit_year)
                            if boot_hit_year else None),
        "risk": risk,
        "households": transect.households,
        "asset_value_lakh": transect.asset_value_lakh,
        # Probability-weighted exposure: the ranking currency.
        "expected_households_at_risk": p_buffer * transect.households,
        "expected_loss_lakh": p_buffer * transect.asset_value_lakh,
    }


def rank(transects, horizon_years=10, buffer_m=30.0):
    """Forecast every transect; sort by expected households, then p."""
    results = [forecast(t, horizon_years, buffer_m) for t in transects]
    return sorted(results,
                  key=lambda r: (r["expected_households_at_risk"],
                                 r["p_within_buffer"]),
                  reverse=True)


def load_csv(path):
    """CSV columns: transect,year,distance_m[,households,asset_value_lakh]"""
    groups: dict[str, Transect] = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            t = groups.setdefault(row["transect"],
                                  Transect(row["transect"], [], []))
            t.years.append(float(row["year"]))
            t.distances.append(float(row["distance_m"]))
            if row.get("households"):
                t.households = float(row["households"])
            if row.get("asset_value_lakh"):
                t.asset_value_lakh = float(row["asset_value_lakh"])
    for t in groups.values():
        pairs = sorted(zip(t.years, t.distances))
        t.years = [p[0] for p in pairs]
        t.distances = [p[1] for p in pairs]
    return list(groups.values())


if __name__ == "__main__":
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    sample = os.path.join(here, "sample_transects_synthetic.csv")
    print("SYNTHETIC sample transects (not real survey data)\n")
    print(f"{'transect':<22}{'LRR m/yr':>10}{'TheilSen':>10}{'R2':>6}"
          f"{'dist now':>10}{'P(buffer,10y)':>15}{'yrs2buf':>9}  risk")
    for r in rank(load_csv(sample)):
        ytb = "inf" if math.isinf(r["years_to_buffer"]) \
            else f"{r['years_to_buffer']:.1f}"
        print(f"{r['name']:<22}{r['lrr_m_per_yr']:>10.1f}"
              f"{r['theil_sen_m_per_yr']:>10.1f}{r['r2']:>6.2f}"
              f"{r['last_distance_m']:>10.0f}{r['p_within_buffer']:>15.2f}"
              f"{ytb:>9}  {r['risk']}")
