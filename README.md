# BD Riverbank Erosion Forecast

**Live demo:** https://heijahid.github.io/bd-riverbank-erosion-forecast/

Bangladesh loses homesteads, schools, roads and embankment reaches to riverbank
erosion every monsoon — and the practical question is rarely *"is the river
moving?"* but **"how many years do we have, and which village should be
prioritised first?"** This tool answers that from the data a student, NGO or
local engineer can actually obtain: repeated bankline positions along a fixed
transect, digitised from satellite imagery or surveyed on the ground.

## What it does

For each transect you record, per survey year, the **distance from the
bankline to the asset** (house / school / road / embankment toe) in metres.
The tool then computes:

| Output | Meaning |
|---|---|
| **LRR** (linear regression rate) | OLS trend of distance vs year, m/yr. Negative = bank approaching the asset. The standard DSAS-style rate. |
| **Theil–Sen slope** | Median pairwise slope — robust to one bad survey year (cloud, digitising slip). If it disagrees strongly with LRR, check your data. |
| **End-point rate** | First-to-last change only; shown so you can see how fragile it is. |
| **R² + residual std** | How linear the migration has actually been. |
| **Backtest MAE** | Fit on all but the last two surveys, predict them. If the tool could not predict this transect's own recent past, distrust its future. |
| **Bootstrap forecast** | Residuals are resampled and the line refitted 4,000 times, giving a P10–P90 forecast band and **P(distance ≤ safety buffer within the horizon)** instead of one fragile point estimate. |
| **Years to buffer / risk class** | Deterministic time to reach the buffer at the current rate; CRITICAL / HIGH / MODERATE / LOW screening class. |
| **Priority ranking** | Across transects, ranked by probability-weighted exposure: expected households (and asset value) at risk. A fast-eroding empty char should not outrank a slower reach in front of 400 homes. |

## Quick start

```bash
python3 erosion.py        # runs the labelled synthetic sample
python3 -m unittest       # 8 tests
```

Use your own data as CSV (`transect,year,distance_m,households,asset_value_lakh`):

```python
from erosion import load_csv, rank
for r in rank(load_csv("my_transects.csv"), horizon_years=10, buffer_m=30):
    print(r["name"], round(r["lrr_m_per_yr"], 1), "m/yr",
          "P(buffer) =", round(r["p_within_buffer"], 2), r["risk"])
```

Or open `index.html` / the live demo, paste your surveys, and read the chart.

## Example (synthetic sample)

```
transect                LRR m/yr  TheilSen    R2  dist now  P(buffer,10y)  yrs2buf  risk
Padma-south-B (synthetic)     -15.6     -15.5  0.99       121           1.00      5.8  CRITICAL
Teesta-north-D (synthetic)      -8.9      -8.8  0.99        44           1.00      1.6  CRITICAL
Jamuna-west-A (synthetic)     -21.4     -21.5  1.00       365           0.00     15.7  MODERATE
Meghna-east-C (synthetic)       3.1       3.3  0.89       281           0.00      inf  LOW
```

Note the ranking lesson: Jamuna-west-A erodes *fastest* (−21 m/yr) but is
still 365 m away, while Padma-south-B is the urgent one. Rate alone misleads;
rate × distance × exposure is the decision variable.

## Data honesty

- The bundled sample transects are **synthetic**, constructed to exercise the
  methods. They are labelled synthetic in the file, the CLI output and the
  demo. They are **not** measurements of the Jamuna, Padma, Meghna or Teesta.
- No erosion statistics are invented in this repo. Bring your own transect
  distances (e.g. from georeferenced Landsat/Sentinel imagery, measured the
  same way each year, ideally same-season to avoid water-level bias).
- The bootstrap assumes residuals are exchangeable — reasonable for a
  screening band, not a formal prediction interval under regime change.

## Limitations

- **River migration is episodic.** Avulsion, a single extreme monsoon,
  dredging, a new upstream structure or bank protection works can break any
  linear trend overnight. A high R² describes the past, not a promise.
- One transect is one line; erosion varies strongly along a reach. Use
  several transects per village and look at the worst credible one.
- Bankline definition (water edge vs vegetated bank vs erosion scarp) must be
  consistent across years or the "trend" is partly measurement drift.
- This is an **educational / screening tool**. It does not replace a BWDB or
  river-engineering study, and must not be the sole basis for relocation,
  compensation or protection-works decisions.

## Method references

- USGS Digital Shoreline Analysis System (DSAS) — EPR / LRR rate definitions.
- Theil (1950) / Sen (1968) — median pairwise slope estimator.
- Residual (pairs-style) bootstrap for regression forecast uncertainty.

## License

MIT — see `LICENSE`.
