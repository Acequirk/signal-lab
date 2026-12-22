# SignalLab — quantitative signal recovery under noise

An AI-assisted reproducible quantitative data project inspired by [NASA's exoplanet transit method](https://science.nasa.gov/exoplanets/whats-a-transit/). A planet passing in front of a star creates a small recurring decrease in observed brightness. This project asks a narrower question: **given a noisy simulated time series, can a recurring signal be distinguished from random fluctuations, and how often is its period recovered?**

The Monte Carlo experiment is synthetic; a second, separately labelled validation case uses public real Kepler-6 photometry. This is an educational experiment, not a new planet discovery, a reconstruction of old light, a trading strategy, or a production system. Its analytical methods are transferable to anomaly detection, fraud monitoring, data quality and quantitative research, where false alarms and uncertainty matter.

## Quick start
Requires Python 3.10 or later. From the project directory:

```bash
python3 -m venv .venv
source .venv/bin/activate  # macOS/Linux
pip install -r requirements.txt
python -m unittest discover -s tests -v
python signal_lab.py --out outputs
```

Open `outputs/dashboard.html` in any modern browser (offline; all data embedded). The provided `sample_results/dashboard.html` already contains the reproducible default run. Switch the noise-model selector to compare independent vs correlated noise. No credentials or real customer data are used. Run the real case with `python kepler_case.py --out outputs` and open `outputs/kepler_case.html` (a prepared copy is in sample_results).

## Method

1. **Simulation:** start with 30 days of hourly cadence, remove 12% of timestamps randomly (a single observed cadence shared across trials), and simulate normalized flux with Gaussian noise at 1000 ppm. Two scenarios: independent and AR(1)-style correlation (rho 0.65 per hour, decaying over observation gaps).
2. **Injection:** half the held-out curves get an artificial recurring box-shaped dip with random period (2.2–7.3 d), phase and duration (0.17–0.25 d). Depth is balanced across 400, 800, 1500 and 3000 ppm. The null curves contain no injected signal.
3. **Blind search:** scan 3,584 candidate period/phase/duration combinations from an independently chosen fixed grid. Each box is mean-centered and normalized; the largest negative projection divided by the flux standard deviation is the score. The fitted contrast estimates depth. This is a simplified rectangular template search inspired by [Kovács, Zucker & Mazeh's box-fitting approach](https://arxiv.org/abs/astro-ph/0206099), not an implementation of their full algorithm.
4. **Calibrate:** use 300 separate noise-only curves per scenario to select the 95th percentile of the *maximum* score. This controls for searching many candidates empirically, not by assuming one test. The single-most-negative-point baseline receives its own separately calibrated cutoff.
5. **Evaluate:** freeze the cutoffs and run 240 injected + 240 null held-out curves per scenario. Compute recall, false positive rate, ROC AUC, 95% Wilson intervals, recovery by depth, and period accuracy among detections. Independent random streams keep calibration labels out of the evaluation.
6. **Report:** write row-level CSV, SQLite table/view, JSON metadata, and an offline interactive dashboard.

## Default experiment (seed 20261222)

**600 calibration null curves and 960 independent held-out evaluation curves**, across two noise scenarios (1,560 simulated curves total; 629 observed timestamps per curve).

| Noise | Detector | Recall | False positive rate | ROC AUC |
|---|---|---:|---:|---:|
| Independent | Periodic box | 56.7% (136/240) | 3.8% (9/240) | 0.800 |
| Independent | Single-dip baseline | 27.1% (65/240) | 6.2% (15/240) | 0.671 |
| Correlated | Periodic box | 35.4% (85/240) | 4.6% (11/240) | 0.690 |
| Correlated | Single-dip baseline | 25.0% (60/240) | 5.8% (14/240) | 0.631 |

The repeating-pattern detector has higher recall and AUC than the baseline in both scenarios. With independent noise it recovered 90% of 1,500 ppm injections (54/60) and all 3,000 ppm injections (60/60). Correlated noise reduced the 1,500 ppm recovery to 35% (21/60). Of the detected injected curves, 86.8% (independent) and 78.8% (correlated) had an estimated period within 5% of truth. Neither detector can guarantee a true discovery. The improvement applies only to this simulation, not to arbitrary astronomical or commercial datasets.

## Real observational validation: Kepler-6 b

**Input:** Kepler Quarter 1 long-cadence, KIC 10874614, NASA/Ames DR25. Public raw FITS from [MAST](https://archive.stsci.edu/pub/kepler/lightcurves/0108/010874614/kplr010874614-2009166043257_llc.fits), accessed 22 Dec 2026. Verified byte-for-byte against the [official public-data AWS mirror](https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/0108/010874614/kplr010874614-2009166043257_llc.fits), SHA-256 `9fa1cfd9ec06c1640dd622cbcc68808219d6d7af8630798d2402e97509d1d615`. The archive FITS reports embedded checksum mismatches for LIGHTCURVE and APERTURE (no DATASUM cards); both independent downloads are identical. Preserve and disclose the archive warning rather than silently repairing or changing the raw file.

- Ingested 1,639 rows; retained 1,405 with finite positive PDCSAP flux and errors, finite time and zero SAP_QUALITY. PDCSAP is mission-processed photometry, not raw pixel images.
- Chronological split, first 75% of the **time span**: 1,117 earlier fit rows; 288 observations in the later holdout. Normalize from training median only. Coarse box search (2–7.5 days), then refine the best peak at 0.002-day steps and fixed phase/duration grid. The published period is not provided to the search.
- Estimated period **3.2300 days**, compared afterward with **3.234699282 days** in the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-6%20b): **0.145% relative error** (~6.77 minutes). Training depth ~8,932 ppm; later predicted transit windows have a measured ~8,201 ppm dip across two windows (14 in-transit, 274 out-of-transit observations). No period or phase refitted on holdout.
- Saved raw FITS, clean CSV with original zero-based source-row IDs, SQLite observations table, provenance/checksum JSON, and a second offline dashboard that toggles training vs holdout photometry.

The target is already a known transiting planet and was chosen intentionally as a positive validation example. Holdout rows are from the same quarter; no population-level detection performance on real stars is claimed. The code is a simplified box approximation, not publication-quality astronomy or orbital inference.

Run `python kepler_case.py --out outputs` and open `outputs/kepler_case.html`. Query observational results with `SELECT * FROM transit_summary;` in `outputs/kepler.sqlite`.

Acknowledgment: This work uses publicly archived NASA Kepler mission data obtained from the Mikulski Archive for Space Telescopes (MAST) at STScI. The Kepler mission is funded by NASA. See the [MAST Kepler mission page](https://archive.stsci.edu/missions-and-data/kepler) and [Kepler data usage acknowledgment](https://archive.stsci.edu/publishing/mission-acknowledgements). This is an independent educational project, not affiliated with NASA or STScI.

## SQL examples

```sql
SELECT scenario, depth_ppm, n, ROUND(100*recovery,1) AS detection_pct
FROM detection_by_depth ORDER BY scenario, depth_ppm;

SELECT scenario,
       SUM(CASE WHEN signal=1 AND detected=1 THEN 1 ELSE 0 END) AS true_positives,
       SUM(CASE WHEN signal=0 AND detected=1 THEN 1 ELSE 0 END) AS false_positives,
       COUNT(*) AS trial_count
FROM trials GROUP BY scenario;
```

Run from Python with the built-in `sqlite3` module or any SQLite viewer. The synthetic signals database contains no actual financial or astronomical records; the separately named kepler.sqlite contains the public Kepler observations.

## Files and data dictionary

- `signal_lab.py`: simulation, template search, calibration, evaluation, export.
- `dashboard_template.html`: zero-dependency HTML/CSS/JS report, embedded generated data.
- `tests/test_signal_lab.py`: 11 synthetic unit/integration checks (plus 4 real-case tests) including exact-template recovery, normalization, reproducibility, invalid input, ROC AUC, database integrity.
- `sample_results/trials.csv`: only held-out evaluation rows; excludes calibration trials.
- `sample_results/summary.json`: configuration, metrics, two example light curves; examples are selected by a fixed order, not by detection quality.
- `sample_results/signals.sqlite`: same evaluated rows plus aggregation SQL view.
- `sample_results/dashboard.html`: standalone visual report.
- `.github/workflows/tests.yml`: CI definition for automated verification on GitHub Actions.
- Columns: `scenario`, `trial` (composite key), `signal` (0/1), `depth_ppm`, `true_period_days` (null for no signal), `estimated_period_days`, `estimated_depth_ppm`, detector scores, detection flags and period recovery flag (null for null trials).

## Limitations / next steps

The synthetic experiment uses simplified box-shaped signals and does not model physical limb-darkening, eclipse impostors or realistic instrument systematics. The separate real-data case uses processed telescope photometry. Noise models and parameter ranges are fixed; estimated detection rates and CIs are conditional on them. The grid can introduce period aliases and depth underestimation. Further work: generalise the single Kepler-6 validation to an independent multi-star Kepler/TESS dataset with real negative controls, expand null models, test multiple cadence patterns, and compare a validated astronomy package. Do not claim actual historic-image recovery.

## Interview explanation

- **What problem?** Weak signals can be buried in noise; a naive single extreme observation can give false alarms.
- **Why independent calibration?** If I choose a threshold on the same samples I evaluate, I risk overstating performance. Separate null calibration sets the threshold before testing.
- **Why not accuracy alone?** Positive and negative costs differ. A 90% recall claim alone says nothing about how often random noise is classified as signal.
- **What did results teach us?** Predictive power falls when observations are jointly correlated; the model assumptions matter. At a nominal 5% false alarm target, stronger repeated patterns were recoverable more often than weaker ones.
- **Business parallel:** detecting recurring anomalies in transaction series requires a calibrated alert threshold and reporting false alarms, not just identifying suspicious points.
