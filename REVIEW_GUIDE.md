# Prepare to explain this project

The code and sample report were prepared with AI assistance. Before including it as your completed personal portfolio work, run the tests and experiment yourself and make sure you understand the following:

1. Open sample_results/dashboard.html. Compare the independent and correlated noise models. Why does recall drop?
2. Run `python signal_lab.py --seed 17 --out outputs-seed17` and compare both metrics against the default. The numbers change because simulated samples change.
3. Open signal_lab.py. Explain what a template is and how the code looks for a periodic fall in brightness rather than a single extreme sample.
4. Find the threshold and experiment functions. Explain why 300 null curves are separate from the test curves.
5. Use SQLite to query detection_by_depth. Explain why a 3000 ppm signal is easier to detect than a 400 ppm signal.
6. Be precise with the limitations: synthetic simulation plus one separately labeled real Kepler photometry validation; no new planet discovery, no prediction of market prices and no commercial deployment. The quantitative skills are experiment design, Python, SQL, statistical evaluation and communicating uncertainty.

Suggested resume wording after review: “SignalLab | Python, NumPy, SQL, statistical simulation — Evaluated periodic signal detection across 960 held-out synthetic time series; calibrated false alarms on 600 independent null trials and reported ROC AUC, recall, confidence intervals and noise-model effects in an interactive dashboard.”

## Real validation teach-back
- Run `python kepler_case.py --out outputs` and open `outputs/kepler_case.html`. Toggle off training points. Does the held-out dip remain?
- Why use a chronological split? Explain why the model sees only earlier times, and how the frozen period predicts later dips.
- The recovered 3.2300 d period differs from the published value by about 6.77 minutes, not zero. Why? Grid resolution, finite observations, noise and the box approximation.
- Why remove 234 rows? Quality flags and invalid measurements are excluded before fitting; original row numbers make decisions auditable.
- Be transparent that the downloaded FITS has two embedded checksum warnings; the official mirror's SHA-256 exactly matches. Do not claim the checksum passed.
