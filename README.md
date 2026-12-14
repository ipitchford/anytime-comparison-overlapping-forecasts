# Anytime comparison of overlapping forecasts

Anonymous · research note, 14 December 2026

Version 0.1.0-candidate. DOI [10.5281/zenodo.25215361](https://doi.org/10.5281/zenodo.25215361) (all versions: [10.5281/zenodo.25215360](https://doi.org/10.5281/zenodo.25215360)). Repository https://github.com/ipitchford/anytime-comparison-overlapping-forecasts. Page https://evidencepress.org/releases/anytime-comparison-overlapping-forecasts/

Two forecasters predict an event h days ahead, every day. Each prediction is scored only when its event
resolves, so h−1 predictions are always open and the daily score differences overlap. This package studies
how to monitor the comparison continuously without inflating the error rate.

Start with **[manuscript.pdf](manuscript.pdf)** (LaTeX source **manuscript.tex**). Its main findings:

- A weak-null p-process printed in the online supplement of Choe and Ramdas, *Comparing sequential forecasters*,
  Operations Research 72(4) (equation EC.68; equation 94 of the arXiv version 6 manuscript), keeps separate running maxima for the h daily streams.
  For every lag h ≥ 2 and every fixed positive tilt there are null laws under which it falls below any
  level with probability one (Proposition 1).
- A pooled confidence sequence with an explicit allowance for open forecasts is valid at every stopping
  time under arbitrary dependence (Theorem 2, Corollary 4).
- On the iterated-logarithm scale the best worst-case leading width is (Σ_k √V^(k))·√(2 log log V)
  (Theorems 5 and 7, Lemma 6). Equal-weight pooling attains it only when the h streams are balanced;
  splitting the error budget across streams attains it always.
- For irregular deterministic delays: the exact worst-case variance proxy, the coefficient 2 in Vovk's
  fixed-time bound, a strong-law criterion for growing delays, and exact conditions for learnability
  (Theorems 8, 10, 11 and Corollary 9).
- On archived precipitation forecasts, pooling narrowed 95% intervals by a median of 11.5% during daily
  monitoring at leads of 2–5 days, mostly because it does not split α into h parts. No delayed comparison
  excluded zero.

**Status.** AI-assisted and internally checked, including independent adversarial audits and exact or
high-precision computation. Not peer reviewed. Not formalised in a proof assistant. The software statements
about `comparecast` 1.0.0 and `seqcomp` 0.3.0 rest on transcriptions of their source code, not on runs of
the installed packages. **REVIEW.md** records the substantive objections raised in internal review and the
responses.

## Reproduce

Python 3.12 with NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and Matplotlib 3.10.7. All jobs are single-threaded.
From `code/`:

```sh
python check_exact.py > ../outputs/check_exact.txt      # about 1 s, offline
python weather_replay.py --fetch weather-raw             # downloads 20 public files (~30 MB), checks hashes; ~12 s
python figure.py                                         # redraws figures/fig_weather.pdf
python lagged_forecast.py --demo > demo.csv              # the practical tool on the counterexample
```

One working command line is
`uv run --no-project --python 3.12 --with numpy==2.3.5 --with scipy==1.17.0 --with mpmath==1.3.0 python3 -I check_exact.py`.
The check scripts refuse to run under `python -O`, because their assertions are part of the evidence.
`check_exact.txt`, `weather_summary.csv` and `weather_path.csv` are rounded to six significant figures so that
replays are byte-identical across platforms. `outputs/lagged_forecast_demo.csv` is an unrounded illustration
and is not part of the byte comparison. Use `--weather DIR` instead of `--fetch DIR` for an existing copy; the Git
blob hashes in `data/forecast-blobs.csv` are checked either way.

## Data

The weather files are the replication material of Choe and Ramdas
(https://github.com/yjchoe/ComparingForecasters, branch `release`, `eprob/replication_material/precip_fcs`),
derived from the Henzi–Ziegel case study and the data of Henzi, Ziegel and Gneiting (2021). That repository's
code is under the MIT licence, and its data notes say third-party data carry their own terms. The raw files are
therefore not redistributed here. The package contains only their hashes and derived summaries.

## Files

| Path | Content |
|---|---|
| manuscript.tex / manuscript.pdf | the paper |
| figures/fig_weather.pdf | Figure 1 |
| code/check_exact.py | exact checks for Proposition 1, Remark 3, Theorem 8 example, Corollary 9, profile ratios |
| code/weather_replay.py | weather replay (Section 7) |
| code/figure.py | Figure 1 |
| code/lagged_forecast.py | dependency-free pooled confidence sequence and weak-null e-process |
| outputs/ | recorded outputs |
| data/forecast-blobs.csv | Git blob hashes of the 20 input files |
| REVIEW.md | internal review: objections, responses, scope |
| AI_INDEX.md | map of claims to evidence for automated readers |

## Licences

Text, outputs and figures: CC0-1.0 (LICENSE-CC0.txt). Original code in code/: MIT (LICENSE-MIT.txt). `lagged_forecast.py` is carried over from the earlier internal draft of this work under the same terms. Third-party data are not
included.
