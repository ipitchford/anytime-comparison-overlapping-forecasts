# Release replay

One replay of the frozen candidate bytes (before the DOI was added), from a fresh extraction, 14 December 2026, on macOS
(Apple silicon) with one thread. Interpreter and packages: Installed 13 packages in 114ms. Only release metadata changed afterwards: the
version and DOI line of `manuscript.tex` and `manuscript.pdf`, one paragraph of `README.md`, a release line at the end
of `AI_INDEX.md`, `SHA256SUMS`, and the new files `CITATION.cff`, `.zenodo.json`, `ENVIRONMENT.txt`,
`RESEARCH_GATES.json`, `REPLAY_RECEIPT.md` and `.github/workflows/verify.yml`.

## Commands

Each script was run from `code/` as in `README.md`; printed outputs were written to separate files and compared with
the stored outputs.

| Command | Exit | Result | Seconds |
|---|---|---|---|
| `python check_exact.py` | 0 | identical to `outputs/check_exact.txt` | 1 |
| `python weather_replay.py --fetch DIR` | 0 | stdout identical to `outputs/weather_replay.txt`; `weather_summary.csv` and `weather_path.csv` identical | 14 (with download) |
| `python weather_replay.py --weather DIR` | 0 | identical again from the downloaded copy | 4 |
| `python figure.py` | 0 | `figures/fig_weather.pdf` identical | 1 |
| `python lagged_forecast.py --demo` | 0 | identical to `outputs/lagged_forecast_demo.csv` (last row n = 164, p = 1.0) | 0 |

`SHA256SUMS` verified before the run; all 20 downloaded files matched their Git blob hashes; the extraction was
unchanged afterwards. Seconds are wall-clock on a shared laptop and are not part of any compared output.

## Refusal under python -O

`check_exact.py` and `weather_replay.py` exit with "Refusing to run with python -O" when assertions are disabled.
`figure.py` (drawing) and `lagged_forecast.py` (the practical tool) contain no assertions.

## Negative controls

- `check_exact.py` asserting that the exact variance proxy of the Theorem 8 example equals 6 (the equal-weight value)
  instead of 3 + 2√2: fails with an `AssertionError` at that check.
- `check_exact.py` asserting that the separate-maxima p-value stays above 0.01 (the negation of Proposition 1):
  fails with an `AssertionError` at that check.
- `weather_replay.py` with one corrupted Git blob hash in `data/forecast-blobs.csv`: fails with an `AssertionError`
  naming the file.

## Manuscript

`pdflatex` (three passes, `-halt-on-error`) of the frozen `manuscript.tex` reproduced the text of the frozen PDF
(18 pages). After the DOI line was added the PDF was rebuilt the same way; its text differs from the approved PDF only
by that line, and every page was inspected.

## Continuous integration

GitHub Actions (`.github/workflows/verify.yml`, ubuntu-24.04) compares every regenerated output with the stored copy, exactly where possible and otherwise with a declared tolerance: in the six-significant-figure outputs (check_exact.txt, weather_replay.txt, weather_summary.csv, weather_path.csv) a number with a decimal point may differ by at most two units in its last printed digit, and all other text must match exactly; in the unrounded illustration lagged_forecast_demo.csv numbers may differ by a relative 1e-9 (Linux and macOS maths libraries may round the last digit differently).
