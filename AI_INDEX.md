# AI index: Anytime comparison of overlapping forecasts

Purpose: map every headline claim to the place it is proved and the file that checks it.
Status: AI-assisted, internally checked, not peer reviewed, not formalised in a proof assistant.

| Claim | Proof | Evidence |
|---|---|---|
| Separate running maxima (Choe–Ramdas online supplement eq. EC.68; arXiv v6 eq. 94) reject with probability one under the weak null, every h ≥ 2, every fixed tilt 0 < λ < 1/c | Proposition 1, [manuscript.tex](manuscript.tex) Section 3 | [check_exact.txt](outputs/check_exact.txt) section 1–3, [check_exact.py](code/check_exact.py) |
| Pooled process with open-forecast floor is dominated by a full-filtration supermartingale | Theorem 2 | [check_exact.txt](outputs/check_exact.txt) section 4 (exact optimal stopping) |
| Confidence sequence and weak-null e-process | Corollary 4 | [lagged_forecast.py](code/lagged_forecast.py) |
| Worst-case LIL constant (Σ_k √V^(k))·√(2 log log V); equal-weight pooling attains √(2hV log log V) | Theorems 5, 7, Lemma 6, Appendix A.1–A.2 | [check_exact.txt](outputs/check_exact.txt) section 7 (profile ratios) |
| Exact variance proxy C_* for deterministic schedules | Theorem 8 | [check_exact.txt](outputs/check_exact.txt) section 5 |
| Coefficient 2 in Vovk's fixed-time bound, optimal | Corollary 9 | [check_exact.txt](outputs/check_exact.txt) section 6 |
| Strong law for nondecreasing delays iff Σ exp(−c 2^ℓ/h_{2^ℓ}) < ∞ ∀c | Theorem 10 | proof only |
| Learnability iff hitting-number condition | Theorem 11, Appendix A.3 | proof only |
| Weather: median 11.5% narrower pooled intervals during monitoring at leads 2–5; no delayed interval excludes zero | Section 7, Table 4, Figure 1 | [weather_summary.csv](outputs/weather_summary.csv), [weather_path.csv](outputs/weather_path.csv), [weather_replay.txt](outputs/weather_replay.txt), [fig_weather.pdf](figures/fig_weather.pdf) |

Scope limits: worst-case (minimax over dependence) statements on the iterated-logarithm scale; the counterexample
concerns printed equations (EC.68)–(EC.69) of the journal supplement, (94)–(95) of arXiv:2110.00115v6, which print the same construction; not the period-wise null or eq. (EC.67)/(93); software
statements are source transcriptions; the weather section is descriptive. See [README.md](README.md) and
[REVIEW.md](REVIEW.md).

Release: version 0.1.0-candidate, DOI 10.5281/zenodo.25215361 (concept DOI 10.5281/zenodo.25215360), repository https://github.com/ipitchford/anytime-comparison-overlapping-forecasts. Release records: [RESEARCH_GATES.json](RESEARCH_GATES.json) (prior-art and limitation records), [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md) (release replay), [ENVIRONMENT.txt](ENVIRONMENT.txt), [CITATION.cff](CITATION.cff).
