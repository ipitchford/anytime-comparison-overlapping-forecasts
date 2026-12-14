# Internal review: objections, responses and scope

This file records the substantive objections raised when this note was reviewed internally, before release, and
how each was handled. The review used five independent reviewer perspectives (editorial, proof-checking, domain
literature, applied forecasting and an adversarial reader), three independent adversarial proof audits, and the
author's own exact computations. It is not an external peer review.

## Correctness

No reviewer or audit found an error in any proof. The checks covered the counterexample, the pooled
supermartingale, the grid asymptotics, the Bernoulli lower-bound lemma, the transfer to forecasts, the colouring
bound, the KKT witness, the fixed-time constant, the strong-law criterion and the learnability theorem. Points of
precision that were tightened:

- **Counterexample scope.** The original example was for h = 2 and λ = 1/2. Proposition 1 now covers every lag
  h ≥ 2 and every fixed tilt 0 < λ < 1/c, via a related construction (the peaks are max(0, m g₊ − g₋), m(J g₊ − g₋)
  and m g₊). The quantifier is stated precisely: for every level there is a finite deterministic run. An audit
  corrected a draft's forecast values (½ ± ε/2 give differences ±ε) and the set of partial totals.
- **Floor for open forecasts.** The bound Z ≥ 1 − λd is now derived by a direct minimisation and shown to be attained.
- **Lemma 6.** The proof now states that the conditional Borel–Cantelli lemma is applied under the joint prior–data
  law along the filtration of the geometric subsequence, and that only the upper half of the LIL is used there.
- **Theorem 8.** The colour classes, including unassigned space, have lengths summing to one; this is now explicit.
- **Theorem 11.** Empty or unbounded intervals receive an arbitrary finite centre in the converse.

## Overstatement and positioning

- **"Optimal over all interval procedures."** Reviewers noted that the lower bound is a worst case over
  dependence, and that the split procedure (one interval per daily stream at level α/h) reaches the same leading
  constant and is better in leading order when the streams are unbalanced (by Cauchy–Schwarz). *Response:* the
  width section was rebuilt. Theorems 5 and 7 now identify the sharp worst-case constant (Σ_k √V^(k))·√(2 log log V)
  for every stream profile, attained by the split procedure and by a weighted pooled version. Equal-weight pooling
  attains it only for balanced streams. An audit required a product grid with fixed prior weights and a stream-wise
  predictor for attainment; both are in the proofs. The quantifiers (fixed profile shape, almost every parameter,
  lim sup, coverage event) are stated.
- **Weather gains.** Reviewers noted that the headline 13.22% compared a planned-end interval with a split
  baseline, and that the like-for-like monitoring figure in the earlier draft was only 2.30% (−3.18% at lead 2).
  *Response:* the replay now inverts the pooled normal mixture at every settlement using the open forecasts, whose
  ranges are known at issue. The median gain while monitoring is 11.50% (6.63–14.32% at leads 2–5). The text says
  that almost all of it comes from not splitting α into h parts, that the streams are nearly balanced in these data
  (profile ratio ≥ 0.9991), and that ignoring open forecasts loses at lead 2. "Practically important" was removed.
  Two lead-1 intervals that exclude zero are now reported.
- **Credit.** Arnold, Henzi and Ziegel (2023) introduced averaging over residue streams for lagged forecasts. This
  and the Choe–Ramdas appendix are now credited, and the new parts are named: the geometric-mean exponent with
  stream weights and the floor for open forecasts. Vovk's Remark 4, which already notes that the factor 8 can
  approach 2 for restricted levels, is now acknowledged. The contribution there is the exact coefficient 2 for all
  levels with N in place of N + K, together with its lower bound. No claim is made that the Bernoulli lemma is
  historically new.
- **Version of the source.** The paper now cites the journal's online supplement (Section EC.5) as the primary
  source, with arXiv version 6 equation numbers in parentheses. Section EC.5 was compared symbol by symbol with
  Appendix E of arXiv version 6: (EC.41)–(EC.50) correspond to (67)–(76) and (EC.67)–(EC.69) to (93)–(95), with
  identical definitions and statements; the differences are numbering, line breaks and the year given for one
  cited preprint.
- **Software.** The statements about `comparecast` 1.0.0 and `seqcomp` 0.3.0 rest on transcriptions of their
  source code, not on runs of the installed packages. The text says this explicitly.

## Readability and practice

Reviewers asked for an introduction aimed at forecast users, a heuristic, a figure, a notation table, practitioner
guidance and links to fixed-sample methods (Diebold–Mariano, Giacomini–White). All were added. Symbols that had
been reused across sections were renamed.

## Open points

- Whether a valid procedure can beat the profile constant on laws whose streams carry genuinely different
  information, for example by using cross-stream residual products.
- Finite-sample calibration of the weighted pooled procedure; the supplied tool implements equal weights only.
- Computable tail bounds for the existence construction in Theorem 11.
