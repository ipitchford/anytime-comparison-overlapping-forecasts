"""Exact and high-precision checks for 'Anytime comparison of overlapping forecasts'.

Run:  python check_exact.py > ../outputs/check_exact.txt
Needs Python 3.10+, numpy, scipy and mpmath. No network access. Single-threaded.

The assertions in this file are part of the evidence, so the script refuses to run
under `python -O` (which would silently skip them).

Sections
  1. Proposition 1 (every lag h >= 2, several fixed tilts): exact prefix sums and
     per-offset peaks of the separate-maxima p-process (1); comparison with the
     closed-form peaks of the construction.
  2. The original h = 2 example of the note (m = 20 and m = 100) and the calibrated
     e-values; source-formula transcriptions of two software options.
  3. Noisy version of the h = 2 example (simulation, fixed seed).
  4. Why the pending factor is needed: two-point example and exact optimal stopping
     on full binary trees for h = 2 and h = 3.
  5. Theorem 6 example: intervals {1},{1,2},{2}; KKT witness and covariance check.
  6. Inequality (9): exact binomial tail of the block construction.
  7. Residue profiles: Cauchy-Schwarz ratio between the profile-sharp constant and
     the equal-weight pooled constant.
"""
import sys
if sys.flags.optimize:
    raise SystemExit("Refusing to run with python -O: the assertions are part of the checks.")

import itertools
import math
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
from scipy.special import gammainc, gammaln, lambertw

mp.mp.dps = 50


def g(x, digits=6):
    """Round for byte-stable output across platforms."""
    return float(f"{float(x):.{digits}g}")


def F(q):
    """Exact Fraction to mpf."""
    return mp.mpf(q.numerator) / q.denominator


def psi(lam, c=1):
    lam = mp.mpf(lam)
    return (-mp.log(1 - c * lam) - c * lam) / c**2


# ---------------------------------------------------------------------------
# 1. Proposition 1 for every h >= 2
def construction(h, m, eps, K):
    """Rounds of h issues; issue j of a round belongs to offset j (1-based).
    Returns the list of score differences as Fractions."""
    rounds = [[0] * h, [-1] + [0] * (h - 1)]               # round 0 tied, round 1
    for phase in range(1, h + 1):
        length = K * m if phase == 2 else m
        r = [0] * h
        r[phase - 1] = 1                                      # winner of this phase
        loser = 2 if phase == 1 else phase - 1
        r[loser - 1] = -1
        rounds += [r] * length
    return [Fr(s) * eps for r in rounds for s in r]


def offset_peaks(x, h, lam, c=1, gamma=0):
    """Running maxima of log E_k for each offset k (residue of the issue index),
    E_k as in (1): increments lam*X - psi_c(lam)*(X-gamma)^2."""
    ps = psi(lam, c)
    logs = [mp.mpf(0)] * h
    peaks = [mp.mpf(0)] * h
    for i, xi in enumerate(x):              # issue index i+1, offset ((i) mod h)+1
        k = i % h
        xv = F(xi)
        logs[k] += lam * xv - ps * (xv - gamma) ** 2
        peaks[k] = max(peaks[k], logs[k])
    return peaks


def section1():
    print("== 1. Separate-maxima p-process under the weak null, every lag ==")
    for h in (2, 3, 4, 5, 6):
        for lam in (mp.mpf(1) / 10, mp.mpf(1) / 2, mp.mpf(9) / 10):
            ps = psi(lam)
            eps = Fr(1, 2)
            while not lam * F(eps) - ps * F(eps) ** 2 > 0:
                eps /= 2
            A = lam * F(eps) - ps * F(eps) ** 2
            B = lam * F(eps) + ps * F(eps) ** 2
            K = int(mp.floor(B / A)) + 1
            # smallest m with every peak above log(100), i.e. p_sep <= 0.01
            m = 1
            while min(m * A - B, m * (K * A - B), m * A) <= mp.log(100):
                m += 1
            x = construction(h, m, eps, K)
            prefix = list(itertools.accumulate(x))
            assert max(prefix) <= 0, "weak null violated"
            peaks = offset_peaks(x, h, lam)
            closed = [m * A - B, K * m * A - m * B] + [m * A] * (h - 2)
            assert all(abs(p - q) < mp.mpf(10) ** -40 for p, q in zip(peaks, closed))
            p_sep = mp.e ** (-min(peaks))
            assert all(q > 0 for q in closed)
            assert p_sep <= mp.mpf(1) / 100
            print(f"h={h} lambda={g(lam,3)} eps={eps} K={K} m={m} issues={len(x)} "
                  f"min peak={g(min(peaks))} p_sep={g(p_sep)}")
    print("all prefix sums <= 0; peaks equal mA-B, m(KA-B), mA,...; p_sep <= 0.01 with certainty at the stated length")


# ---------------------------------------------------------------------------
# 2. Original h=2 example and software formula transcriptions
def calibrator(p):
    p = mp.mpf(p)
    return (1 - p + p * mp.log(p)) / (p * mp.log(p) ** 2)


def original(m):
    return [Fr(0), Fr(0)] + [Fr(-1, 2), Fr(1, 2)] * m + [Fr(-1, 2), Fr(-1, 2)] + [Fr(1, 2), Fr(-1, 2)] * (3 * m)


def section2():
    print("== 2. Original h=2 example (lambda=1/2, c=1, gamma=0) ==")
    d = (mp.log(2) - mp.mpf(1) / 2) / 4
    A = mp.mpf(1) / 4 - d
    B = mp.mpf(1) / 4 + d
    assert abs((3 * A - B) - (1 - mp.log(2))) < mp.mpf(10) ** -45
    for m in (20, 100):
        x = original(m)
        assert max(itertools.accumulate(x)) == 0
        peaks = offset_peaks(x, 2, mp.mpf(1) / 2)
        assert abs(min(peaks) - m * A) < 1e-40 and abs(max(peaks) - (3 * m * A - (m + 1) * B)) < 1e-40
        p = mp.e ** (-min(peaks))
        print(f"m={m} issues={len(x)} peaks={g(min(peaks))},{g(max(peaks))} p_sep={g(p)} calibrated={g(calibrator(p))}")
    # Source-formula transcriptions (not executions of the packages).
    for m in (20, 100):
        x = np.array([float(v) for v in original(m)])
        ps = math.log(2) - .5
        gpred = np.r_[0., 0., np.cumsum(x[:-2]) / np.arange(1, len(x) - 1)]
        pe = np.cumsum((.5 * x - ps * (x - gpred) ** 2).reshape(-1, 2), axis=0)
        ppy = math.exp(-min(np.log(1e7), *pe.max(axis=0)))
        epy = (1 - ppy + ppy * math.log(ppy + 1e-16)) / (ppy * math.log(ppy + 1e-16) ** 2 + 1e-8)
        c = 2.
        rho = 10 / (-lambertw(-.025 ** 2 / math.e, -1).real - 1)
        mm = x.reshape(-1, 2)
        s = np.cumsum(mm, axis=0)
        gamma = np.vstack((np.zeros(2), s[:-1] / np.arange(1, len(s))[:, None]))
        v = np.cumsum((mm - gamma) ** 2, axis=0)
        a0 = rho / c ** 2
        b = a0 + v / c ** 2
        u = (c * s + v + rho) / c ** 2
        with np.errstate(divide='ignore', invalid='ignore'):
            loge = (a0 * math.log(a0) - gammaln(a0) - math.log(gammainc(a0, a0))
                    + gammaln(b) + np.log(gammainc(b, u)) - b * np.log(u) + (c * s + v) / c ** 2)
        loge = np.where((u > 0) & np.isfinite(loge), loge, np.log(np.finfo(float).eps))
        pr = math.exp(-min(np.log(1e7), *loge.max(axis=0)))
        er = (1 - pr + pr * math.log(pr)) / (pr * math.log(pr) ** 2 + 1e-16)
        print(f"m={m} transcription comparecast-style p={g(ppy)} e={g(epy)}; seqcomp-style p={g(pr)} e={g(er)}")
        if m == 100:
            assert min(epy, er) > 20


# ---------------------------------------------------------------------------
# 3. Noisy version
def section3():
    print("== 3. Noisy h=2 example: outcomes with success probability 0.9 / 0.1 at +/- positions ==")
    rng = np.random.default_rng(20261214)
    ps = math.log(2) - .5
    for m in (50, 200, 800):
        signs = np.array([float(v) * 2 for v in original(m)])          # -1, 0, +1
        prob = np.where(signs > 0, .9, np.where(signs < 0, .1, .5))
        rejections = 0
        runs = 200
        for _ in range(runs):
            y = (rng.random(len(signs)) < prob).astype(float)
            x = np.where(signs == 0, 0., y - .5)
            pe = np.cumsum((.5 * x - ps * x * x).reshape(-1, 2), axis=0).max(axis=0)
            p = math.exp(-min(pe.min(), 700.))
            rejections += p <= .05
        # conditional means: 0.4*sign, so every prefix of D_n is <= 0
        assert max(np.cumsum(.4 * signs)) <= 1e-12
        print(f"m={m}: rejections at alpha=0.05 in {rejections}/{runs} runs")


# ---------------------------------------------------------------------------
# 4. Pending factor
def snell(h, T, lam=.5, corrected=True):
    """Optimal stopped expectation of L_t (one-sided, sigma=+1) on the full tree in
    which fair bit i (X_i = +-1/2, conditional mean 0) is revealed at time i, one
    step after issue i is made (time i-1), but scored only at time i+h-1."""
    ps = math.log(2) - .5 if lam == .5 else -math.log(1 - lam) - lam
    bits = np.array(list(itertools.product((-.5, .5), repeat=T)))
    def value(t):                       # L_t on every path, shape (2^T,)
        n = max(t - h + 1, 0)
        s = bits[:, :n].sum(axis=1)
        q = ps * (bits[:, :n] ** 2).sum(axis=1)
        pend = sum(1 for i in range(1, T + 1) if i - 1 < t < i + h - 1)
        k = pend * (-math.log(1 - lam)) if corrected else 0.
        return np.exp((lam * s - q - k) / h)
    v = value(T + h - 1)
    for t in range(T + h - 2, -1, -1):
        known = min(t, T)                  # bits revealed by time t
        cont = v.reshape(2 ** known, -1).mean(axis=1).repeat(2 ** (T - known))
        v = np.maximum(value(t), cont)
    return v.mean()


def section4():
    print("== 4. Pending factor ==")
    d = (mp.log(2) - mp.mpf(1) / 2) / 4
    A = mp.mpf(1) / 4 - d
    print(f"two-point example: expected stopped value without K = {g((1 + mp.e ** (A / 2)) / 2)} (> 1)")
    for h, T in ((2, 10), (3, 9)):
        for lam in (.3, .5, .9):
            raw = snell(h, T, lam, corrected=False)
            cor = snell(h, T, lam, corrected=True)
            assert cor <= 1 + 1e-12 and raw > 1
            print(f"h={h} T={T} lambda={lam}: sup_tau E[L_tau] without K = {g(raw)}, with K = {g(cor)}")


# ---------------------------------------------------------------------------
# 5. Theorem 6 example
def section5():
    print("== 5. Exact variance proxy for intervals {1},{1,2},{2} with unit scales ==")
    R = np.array([[1, 0], [1, 1], [0, 1]], float)
    q = np.repeat((1 + 1 / math.sqrt(2)) ** 2, 2)
    w = 1 / np.sqrt(R @ q)
    assert np.allclose(R.T @ w, 1)                      # constraints active
    B = R * w[:, None]
    cov = (B * q) @ B.T
    assert np.allclose(np.diag(cov), 1)                  # unit conditional variances
    assert np.allclose([cov.sum(), (1 / w).sum(), q.sum()], 3 + 2 * math.sqrt(2))
    grid = np.linspace(1e-4, 1 - 1e-4, 200001)           # brute-force: w1=w3=1-w2
    brute = (2 / (1 - grid) + 1 / grid).min()
    assert abs(brute - (3 + 2 * math.sqrt(2))) < 1e-6
    print(f"C_* = {g(q.sum(), 8)} = 3+2*sqrt(2); equal weights give 6; brute force {g(brute, 8)}")


# ---------------------------------------------------------------------------
# 6. Inequality (9) on the block construction
def section6():
    print("== 6. Fixed-time bound (9): exact tails of the block construction ==")
    for h in (2, 5):
        for m in (10, 40, 160):
            N = m * h
            for alpha in (.1, .01):
                x = math.sqrt(2 * h * N * math.log(2 / alpha))
                # W = h * (sum of m fair signs); |W| >= x  <=>  |2k-m| >= x/h
                tail = sum(math.comb(m, k) for k in range(m + 1) if abs(2 * k - m) * h >= x - 1e-12) / 2 ** m
                assert tail <= alpha
                print(f"h={h} m={m} alpha={alpha}: exact tail {g(tail)}")


# ---------------------------------------------------------------------------
# 7. Residue profiles
def section7():
    print("== 7. Profile-sharp constant versus equal-weight pooling (h=2) ==")
    for ratio in (1, 3, 9, 100):
        v = np.array([ratio, 1.])
        print(f"variance ratio {ratio}:1  sum sqrt(V_k)/sqrt(h*V) = {g(np.sqrt(v).sum() / math.sqrt(2 * v.sum()), 4)}")


if __name__ == "__main__":
    section1()
    section2()
    section3()
    section4()
    section5()
    section6()
    section7()
    print("all assertions passed")
