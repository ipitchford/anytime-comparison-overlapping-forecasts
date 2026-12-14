"""Weather illustration: pooled versus split confidence sequences on archived
precipitation forecasts (Section 8 of the manuscript).

The 20 third-party input files are NOT redistributed. Obtain them first:
  python weather_replay.py --fetch DIR      # downloads, checks Git blob hashes
  python weather_replay.py --weather DIR    # uses an existing copy (hashes checked)
Outputs (rounded to 6 significant figures for byte-stable replays):
  ../outputs/weather_summary.csv   one row per comparison and prior scale rho
  ../outputs/weather_path.csv      running intervals for the comparison in Figure 1
  stdout                           medians quoted in the manuscript
Needs numpy and scipy. Single-threaded, a few seconds of CPU.

Conventions (see the manuscript, Section 8). Each file holds one airport and one
lead h in days. A row is the forecast for a valid date d; it is issued at d-h and
settles at d. Missing calendar dates are skipped issues. Residue class = date mod h.
Score difference x = (y-q)^2 - (y-p)^2 (Brier reward of p minus that of q), with
predictable half-range a = |p-q|. Three anytime-valid half-widths for the running
mean are computed at every settlement:
  split   : one normal-mixture CS per residue at level alpha/h, radii added;
  pooled  : the normal mixture of (11), inverted exactly with the actual pending
            forecasts (their a_i are known at issue);
  pooled7 : the bound from Theorem 6 that needs no pending values (threshold e/alpha).
At a planned end with nothing pending, 'pooled' reduces to the closed form (12).
"""
import sys
if sys.flags.optimize:
    raise SystemExit("Refusing to run with python -O: the assertions are part of the checks.")
import argparse, csv, hashlib, math, urllib.request
from datetime import date
from pathlib import Path
import numpy as np
from scipy.special import log_ndtr, logsumexp

HERE = Path(__file__).resolve().parent
BASE = ('https://raw.githubusercontent.com/yjchoe/ComparingForecasters/release/'
        'eprob/replication_material/precip_fcs/')
PAIRS = [('hclr', 'idr'), ('idr', 'hclr_noscale'), ('hclr', 'hclr_noscale')]
ALPHA = .05
RHOS = (.25, 1., 4.)


def g(x):
    return f"{float(x):.6g}"


def H(v, alpha, rho):
    """Normal-mixture radius on the sum scale, equation (12)."""
    v = np.asarray(v, float)
    return np.sqrt((rho + v) * (np.log1p(v / rho) + 2 * math.log(1 / alpha)))


def pooled_radius(A, P1, P2, h, rho, alpha=ALPHA):
    """Smallest b with  int N(0,1/rho)(dl) exp{(l b - |l| 2 P1 - l^2 (A+P2)/2)/h} = 1/alpha,
    vectorised over arrays A, P1, P2 (resolved sum of a^2, pending sums of a and a^2)."""
    tau = rho + (A + P2) / h
    target = math.log(1 / alpha)

    def logf(b):
        sp, sm = (b - 2 * P1) / h, (b + 2 * P1) / h
        terms = np.stack([sp ** 2 / (2 * tau) + log_ndtr(sp / np.sqrt(tau)),
                          sm ** 2 / (2 * tau) + log_ndtr(-sm / np.sqrt(tau))])
        return .5 * np.log(rho / tau) + logsumexp(terms, axis=0)

    lo = np.zeros_like(A)
    hi = h * H((A + P2) / h, alpha, rho) + 4 * P1 + 1.
    assert np.all(logf(hi) >= target)
    for _ in range(100):
        mid = (lo + hi) / 2
        up = logf(mid) >= target
        hi = np.where(up, mid, hi)
        lo = np.where(up, lo, mid)
    return hi


def load(root, name, git_blob, fetch):
    path = root / name
    if fetch:
        with urllib.request.urlopen(BASE + name, timeout=60) as r:
            raw = r.read()
    else:
        raw = path.read_bytes()
    assert hashlib.sha1(b'blob ' + str(len(raw)).encode() + b'\0' + raw).hexdigest() == git_blob, name
    if fetch:
        path.write_bytes(raw)
    rows = sorted(csv.DictReader(raw.decode('utf-8').splitlines()), key=lambda r: r['date'])
    return rows


def analyse(rows, h, p, q, rho):
    day = np.array([date.fromisoformat(r['date']).toordinal() for r in rows])
    assert np.all(np.diff(day) > 0)
    y = (np.array([float(r['obs']) for r in rows]) > 0).astype(float)
    fp, fq = (np.array([float(r['pop_' + k]) for r in rows]) for k in (p, q))
    assert np.all((0 <= fp) & (fp <= 1) & (0 <= fq) & (fq <= 1))
    x = (y - fq) ** 2 - (y - fp) ** 2
    a = np.abs(fp - fq)
    n = np.arange(1, len(x) + 1)
    mean = np.cumsum(x) / n
    A = np.cumsum(a ** 2)
    # pending at the settlement of row j: rows with date in (d_j, d_j + h)
    P1 = np.zeros(len(x)); P2 = np.zeros(len(x)); cnt = np.zeros(len(x), int)
    for j in range(len(x)):
        k = j + 1
        while k < len(x) and day[k] < day[j] + h:
            P1[j] += a[k]; P2[j] += a[k] ** 2; cnt[j] += 1; k += 1
    res = day % h
    Ak = np.zeros((h, len(x)))
    for r in range(h):
        Ak[r] = np.cumsum(np.where(res == r, a ** 2, 0.))
    split = H(Ak, ALPHA / h, rho).sum(axis=0) / n if h > 1 else H(A, ALPHA, rho) / n
    pooled = pooled_radius(A, P1, P2, h, rho) / n
    pooled7 = h * H(A / h, ALPHA / (math.e if h > 1 else 1), rho) / n
    closed_end = h * H(A[-1] / h, ALPHA, rho) / len(x)
    if h == 1:
        assert np.allclose(pooled, split, rtol=1e-9)
    return dict(day=day, mean=mean, split=split, pooled=pooled, pooled7=pooled7, cnt=cnt,
                closed_end=closed_end, Ak=Ak[:, -1], A=A[-1], n=len(x),
                missing=int(day[-1] - day[0] + 1 - len(x)))


def main():
    ap = argparse.ArgumentParser()
    grp = ap.add_mutually_exclusive_group(required=True)
    grp.add_argument('--weather'); grp.add_argument('--fetch')
    args = ap.parse_args()
    root = Path(args.weather or args.fetch)
    if args.fetch:
        root.mkdir(parents=True, exist_ok=True)
    with open(HERE.parent / 'data' / 'forecast-blobs.csv') as f:
        files = list(csv.DictReader(f))
    out, path_rows = [], []
    for fr in files:
        rows = load(root, fr['file'], fr['git_blob'], bool(args.fetch))
        airport, hs = fr['file'][:-4].split('_'); h = int(hs)
        for p, q in PAIRS:
            for rho in RHOS:
                r = analyse(rows, h, p, q, rho)
                full = np.where(r['cnt'] == h - 1)[0]
                j = full[-1]                     # last settlement with h-1 pending forecasts
                late = np.arange(len(r['mean'])) >= 99
                gain_t = 1 - r['pooled'][late] / r['split'][late]
                prof = np.sqrt(r['Ak']).sum() / math.sqrt(h * r['Ak'].sum())
                out.append(dict(airport=airport, lead=h, first=rows[0]['date'], last=rows[-1]['date'],
                                n=r['n'], missing=r['missing'], p=p, q=q, rho=rho,
                                mean=g(r['mean'][-1]), sumA=g(r['A']), profile_ratio=g(prof),
                                end_pooled12=g(r['closed_end']), end_split=g(r['split'][-1]),
                                mon_index=j + 1, mon_pooled11=g(r['pooled'][j]),
                                mon_pooled7=g(r['pooled7'][j]), mon_split=g(r['split'][j]),
                                median_gain_over_time=g(np.median(gain_t)),
                                excludes_zero_end=int(abs(r['mean'][-1]) > r['closed_end'])))
                if airport == 'London' and h == 5 and (p, q) == ('hclr', 'idr') and rho == 1.:
                    for t in range(len(r['mean'])):
                        path_rows.append(dict(index=t + 1, date=date.fromordinal(int(r['day'][t])).isoformat(),
                                              mean=g(r['mean'][t]), pooled=g(r['pooled'][t]),
                                              pooled7=g(r['pooled7'][t]), split=g(r['split'][t])))
    od = HERE.parent / 'outputs'
    with open(od / 'weather_summary.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    with open(od / 'weather_path.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(path_rows[0])); w.writeheader(); w.writerows(path_rows)

    def med(xs):
        return g(100 * np.median(xs))
    base = [o for o in out if o['rho'] == 1.]
    print('comparisons', len(base), 'records (one pair, rho=1)',
          sum(o['n'] for o in base if (o['p'], o['q']) == PAIRS[0]),
          'calendar gaps', sum(o['missing'] for o in base if (o['p'], o['q']) == PAIRS[0]))
    print('percent width reduction of pooled versus split (median over the 12 comparisons per lead), rho=1')
    print('lead planned_end monitoring_open_known monitoring_open_unknown over_time_open_known min_profile_ratio')
    for h in range(1, 6):
        rs = [o for o in base if o['lead'] == h]
        print(h, med([1 - float(o['end_pooled12']) / float(o['end_split']) for o in rs]),
              med([1 - float(o['mon_pooled11']) / float(o['mon_split']) for o in rs]),
              med([1 - float(o['mon_pooled7']) / float(o['mon_split']) for o in rs]),
              med([float(o['median_gain_over_time']) for o in rs]),
              g(min(float(o['profile_ratio']) for o in rs)))
    for rho in RHOS:
        rs = [o for o in out if o['rho'] == rho and o['lead'] > 1]
        print('rho', rho, 'delayed comparisons', len(rs),
              'median planned end', med([1 - float(o['end_pooled12']) / float(o['end_split']) for o in rs]),
              'median monitoring open known', med([1 - float(o['mon_pooled11']) / float(o['mon_split']) for o in rs]),
              'median monitoring open unknown', med([1 - float(o['mon_pooled7']) / float(o['mon_split']) for o in rs]),
              'intervals excluding zero at end', sum(o['excludes_zero_end'] for o in rs))
    ex = [(o['airport'], o['lead'], o['p'], o['q'], o['mean'], o['end_pooled12']) for o in base if o['excludes_zero_end']]
    print('rho=1 comparisons whose final interval excludes zero:', ex)
    lon = [o for o in base if o['airport'] == 'London' and o['lead'] == 5 and o['p'] == 'hclr' and o['q'] == 'idr'][0]
    print('London lead 5 hclr vs idr: mean', lon['mean'], 'end pooled', lon['end_pooled12'], 'end split', lon['end_split'],
          'monitoring pooled', lon['mon_pooled11'], 'monitoring split', lon['mon_split'])


if __name__ == '__main__':
    main()
