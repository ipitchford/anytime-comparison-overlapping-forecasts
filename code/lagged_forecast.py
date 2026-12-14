"""Pooled confidence sequence for a score advantage resolved h rounds after issue.

Input: a CSV column named x, one score difference per row, chronological,
on a complete fixed-lag schedule. For Brier reward advantage, x=(q-y)^2-(p-y)^2.
Choose lower and upper *before* observing the data. Defaults [-1,1] are safe
for Brier reward differences between probability forecasts of binary outcomes.
Positive x favours p. The target is the running average conditional expectation
at issue. The interval is simultaneous across times for that one comparison.
The e-process tests that every cumulative conditional advantage is nonpositive.
The issued forecast for row i may use outcomes through row i-h.

python lagged_forecast.py scores.csv --lag 3 > intervals.csv
python lagged_forecast.py --demo > demonstration.csv

Pure Python 3.10+. This implements the symmetric, equal-weight version of
Corollary 4 of the manuscript, with the tilts and prior weights of Theorem 5(a)
truncated to a finite grid (the unused prior mass is simply not spent, so the
intervals remain valid at every horizon), the full allowance for the h-1 open
forecasts, and a pooled running-mean predictor. Use the infinite grid of
Theorem 5(a) for the asymptotic statement. The schedule must be complete: one
row per issue, no skipped issues. Blank or malformed rows must be resolved
before using this calculation. Omitting an outcome because of its value is
invalid. For Brier comparisons with known |p-q| the normal-mixture bound in
weather_replay.py is usually much narrower.
"""
import argparse, csv, math, sys
from collections import deque

def intervals(values, h, lower=-1., upper=1., alpha=.05, terms=64):
    """Yield tuples of count, resolution time, mean, limits, log e and p."""
    c = upper - lower
    if not (isinstance(h, int) and h >= 1 and isinstance(terms, int) and terms >= 1
            and 0 < alpha < 1 and math.isfinite(c) and c > 0):
        raise ValueError("Use a positive integer lag and grid size, finite increasing bounds and 0 < alpha < 1")
    # Work in normalised units so that the score range length is one.
    midpoint = lower + c/2
    grid = []
    for j in range(1, terms+1):
        tilt = math.exp(-j/math.log(j+2))
        if tilt < 1e-100:
            break
        mass = math.log(2)*(1/math.log(j+1)-1/math.log(j+2))
        psi = -math.log1p(-tilt)-tilt
        if tilt < 1e-5:
            psi = tilt**2*(.5 + tilt/(3*(1-tilt)))  # upper bound by series
        pending = (h-1)*(-math.log1p(-tilt))
        grid.append((tilt,math.log(mass),psi,pending))
    log_threshold = math.log(2)-math.log(alpha)
    # Withhold the h-1 most recent past scores from the forecast-time centre.
    queue = deque()
    known = score_sum = variance = peak = 0.
    for n, x in enumerate(values, 1):
        if not lower <= x <= upper:
            raise ValueError(f"Row {n} lies outside fixed bounds or is missing")
        if n > h:
            known += queue.popleft()
            gamma = min(upper, max(lower, known/(n-h)))
        else:
            gamma = midpoint
        queue.append(x)
        score_sum += x
        variance += ((x-gamma)/c)**2
        radius = c  # The full score range always covers the target.
        logs = []
        for tilt, log_mass, psi, pending in grid:
            cost = psi*variance+pending
            radius = min(radius, c*((h*(log_threshold-log_mass)+cost)/(n*tilt)))
            logs.append(log_mass+(tilt*(score_sum/c)-cost)/h)
        high = max(logs)
        log_e = high+math.log(math.fsum(math.exp(y-high) for y in logs))
        peak = max(peak,log_e)
        mean = score_sum/n
        yield (n,n+h-1,mean,max(lower,mean-radius),min(upper,mean+radius),log_e,math.exp(-peak))

def read_scores(src):
    with open(src, newline='', encoding='utf-8-sig') as f:
        rows=csv.reader(f)
        header=next(rows,[])
        if header.count("x")!=1:
            raise ValueError('Expected exactly one column named x')
        idx=header.index("x")
        for row in rows:
            if len(row)!=len(header):
                raise ValueError("Missing or extra fields in CSV")
            yield float(row[idx])

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("csv",nargs="?")
    parser.add_argument("--lag",type=int)
    parser.add_argument("--lower",type=float,default=-1.)
    parser.add_argument("--upper",type=float,default=1.)
    parser.add_argument("--alpha",type=float,default=.05)
    parser.add_argument("--demo",action="store_true")
    args=parser.parse_args()
    if args.demo:
        m=20
        x=[0.,0.]+[-.5,.5]*m+[-.5,-.5]+[.5,-.5]*(3*m)
        stream=intervals(x,2,-.5,.5)
    else:
        if not args.csv or args.lag is None:
            parser.error("Give a CSV file and --lag, or choose --demo")
        stream=intervals(read_scores(args.csv),args.lag,args.lower,args.upper,args.alpha)
    out=csv.writer(sys.stdout)
    out.writerow(("n","time","mean","lower","upper","log_e_weak_null","p_weak_null"))
    out.writerows(stream)
