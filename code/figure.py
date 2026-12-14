"""Draw Figure 1 from ../outputs/weather_path.csv and ../outputs/weather_summary.csv.
Needs numpy and matplotlib.  python figure.py  ->  ../figures/fig_weather.pdf"""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / 'outputs'
plt.rcParams.update({'font.size': 8.5, 'pdf.fonttype': 42, 'svg.hashsalt': 'lags',
                     'axes.spines.top': False, 'axes.spines.right': False})

path = list(csv.DictReader(open(OUT / 'weather_path.csv')))
t = np.array([int(r['index']) for r in path])
mean = np.array([float(r['mean']) for r in path])
pooled = np.array([float(r['pooled']) for r in path])
split = np.array([float(r['split']) for r in path])
summ = [r for r in csv.DictReader(open(OUT / 'weather_summary.csv')) if float(r['rho']) == 1.]

fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.4), gridspec_kw={'width_ratios': [1.45, 1]})
keep = t >= 60
a = ax[0]
a.fill_between(t[keep], (mean - split)[keep], (mean + split)[keep], color='#c9d6da', label='split: one interval per calendar stream, level 0.01 each')
a.fill_between(t[keep], (mean - pooled)[keep], (mean + pooled)[keep], color='#20444C', alpha=.55, label='pooled, open forecasts included')
a.plot(t[keep], mean[keep], color='#853551', lw=1, label='running mean score gain')
a.axhline(0, color='k', lw=.6)
a.set_ylim(-.12, .12)
a.set_xlabel('forecasts settled (London Heathrow, lead 5 days)')
a.set_ylabel('mean Brier gain, HCLR minus IDR')
a.set_title('(a) 95% anytime-valid intervals', loc='left', fontsize=9)
a.legend(frameon=False, fontsize=7, loc='upper center', bbox_to_anchor=(.5, -.2), ncol=1)

b = ax[1]
leads = np.arange(2, 6)
def med(key_p, key_s):
    return [100 * np.median([1 - float(r[key_p]) / float(r[key_s]) for r in summ if int(r['lead']) == h]) for h in leads]
b.plot(leads, med('end_pooled12', 'end_split'), 'o-', color='#853551', label='planned end, nothing open')
b.plot(leads, med('mon_pooled11', 'mon_split'), 's-', color='#20444C', label='monitoring, open forecasts known')
b.plot(leads, med('mon_pooled7', 'mon_split'), '^--', color='#7a8a8e', label='monitoring, open forecasts unknown')
b.axhline(0, color='k', lw=.6)
b.set_xticks(leads)
b.set_xlabel('lead time h (days)')
b.set_ylabel('median width reduction vs split (%)')
b.set_title('(b) 12 comparisons per lead', loc='left', fontsize=9)
b.legend(frameon=False, fontsize=7, loc='upper center', bbox_to_anchor=(.5, -.2), ncol=1)
fig.tight_layout()
(HERE.parent / 'figures').mkdir(exist_ok=True)
fig.savefig(HERE.parent / 'figures' / 'fig_weather.pdf', metadata={'CreationDate': None, 'ModDate': None, 'Creator': None, 'Producer': None})
print('wrote figures/fig_weather.pdf')
