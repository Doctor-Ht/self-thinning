"""Usage: python analyze_early.py [previous.csv]. Python 3, standard library only.
The fit is descriptive. Time points on a given trajectory are dependent.
Reported standard deviations are across replicate fits, not OLS standard errors.
"""
import csv
import math
import statistics as st
import sys
from pathlib import Path
from collections import defaultdict

folder = Path(__file__).resolve().parent
src = folder / (sys.argv[1] if len(sys.argv) > 1 else 'previous.csv')
data = defaultdict(lambda: defaultdict(list))
with src.open('r', encoding='utf-8-sig') as f:
    for raw in csv.DictReader(f):
        d = {k: float(v) for k,v in raw.items()}
        data[d['alpha']][d['time']].append(d)

def slope(s, x, y):
    xs = [math.log(d[x]) for d in s]
    ys = [math.log(d[y]) for d in s]
    xx, yy = st.mean(xs), st.mean(ys)
    return sum((a-xx)*(b-yy) for a,b in zip(xs,ys))/sum((a-xx)**2 for a in xs)

def output(name, rows):
    (src.parent/'early').mkdir(exist_ok=True)
    with (src.parent/'early'/name).open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

fits = []
curves = []
for alpha, times in sorted(data.items(),reverse=True):
    pool, individuals = [], defaultdict(list)
    seeds = None
    for t, rows in sorted(times.items()):
        ids = {d['seed'] for d in rows}
        assert len(rows)==len(ids) and (seeds is None or ids==seeds)
        seeds = ids
        n = sum(d['count'] for d in rows)
        b = sum(d['live_mass'] for d in rows)
        A = sum(d['L']**2 for d in rows)
        ell = t**(1/alpha)
        pool.append(dict(alpha=alpha, time=t, ell=ell, density=n/A, mean_mass=b/n,
                         stand_mass=b/A, mean_count=n/len(rows), runs=len(rows)))
        for d in rows:
            d['ell'] = ell
            individuals[d['seed']].append(d)
    curves.extend(pool)
    print('alpha',alpha, 'max balance error',max(d['balance_error'] for s in individuals.values() for d in s))
    for lo,hi in [(4,16),(8,32),(16,64),(4,64)]:
        def cut(s):
            return [d for d in s if lo*(1-1e-10)<=d['ell']<=hi*(1+1e-10)]
        z = cut(pool)
        assert len(z)>=3
        fits.append(dict(alpha=alpha,ell_min=lo,ell_max=hi,n_times=len(z),runs=len(seeds),
                         start_count=z[0]['mean_count'],end_count=z[-1]['mean_count']))
        for short,x,y in [('n_t','time','density'), ('m_t','time','mean_mass'), ('m_n','density','mean_mass')]:
            scores = [slope(cut(s),x,y) for s in individuals.values()]
            fits[-1][short] = slope(z,x,y)
            fits[-1][short+'_runs_mean'] = st.mean(scores)
            fits[-1][short+'_runs_sd'] = st.stdev(scores) if len(scores)>1 else 0
        print('%2d-%2d   K %.1f to %.1f    n/t=%.4f   m/t=%.4f   m/n=%.4f   run mean=%.4f   sd=%.4f'
              % (lo,hi,*(fits[-1][k] for k in ['start_count','end_count','n_t','m_t','m_n','m_n_runs_mean','m_n_runs_sd'])))
output('fits.csv',fits)
output('curves.csv',curves)
