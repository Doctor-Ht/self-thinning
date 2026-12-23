"""Standard-library verification: pooled fits, live shares, and an independent
Poisson jump decomposition of the absorbing random-walk area."""
from pathlib import Path
from math import exp, expm1, log, fsum
from collections import defaultdict
from statistics import mean, stdev
import csv

root=Path(__file__).resolve().parent
def dump(filename, rows):
    with (root/filename).open('w',newline='',encoding='utf8') as fd:
        w=csv.DictWriter(fd,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def slope(rows,x,y):
    xs=[log(r[x]) for r in rows]
    ys=[log(r[y]) for r in rows]
    x0=mean(xs);y0=mean(ys)
    return fsum((a-x0)*(b-y0) for a,b in zip(xs,ys))/fsum((a-x0)**2 for a in xs)
def groupfit(rows):
    return dict(n_time=slope(rows,'time','density'),m_time=slope(rows,'time','mass'),
                m_n=slope(rows,'density','mass'),F_time=slope(rows,'time','F'))
allruns=defaultdict(lambda:defaultdict(list))
for name,d in [('previous',2),('plane256',2),('plane512',2),('line',1)]:
    with (root/(name+'.csv')).open() as fd:
        for r in csv.DictReader(fd):
            x={k:float(v) for k,v in r.items()}
            z=x['alpha'];b=x['bias'];t=x['time'];L=int(x['L'])
            assert x['balance_error']<1e-8
            assert abs(x['density']*L**d/x['count']-1)<1e-12
            allruns[d,z,b,L][x['seed']].append(dict(time=t,ell=t**(1/z),density=x['density'],
                 mass=x['mean_mass'],F=x['stand_mass']/t,count=x['count']))
curves=[];fits=[]
for (d,z,b,L),byseed in allruns.items():
    assert len(byseed)==16 and all(len(v)==33 for v in byseed.values())
    pool=[]
    for grp in zip(*byseed.values()):
        r=grp[0];den=mean(g['density'] for g in grp)
        assert all(g['time']==r['time'] and 0<=g['F']<=1+1e-9 for g in grp)
        F=mean(g['F'] for g in grp)
        pool.append(dict(d=d,z=z,bias=b,L=L,time=r['time'],ell=r['ell'],density=den,
                         mass=F*r['time']/den,F=F,F_sd=stdev(g['F'] for g in grp),count=den*L**d))
    curves.extend(pool)
    for lo,hi in ([(4,16),(8,32),(16,64)]+([(32,128),(64,256)] if d==1 else [])):
        def cut(rows):return [r for r in rows if lo-1e-7<=r['ell']<=hi+1e-7]
        g=cut(pool); assert len(g)==9
        fits0=[groupfit(cut(v))['m_n'] for v in byseed.values()]
        est=groupfit(g)
        fits.append(dict(d=d,z=z,bias=b,L=L,lo=lo,hi=hi,runs=16,target=-1-z/d,**est,
             fits_mean=mean(fits0),fits_sd=stdev(fits0),nend=g[-1]['count'],Fend=g[-1]['F'],Fend_sd=g[-1]['F_sd']))
        print('d%g z%g b%g L%d %d..%d    n/t=%.4f, m/n=%.4f, sd=%.4f   F=%.4f (%.4f)    K=%.2f'%
            (d,z,b,L,lo,hi,est['n_time'],est['m_n'],stdev(fits0),g[-1]['F'],g[-1]['F_sd'],g[-1]['count']))
dump('pooled.csv',curves);dump('fits.csv',fits)

# Conditional on k Poisson jumps of rate 2 by time t, each of the k+1 holding
# intervals has conditional mean t/(k+1). H_j = sum of visited positions weighted
# by probability of an unkilled path ending at j. This does not use resolvents.
def check_area(t):
    p=[0.,1.,0.];h=[0.,1.,0.];w=exp(-2*t)
    q=U=weight=0.
    for k in range(int(2*t+16*(2*t)**.5+70)):
        q+=w*fsum(p);U+=w*fsum(h)*t/(k+1);weight+=w
        w*=2*t/(k+1)
        p.append(0.);h.append(0.)
        pn=[0.]+[.5*(p[j-1]+p[j+1]) for j in range(1,len(p)-1)]+[0.]
        hn=[0.]+[.5*(h[j-1]+h[j+1])+j*pn[j] for j in range(1,len(h)-1)]+[0.]
        p,h=pn,hn
    exact=.75*t-expm1(-4*t)/16
    assert abs(weight-1)<2e-13 and abs(U-exact)/t<2e-13
    return dict(t=t,survival=q,U_steps=U,U_formula=exact,F=U/t,err=abs(U-exact)/t,mass=U/q)
checks=[check_area(t) for t in [.01,.05,.1,.25,.5,1,2,4,8,16,32,64,128,256]]
print('one-dimensional independent area checks:',len(checks),'max normalised error',max(r['err'] for r in checks))
dump('voter_check.csv',checks)
