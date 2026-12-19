#!/usr/bin/env python3
"""Stdlib verifier for T-1754. Recomputes lag rates per J from raw counts
(20M additions per J) and fits excess(J)=lag2_rate-1/(2J) to c/J^2, c/J,
and saturation a+b/J^2 models with R^2; bootstrap CI for c over runs."""
import json, math, random, statistics
_d=json.load(open('data1754_ship.json'))
data=[dict(zip(_d['header'],row)) for row in _d['rows']]
assert len(data)==280
Js=(8,16,24,32,48,64,96)
rates={}
for J in Js:
    rs=[r for r in data if r['J']==J]
    assert len(rs)==40
    adds=sum(r['additions'] for r in rs)
    assert adds>=200000
    rates[J]={'additions':adds,
        'lag2':sum(r['cyc2'] for r in rs),'lag3':sum(r['cyc3'] for r in rs),
        'lag4':sum(r['cyc4'] for r in rs),
        'lag2_rate':sum(r['cyc2'] for r in rs)/adds,
        'excess':sum(r['cyc2'] for r in rs)/adds-1/(2*J)}
def fit_origin(xs,ys):
    c=sum(x*y for x,y in zip(xs,ys))/sum(x*x for x in xs)
    ss_res=sum((y-c*x)**2 for x,y in zip(xs,ys))
    ss_tot=sum((y-statistics.mean(ys))**2 for y in ys)
    return c,1-ss_res/ss_tot
def fit_affine(xs,ys):
    n=len(xs); mx=statistics.mean(xs); my=statistics.mean(ys)
    b=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
    a=my-b*mx
    ss_res=sum((y-(a+b*x))**2 for x,y in zip(xs,ys))
    ss_tot=sum((y-my)**2 for y in ys)
    return a,b,1-ss_res/ss_tot
ys=[rates[J]['excess'] for J in Js]
c2,r2_2=fit_origin([1/J**2 for J in Js],ys)
c1,r2_1=fit_origin([1/J for J in Js],ys)
a,b,r2_sat=fit_affine([1/J**2 for J in Js],ys)
# log-log slope over J>=16
lx=[math.log(J) for J in Js if J>=16]; ly=[math.log(rates[J]['excess']) for J in Js if J>=16]
slope=fit_affine(lx,ly)[1]
rng=random.Random(1754)
cs=[]
for _ in range(2000):
    ys_b=[]
    for J in Js:
        rs=[r for r in data if r['J']==J]
        samp=[rs[rng.randrange(len(rs))] for _ in rs]
        adds=sum(r['additions'] for r in samp)
        ys_b.append(sum(r['cyc2'] for r in samp)/adds-1/(2*J))
    cs.append(fit_origin([1/J**2 for J in Js],ys_b)[0])
cs.sort()
out={'rates':{str(J):{k:(round(v,6) if isinstance(v,float) else v) for k,v in rates[J].items()} for J in Js},
 'fit_c_over_J2':{'c':round(c2,3),'R2':round(r2_2,4),'c_ci95':[round(cs[50],3),round(cs[1949],3)]},
 'fit_c_over_J':{'c':round(c1,4),'R2':round(r2_1,4)},
 'fit_saturation_a_plus_b_over_J2':{'a':round(a,6),'b':round(b,3),'R2':round(r2_sat,4)},
 'loglog_slope_Jge16':round(slope,3),
 'excess_over_baseline_J64':round(rates[64]['excess']/(1/128),3),
 'excess_over_baseline_J96':round(rates[96]['excess']/(1/192),3)}
print(json.dumps(out,indent=1,sort_keys=True))
