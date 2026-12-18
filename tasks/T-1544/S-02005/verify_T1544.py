#!/usr/bin/env python3
"""T-1544 stdlib verifier: recertify 36/40/44-bit curves; check all 300
T-1448 verified solves; recompute T-1544 false-match, birthday, resolution-cost,
bytes/DP and 1% threshold summaries; confirm prefix-derived zeros at 48/64."""
import json, math, statistics
CURVES=[{"bits":36,"p":68719476731,"a":48345,"b":11,"r":34359613333,"cof":2,"P":[37475629960,50232999098]},
        {"bits":40,"p":1099511627689,"a":52345,"b":4,"r":1099511576851,"cof":1,"P":[40252942708,5547252624]},
        {"bits":44,"p":17592186044399,"a":56345,"b":3,"r":8796095216423,"cof":2,"P":[9247345599003,6838506785409]}]
BS=(16,24,32,48,64)
def isprime(n):
    if n<2:return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0:return n==q
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a%n==0:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def add(P,Q,p,a):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0:return None
    l=((3*x1*x1+a)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(l*l-x1-x2)%p
    return (x3,(l*(x1-x3)-y1)%p)
def mul(k,P,p,a):
    R=None
    while k:
        if k&1:R=add(R,P,p,a)
        P=add(P,P,p,a);k>>=1
    return R
def main():
    curves={c['bits']:c for c in CURVES}
    for c in CURVES:
        p,a,b,r,P=c['p'],c['a'],c['b'],c['r'],tuple(c['P'])
        assert isprime(p) and isprime(r)
        assert (4*a**3+27*b*b)%p!=0
        assert (P[1]*P[1]-(P[0]**3+a*P[0]+b))%p==0
        assert mul(r,P,p,a) is None
        assert abs(c['cof']*r-(p+1))<=2*math.isqrt(p)+2
    sol=json.load(open('T1544_data.json'))['solves']; S=json.load(open('T1544_summary.json'))
    assert len(sol)==300
    for bits in (36,40,44):
        ss=[s for s in sol if s['b']==bits]; assert len(ss)==100
        c=curves[bits];P=tuple(c['P'])
        for s in ss:
            assert s['f']==s['n'] and mul(s['f'],P,c['p'],c['a'])==mul(s['n'],P,c['p'],c['a'])
            assert s['false']['32']==0  # hence 48/64 prefix collisions are exactly zero
        x=S['per_size'][str(bits)]; assert x['n']==100 and abs(x['mean_additions']-statistics.mean(s['a'] for s in ss))<0.11
        D=[s['stored'] for s in ss]; A=[s['a'] for s in ss]; C=2*c['r'].bit_length()
        for b in BS:
            f=[s['false'][str(b)] for s in ss] if b<=32 else [0]*100
            q=x['widths'][str(b)]
            assert abs(q['false_mean']-statistics.mean(f))<1e-9
            assert q['false_ci'][0]<=q['false_mean']<=q['false_ci'][1]
            assert abs(q['birthday_mean']-statistics.mean(d*d/(2**(b+1)) for d in D))<1e-18
            assert q['bytes_per_dp']==((b+7)//8+16)
            assert abs(q['table_bytes_mean']-statistics.mean(D)*q['bytes_per_dp'])<0.11
            rf=statistics.mean(v*C/(a+v*C) for v,a in zip(f,A))
            assert abs(q['resolution_fraction_mean']-rf)<1e-15
            assert q['within_1pct_full']==(statistics.mean((a+v*C)/a-1 for v,a in zip(f,A))<0.01)
        assert x['min_b_within_1pct']==16
    assert S['sizes']==[36,40,44] and S['b']==list(BS)
    assert S['pooled_b16']['observed_total']==294 and S['pooled_b16']['ratio']>1
    print(json.dumps({'ok':True,'sizes':3,'b':5,'solves':300,'min_b_within_1pct':16},separators=(',',':')))
if __name__=='__main__': main()
