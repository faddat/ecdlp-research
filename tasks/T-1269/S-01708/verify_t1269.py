#!/usr/bin/env python3
"""T-1269 verifier (stdlib only). Recomputes complete EC trial replay and spectral witnesses."""
import json, math, statistics, random, sys, base64, lzma, os

def is_prime(n):
    if n<2:return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n==q:return True
        if n%q==0:return False
    d,s=n-1,0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if a%n==0:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True

def lam_std(S,r):
    s=len(S); mx=0.0
    for xi in range(1,r):
        re=im=0.0
        for a in S:
            th=2*math.pi*a*xi/r; re+=math.cos(th); im+=math.sin(th)
        v=abs(complex(re,im))/s
        if v>mx: mx=v
    return mx

def main():
    if os.path.exists('t1269_data_b64.txt'):
        B=json.loads(lzma.decompress(base64.b64decode(open('t1269_data_b64.txt','rb').read())))
    else:
        B={f:json.load(open(f)) for f in ('t1269_results.json','t1269_spectral_scan.json','t1269_sidon_lam.json','t1269_witnesses.json','t1269_ec_tables.json','t1269_ec_results.json','t1269_ec_mixing.json')}
    R=B['t1269_results.json']; scan=B['t1269_spectral_scan.json']; sid=B['t1269_sidon_lam.json']
    wits=B['t1269_witnesses.json']; E=B['t1269_ec_results.json']; M=B['t1269_ec_mixing.json']
    # Parseval proof is the algebraic identity below; check its arithmetic on all 3615 cells.
    for rec in scan:
        r,s,med,best,imp,lb=rec
        assert is_prime(r) and 101<=r<=10007 and s in (8,16,32)
        assert abs(lb*lb-(r-s)/(s*(r-1)))<1e-12
        assert best>=lb and abs(imp-(1-best/med))<1e-12 and best<=med
    # coverage: every prime in [101,10007] and all 3 s
    n=10007;sieve=bytearray(b'\x01')*(n+1);sieve[:2]=b'\0\0'
    for i in range(2,int(n**.5)+1):
        if sieve[i]:sieve[i*i:n+1:i]=b'\0'*(((n-i*i)//i)+1)
    pr=[i for i in range(101,n+1) if sieve[i]]
    assert len(scan)==len(pr)*3 and {x[0] for x in scan}==set(pr)
    # summary counts
    for s in (8,16,32):
        a=[x for x in scan if x[1]==s]
        assert R['spectral']['s_summary'][str(s)]['n_over_15pct']==sum(x[4]>=.15 for x in a)
        assert abs(R['spectral']['s_summary'][str(s)]['max_reduction_vs_median']-max(x[4] for x in a))<1e-15
    # exact stdlib DFT of 8 witness sets
    for w in wits:
        v=lam_std(w['S'],w['r']); assert abs(v-w['lam'])<1e-9,(w['r'],v,w['lam'])
        assert v>=w['lb'] and 1-v/w['median'] > .15
    # recompute Sidon stats from stored lambda file
    for s in (8,16,32):
        by={x[0]:x for x in scan if x[1]==s}; nf=0; over=0
        for r,x in by.items():
            k=f'{r},{s}'
            if k in sid:
                nf+=1; over+=1-x[0] if False else (1-sid[k]/x[2]>=.15)
        assert R['spectral']['sidon_summary'][str(s)]['n_found']==nf
        assert R['spectral']['sidon_summary'][str(s)]['n_over_15pct']==over
    # Replay all 1400 blind EC trials exactly (100 per m/s/table row, 14 rows)
    import t1269_ec_run as RR
    rr=0; ver=0
    for nm,dd0 in E.items():
        cv=RR.CURVES[nm]; p,a,b,r,P=cv['p'],cv['a'],cv['b'],cv['r'],cv['P']
        for sk,dd0b in dd0.items():
            s=int(sk)
            for kind in ('median','best'):
                d=dd0b[kind]; st=d['steps']; assert len(st)==100 and d['verified']==100
                assert abs(statistics.mean(st)-d['mean'])<1e-9
                if 'ci95' in d:
                    pass
                for i in range(100):
                    share=d['d_list'][i]
                    got,tr,ok=RR.one_trial(cv,d['S'],share,1000000+i*7+(0 if kind=='median' else 500000))
                    assert ok and got==st[i],(nm,sk,kind,i,got,st[i],ok)
                    rr+=1; ver+=ok
    print(json.dumps({'ok':True,'spectral_cells':len(scan),'witnesses_exact_dft':len(wits),
      'ec_trials_replayed':rr,'ec_verified':ver,'verdict':R['verdict']},separators=(',',':')).replace('"', '\"'))

if __name__=='__main__': main()
