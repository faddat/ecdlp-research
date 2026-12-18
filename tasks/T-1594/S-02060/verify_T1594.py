#!/usr/bin/env python3
"""Deterministic stdlib verifier for T-1594. Recomputes the exact character-sum
point count for every p<=2000, p=1 mod3, b in 1..p-1; compares every per-p
count and every prime-order row to the shipped compressed enumeration; checks
the T-1576 prediction Legendre(b)=-1 for all prime-order rows."""
import base64,gzip,hashlib,json

def isprime(n):
    if n<2:return False
    if n%2==0:return n==2
    d=3
    while d*d<=n:
        if n%d==0:return False
        d+=2
    return True

def enumerate_exact():
    per=[]; rows=[]; all_curves=0; all_prime=0; nonsq=0
    for p in range(5,2001):
        if p%3!=1 or not isprime(p): continue
        chi=[-1]*p; chi[0]=0
        for y in range(1,p): chi[(y*y)%p]=1
        cnt=[0]*p
        for x in range(p): cnt[(x*x%p)*x%p]+=1
        us=[u for u in range(p) if cnt[u]]
        nprime=0; nn=0
        for b in range(1,p):
            s=0
            for u in us:
                j=u+b
                if j>=p:j-=p
                s+=cnt[u]*chi[j]
            N=p+1+s
            if N>3 and isprime(N):
                nprime+=1
                leg=chi[b]
                if leg==-1: nn+=1
                rows.append([p,b,N,leg])
        all_curves+=p-1; all_prime+=nprime; nonsq+=nn
        per.append([p,p-1,nprime])
    return {"limit":2000,"p_eq":1,"all_curves":all_curves,
            "prime_order_curves":all_prime,"prime_order_nonsquare_b":nonsq,
            "square_b_prime_order_exceptions":[r for r in rows if r[3]!=-1],
            "per_p":[["p","curves","prime_order_curves"]]+per,
            "rows":[["p","b","N","legendre_b"]]+rows}

def main():
    s=json.load(open('T1594_summary.json'))
    enc=open('T1594_exact.json.gz.b64').read().strip()
    assert hashlib.sha256(enc.encode()).hexdigest()==s['gzip_b64_sha256']
    raw=gzip.decompress(base64.b64decode(enc))
    assert hashlib.sha256(raw).hexdigest()==s['json_sha256']
    D=json.loads(raw)
    R=enumerate_exact()
    assert D==R, 'recomputed exact enumeration differs'
    assert D['all_curves']==sum(r[1] for r in D['per_p'][1:])==137712
    assert D['prime_order_curves']==len(D['rows'])-1==17325
    assert D['prime_order_nonsquare_b']==17325
    assert D['square_b_prime_order_exceptions']==[]
    assert all(row[3]==-1 for row in D['rows'][1:])
    # second, brute-force check of the character-sum count on small p values
    for p in (7,13,19):
        for b in (1,p-1):
            brute=1
            for x in range(p):
                rhs=(x*x%p)*x%p+b
                rhs%=p
                for y in range(p):
                    if (y*y)%p==rhs: brute+=1
            match=next(r for r in D['rows'] if r[0]==p and r[1]==b)[2] if any(r[0]==p and r[1]==b for r in D['rows']) else None
            # compute by the sum formula for p,b (not only prime rows)
            q=sum(1+ (0 if (v:=((x*x%p)*x%p+b)%p)==0 else (1 if pow(v,(p-1)//2,p)==1 else -1)) for x in range(p))+1
            assert q==brute
    print(json.dumps({'ok':True,'all_curves':D['all_curves'],'prime_order_curves':len(D['rows'])-1,'nonsquare':D['prime_order_nonsquare_b'],'exceptions':0}))

if __name__=='__main__': main()
