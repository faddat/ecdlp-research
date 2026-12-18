#!/usr/bin/env python3
"""T-1637 verifier + analysis (stdlib only).  curves.txt is the 60-curve
T-1565 family; indices 200..399 are the 20 44-bit curves (10 targets each).
data.b64 rows: arm idx additions escapes restarts dpcount badcoll found ev2 ev3 ev4.
Re-certifies all curves, rechecks all planted scalars, reruns every bootstrap
with the fixed seeds, and asserts the recomputed values equal results.json."""
import json, math, random, gzip, base64, collections

def isprime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        m=3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else: m=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(m*m-P[0]-Q[0])%p
    return (x,(m*(P[0]-x)-P[1])%p)

def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R

def main():
    curves=[]
    for l in open('curves.txt'):
        t=list(map(int,l.split())); curves.append(dict(id=t[0],p=t[1],b=t[2],r=t[3],P=(t[4],t[5]),beta=t[6],lam=t[7]))
    inst=[tuple(map(int,l.split())) for l in open('inst.txt')]; assert len(inst)==600
    assert len(curves)==60
    for c in curves:
        p,r,P=c['p'],c['r'],c['P']
        assert c['id']<60 and isprime(p) and isprime(r) and p%12==7
        assert (P[1]*P[1]-P[0]**3-c['b'])%p==0 and mul(r,P,p) is None
        assert pow(c['beta'],3,p)==1 and c['beta']!=1 and (c['lam']**2+c['lam']+1)%r==0
        assert mul(c['lam'],P,p)==(c['beta']*P[0]%p,P[1])
    ids=list(range(200,400)); assert len(ids)==200
    for i in ids:
        ci,k=inst[i]; c=curves[ci]; assert 0<k<c['r']; Q=mul(k,c['P'],c['p'])
        assert Q is not None and (Q[1]*Q[1]-Q[0]**3-c['b'])%c['p']==0
    D={e:{} for e in (1,2,3,4)}; nrow=0
    dec=gzip.decompress(base64.b64decode(open('data.b64').read())).decode().splitlines()
    for l in dec:
        t=list(map(int,l.split())); assert len(t)==11
        e,i=t[0],t[1]; nrow+=1
        assert e in D and i not in D[e]
        D[e][i]={'add':t[2],'esc':t[3],'res':t[4],'dp':t[5],'bad':t[6],'found':t[7],'ev':{2:t[8],3:t[9],4:t[10]}}
    assert nrow==800 and all(set(D[e])==set(ids) for e in D)
    recovered=0
    for e in D:
        for i in ids:
            v=D[e][i]; k=inst[i][1]; c=curves[inst[i][0]]
            assert v['found']==k and v['bad']==0,(e,i,v['found'],k)
            assert mul(v['found'],c['P'],c['p'])==mul(k,c['P'],c['p'])
            recovered+=1
    assert recovered==800

    groups=collections.defaultdict(list)
    for j,i in enumerate(ids): groups[inst[i][0]].append(j)
    cl=list(groups.values()); assert len(cl)==20 and all(len(x)==10 for x in cl)
    sq={i:math.sqrt(curves[inst[i][0]]['r']/6.0) for i in ids}
    def cboot(f,B,seed):
        rng=random.Random(seed); v=[]
        for _ in range(B):
            ix=[j for c in (rng.randrange(len(cl)) for _ in cl) for j in cl[c]]
            v.append(f(ix))
        v.sort(); return v[int(.025*B)],v[int(.975*B)-1]
    A={e:[D[e][i]['add']/sq[i] for i in ids] for e in D}
    B={e:[D[e][i]['add'] for i in ids] for e in D}
    arms={}
    for e in (1,2,3,4):
        m=sum(A[e])/200.0; lo,hi=cboot(lambda ix:sum(A[e][j] for j in ix)/len(ix),1000,3*44+e)
        ratio=1.0 if e==2 else sum(B[e])/sum(B[2])
        if e==2: rlo=rhi=1.0
        else: rlo,rhi=cboot(lambda ix:sum(B[e][j] for j in ix)/sum(B[2][j] for j in ix),1000,5*44+e)
        cyc={}
        for lag in (2,3,4):
            ev=[D[e][i]['ev'][lag] for i in ids]
            p=1e5*sum(ev)/sum(B[e])
            l,h=cboot(lambda ix:1e5*sum(ev[j] for j in ix)/sum(B[e][j] for j in ix),300,7*44+e+lag)
            cyc[lag]=[round(p,3),round(l,3),round(h,3)]
        arms[str(e)]={'n':200,'curves':20,'mean':round(m,4),'lo':round(lo,4),'hi':round(hi,4),
                      'ratio_to_b':round(ratio,4),'rlo':round(rlo,4),'rhi':round(rhi,4),
                      'restarts_total':sum(D[e][i]['res'] for i in ids),
                      'restarts_per_solve':round(sum(D[e][i]['res'] for i in ids)/200.0,3),
                      'esc_per_1e5':round(1e5*sum(D[e][i]['esc'] for i in ids)/sum(B[e]),2),
                      'lag2':cyc[2],'lag3':cyc[3],'lag4':cyc[4]}
    out={'ok':True,'curves':len(curves),'used_curves':20,'instances':200,'rows':nrow,'recovered':recovered,'censored':0,'arms':arms}
    assert out==json.load(open('results.json')),'recomputed table differs from results.json'
    print(json.dumps(out,sort_keys=True,separators=(',',':')))

if __name__=='__main__': main()
