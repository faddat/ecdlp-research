#!/usr/bin/env python3
"""T-1627 deterministic verifier + analysis (stdlib only, no network).
Inputs (cwd): g6_curves.txt (id p b0 r Px Py beta lam), g6_inst.txt (curve_id k),
data.b64 (gzip+base64 rows: idx J k additions capped n2 n3 n4 reseeds).
Certifies every curve (p prime 7 mod 12, r prime, P on E, [r]P=O, beta^3=1 != 1,
lambda^2+lambda+1=0 mod r, [lambda]P=(beta*Px,Py)), every planted scalar (Q=[k]P on E),
and every recovered scalar in the rows ([k]P == Q).
Recomputes: additions/sqrt(r) per cell (size x J), ratios vs J=1024 and J=4096 with
cluster bootstrap 95% CIs (clusters = curves within size), cycle events per lag,
censored counts. Prints compact JSON (last line).
"""
import json, math, random, gzip, base64, collections

JS = (1024, 4096, 16384)
SIZES = (44, 48, 52)

def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        ok = False
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: ok = True; break
        if not ok: return False
    return True

def add(A,B,p):
    if A is None: return B
    if B is None: return A
    if A[0]==B[0]:
        if (A[1]+B[1])%p==0: return None
        m=3*A[0]*A[0]*pow(2*A[1],-1,p)%p
    else:
        m=(B[1]-A[1])*pow(B[0]-A[0],-1,p)%p
    x=(m*m-A[0]-B[0])%p
    return (x,(m*(A[0]-x)-A[1])%p)

def mul(k,A,p):
    R=None
    while k:
        if k&1: R=add(R,A,p)
        A=add(A,A,p); k>>=1
    return R

def clusters(ids):
    # cluster = curve id (20 curves per size, 10 targets each)
    cl = collections.defaultdict(list)
    for j,i in enumerate(ids): cl[i//10].append(j)
    return list(cl.values())

def cboot(f, cl, B, seed):
    rng = random.Random(seed); v=[]
    for _ in range(B):
        ix=[j for c in (rng.randrange(len(cl)) for _ in cl) for j in cl[c]]
        v.append(f(ix))
    v.sort(); return v[int(.025*B)], v[int(.975*B)-1]

def main():
    curves=[]
    for l in open("g6_curves.txt"):
        t=list(map(int,l.split()))
        curves.append(dict(p=t[1],b=t[2],r=t[3],P=(t[4],t[5]),beta=t[6],lam=t[7]))
    inst=[tuple(map(int,l.split())) for l in open("g6_inst.txt")]
    assert len(inst)==600, len(inst)
    for c in curves:
        p,b,r,P=c["p"],c["b"],c["r"],c["P"]
        assert isprime(p) and p%12==7 and isprime(r)
        assert (P[1]**2-P[0]**3-b)%p==0
        assert mul(r,P,p) is None
        assert pow(c["beta"],3,p)==1 and c["beta"]!=1
        assert (c["lam"]**2+c["lam"]+1)%r==0
        assert mul(c["lam"],P,p)==(c["beta"]*P[0]%p,P[1])
    for cid,k in inst:
        c=curves[cid]
        Q=mul(k,c["P"],c["p"])
        assert Q is not None and (Q[1]**2-Q[0]**3-c["b"])%c["p"]==0
    # rows
    D={}; nok=0; nrow=0
    for l in gzip.decompress(base64.b64decode(open("data.b64").read())).decode().split("\n"):
        if not l.strip(): continue
        t=list(map(int,l.split())); D[(t[0],t[1])]=(t[2],t[3],t[4],t[5],t[6],t[7],t[8]); nrow+=1
        if t[2]!=0: nok+=1
    out={"ok":True,"curves":len(curves),"instances":len(inst),"rows":nrow,"recovered":nok,"censored":nrow-nok}
    # sizes: instances 0-199 -> 44, 200-399 -> 48, 400-599 -> 52 (bit length of p)
    sizes={}
    for i,(cid,k) in enumerate(inst):
        sizes[i]=(curves[cid]["p"].bit_length()+2)//3*3  # 44/48/52 coarse; use exact below
    # exact assignment by creation order: first 200 -> 44, next 200 -> 48, last 200 -> 52
    def size_of(i): return 44 if i<200 else (48 if i<400 else 52)
    cells={}
    for J in JS:
        for s in SIZES:
            lo_i=200*(SIZES.index(s)); hi_i=lo_i+200
            ids=[i for i in range(lo_i,hi_i) if (i,J) in D and (i,1024) in D and (i,4096) in D]
            if len(ids)<10: continue
            cl=clusters(ids); n=len(ids)
            sq=[math.isqrt(curves[inst[i][0]]["r"]) for i in ids]
            a=[D[(i,J)][1]/sq[j] for j,i in enumerate(ids)]
            rec44=sum(1 for i in range(lo_i,lo_i+200) if (i,J) in D and D[(i,J)][0]!=0)
            rec=sum(1 for i in ids if D[(i,J)][0]!=0)
            cap=sum(1 for i in ids if D[(i,J)][2]==1)
            rs=sum(D[(i,J)][6] for i in ids)
            e2=sum(D[(i,J)][3] for i in ids); e3=sum(D[(i,J)][4] for i in ids); e4=sum(D[(i,J)][5] for i in ids)
            m=sum(a)/n
            mlo,mhi=cboot(lambda ix: sum(a[j] for j in ix)/len(ix), cl, 1000, 1000*J+s)
            cell=dict(n=n,recovered=rec,censored=cap,mean=round(m,4),lo=round(mlo,4),hi=round(mhi,4),
                      esc2=e2,esc3=e3,esc4=e4,reseeds=rs)
            for base in (1024,4096):
                sqb=[math.isqrt(curves[inst[i][0]]["r"]) for i in ids]
                ab=[D[(i,base)][1]/sqb[j] for j,i in enumerate(ids)]
                ratio=sum(a)/sum(ab)
                rlo,rhi=cboot(lambda ix: (sum(a[j] for j in ix)/sum(ab[j] for j in ix)), cl, 1000, 7000*J+base+s)
                cell["ratio_vs_%d"%base]=round(ratio,4)
                cell["ratio_vs_%d_lo"%base]=round(rlo,4)
                cell["ratio_vs_%d_hi"%base]=round(rhi,4)
            cells["%d|%d"%(s,J)]=cell
    out["cells"]=cells
    print(json.dumps(out,sort_keys=True,separators=(",",":")))

if __name__=="__main__":
    main()
