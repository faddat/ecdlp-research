#!/usr/bin/env python3
"""T-1666: Amortization law: additions per solve vs m (shared-table BSGS, Kuhn-Struik)."""
import json, random, sys, math, hashlib

try:
    import gmpy2
    def is_prime(n): return bool(gmpy2.is_prime(n))
except ImportError:
    def is_prime(n):
        if n < 2: return False
        for p in (2,3,5,7,11,13,17,19,23,29,31,37):
            if n % p == 0: return n == p
        d, s = n-1, 0
        while d % 2 == 0: d //= 2; s += 1
        for a in (2,3,5,7,11,13,17,19,23,29,31,37):
            x = pow(a, d, n)
            if x in (1, n-1): continue
            for _ in range(s-1):
                x = x*x % n
                if x == n-1: break
            else: return False
        return True

class Curve:
    __slots__=('p','b','r')
    def __init__(self,p,b,r): self.p=p; self.b=b; self.r=r

def gen_curve(bits, seed):
    rng = random.Random(seed)
    while True:
        r = rng.getrandbits(bits) | (1 << (bits-1)) | 1
        if not is_prime(r): continue
        c = 2*rng.getrandbits(max(2, bits//4)) + 2   # even cofactor >= 2
        p = c*r - 1
        if p.bit_length() < bits or p % 3 != 2 or not is_prime(p): continue
        b = rng.randrange(2, p-1)
        # supersingular: #E(F_p) = p+1 = c*r
        n = p + 1
        assert n % r == 0
        # order-r generator
        R = None
        for _ in range(200):
            x = rng.randrange(2, p-1)
            rhs = (x*x % p * x + b) % p
            if pow(rhs, (p-1)//2, p) != 1: continue   # no point, skip
            y = pow(rhs, (p+1)//4, p)
            if y*y % p != rhs: continue
            R = (x, y); break
        if R is None: continue
        co = n // r
        P = mul(R, co, p, b)
        if P is None: continue
        assert mul(P, r, p, b) is None
        return Curve(p,b,r), P

def add(A,Bn,p,b):
    if A is None: return Bn
    if Bn is None: return A
    x1,y1=A; x2,y2=Bn
    if x1==x2 and (y1+y2)%p==0: return None
    if A==Bn:
        lam = (3*x1*x1) * pow(2*y1, -1, p) % p
    else:
        lam = (y2-y1) * pow(x2-x1, -1, p) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1-x3) - y1) % p)

def mul(P,k,p,b):
    R=None; Q=P
    while k:
        if k&1: R=add(R,Q,p,b)
        Q=add(Q,Q,p,b); k>>=1
    return R

def build_table(P,B,p,b,inv_chunk=4096):
    """Baby steps jP, j=0..B-1. Batch inversion. Returns dict x->j."""
    xs=[0]*B; ys=[None]*B
    xs[0]=None; ys[0]=None  # identity
    if B>1:
        cur=P
        for j in range(1,B):
            xs[j]=cur[0]; ys[j]=cur[1]
            cur=add(cur,P,p,b)
    # no batch inversion since chain is sequential; done
    d={}
    for j in range(1,B): d.setdefault(xs[j], j)
    return d

def batch_chain(P,B,p,b,chunk=2048):
    """Return list of (x,j) for j=1..B-1 using batch inversion (Montgomery)."""
    out=[]
    cur=P
    j=1
    while j<B:
        n=min(chunk, B-j)
        prods=[1]*(n+1); prods[0]=1
        pts=[]
        c2=cur
        for i in range(n):
            pts.append(c2)
            prods[i+1]=prods[i]*c2[0]%p
            c2=add(c2,P,p,b)
        inv=pow(prods[n],-1,p)
        for i in range(n-1,-1,-1):
            xinv=prods[i]*inv%p
            inv=inv*pts[i][0]%p
            out.append((pts[i][0], j+i))
        cur=c2; j+=n
    return out

def solve_session(curve, P, targets, m, counter):
    """Shared-table BSGS for first m targets. Returns (aps_additions, ks_found)."""
    p,b,r = curve.p, curve.b, curve.r
    B = max(2, int(round(math.sqrt(m*r/2))))
    counter[0]+=0
    # build table
    entries = batch_chain(P,B,p,b)
    counter[0]+= B-1 + max(0,(B-1))  # chain additions (batch inversions not counted as additions)
    d={}
    for x,j in entries: d.setdefault(x,j)
    Bneg = neg(add(P,P,p,b), p)  # not used
    # giant step point: -B*P
    BP = mul(P,B,p,b); nBP=(BP[0], (-BP[1])%p)
    addcount_used=[0]
    ks=[]
    for i in range(m):
        Q=targets[i]
        Y=Q; gi=0; found=False
        maxg = r//B + 2
        while gi<=maxg:
            j=d.get(Y[0])
            addcount_used[0]+=1
            if j is not None:
                k=(gi*B+j)%r
                if mul(P,k,p,b)==Q:
                    ks.append(k); found=True; break
            Y=add(Y,nBP,p,b); counter[0]+=1; gi+=1
        if not found: ks.append(None)
    return ks

def neg(A,p): return None if A is None else (A[0],(-A[1])%p)

def run(bits, nsessions, ms, seed0):
    res={}   # m -> list of per-session aps
    for m in ms: res[m]=[]
    verif_ok=True; fails=0
    for s in range(nsessions):
        seed=seed0+s
        curve,P = gen_curve(bits, seed*1000003+7)
        rng=random.Random(seed*7919+13)
        Ks=[rng.randrange(1,curve.r) for _ in range(32)]
        targets=[mul(P,k,curve.p,curve.b) for k in Ks]
        for m in ms:
            counter=[0]
            ks=solve_session(curve,P,targets,m,counter)
            ok=all(ks[i]==Ks[i] for i in range(m))
            if not ok:
                verif_ok=False; fails+=1
            res[m].append(counter[0]/m)
        print(f"  session {s+1}/{nsessions} done", flush=True)
    return res, verif_ok, fails

def main():
    bits=int(sys.argv[1]); nsessions=int(sys.argv[2]); seed0=int(sys.argv[3]); outfile=sys.argv[4]
    ms=[1,2,4,8,16,32]
    res, ok, fails = run(bits,nsessions,ms,seed0)
    json.dump({"bits":bits,"seed0":seed0,"nsessions":nsessions,"res":res,"verif_ok":ok,"fails":fails}, open(outfile,"w"))
    print("done", bits, "verif_ok", ok, "fails", fails)

if __name__=="__main__":
    main()
