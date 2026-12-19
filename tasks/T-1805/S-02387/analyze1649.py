#!/usr/bin/env python3
"""T-1649 analysis: period-2 cycle-entry rates for negation vs order-6 walks.
stdlib only. Reads t1649res_<walk>_<J>.jsonl and curves_44.txt; recomputes
certificates, bindings, all k, per-cell lag-2 counts and rates, ratio verdicts
with instance-level cluster bootstrap, and prints a final JSON line.
"""
import json, math, os, random, sys

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n-1; s = 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def make_add(p):
    def add(A,B):
        if A is None: return B
        if B is None: return A
        x1,y1=A; x2,y2=B
        if x1==x2:
            if (y1+y2)%p==0: return None
            l=(3*x1*x1)*pow(2*y1,p-2,p)%p
        else:
            l=(y2-y1)*pow(x2-x1,p-2,p)%p
        x3=(l*l-x1-x2)%p
        return (x3,(l*(x1-x3)-y1)%p)
    return add

def mul(add, k, A):
    R=None
    while k:
        if k&1: R=add(R,A)
        A=add(A,A); k>>=1
    return R

def load_curves(path):
    curves = []; cur=None; qs=[]
    for line in open(path):
        if line.startswith('C'):
            if cur is not None: curves.append((cur, qs))
            parts=line.split()
            cur=dict(p=int(parts[1]), b=int(parts[2]), r=int(parts[3]),
                     P=(int(parts[4]),int(parts[5])), lam=int(parts[6]),
                     lam2=int(parts[7]), om=int(parts[8]), ninst=int(parts[9]))
            qs=[]
        elif line.startswith('Q'):
            parts=line.split(); qs.append((int(parts[1]),int(parts[2])))
    if cur is not None: curves.append((cur, qs))
    return curves

def main():
    d = os.path.dirname(os.path.abspath(__file__))
    RNG = random.Random(20261219)
    S = {"cells":{}, "all_ok":True}
    curves = load_curves(os.path.join(d, "curves_44.txt"))
    # certificates
    for cur, qs in curves:
        p=cur['p']; P=cur['P']; add=make_add(p)
        ok = (is_prime(p) and is_prime(cur['r'])
              and (P[1]**2 - P[0]**3 - cur['b']) % p == 0
              and mul(add, cur['r'], P) is None
              and (cur['lam']**2+cur['lam']+1) % cur['r'] == 0
              and mul(add, cur['lam'], P) == (cur['om']*P[0] % p, P[1] % p))
        if not ok: print("CERT FAIL"); S["all_ok"]=False
    secrets = [int(l.split()[1]) for l in open(os.path.join(d,"secret_44.txt"))]
    si = 0
    for cur, qs in curves:
        add = make_add(cur['p'])
        for Q in qs:
            if mul(add, secrets[si], cur['P']) != Q:
                print("BIND FAIL"); S["all_ok"]=False
            si += 1
    # cells
    per = {}
    for walk in ("neg","g6"):
        for J in (64,256):
            path = os.path.join(d, f"t1649res_{walk}_{J}.jsonl")
            seen = {}
            for line in open(path):
                line=line.strip()
                if not line.startswith('{'): continue
                try: r=json.loads(line)
                except: continue
                seen[(r['curve'],r['inst'])] = r
            rows = list(seen.values())
            solved=0; okc=0; adds=0; lag2=0; cyc=0; cyc2=0; cap=0; esc=0
            for r in rows:
                adds += r['adds']; lag2 += r.get('lag2',0)
                cyc += r.get('cyc',0); cyc2 += r.get('cyc2',0)
                cap += r.get('cap',0); esc += r.get('esc',0)
                if r.get('fail'): continue
                solved += 1
                cur, qs = curves[r['curve']]
                add = make_add(cur['p'])
                if mul(add, r['k'], cur['P']) == qs[r['inst']]: okc += 1
                else: S["all_ok"]=False
            cell = dict(n=len(rows), solved=solved, k_verified=okc,
                        adds_total=adds, lag2_events=lag2, cyc=cyc, cyc2=cyc2,
                        cap=cap, esc=esc)
            per[(walk,J)] = dict(cell=cell, rows=rows)
            S["cells"][f"{walk}_J{J}"] = cell
    # rates and ratios on the paired intersection
    rates = {}
    for (walk,J),(pc,) in per.items():
        pass
    for walk in ("neg","g6"):
        for J in (64,256):
            rows = per[(walk,J)][1]
            tot = sum(r['adds'] for r in rows)
            rates[(walk,J)] = (sum(r.get('lag2',0) for r in rows), tot)
    for J in (64,256):
        ln, an = rates[('neg',J)]
        lg, ag = rates[('g6',J)]
        rn = ln/an if an else 0.0
        rg = lg/ag if ag else 0.0
        ratio = rn/rg if rg else None
        # paired bootstrap over instances present in both cells
        kn = {(r['curve'],r['inst']):r for r in per[('neg',J)][1]}
        kg = {(r['curve'],r['inst']):r for r in per[('g6',J)][1]}
        common = sorted(set(kn)&set(kg))
        boots = []
        for _ in range(10000):
            sn=0.0; sa=0.0; sg=0.0; ga=0.0
            for _i in range(len(common)):
                k = common[RNG.randrange(len(common))]
                sn += kn[k]['lag2']; sa += kn[k]['adds']
                sg += kg[k]['lag2']; ga += kg[k]['adds']
            rn2 = sn/sa if sa else 0.0
            rg2 = sg/ga if ga else 0.0
            boots.append(rn2/rg2 if rg2 else 0.0)
        boots.sort()
        lo = boots[250]; hi = boots[9749]
        verdict = "contains3" if lo <= 3 <= hi else ("above3" if lo > 3 else "below3")
        Aeff_neg = 1.0/(J*rn) if rn else None
        S[f"ratio_J{J}"] = dict(
            rate_neg_per_add=rn, rate_g6_per_add=rg, ratio=ratio,
            ci95=[lo,hi], verdict=verdict,
            Aeff_neg=Aeff_neg, lag2_neg=ln, lag2_g6=lg,
            adds_neg=an, adds_g6=ag)
    print(json.dumps(S))
    json.dump(S, open(os.path.join(d,"t1649_summary.json"),"w"), indent=1)

if __name__ == '__main__':
    main()
