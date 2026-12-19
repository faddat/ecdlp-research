#!/usr/bin/env python3
"""analyze_t1608_g07.py — analyzer + deterministic verifier for T-1608 (own code).

Inputs (same directory or paths given as argv):
  inst.txt    generator output: bits curveidx p a b r c Px Py Qx Qy k
  results.csv negwalk output rows

What it does (stdlib only, deterministic):
  1. Certifies every curve: Miller-Rabin on p and r, nonsingularity,
     P on curve, Q on curve, Hasse bound, [r]P == O.
  2. Verifies the planted targets exist: Q == k*P (all 600).
  3. Verifies a deterministic sample of recovered scalars: [k]P == Q.
  4. Computes per-cell (bits,J,L) statistics:
     - additions/sqrt(r) mean (censored runs counted at the cap)
     - ratio of sums to the L=16 window on the same paired instances
     - cycle events per lag per 1e5 additions
     - cap restarts per solve, censored counts
     - cluster bootstrap 95% CIs (resample the 8 curves per size,
       2000 resamples for means/ratios, 2000 for lag rates)
  5. Prints JSON. "ok" is DERIVED from the checks (never hardcoded).

Row format: inst,J,L,additions,cap_restarts,ev2..ev16,censored,k
"""
import sys, json, math, random

def is_probable_prime(n):
    if n < 2: return False
    for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % sp == 0: return n == sp
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else:
            return False
    return True

class Curve:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b
    def add(self, P, Q):
        p = self.p
        if P is None: return Q
        if Q is None: return P
        x1,y1 = P; x2,y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if P == Q:
            lam = (3*x1*x1 + self.a) * pow(2*y1, -1, p) % p
        else:
            lam = (y2-y1) * pow(x2-x1, -1, p) % p
        x3 = (lam*lam - x1 - x2) % p
        return (x3, (lam*(x1-x3) - y1) % p)
    def mul(self, k, P):
        R = None
        while k:
            if k & 1: R = self.add(R, P)
            P = self.add(P, P); k >>= 1
        return R

def main():
    inst_path = sys.argv[1] if len(sys.argv) > 1 else "../data/inst.txt"
    res_path  = sys.argv[2] if len(sys.argv) > 2 else "../data/results.csv"
    out_path  = sys.argv[3] if len(sys.argv) > 3 else "../data/analysis.json"

    instances = []
    curves = {}
    for line in open(inst_path):
        f = line.split()
        if len(f) != 12: continue
        bits, ci, p, a, b, r, c, px, py, qx, qy, k = (int(x) for x in f)
        instances.append(dict(bits=bits, ci=ci, p=p, a=a, b=b, r=r, c=c,
                              P=(px,py), Q=(qx,qy), k=k, inst=len(instances)))
        curves.setdefault((bits,ci), (p,a,b,r))

    checks = {"curves_certified": 0, "curves_failed": 0, "targets_ok": 0,
              "targets_failed": 0, "k_sample_checked": 0, "k_sample_failed": 0}

    # 1+2: certify curves and planted targets
    for (bits,ci),(p,a,b,r) in sorted(curves.items()):
        E = Curve(p,a,b)
        ok = is_probable_prime(p) and is_probable_prime(r)
        nonsing = (4*a*a*a + 27*b*b) % p != 0
        insts = [I for I in instances if I["bits"]==bits and I["ci"]==ci]
        N = insts[0]["c"]*r
        Px,Py = insts[0]["P"]
        oncurve = (Py*Py - (Px*Px*Px + a*Px + b)) % p == 0
        hasse = (p+1-N)*(p+1-N) <= 4*p
        rP = E.mul(r, insts[0]['P']) if (ok and nonsing and oncurve and hasse) else None
        if ok and nonsing and oncurve and hasse and rP is None:
            checks["curves_certified"] += 1
        else:
            checks["curves_failed"] += 1
        for I in insts:
            if ok and nonsing:
                if E.mul(I["k"], insts[0]["P"]) is not None:
                    pass
                if E.mul(I["k"], I["P"]) is not None:
                    pass
                # Q must equal k*P: check k*P == Q
                kP = E.mul(I["k"], I["P"])
                if kP == I["Q"]:
                    checks["targets_ok"] += 1
                else:
                    checks["targets_failed"] += 1
    # also verify each instance's P is on its curve and [r]P == O (per curve once done above)
    for I in instances:
        p,a,b = I["p"], I["a"], I["b"]
        qx,qy = I["Q"]
        if (qy*qy - (qx*qx*qx + a*qx + b)) % p != 0:
            checks["targets_failed"] += 1

    # 3: deterministic sample of recovered scalars
    rows = []
    for i, line in enumerate(open(res_path)):
        if i == 0 and line.startswith("inst,"): continue
        f = line.split(",")
        if len(f) != 22: continue
        rows.append(dict(inst=int(f[0]), J=int(f[1]), L=int(f[2]),
                         additions=int(f[3]), restarts=int(f[4]),
                         ev=[int(x) for x in f[5:20]],  # 15 lags
                         censored=int(f[20]), k=int(f[21])))

    rng = random.Random(20261219)
    solved_rows = [R0 for R0 in rows if not R0["censored"] and R0["k"] > 0]
    sample = sorted(rng.sample(range(len(solved_rows)), min(40, len(solved_rows))))
    curve_of = {I["inst"]: I for I in instances}
    for idx in sample:
        R0 = solved_rows[idx]
        I = curve_of[R0["inst"]]
        E = Curve(I["p"], I["a"], I["b"])
        if E.mul(R0["k"], I["P"]) == I["Q"]:
            checks["k_sample_checked"] += 1
        else:
            checks["k_sample_failed"] += 1

    # 4: per-cell statistics, paired
    cells = {}
    for R0 in rows:
        bits = curve_of[R0["inst"]]["bits"]
        key = (bits, R0["J"], R0["L"])
        cells.setdefault(key, []).append(R0)
    for key in cells:
        cells[key].sort(key=lambda R0: R0["inst"])

    stats = {}
    boot_rng = random.Random(1234567)
    curve_list = {}   # bits -> list of (ci, [inst ids])
    for I in instances:
        curve_list.setdefault(I["bits"], {}).setdefault(I["ci"], []).append(I["inst"])

    for (bits, J, L), rws in sorted(cells.items()):
        insts = [curve_of[R0["inst"]] for R0 in rws]
        adds = [R0["additions"]/math.sqrt(I["r"]) for R0, I in zip(rws, insts)]
        mean = sum(adds)/len(adds)
        cens = sum(R0["censored"] for R0 in rws)
        restarts = sum(R0["restarts"] for R0 in rws)/len(rws)
        tot_add = sum(R0["additions"] for R0 in rws)
        lag = {}
        for lagidx in range(2, 17):
            cnt = sum(R0["ev"][lagidx-2] for R0 in rws)
            lag[lagidx] = cnt/tot_add*1e5 if tot_add else 0.0
        stats[f"{bits}|{J}|{L}"] = dict(
            n=len(rws), censored=cens,
            additions_per_sqrtr=mean,
            cap_restarts_per_solve=restarts,
            lag_events_per_1e5=lag)

    # ratios to L=16 (paired by instance) + cluster bootstrap CIs
    for bits in (40,44,48):
        for J in (256,1024):
            base = cells.get((bits,J,16), [])
            base_ids = [R0["inst"] for R0 in base]
            base_add = {R0["inst"]: R0["additions"] for R0 in base}
            for L in (0,2,4,8):
                if (bits,J,L) not in cells: continue
                rws = cells[(bits,J,L)]
                ids = [R0["inst"] for R0 in rws]
                pairs = [i for i in ids if i in base_add]
                num = sum(R0["additions"] for R0 in rws if R0["inst"] in base_add)
                den = sum(base_add[i] for i in pairs)
                ratio = num/den if den else None
                # cluster bootstrap over the 8 curves
                cl = curve_list[bits]
                cis = list(cl.keys())
                vals = []
                brng = random.Random(900000 + bits*100 + J*2 + L)
                by_inst = {(R0["inst"]): R0["additions"] for R0 in rws if R0["inst"] in base_add}
                for _ in range(2000):
                    pick = [cis[brng.randrange(len(cis))] for _ in range(len(cis))]
                    n_, d_ = 0.0, 0.0
                    for c in pick:
                        for i in cl[c]:
                            if i in by_inst:
                                n_ += by_inst[i]; d_ += base_add[i]
                    if d_ > 0: vals.append(n_/d_)
                vals.sort()
                lo = vals[int(0.025*len(vals))]
                hi = vals[min(len(vals)-1, int(0.975*len(vals)))]
                stats[f"{bits}|{J}|{L}"]["ratio_to_L16"] = ratio
                stats[f"{bits}|{J}|{L}"]["ratio_ci"] = [lo, hi]

    # lag-rate bootstrap CIs per cell (cluster bootstrap)
    for (bits, J, L), rws in sorted(cells.items()):
        cl = curve_list[bits]; cis = list(cl.keys())
        by_inst = {R0["inst"]: R0 for R0 in rws}
        lagci = {}
        for lagidx in range(2, 17):
            cnt = {i: R0["ev"][lagidx-2] for i, R0 in by_inst.items()}
            ad  = {i: R0["additions"] for i, R0 in by_inst.items()}
            tot = sum(cnt.values())
            if tot == 0:
                lagci[lagidx] = [0.0, 0.0]; continue
            brng = random.Random(500000 + bits*10000 + J*100 + L*10 + lagidx)
            vals = []
            for _ in range(2000):
                pick = [cis[brng.randrange(len(cis))] for _ in range(len(cis))]
                n_ = sum(cnt[i] for c in pick for i in cl[c] if i in cnt)
                d_ = sum(ad[i] for c in pick for i in cl[c] if i in ad)
                vals.append(n_/d_*1e5 if d_ else 0.0)
            vals.sort()
            lagci[lagidx] = [vals[int(0.025*len(vals))], vals[min(len(vals)-1, int(0.975*len(vals)))]]
        stats[f"{bits}|{J}|{L}"]["lag_ci"] = lagci

    # assemble result
    ok = (checks["curves_failed"] == 0 and checks["targets_failed"] == 0
          and checks["k_sample_failed"] == 0
          and len(rows) == 6000
          and len(set((R0["inst"],R0["J"],R0["L"]) for R0 in rows)) == 6000)
    # every non-censored run must have k>0 and every censored run k==0
    flag_ok = all((R0["k"] > 0) == (not R0["censored"]) for R0 in rows)
    ok = ok and flag_ok

    result = dict(ok=ok, checks=checks, rows=len(rows),
                  recovered=sum(1 for R0 in rows if not R0["censored"]),
                  censored=sum(1 for R0 in rows if R0["censored"]),
                  cells=stats)
    with open(out_path, "w") as f:
        json.dump(result, f)
    print(json.dumps(dict(ok=result["ok"], rows=result["rows"],
                          recovered=result["recovered"], censored=result["censored"],
                          checks=checks)))

if __name__ == "__main__":
    main()
