"""T-1692: hexagonal-lattice BSGS vs standard BSGS vs k=3 folded walk.

Paired instances on j=0 CM curves (p = 2^k - c pseudo-Mersenne, prime order r).
All recovered logs verified by [n]P == Q. Pure stdlib.
"""
import json, random, statistics, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ecdlp_j0 import Curve, gen_instance, lambda_for

def bsgs_standard(E, P, Q, r):
    """Standard BSGS. Returns (n, baby_entries, adds)."""
    m = int(math.isqrt(r)) + 1
    T = m * P if False else None
    # baby table: jP for j in [0, m)
    table = {}
    cur = P
    adds = 0
    for j in range(m):
        key = (cur[0], min(cur[1], E.p - cur[1]))
        if key not in table:
            table[key] = j + 1   # cur = (j+1) * P
        cur = E.add(cur, P)
        adds += 1
    factor = E.mul(m, P)
    adds += 0
    gamma = Q
    for i in range(m + 1):
        key = (gamma[0], min(gamma[1], E.p - gamma[1]))
        if key in table:
            j = table[key]
            # gamma = ± jP -> n = m*i ± j  (mod r)
            for n in ((m * i + j) % r, (m * i - j) % r):
                if E.mul(n, P) == Q:
                    return n, len(table), adds + i
        gamma = sub_add(E, gamma, factor)
        adds += 1
    return None, len(table), adds

def pnone_add(E):
    return None

def sub_add(E, A, B):
    # A - B
    if B is None: return A
    p = E.p
    Bn = (B[0], (p - B[1]) % p)
    return E.add(A, Bn)

def hex_disk(M):
    """Hex-disk coordinates {(x,y): |x|<=M, |y|<=M, |x+y|<=M} (axial coords)."""
    out = []
    for y in range(-M, M + 1):
        lo = max(-M, -M - y)
        hi = min(M, M - y)
        for x in range(lo, hi + 1):
            out.append((x, y))
    return out


def _az(v):
    return None if v is None else (v[0], v[1])

def is0(v):
    return v is None or (v[0] == 0 and v[1] == 0)

def addz(E, A, B):
    if is0(A): return (0, 0) if is0(B) else B
    if is0(B): return A
    R = E.add(A, B)
    return (0, 0) if R is None else R

def mulz(E, n, P):
    R = E.mul(n, P)
    return (0, 0) if R is None else R

def bsgs_hex(E, P, Q, r, lam, M):
    """2D hex-lattice BSGS with generators P and phi(P)=[lam]P.
    n = a1 + lam*a2 + M*(b1 + lam*b2); baby disk radius M, giant disk radius Mg."""
    # coverage: worst-case reduced rep has hex radius <= sqrt(r/3);
    # disks add along directions: M + Mg >= sqrt(r/3). Balance point counts.
    # hex radius of the min-q rep is at most 2*sqrt(rho^2/3) <= 2*sqrt(r/3)
    # (max-form bound: hexR^2 <= (4/3)*q <= (4/3)*rho^2), given rho^2 <= r
    R = 2 * math.sqrt(r / 3)
    M = max(2, int(R / 2) + 1)
    Mg = max(2, int(R - M) + 1)
    p = E.p
    adds = 0
    baby = {}
    pts = hex_disk(M)
    # row-incremental construction: [a1]P + [lam a2]P
    lamP = E.mul(lam, P)
    adds += 0
    base = {}  # lazy per-row start points: use direct construction with increments
    # build row by row: for y=a2 in -M..M: start [(-lo)P + lam*y P] then increment
    for a2 in range(-M, M + 1):
        lo = max(-M, -M - a2)
        hi = min(M, M - a2)
        rowstart = addz(E, mulz(E, lo % r, P), mulz(E, lam * a2 % r, P))
        adds += 1
        cur = rowstart
        for a1 in range(lo, hi + 1):
            key = (cur[0], min(cur[1], p - cur[1]))
            if key not in baby:
                baby[key] = (a1, a2)
            cur = addz(E, cur, P)
            adds += 1
    # giant steps: Q - M*(b1 P + lam b2 P), row-incremental (1 add per step)
    MP = E.mul(M, P); MlamP = E.mul((M * lam) % r, P)
    if MP is None or MlamP is None:
        return None, len(baby), adds
    negMlamP = (MlamP[0], (p - MlamP[1]) % p)  # -M*lam*P
    negMP = (MP[0], (p - MP[1]) % p)           # -M*P
    import sys as _sys
    # walk hex_disk(Mg) rows: y = b2 from -Mg..Mg, b1 from lo..hi
    G = None
    for b2 in range(-Mg, Mg + 1):
        lo = max(-Mg, -Mg - b2)
        hi = min(Mg, Mg - b2)
        # row start point: Q - M*(lo*P + lam*b2*P)
        S = addz(E, Q, addz(E, mulz(E, lo % r, negMP), mulz(E, b2 % r, negMlamP)))
        adds += 2
        G = S
        _sys.stderr.write("row %d adds=%d\n" % (b2, adds)); _sys.stderr.flush()
        for b1 in range(lo, hi + 1):
            key = (G[0], min(G[1], p - G[1]))
            if key in baby:
                a1, a2 = baby[key]
                # G = eps * baby  (eps = +-1):  n = eps*(a1 + lam*a2) + M*(b1 + lam*b2)
                for sgn in (1, -1):
                    n = (sgn * (a1 + lam * a2) + M * (b1 + lam * b2)) % r
                    if E.mul(n, P) == Q:
                        return n, len(baby), adds
            G = addz(E, G, MP)
            adds += 1
            if b1 == hi:
                G = addz(E, G, negMP)
                adds += 1
    return None, len(baby), adds

def rho_fold3(E, P, Q, r, lam, rng, theta_bits=8):
    """rho walk with canonical fold over {R, phi(R), phi^2(R)} (A=3)."""
    p = E.p; beta = E.beta
    L = 32
    A = [rng.randrange(r) for _ in range(L)]
    B = [rng.randrange(r) for _ in range(L)]
    offs = [E.add(E.mul(A[i], P), E.mul(B[i], Q)) for i in range(L)]
    DPmod = 1 << theta_bits
    table = {}
    adds = 0; restarts = 0; cycles = 0; trapresets = 0
    solved = None
    cap = 20 * int(r ** 0.5) + 10000
    A2 = [rng.randrange(r) for _ in range(L)]
    B2 = [rng.randrange(r) for _ in range(L)]
    offs2 = [E.add(E.mul(A2[i], P), E.mul(B2[i], Q)) for i in range(L)]
    win = []
    lastdet = 0; consec = 0
    while solved is None and adds < cap:
        restarts += 1
        a = rng.randrange(r); b = rng.randrange(r)
        R = E.add(E.mul(a, P), E.mul(b, Q))
        adds += 1
        win = []
        consec = 0
        for it in range(8 * int(r ** 0.5) + 1000):
            # canonical fold over phi^j (keep min x)
            bx = beta * R[0] % p
            b2x = beta * bx % p
            bx_ = min(R[0], bx, b2x)
            if bx_ != R[0]:
                j = 1 if bx_ == bx else 2
                m = pow(lam, j, r)
                a = a * m % r; b = b * m % r
                R = (bx_, R[1])
            # cycle detection by x-repetition over 12-window
            dist = None
            for s3, w in enumerate(win):
                if w == R[0]:
                    dist = s3 + 1
                    break
            if dist is not None:
                if dist == 2: cycles += 1
                if consec > 0 and adds - lastdet < 60: consec += 1
                else: consec = 1
                lastdet = adds
                if consec >= 3:
                    trapresets += 1
                    break  # trapped: random restart
                for e in range(25):
                    idx = (R[0] + e) % L
                    R = E.add(R, offs2[idx])
                    a = (a + A2[idx]) % r; b = (b + B2[idx]) % r
                    adds += 1
                win = []
                continue
            win.insert(0, R[0]); win = win[:12]
            if R[0] % DPmod == 0:
                if R in table:
                    a2, b2 = table[R]
                    if b2 != b:
                        n = (a - a2) * pow((b2 - b) % r, r - 2, r) % r
                        if E.mul(n, P) == Q:
                            solved = n
                            break
                else:
                    table[R] = (a, b)
            idx = R[0] % L
            R = E.add(R, offs[idx]); a = (a + A[idx]) % r; b = (b + B[idx]) % r
            adds += 1
    return solved, len(table), adds, restarts

import math

def run(sizes=(16, 20, 24), per_size=30, seed0=555):
    rng = random.Random(seed0)
    out = {"sizes": []}
    for k in sizes:
        rows = []
        hex_limit = per_size
        if k >= 24:
            hex_limit = min(per_size, 8)  # hex 2D BSGS costs ~r/2 adds; cap at k=24
        for t in range(per_size):
            inst = gen_instance(k, rng)
            p, b, r = inst["p"], inst["b"], inst["r"]
            E = Curve(p, b); P = tuple(inst["P"])
            lam = lambda_for(E, r, P)
            n_true = rng.randrange(1, r)
            Q = E.mul(n_true, P)
            # standard BSGS
            n1, mem1, adds1 = bsgs_standard(E, P, Q, r)
            ok1 = (n1 is not None and E.mul(n1, P) == Q)
            # hex BSGS
            M = max(2, int(2 * math.sqrt(r / 3) / 2) + 1)
            if t < hex_limit:
                n2h, mem2, adds2 = bsgs_hex(E, P, Q, r, lam, M)
                ok2 = (n2h is not None and E.mul(n2h, P) == Q)
            else:
                n2h, mem2, adds2, ok2 = None, None, None, False
            # folded rho
            n3, mem3, adds3, res3 = rho_fold3(E, P, Q, r, lam, random.Random(seed0 * 7 + t))
            ok3 = (n3 is not None and E.mul(n3, P) == Q)
            rows.append({"k": k, "t": t, "r": r, "p": p, "c": inst["c"], "b": b,
                         "n_true": n_true,
                         "std": {"adds": adds1, "mem": mem1, "ok": ok1, "n": n1},
                         "hex": {"adds": adds2, "mem": mem2, "ok": ok2, "n": n2h, "M": M},
                         "rho3": {"adds": adds3, "mem": mem3, "ok": ok3, "restarts": res3, "cycles": 0}})
            print(json.dumps(rows[-1]), flush=True)
        okr = [x for x in rows if x["std"]["ok"] and x["hex"]["ok"] and x["rho3"]["ok"]]
        def med(xs): return statistics.median(xs)
        def boot_ci(xs, B=2000, seed=9):
            rngb = random.Random(seed)
            ms = []
            for _ in range(B):
                ms.append(statistics.median([xs[rngb.randrange(len(xs))] for _ in xs]))
            ms.sort()
            return ms[int(0.025 * B)], ms[int(0.975 * B)]
        ratios_hex = [x["std"]["adds"] / x["hex"]["adds"] for x in okr]
        ratios_rho = [x["std"]["adds"] / x["rho3"]["adds"] for x in okr]
        lo6, hi6 = boot_ci(ratios_hex); lor, hir = boot_ci(ratios_rho)
        out["sizes"].append({
            "k": k, "solved_all": len(okr), "trials": len(rows),
            "std_adds_med": med([x["std"]["adds"] for x in okr]),
            "hex_adds_med": med([x["hex"]["adds"] for x in okr]),
            "rho3_adds_med": med([x["rho3"]["adds"] for x in okr]),
            "std_mem_med": med([x["std"]["mem"] for x in okr]),
            "hex_mem_med": med([x["hex"]["mem"] for x in okr]),
            "rho3_mem_med": med([x["rho3"]["mem"] for x in okr]),
            "ratio_hex_med": med(ratios_hex),
            "ratio_hex_ci": [lo6, hi6],
            "ratio_rho3_med": med(ratios_rho),
            "ratio_rho3_ci": [lor, hir],
        })
    return out

if __name__ == "__main__":
    sizes = tuple(int(x) for x in sys.argv[1].split(",")) if len(sys.argv) > 1 else (16, 20, 24)
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    print(json.dumps(run(sizes, per)))
