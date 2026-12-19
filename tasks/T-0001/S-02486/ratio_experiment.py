#!/usr/bin/env python3
"""
Period-2 cycle-rate ratio R(J) between the A=2 negation walk and the A=6
order-6 class walk on the same certified prime-order j=0 curves over F_p,
at J = 16, 32, 64, 128, using the standard restart-on-repeat protocol.

Prediction under test (S-02387, verified at J = 64 and J = 256 only):
    R(J) = 3 * (1 - 1/(2J))^2
  R(16) = 2.81543, R(32) = 2.90719, R(64) = 2.95358, R(128) = 2.97674.
New regime: small J (16, 32) never published with a direct ratio measurement.

Engine (fresh, independent, pure Python; no third-party code):
  - r-adding walk, jump table a_0..a_{J-1} (distinct, uniform in [1, N-1]);
  - index function i = x(c) mod J on the canonical state;
  - canonical fold: A=2 -> (x, min(y, p-y)); A=6 -> lexicographic min of the
    mu_6 orbit {(zeta^e x, +-y)}, zeta a fixed primitive cube root of unity;
  - restart on ANY canonical repeat at shortest lag 1..10, event counted at
    its shortest lag, history cleared, fresh trail start;
  - rate(lag 2) = lag2 events / steps with >= 2 history; R = rate_neg/rate_class;
  - cluster bootstrap over instances.

Curve certificate (in-code): p = 1 mod 3 prime, t from Cornacchia
t^2 + 3v^2 = 4p, N = p+1-t prime with 3 | N-1; G with N*G = O; lambda in F_N
with lambda^2 + lambda + 1 = 0 certified on 5 points. ord(G) = N and #E = N
(N | #E, #E in {p+1-t, p+1+t}, N > 2t so N does not divide p+1+t).

Output: JSON on the final line, prefixed RESULT_JSON.
"""
import json, math, random, sys
sys.path.insert(0, '/Users/faddat/ecdlp-work')
from cycle_rate_exp import (is_prime, sqrt_mod, cornacchia_t, prime_cube_root,
                            Curve, certify_lambda, gen_instance)

WINDOW = 10

def run_session(cur, G, lam, Q, J, mode, max_add, rng):
    """Restart-protocol batch session (stops at verified solve or max_add).
    Returns (ev2, elig2, solved or None, other_lag_counts)."""
    p = cur.p; N = cur.N
    z = cur.zeta; z2 = z*z % p
    if mode == 'neg':
        def canon(P):
            x, y = P
            return (x, y if y <= p-y else p-y)
        def fold_scalar(wpt, cn):
            return 1 if wpt[1] == cn[1] else N-1
    else:
        def canon(P):
            x, y = P
            yn = p - y
            return min(((x,y),(x,yn),(z*x % p,y),(z*x % p,yn),
                        (z2*x % p,y),(z2*x % p,yn)))
        def fold_scalar(wpt, cn):
            x_u, y_u = wpt
            yn = p - y_u
            for e, xx in enumerate((x_u, z*x_u % p, z2*x_u % p)):
                for sg, yy in ((1, y_u), (N-1, yn)):
                    if (xx, yy) == cn:
                        return sg if e == 0 else (sg*lam % N if e == 1
                                                  else sg*(lam*lam % N) % N)
            return None  # degenerate (x = 0); caller respawns

    tab = sorted({rng.randrange(1, N) for _ in range(J*2)})[:J]
    pts = [cur.mul(a, G) for a in tab]
    dpmod = 1 << 8

    def new_walker():
        A0 = rng.randrange(1, N)
        B0 = rng.randrange(0, N)
        wpt = cur.add(cur.mul(A0, G), cur.mul(B0, Q)) if B0 else cur.mul(A0, G)
        if wpt is None:
            return new_walker()
        c0 = canon(wpt)
        s0 = fold_scalar(wpt, c0)
        if s0 is None: return new_walker()
        return [s0*A0 % N, s0*B0 % N, c0, []]

    walkers = [new_walker() for _ in range(4)]
    ev2 = elig2 = 0
    other = {}
    solved = None
    dps = {}
    additions = 0
    while additions < max_add:
        for w in walkers:
            a_hat, b_hat, c, hist = w
            i = c[0] % J
            u = cur.add(c, pts[i])
            additions += 1
            elig2 += 1
            if u is None:
                w[:] = new_walker(); continue
            x_u, y_u = u
            if x_u == 0:
                w[:] = new_walker(); continue
            cn = canon(u)
            s = fold_scalar(u, cn)
            if s is None:
                w[:] = new_walker(); continue
            na = s * (a_hat + tab[i]) % N
            nb = s * b_hat % N
            hit = None
            if cn == c:
                hit = 1
            else:
                for l in range(1, min(WINDOW, len(hist)) + 1):
                    if cn == hist[-l]:
                        hit = l; break
            if hit is not None:
                if hit == 2: ev2 += 1
                else: other[hit] = other.get(hit, 0) + 1
                w[:] = new_walker()
                continue
            hist.append(cn)
            if len(hist) > WINDOW: hist = hist[1:]
            w[0], w[1], w[2], w[3] = na, nb, cn, hist
            if cn[0] % dpmod == 0:
                prev = dps.get(cn[0])
                if prev is None:
                    dps[cn[0]] = (na, nb)
                else:
                    A2, B2 = prev
                    dB = (nb - B2) % N
                    if dB:
                        K = (A2 - na) * pow(dB, -1, N) % N
                        if cur.mul(K, G) == Q:
                            solved = K
                    w[:] = new_walker()
    return ev2, elig2, solved, other

def main():
    J_list = [16, 32, 64]
    n_inst = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    n_trails = int(sys.argv[2]) if len(sys.argv) > 2 else 600
    L = int(sys.argv[3]) if len(sys.argv) > 3 else 1500
    rng = random.Random(0xC1CA + 20261219)
    res = {}
    for J in J_list:
        rows = []
        acc = {'neg': [0, 0], 'class': [0, 0]}
        solves_ok = solves_bad = 0
        for inst in range(n_inst):
            cur, G, lam, N = gen_instance(24, rng)
            K = rng.randrange(1, N)
            Q = cur.mul(K, G)
            row = {}
            for mode in ('neg', 'class'):
                ev2, elig2, solved, other = run_session(
                    cur, G, lam, Q, J, mode, 150000, rng)
                if solved is not None:
                    if solved == K: solves_ok += 1
                    else: solves_bad += 1
                row[mode] = (ev2, elig2)
                acc[mode][0] += ev2; acc[mode][1] += elig2
            rows.append(row)
            rn = row['neg'][0]/row['neg'][1] if row['neg'][1] else 0
            rc = row['class'][0]/row['class'][1] if row['class'][1] else 0
            print(f'  inst {inst}: negAJ {rn*2*J:.3f} classAJ {rc*6*J:.3f} '
                  f'R {rn/rc if rc else 0:.3f}', flush=True)
        lam_n = acc['neg'][0] / acc['neg'][1]
        lam_c = acc['class'][0] / acc['class'][1]
        R = lam_n / lam_c
        boot = []
        bs = random.Random(0xB011 + J)
        for _ in range(2000):
            idx = [bs.randrange(n_inst) for _ in range(n_inst)]
            an = sum(rows[i]['neg'][0] for i in idx)
            sn = sum(rows[i]['neg'][1] for i in idx)
            ac = sum(rows[i]['class'][0] for i in idx)
            sc = sum(rows[i]['class'][1] for i in idx)
            if sn and sc and ac:
                boot.append((an/sn)/(ac/sc))
        boot.sort()
        lo, hi = boot[49], boot[1949]
        pred = 3 * (1 - 1/(2*J))**2
        res[f'J{J}'] = {
            'J': J, 'n_inst': n_inst, 'trails_per_cell': n_trails, 'L': L,
            'rate_neg': lam_n, 'rate_neg_AJ': lam_n*2*J,
            'rate_class': lam_c, 'rate_class_AJ': lam_c*6*J,
            'R': R, 'CI95': [lo, hi], 'pred_R': pred,
            'ci_contains_pred': bool(lo <= pred <= hi),
            'ci_contains_3': bool(lo <= 3.0 <= hi),
            'solves_ok': solves_ok, 'solves_bad': solves_bad,
        }
        d = res[f'J{J}']
        print(f"J={J}: rate_neg*2J={d['rate_neg_AJ']:.3f} rate_class*6J={d['rate_class_AJ']:.3f} "
              f"R={R:.4f} CI=[{lo:.4f},{hi:.4f}] pred={pred:.5f} "
              f"inCI={d['ci_contains_pred']} 3inCI={d['ci_contains_3']} "
              f"solves {solves_ok}ok/{solves_bad}bad", flush=True)
    print('RESULT_JSON ' + json.dumps(res))

if __name__ == '__main__':
    main()
