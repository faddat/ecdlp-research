#!/usr/bin/env python3
"""
Cycle-formation rate via trail survival (T-0001, lease L-302030019c94f98c).

Design (escape-free, so no escape mechanics can contaminate the channel):
  - certified prime-order j=0 curves over F_p (certificate in-code);
  - canonical-rescaling r-adding walks, jump index i = x(c) mod J;
  - a trail = one walk from a fresh uniform random start, run for L additions
    with NO escape rule of any kind;
  - tau = first addition index t where the lag-2 canonical return happens,
    i.e. c_{t+1} == c_{t-1} (a formed period-2 class cycle); also record
    tau_any (first lag-k return for k = 1..4) for reference;
  - lambda_hat = (# trails with tau <= L) / sum(min(tau, L))   (exponential MLE)
  - headline: R(J) = lambda_neg / lambda_class vs prediction 3*(1-1/(2J))^2
    from S-02387; J = 64 included as calibration (published rate*A*J ~ 0.983).

Output: JSON on the final line prefixed RESULT_JSON.
"""
import json, math, random, sys
sys.path.insert(0, '/Users/faddat/ecdlp-work')
from cycle_rate_exp import (is_prime, sqrt_mod, cornacchia_t, prime_cube_root,
                            Curve, certify_lambda, gen_instance, make_canon)

def run_trails(cur, G, lam, J, mode, L, n_trails, rng):
    """Return (n_cycled, sum(min(tau,L)), n_cycled_any, sum_any, lag1_count)."""
    p = cur.p; N = cur.N
    canon, _ = make_canon(mode, cur)
    tab = sorted({rng.randrange(1, N) for _ in range(J * 2)})[:J]
    pts = [cur.mul(a, G) for a in tab]
    z = cur.zeta
    n_ev = 0; s_ev = 0
    n_any = 0; s_any = 0
    lag1 = 0
    for _ in range(n_trails):
        c = canon(cur.mul(rng.randrange(1, N), G))
        h1 = None; h2 = None; h3 = None   # c_{t-1}, c_{t-2}, c_{t-3}
        tau = None; tau_any = None
        for t in range(L):
            i = c[0] % J
            u = cur.add(c, pts[i])
            x_u, y_u = u
            if x_u == 0:
                # degenerate state; treat as censored step (no fold defined)
                h3 = h2; h2 = h1; h1 = c
                continue
            if mode == 'neg':
                cn = (x_u, y_u if y_u <= p - y_u else p - y_u)
            else:
                cn = min((x_u, y_u), (x_u, p - y_u),
                         (z*x_u % p, y_u), (z*x_u % p, p - y_u),
                         (z*z*x_u % p, y_u), (z*z*x_u % p, p - y_u))
            if h1 is not None and cn == h1:
                tau = t + 1; break
            if tau_any is None and (cn == c or (h2 is not None and cn == h2)
                                    or (h3 is not None and cn == h3)):
                tau_any = t + 1
            if cn == c:
                lag1 += 1
            h3 = h2; h2 = h1; h1 = c
            c = cn
        if tau is not None:
            n_ev += 1; s_ev += tau
        else:
            s_ev += L
        if tau_any is not None:
            n_any += 1; s_any += tau_any
        else:
            s_any += L
    return n_ev, s_ev, n_any, s_any, lag1

def main():
    J_list = [16, 32, 64]
    bits = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    n_inst = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    L = int(sys.argv[3]) if len(sys.argv) > 3 else 2500
    n_trails = int(sys.argv[4]) if len(sys.argv) > 4 else 600
    rng = random.Random(0xA11CE ^ (bits * 7919))
    res = {}
    for J in J_list:
        acc = {'neg': [0, 0, 0, 0, 0], 'class': [0, 0, 0, 0, 0]}
        per_inst = []
        for inst in range(n_inst):
            cur, G, lam, N = gen_instance(bits, rng)
            row = {}
            for mode in ('neg', 'class'):
                r = run_trails(cur, G, lam, J, mode, L, n_trails, rng)
                for k in range(5):
                    acc[mode][k] += r[k]
                row[mode] = r
            per_inst.append(row)
        lam_n = acc['neg'][0] / acc['neg'][1]
        lam_c = acc['class'][0] / acc['class'][1]
        R = lam_n / lam_c
        # cluster bootstrap over instances
        boot = []
        bs = random.Random(0xB007 + J)
        for _ in range(2000):
            idx = [bs.randrange(n_inst) for _ in range(n_inst)]
            an = sum(per_inst[i]['neg'][0] for i in idx)
            sn = sum(per_inst[i]['neg'][1] for i in idx)
            ac = sum(per_inst[i]['class'][0] for i in idx)
            sc = sum(per_inst[i]['class'][1] for i in idx)
            if sn and sc and ac:
                boot.append((an/sn)/(ac/sc))
        boot.sort()
        lo, hi = boot[49], boot[1949]
        pred = 3 * (1 - 1/(2*J))**2
        res[f'J{J}'] = {
            'J': J, 'L': L, 'n_trails': n_trails * n_inst,
            'lam_neg': lam_n, 'lam_neg_AJ': lam_n * 2 * J,
            'lam_class': lam_c, 'lam_class_AJ': lam_c * 6 * J,
            'R': R, 'CI95': [lo, hi], 'pred_R': pred,
            'ci_contains_pred': bool(lo <= pred <= hi),
            'ci_contains_3': bool(lo <= 3.0 <= hi),
            'lag1_neg': acc['neg'][4], 'lag1_class': acc['class'][4],
            'any_neg_rate': acc['neg'][2] / acc['neg'][3],
            'any_class_rate': acc['class'][2] / acc['class'][3],
        }
        d = res[f'J{J}']
        print(f"J={J}: lam_neg={lam_n:.6f} (AJ {d['lam_neg_AJ']:.3f}) "
              f"lam_class={lam_c:.6f} (AJ {d['lam_class_AJ']:.3f}) "
              f"R={R:.4f} CI=[{lo:.4f},{hi:.4f}] pred={pred:.5f} "
              f"inCI={d['ci_contains_pred']} 3inCI={d['ci_contains_3']}", flush=True)
    print('RESULT_JSON ' + json.dumps(res))

if __name__ == '__main__':
    main()
