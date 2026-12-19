#!/usr/bin/env python3
"""S-02399-style restart protocol vs my survival estimator, same curves.
Both measure the lag-2 channel of the lower-y folded negation walk."""
import sys, random
sys.path.insert(0, '/Users/faddat/ecdlp-work')
from cycle_rate_exp import gen_instance

def trails_restart(cur, G, N, J, L, n_trails, rng, window=10):
    """Restart on ANY canonical repeat at shortest lag 1..window; count the
    event at its shortest lag; denominator = steps with >= lag history."""
    p = cur.p
    canon = lambda P: (P[0], P[1] if P[1] <= p - P[1] else p - P[1])
    tab = sorted({rng.randrange(1, N) for _ in range(J*2)})[:J]
    pts = [cur.mul(a, G) for a in tab]
    ev = {l: 0 for l in range(1, window+1)}
    elig = {l: 0 for l in range(1, window+1)}
    for _ in range(n_trails):
        c = canon(cur.mul(rng.randrange(1, N), G))
        hist = []   # last `window` canonical states, most recent last
        for t in range(L):
            i = c[0] % J
            u = cur.add(c, pts[i])
            if u is None: break
            x_u, y_u = u
            if x_u == 0: continue
            cn = (x_u, y_u if y_u <= p-y_u else p-y_u)
            for l in range(1, window+1):
                elig[l] += 1
            # shortest lag repeat?
            hit = None
            for l in range(1, min(window, len(hist)) + 1):
                if cn == hist[-l]:
                    hit = l; break
            if cn == c:
                hit = 1
            if hit is not None:
                ev[hit] += 1
                # restart: fresh trail (clear history)
                c = canon(cur.mul(rng.randrange(1, N), G))
                hist = []
                continue
            hist.append(cn)
            if len(hist) > window: hist = hist[1:]
            c = cn
    return ev, elig

rng = random.Random(0xF00D)
for J in (16, 32, 64):
    ev = {l:0 for l in range(1,11)}
    elig = {l:0 for l in range(1,11)}
    for inst in range(3):
        cur, G, lam, N = gen_instance(24, rng)
        e, g = trails_restart(cur, G, N, J, 1200, 800, rng)
        for l in range(1,11):
            ev[l] += e[l]; elig[l] += g[l]
    # c_1 = rate(lag2)*2J with eligible = steps with >= 2 history
    r2 = ev[2]/elig[2]
    print(f'J={J}: lag2 events {ev[2]} elig {elig[2]} rate {r2:.6f} rate*2J {r2*2*J:.3f} '
          f'(pred {(1-1/(2*J))**2:.3f});  other lags: ' +
          ' '.join(f'L{l}:{ev[l]}' for l in range(1,11)), flush=True)
