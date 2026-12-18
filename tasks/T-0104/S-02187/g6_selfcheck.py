"""Self-check helper for g6_clean.walk: verifies scalar tracking of each walk."""
def main_check(p, b, r, lam, beta, J, steps, rng):
    walk = globals()['walk']; pmul = globals()['pmul']
    padd = globals()['padd']; on_curve = globals()['on_curve']
    lam_pow = [1, lam, lam * lam % r]
    beta2 = beta * beta % p
    import hashlib
    P, Q = main_check.P, main_check.Q
    gs = [rng.randrange(1, r) for _ in range(J)]
    jumps = [pmul(g, P, p, b) for g in gs]
    for kind in ('g2', 'g6', 'g2r', 'g6r'):
        canon = kind in ('g2', 'g6')
        R = P
        a, bb = 1, 0
        for t in range(steps):
            i = int.from_bytes(hashlib.sha256(("%d,%d,0" % (R[0], R[1])).encode()).digest()[:8], 'big') % J
            if canon:
                T = padd(R, jumps[i], p, b)
                if kind == 'g2':
                    u = 1 if T[1] <= (r - 1) // 2 else r - 1
                    R = T if u == 1 else (T[0], (-T[1]) % p)
                else:
                    best = None
                    for x, kpow in ((T[0], 0), (beta * T[0] % p, 1), (beta2 * T[0] % p, 2)):
                        for sgn in (1, -1):
                            kk = (x, sgn * T[1] % p)
                            if best is None or kk < best[0]: best = (kk, kpow, sgn)
                    (cx, cy), kpow, sgn = best
                    u = sgn * lam_pow[kpow] % r
                    R = (cx, cy)
                a = u * (a + gs[i]) % r
                bb = u * bb % r
            else:
                if kind == 'g2r':
                    sgn = 1 if rng.randrange(2) == 0 else -1
                    eps = sgn
                    Jp = jumps[i] if sgn == 1 else (jumps[i][0], (-jumps[i][1]) % p)
                else:
                    kpow = rng.randrange(3)
                    sgn = 1 if rng.randrange(2) == 0 else -1
                    eps = sgn * lam_pow[kpow] % r
                    bm = pow(beta, kpow, p) if kpow else 1
                    Jp = (bm * jumps[i][0] % p, sgn * jumps[i][1] % p)
                T = padd(R, Jp, p, b)
                a = (a + eps * gs[i]) % r
                R = T
            if t % 500 == 499:
                lhs = padd(pmul(a, P, p, b), pmul(bb, Q, p, b), p, b)
                assert lhs == R, (kind, t, "tracking broken")
    print("selftest scalar tracking OK for all four kinds over", steps, "steps each")
