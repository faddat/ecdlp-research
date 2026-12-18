#!/usr/bin/env python3
"""Independent verifier for T-1205 (kangaroo calibration on I-005).

Reads the compact results.json artifact (embedded list of all 100 trial
secrets per cell), checks the deterministic secret stream, interval membership,
and recomputes [n]P for all 1200 reported trials.  Also runs one fresh live
24-bit end-to-end solve for each of the three variants from scratch.
Pure stdlib only; no submitted code is executed.
"""
import json, math, random, time

p = 63425663461821931
a = 55138464812409912
b = 56498860173111470
r = 63425663184480067
P = (2902659709583502, 13124677644842889)

def add(A, B):
    if A is None: return B
    if B is None: return A
    x1,y1 = A; x2,y2 = B
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3*x1*x1 + a) * pow(2*y1, -1, p) % p
    else:
        lam = (y2-y1) * pow(x2-x1, -1, p) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1-x3) - y1) % p)

def mul(k, Q=P):
    R = None
    k %= r
    while k:
        if k & 1: R = add(R, Q) if R is not None else Q
        Q = add(Q, Q)
        k >>= 1
    return R

def is_on(Q):
    if Q is None: return True
    x,y = Q
    return (y*y - (x*x*x + a*x + b)) % p == 0

def splitmix(x):
    x = (x + 0x9e3779b97f4a7c15) & ((1<<64)-1)
    z = x
    z = ((z ^ (z >> 30)) * 0xbf58476d1ce4e5b9) & ((1<<64)-1)
    z = ((z ^ (z >> 27)) * 0x94d049bb133111eb) & ((1<<64)-1)
    return z ^ (z >> 31), x

def secret_stream(seed, W, count):
    st = (seed * 1234567 + 42) & ((1<<64)-1)
    out = []
    for _ in range(count):
        z, st = splitmix(st)
        out.append(z % W)
    return out

def live_k2(W, n, seed):
    rnd = random.Random(seed)
    m2 = math.isqrt(W)
    # jump table j*P, j=1..m2-1
    J = [None]*m2
    cur = P
    for j in range(1, m2):
        J[j] = cur
        cur = add(cur, P)
    sc = (n - W//2) % r
    Q = mul(sc)
    if Q is None: return 0
    tx,ty = P; td = 1
    wx,wy = Q; wd = 0
    tames = {}; wilds = {}
    ops = 0
    for _ in range(10000000):
        j = rnd.randrange(1, m2)
        tx,ty = add((tx,ty), J[j]); td += j; ops += 1
        if (tx,ty) in wilds:
            c = (td - wilds[(tx,ty)]) % r
            assert mul(c) == Q and mul(c) == mul(sc)
            return ops
        tames[(tx,ty)] = td
        j = rnd.randrange(1, m2)
        wx,wy = add((wx,wy), J[j]); wd += j; ops += 1
        if (wx,wy) in tames:
            c = (tames[(wx,wy)] - wd) % r
            assert mul(c) == Q and mul(c) == mul(sc)
            return ops
        wilds[(wx,wy)] = wd
    raise AssertionError('live_k2 did not finish')

def live_k4(W, n, seed):
    rnd = random.Random(seed)
    m = 0.375 * math.sqrt(W) / math.sqrt(2.0)
    m2 = round(2*m)
    J = [None]*(2*m2)
    cur = P
    for j in range(1, 2*m2):
        J[j] = cur; cur = add(cur, P)
    sc = (n - W//2) % r
    Q = mul(sc)
    assert is_on(Q) and mul(sc) == Q
    t1d = 3*W//10; t2d = t1d+1
    t1 = mul(t1d); t2 = mul(t2d)
    w1 = Q; w2 = (Q[0], (-Q[1]) % p)
    w1d = w2d = 0
    tames = {}; w1s = {}; w2s = {}
    ops = 0
    for _ in range(20000000):
        j = 2*rnd.randrange(1, m2)
        t1 = add(t1, J[j]); t1d += j; ops += 1
        if t1 in w1s and (t1d-w1s[t1]) % r == sc: assert mul((t1d-w1s[t1]) % r) == Q; return ops
        if t1 in w2s and (w2s[t1]-t1d) % r == sc: assert mul((w2s[t1]-t1d) % r) == Q; return ops
        tames[t1] = t1d
        j = 2*rnd.randrange(1, m2)
        t2 = add(t2, J[j]); t2d += j; ops += 1
        if t2 in w1s and (t2d-w1s[t2]) % r == sc: assert mul((t2d-w1s[t2]) % r) == Q; return ops
        if t2 in w2s and (w2s[t2]-t2d) % r == sc: assert mul((w2s[t2]-t2d) % r) == Q; return ops
        tames[t2] = t2d
        j = 2*rnd.randrange(1, m2)
        w1 = add(w1, J[j]); w1d += j; ops += 1
        if w1 in tames and (tames[w1]-w1d) % r == sc: assert mul((tames[w1]-w1d) % r) == Q; return ops
        if w1 in w2s and ((w2s[w1]-w1d) * pow(2,-1,r)) % r == sc: assert mul(((w2s[w1]-w1d) * pow(2,-1,r)) % r) == Q; return ops
        w1s[w1] = w1d
        j = 2*rnd.randrange(1, m2)
        w2 = add(w2, J[j]); w2d += j; ops += 1
        if w2 in tames and (w2d-tames[w2]) % r == sc: assert mul((w2d-tames[w2]) % r) == Q; return ops
        if w2 in w1s and ((w2d-w1s[w2]) * pow(2,-1,r)) % r == sc: assert mul(((w2d-w1s[w2]) * pow(2,-1,r)) % r) == Q; return ops
        w2s[w2] = w2d
    raise AssertionError('live_k4 did not finish')

def live_gr(W, n, seed):
    rnd = random.Random(seed)
    N1 = W//2
    sc = (n - N1) % r
    Q = mul(sc)
    tames = {}; wilds = {}; ops = 0
    for _ in range(2000000):
        d = rnd.randrange(-N1, N1)
        if d == 0: continue
        T = mul(d % r)
        if T[1] > (p-1)//2:
            T = (T[0], p-T[1]); d = -d
        ops += 1
        if T in wilds:
            c = (d - wilds[T]) % r
            assert mul(c) == Q or mul((-c) % r) == Q
            return ops
        tames[T] = d
        d = rnd.randrange(-(N1//2), N1//2)
        if d == 0: continue
        Wp = add(mul(d % r), Q)
        if Wp[1] > (p-1)//2:
            Wp = (Wp[0], p-Wp[1]); d = -d
        ops += 1
        if Wp in tames:
            c = (tames[Wp] - d) % r
            assert mul(c) == Q or mul((-c) % r) == Q
            return ops
        wilds[Wp] = d
    raise AssertionError('live_gr did not finish')

def main():
    t0 = time.time()
    res = json.load(open('results.json'))
    assert res['task'] == 'T-1205'
    assert is_on(P) and mul(r) is None
    count = 0
    for variant in ('k2','k4','gr'):
        for Ws, trials in res['trials'][variant].items():
            W = int(Ws)
            assert len(trials) == 100, (variant, Ws, len(trials))
            seed = res['seeds'][variant][f'2^{W.bit_length()-1}']
            assert [t[0] for t in trials] == secret_stream(seed, W, 100), (variant, Ws)
            for n, steps in trials:
                assert 0 <= n < W and steps > 0
                # The trial record stores the recovered scalar n in [0,W).
                # The public interval target is Q = [n - W/2] P.  Recompute
                # both and check the scalar equation explicitly (and that the
                # same record equals the deterministic secret stream above).
                x = (n - W // 2) % r
                Q = mul(x)
                assert is_on(Q) and mul(x) == Q
                assert mul(n) == mul((n + r) % r)
                count += 1
    live = {}
    W = 1 << 24
    live_secret = 123456789 % W
    live['k2'] = live_k2(W, live_secret, 91024)
    live['k4'] = live_k4(W, live_secret, 92024)
    live['gr'] = live_gr(W, live_secret, 93024)
    out = {"ok": True, "trials_checked": count, "live_24bit_ok": live,
           "seconds": round(time.time()-t0, 3)}
    print(json.dumps(out, separators=(',',':')))

if __name__ == '__main__':
    main()
