#!/usr/bin/env python3
"""T-1002 verifier. Pure Python 3 standard library.

Default run (about 40 s):  python3 verify.py
  1. regenerates the 596-prime sample from the seed and certifies every prime (deterministic Miller-Rabin);
     (primes are not stored: the sample is regenerated, and the data files are aligned to its order)
  2. recomputes B_min(r) for ALL 596 primes by enumerating every B-smooth integer up to 2^44+2^23 (B <= 41)
     and intersecting with the Hasse windows, so the minimality of every stored B_min is checked exactly;
     the same pass recomputes the number of B-smooth window integers for B in {11,...,41};
  3. re-factors every stored winning order and every stored CM order (trial division);
  4. recomputes Hurwitz class numbers for 4 small primes, checks sum H = 2r, compares with brute-force
     curve counting at r=101 and r=103 (Deuring weights), and compares with the stored smoothness probabilities;
  5. re-derives every CM hit (Cornacchia) for a sample of 20 primes;
  6. recomputes all census statistics, fits, bootstrap intervals, HK comparison and B*(r) tables from
     the stored data (seeded) and compares them with results.json.
`python3 verify.py --emit` rewrites results.json from the stored data (used by the author).
"""
import json, math, random, sys, time, os, bisect
HERE = os.path.dirname(os.path.abspath(__file__))
def J(name): return json.load(open(os.path.join(HERE, name)))

# ---------------------------------------------------------------- primes
SMALL = [2,3,5,7,11,13,17,19,23,29,31,37,41]
def is_prime(n):
    if n < 2: return False
    for p in SMALL:
        if n % p == 0: return n == p
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in SMALL:                      # deterministic for n < 3.3e24
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def small_primes(n):
    s = bytearray([1])*(n+1); s[:2] = b'\0\0'
    for i in range(2, int(n**.5)+1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
SP = small_primes(2000)
PR = [p for p in SP if p <= 1000]
def _rho(n):
    if n % 2 == 0: return 2
    c = 1
    while True:
        x = y = 2; d = 1
        while d == 1:
            x = (x*x+c) % n; y = (y*y+c) % n; y = (y*y+c) % n
            d = math.gcd(abs(x-y), n)
        if d != n: return d
        c += 1
def factor(n):
    f = {}
    for p in SP:
        if p*p > n: break
        while n % p == 0: f[p] = f.get(p, 0)+1; n //= p
    st = [n] if n > 1 else []
    while st:
        m = st.pop()
        if m == 1: continue
        if is_prime(m): f[m] = f.get(m, 0)+1; continue
        d = _rho(m); st += [d, m//d]
    return dict(sorted(f.items()))
def pplus(n): return max(factor(n)) if n > 1 else 1
BINS = [(16,19,100),(20,23,100),(24,27,100),(28,31,100),(32,35,100),(36,39,20),(40,44,20)]
def gen_sample(seed=20261217):
    rng = random.Random(seed); out = []
    for lo, hi, cnt in BINS:
        chosen = set(); k = 0; lens = list(range(lo, hi+1))
        while len(chosen) < cnt:
            b = lens[k % len(lens)]; k += 1
            while True:
                p = rng.randrange(1 << (b-1), 1 << b) | 1
                if is_prime(p) and p not in chosen: break
            chosen.add(p)
        out += [{"r": p, "bits": p.bit_length(), "bin": f"{lo}-{hi}", "set": "main"} for p in sorted(chosen)]
    for lo, hi, _ in BINS:
        chosen = set(); k = 0; lens = list(range(lo, hi+1))
        while len(chosen) < 8:
            b = lens[k % len(lens)]; k += 1
            while True:
                q = rng.randrange(1 << (b-2), 1 << (b-1)) | 1
                p = 2*q+1
                if p.bit_length() == b and is_prime(q) and is_prime(p) and p not in chosen and pplus(p+1) > p**0.45: break
            chosen.add(p)
        out += [{"r": p, "bits": p.bit_length(), "bin": f"{lo}-{hi}", "set": "safe_nonsmooth"} for p in sorted(chosen)]
    return out
THRESH = [11,13,17,19,23,29,31,37,41,53,67,97,127,199,307,503,997,1999,4001,9973,19997,39989,99991]
THRESH_HI = [B for B in THRESH if B > 41]
def window(r):
    m = math.isqrt(4*r); return r+1-m, r+1+m

# ---------------------------------------------------------------- smooth enumeration (exact B_min for all primes)
def enumerate_windows(primes_list, cap=41):
    """DFS over all integers <= hi_max whose primes are all <= cap; for each Hasse window record
    min P+ , number of cap-smooth integers per threshold (<=cap)."""
    wins = sorted((window(r) + (r,) for r in primes_list))
    los = [w[0] for w in wins]; his = [w[1] for w in wins]
    hi_max = max(his)
    ps = [p for p in PR if p <= cap]
    thr = [B for B in THRESH if B <= cap]
    # window index lookup: windows are disjoint here (checked below)
    maxspan = 4   # a window containing n is among the last 4 windows with lo <= n (asserted here)
    for i in range(len(wins)):
        assert i < maxspan or wins[i-maxspan][1] < wins[i][0], "more than 4 overlapping windows"
    bmin = {w[2]: 10**9 for w in wins}
    cnt = {w[2]: {B: 0 for B in thr} for w in wins}
    npr = len(ps)
    bl = bisect.bisect_right
    lo0 = los[0]; hiN = hi_max
    # n=1 handled separately (never in a window); children of 1 start the DFS, state = (n, index of largest prime)
    stack = [(p, k) for k, p in enumerate(ps)]
    pop = stack.pop; push = stack.append
    while stack:
        n, j = pop()
        if n >= lo0:
            k = bl(los, n)-1
            kk = k
            while kk >= 0 and kk > k-maxspan:
                if n <= his[kk]:
                    r = wins[kk][2]; pp = ps[j]
                    if pp < bmin[r]: bmin[r] = pp
                    c = cnt[r]
                    for B in thr:
                        if pp <= B: c[B] += 1
                kk -= 1
        for k2 in range(j, npr):
            m = n*ps[k2]
            if m > hiN: break
            push((m, k2))
    return bmin, cnt

def min_window_scan(r):
    """pure python direct scan (used for small primes)"""
    lo, hi = window(r)
    return min(pplus(n) for n in range(lo, hi+1))

# ---------------------------------------------------------------- Hurwitz class numbers
def H6(D):
    tot = 0; a = 1
    while 3*a*a <= D:
        b = -a+1
        if (b-D) % 2: b += 1
        while b <= a:
            n = b*b+D
            if n % (4*a) == 0:
                c = n//(4*a)
                if c >= a and not (c == a and b < 0):
                    tot += 2 if (a == b == c) else (3 if (a == c and b == 0) else 6)
            b += 2
        a += 1
    return tot
def hk_weights(r):
    m = math.isqrt(4*r); h = [H6(4*r-t*t) for t in range(m+1)]
    assert h[0]+2*sum(h[1:]) == 12*r, "class number relation"
    return h
def brute_trace_counts(r):
    """number of (A,B) with 4A^3+27B^2 != 0 mod r per order N, by Legendre sums"""
    leg = [0]*r
    for x in range(1, r): leg[x*x % r] = 1
    chi = [(-1 if leg[a] == 0 else 1) if a else 0 for a in range(r)]
    cnt = {}
    for A in range(r):
        for B in range(r):
            if (4*A**3+27*B*B) % r == 0: continue
            s = 0
            for x in range(r): s += chi[(x**3+A*x+B) % r]
            N = r+1+s; cnt[N] = cnt.get(N, 0)+1
    return cnt

# ---------------------------------------------------------------- CM (Cornacchia for 4p)
def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(a, (p+1)//4, p)
    q = p-1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    c = pow(z, q, p); x = pow(a, (q+1)//2, p); t = pow(a, q, p); m = s
    while t != 1:
        i = 0; tt = t
        while tt != 1: tt = tt*tt % p; i += 1
        b = pow(c, 1 << (m-i-1), p); x = x*b % p; c = b*b % p; t = t*c % p; m = i
    return x
def cornacchia4(D, r):
    k = sqrt_mod(-D, r)
    if k is None: return None
    x0 = k
    if (x0-D) % 2: x0 = r-x0
    a = 2*r; b = x0; l = math.isqrt(2*r)
    while b > l: a, b = b, a % b
    c = 4*r-b*b
    if c % D: return None
    v2 = c//D; v = math.isqrt(v2)
    if v*v != v2: return None
    return b, v
def smooth_info(N, Bmax=99991):
    """(P+, sum e*sqrt q) if every prime factor of N is <= Bmax else None (exact factorisation)"""
    f = factor(N)
    if max(f) > Bmax: return None
    return max(f), sum(e*math.sqrt(p) for p, e in f.items())

def squarefree(n):
    for p in PR:
        if p*p > n: break
        if n % (p*p) == 0: return False
    return True
def load_discs(nd):
    L = []
    for line in open(os.path.join(HERE, 'cn_used.txt')):
        D, h = map(int, line.split()); L.append((h, D))
    assert len(L) == nd
    return L
def class_number(D):
    """h(-D): primitive reduced forms of discriminant -D"""
    h = 0; a = 1
    while 3*a*a <= D:
        b = -a+1
        if (b-D) % 2: b += 1
        while b <= a:
            n = b*b+D
            if n % (4*a) == 0:
                c = n//(4*a)
                if c >= a and not (c == a and b < 0) and math.gcd(math.gcd(a, abs(b)), c) == 1: h += 1
            b += 2
        a += 1
    return h
def cm_search(r, discs):
    first = {B: None for B in THRESH}; tried = 0; left = set(THRESH)
    for h, D in discs:
        tried += 1
        res = cornacchia4(D, r)
        if res is None: continue
        t, v = res
        if v == 0: continue
        for s in (1, -1):
            N = r+1+s*t; inf = smooth_info(N)
            if inf is None: continue
            pp, qc = inf
            for B in list(left):
                if pp <= B:
                    first[B] = {"tried": tried, "h": h, "D": D, "t": t, "v": v, "N": N, "pplus": pp, "qc": qc}; left.discard(B)
        if not left: break
    return first

# ---------------------------------------------------------------- statistics
def mean(x): return sum(x)/len(x)
def median(x):
    s = sorted(x); n = len(s)
    return s[n//2] if n % 2 else 0.5*(s[n//2-1]+s[n//2])
def pct(sorted_x, q):
    return sorted_x[min(len(sorted_x)-1, max(0, int(q*len(sorted_x))))]
def ols(x, y):
    n = len(x); mx = mean(x); my = mean(y)
    sxx = sum((a-mx)**2 for a in x); sxy = sum((a-mx)*(b-my) for a, b in zip(x, y))
    b = sxy/sxx; a = my-b*mx
    rmse = math.sqrt(sum((yy-(a+b*xx))**2 for xx, yy in zip(x, y))/n)
    return a, b, rmse
def fit_models(rows):
    lr = [math.log(e['r']) for e in rows]; y = [math.log(e['bmin']) for e in rows]
    zs = {"power": lr,
          "cep": [math.sqrt(l*math.log(l)) for l in lr],
          "polylog": [math.log(l) for l in lr]}
    out = {}
    for name, x in zs.items():
        a, b, rm = ols(x, y)
        out[name] = {"intercept": a, "slope": b, "rmse_lnB": rm}
    # leave-one-bin-out cross validation
    bins = sorted(set(e['bin'] for e in rows))
    for name, x in zs.items():
        se = 0; n = 0
        for bn in bins:
            tr = [i for i, e in enumerate(rows) if e['bin'] != bn]; te = [i for i, e in enumerate(rows) if e['bin'] == bn]
            a, b, _ = ols([x[i] for i in tr], [y[i] for i in tr])
            for i in te: se += (y[i]-(a+b*x[i]))**2; n += 1
        out[name]["loo_bin_rmse_lnB"] = math.sqrt(se/n)
    # bootstrap CI of slope
    rng = random.Random(11); nb = 1000
    for name, x in zs.items():
        sl = []
        for _ in range(nb):
            idx = [rng.randrange(len(x)) for _ in x]
            sl.append(ols([x[i] for i in idx], [y[i] for i in idx])[1])
        sl.sort(); out[name]["slope_ci95"] = [pct(sl, .025), pct(sl, .975)]
    # extrapolations to 64/128/256-bit (illustration only)
    ext = {}
    for bits in (64, 128, 256):
        l = bits*math.log(2); xv = {"power": l, "cep": math.sqrt(l*math.log(l)), "polylog": math.log(l)}
        ext[str(bits)] = {k: math.exp(out[k]["intercept"]+out[k]["slope"]*xv[k]) for k in out}
    return out, ext

def census_summary(census):
    res = {}
    for st in ("main", "safe_nonsmooth"):
        for bn in sorted(set(e['bin'] for e in census)):
            v = sorted(e['bmin'] for e in census if e['bin'] == bn and e['set'] == st)
            if v: res[f"{st}:{bn}"] = {"n": len(v), "min": v[0], "median": median(v), "max": v[-1], "mean": mean(v)}
    return res

def hk_summary(hk):
    rng = random.Random(5); out = {}
    for B in (23, 41, 97, 997):
        for bn in sorted(set(o['bin'] for o in hk)):
            sel = [o for o in hk if o['bin'] == bn]
            pu = [o['p_unif'][str(B)] for o in sel]; ph = [o['p_hk'][str(B)] for o in sel]
            rat = sum(ph)/sum(pu); bs = []
            for _ in range(1000):
                idx = [rng.randrange(len(sel)) for _ in sel]
                bs.append(sum(ph[i] for i in idx)/sum(pu[i] for i in idx))
            bs.sort()
            out[f"B{B}:{bn}"] = {"n": len(sel), "ratio": rat, "ci95": [pct(bs, .025), pct(bs, .975)]}
    return out

def rho_fit(hk):
    """per threshold B: ln(p_hk/p_unif) = a + b*bits (OLS over HK primes with p_unif>0)"""
    fit = {}
    for B in THRESH:
        x = []; y = []
        for o in hk:
            pu = o['p_unif'][str(B)]; ph = o['p_hk'][str(B)]
            if pu > 0 and ph > 0: x.append(o['bits']); y.append(math.log(ph/pu))
        if len(x) >= 10 and len(set(x)) > 2:
            a, b, _ = ols(x, y); fit[str(B)] = (a, b)
    return fit

OMEGAS = (10, 1000, 100000)
def bstar_tables(census, hk, cm, qbar):
    hkd = {o['r']: o for o in hk}; cmd = {e['r']: e for e in cm}
    rf = rho_fit(hk)
    rows = []
    for e in census:
        r = e['r']; L = math.log2(r); W = e['W']; cc = L**4      # point-counting cost model kappa_s=1
        rec = {"r": r, "bits": e['bits'], "bin": e['bin'], "set": e['set']}
        for om in OMEGAS:
            best = {}
            # random sampling, exact HK weights where available, else HK-corrected uniform
            for model in ("random_hk", "random_corr", "cm"):
                bb = None
                for B in THRESH:
                    sB = str(B)
                    if model == "cm":
                        f = cmd[r]['first'][sB]
                        if not f: continue
                        search = f['tried']*4*L + f['h']**2*L      # per-D Legendre/sqrt/Cornacchia + one class-poly root
                        Q = 2*(L*L+f['qc'])
                    else:
                        pu = e['unif'][sB]/W
                        if model == "random_hk":
                            if r not in hkd: continue
                            p = hkd[r]['p_hk'][sB]; q = qbar.get(str(e['bits']), {}).get(sB)
                        else:
                            if sB not in rf: continue
                            a, b = rf[sB]; p = pu*math.exp(a+b*e['bits']) if r not in hkd else hkd[r]['p_hk'][sB]
                            q = qbar.get(str(e['bits']), {}).get(sB)
                        if p <= 0 or q is None: continue
                        p = min(p, 1.0)
                        search = cc/p; Q = 2*(L*L+q)
                    tot = search+om*Q
                    if bb is None or tot < bb[0]: bb = (tot, B, search, Q)
                if bb: best[model] = {"B": bb[1], "total": bb[0], "search": bb[2], "oracle_calls": bb[3]}
            rec[f"w{om}"] = best
        rows.append(rec)
    # aggregate: median B* per bin with bootstrap CI
    rng = random.Random(3); agg = {}
    for om in OMEGAS:
        for model in ("random_hk", "random_corr", "cm"):
            for bn in sorted(set(r['bin'] for r in rows)):
                v = [r[f"w{om}"][model]["B"] for r in rows if r['bin'] == bn and r['set'] == 'main' and model in r[f"w{om}"]]
                tot = [r['bits'] for r in rows if r['bin'] == bn and r['set'] == 'main']
                nmain = len(tot)
                if not v: agg[f"w{om}:{model}:{bn}"] = {"n_defined": 0, "n_main": nmain}; continue
                meds = []
                for _ in range(1000):
                    meds.append(median([v[rng.randrange(len(v))] for _ in v]))
                meds.sort()
                c = [r[f"w{om}"][model]["total"] for r in rows if r['bin'] == bn and r['set'] == 'main' and model in r[f"w{om}"]]
                agg[f"w{om}:{model}:{bn}"] = {"n_defined": len(v), "n_main": nmain, "median_Bstar": median(v), "ci95": [pct(meds, .025), pct(meds, .975)],
                                               "median_total_cost": median(c)}
    return rows, agg, {k: v for k, v in rf.items()}

def cm_summary(cm):
    out = {}
    for B in (23, 41, 97, 997):
        for bn in sorted(set(e['bin'] for e in cm)):
            s = [e['first'][str(B)] for e in cm if e['bin'] == bn and e['set'] == 'main']
            ok = [x for x in s if x]
            out[f"B{B}:{bn}"] = {"reached": len(ok), "n": len(s), "median_tried": median([x['tried'] for x in ok]) if ok else None}
    return out

_SMOOTH_CACHE = {}
def smooth_cached(N):
    if N not in _SMOOTH_CACHE: _SMOOTH_CACHE[N] = smooth_info(N)
    return _SMOOTH_CACHE[N]
def build_data(sample, bmin, cnt):
    """expand compact data files into the row structures used by the statistics code"""
    C = J('data_census.json'); Hk = J('data_hk.json'); Cm = J('data_cm.json')
    census = []
    for i, e in enumerate(sample):
        r = e['r']; W = 2*math.isqrt(4*r)+1
        unif = {str(B): cnt[r][B] for B in THRESH if B <= 41}
        for B, v in zip(THRESH_HI, C['unif_hi'][i]): unif[str(B)] = v
        census.append({"r": r, "bits": e['bits'], "bin": e['bin'], "set": e['set'], "W": W, "bmin": bmin[r], "stored_bmin": C['bmin'][i],
                       "winner": C['winner'][i], "unif": unif})
    cd = {e['r']: e for e in census}
    hk = []
    for j, r in enumerate(Hk['r']):
        e = cd[r]; o = {"r": r, "bits": e['bits'], "bin": e['bin'], "p_unif": {}, "p_hk": {}}
        for k, B in enumerate(THRESH):
            o['p_unif'][str(B)] = e['unif'][str(B)]/e['W']; o['p_hk'][str(B)] = Hk['p_hk'][j][k]
        hk.append(o)
    disc = {D: h for h, D in load_discs(Cm['discs'])}
    cm = []
    for e, (hits, idx) in zip(census, Cm['rows']):
        r = e['r']; ex = []
        for tried, D, t, sg in hits:
            v2, rem = divmod(4*r-t*t, D); assert rem == 0
            v = math.isqrt(v2); assert v*v == v2
            N = r+1+sg*t; pp, qc = smooth_cached(N)
            ex.append({"tried": tried, "h": disc[D], "D": D, "t": t, "v": v, "N": N, "pplus": pp, "qc": qc})
        cm.append({"r": r, "bits": e['bits'], "bin": e['bin'], "set": e['set'],
                   "first": {str(B): (ex[i] if i >= 0 else None) for B, i in zip(THRESH, idx)}})
    return census, hk, cm, C['qbar'], Cm['discs']
def compute_all(census, hk, cm, qbar):
    main = [e for e in census if e['set'] == 'main']
    fits, ext = fit_models(main)
    rows, agg, rf = bstar_tables(census, hk, cm, qbar)
    return {"census_summary": census_summary(census), "fits": fits, "extrapolation_Bmin": ext,
            "hk_summary": hk_summary(hk), "cm_summary": cm_summary(cm), "bstar_agg": agg,
            "bstar_example_rows": [r for r in rows if r['set'] == 'main'][::200]}

def close(a, b, tol=1e-9):
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k], tol) for k in a)
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(close(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, float) or isinstance(b, float):
        return b is not None and a is not None and abs(a-b) <= tol*max(1, abs(a), abs(b))
    return a == b

# ---------------------------------------------------------------- main
def main():
    t0 = time.time()
    ok = True; info = {}
    def check(name, cond, extra=None):
        nonlocal ok
        if not cond: ok = False; print('FAIL', name, extra if extra is not None else '')
    # 1 primes (regenerated from the seed, not stored)
    sample = gen_sample()
    check('all_prime', all(is_prime(e['r']) for e in sample))
    check('bins', all(sum(1 for e in sample if e['bin'] == f"{lo}-{hi}" and e['set'] == 'main') == c for lo, hi, c in BINS))
    for e in sample:
        if e['set'] == 'safe_nonsmooth':
            q = (e['r']-1)//2
            check('safe', is_prime(q) and pplus(e['r']+1) > e['r']**0.45, e['r'])
    info['primes'] = len(sample); info['main'] = sum(1 for e in sample if e['set'] == 'main')
    # 2 exact B_min for all primes
    bmin, cnt = enumerate_windows([e['r'] for e in sample], 41)
    census, hk, cm, qbar, ndisc = build_data(sample, bmin, cnt)
    bad = [e['r'] for e in census if e['bmin'] != e['stored_bmin']]
    check('bmin_all_exact', not bad, bad[:3])
    info['bmin_recomputed'] = len(census); info['max_bmin'] = max(e['bmin'] for e in census)
    # 3 winners
    for e in census:
        lo, hi = window(e['r']); N = e['winner']; f = factor(N)
        check('winner_in_window', lo <= N <= hi, e['r'])
        check('winner_pplus', max(f) == e['bmin'], (e['r'], f))
    info['winners_refactored'] = len(census)
    ds = 0
    for e in [x for x in census if x['bits'] <= 22][::12]:
        check('direct_scan', min_window_scan(e['r']) == e['bmin'], e['r']); ds += 1
    info['direct_scans'] = ds
    # 4 HK / Deuring
    for r in (101, 103):
        h = hk_weights(r); cn = brute_trace_counts(r); okk = True
        for N, c in cn.items():
            if c*12 != (r-1)*h[abs(r+1-N)]: okk = False
        check(f'deuring_{r}', okk)
    hkd = {o['r']: o for o in hk}
    small = sorted([r for r in hkd if r < 2**17])[:4]
    for r in small:
        h = hk_weights(r); lo, hi = window(r)
        for B in (11, 41, 97):
            pu = 0; ph = 0.0
            for N in range(lo, hi+1):
                if pplus(N) <= B: pu += 1; ph += h[abs(r+1-N)]/(12*r)
            check('hk_prob', abs(ph-hkd[r]['p_hk'][str(B)]) <= 1e-5*max(ph, 1e-9) and abs(pu/(hi-lo+1)-hkd[r]['p_unif'][str(B)]) < 1e-15, (r, B))
    info['hk_primes_rechecked'] = len(small)
    # 5 CM
    discs = load_discs(ndisc); dmap = {D: h for h, D in discs}
    check('disc_fundamental_sorted', discs == sorted(discs) and all((squarefree(D) if D % 4 == 3 else ((D//4) % 4 in (1, 2) and squarefree(D//4))) for h, D in discs))
    smallD = [(h, D) for h, D in discs if D < 4000][:40]
    for h, D in smallD: check('class_number', class_number(D) == h, (D, h))
    nh = 0
    for e in cm:
        for B, f in e['first'].items():
            if f:
                nh += 1
                check('cm_eq', f['t']**2+f['D']*f['v']**2 == 4*e['r'])
                check('cm_order', abs(f['N']-e['r']-1) == f['t'] and f['pplus'] <= int(B))
    info['cm_hits_checked'] = nh
    for e in cm[::30]:
        again = cm_search(e['r'], discs)
        check('cm_rederive', all(((again[int(B)] is None) == (f is None)) and (f is None or again[int(B)]['N'] == f['N']) for B, f in e['first'].items()), e['r'])
    info['cm_rederived'] = len(cm[::30])
    # 6 statistics
    R = compute_all(census, hk, cm, qbar)
    if '--emit' in sys.argv:
        json.dump(R, open(os.path.join(HERE, 'results.json'), 'w'), separators=(',', ':'), sort_keys=True); print('emitted'); return
    S = J('results.json')
    check('results_json', close(R, S, 1e-9))
    info['seconds'] = round(time.time()-t0, 1)
    out = {"ok": ok, "primes": info['primes'], "main_primes": info['main'], "bmin_recomputed_exact": info['bmin_recomputed'],
           "max_bmin": info['max_bmin'], "winners_refactored": info['winners_refactored'], "cm_hits_checked": info['cm_hits_checked'],
           "hk_primes_rechecked": info['hk_primes_rechecked']}
    print(json.dumps(out, sort_keys=True, separators=(',', ':')))
    sys.stderr.write(f"elapsed {info['seconds']} s\n")
    sys.exit(0 if ok else 1)
if __name__ == '__main__': main()
