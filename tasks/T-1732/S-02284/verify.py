import json, random
from collections import deque

data = json.load(open("data.json"))
p, r, P = data["p"], data["r"], tuple(data["P"])
N = data["N_classes"]

def is_prime(n):
    if n < 2: return False
    for q in [2,3,5,7,11,13,17,19,23,29,31,37]:
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in [2,3,5,7,11,13]:
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def add(Pt, Q, p):
    if Pt is None: return Q
    if Q is None: return Pt
    x1,y1 = Pt; x2,y2 = Q
    if x1 == x2 and (y1+y2) % p == 0: return None
    lam = (3*x1*x1*pow(2*y1,-1,p) if Pt == Q else (y2-y1)*pow(x2-x1,-1,p)) % p
    x3 = (lam*lam-x1-x2) % p
    return (x3, (lam*(x1-x3)-y1) % p)

def mul(k, Pt, p):
    R = None
    while k:
        if k & 1: R = add(R, Pt, p)
        Pt = add(Pt, Pt, p); k >>= 1
    return R

assert is_prime(p) and is_prime(r) and p == 6*r-1 and N == (r-1)//2
assert (P[1]*P[1] - P[0]**3 - 1) % p == 0 and mul(r, P, p) is None

xs = [0]*(N+1); Q = None
for k in range(1, r):
    Q = add(Q, P, p)
    if k <= N: xs[k] = Q[0]

def v2(n): return (n & -n).bit_length()-1 if n else 999

def analyze(J, variant, jumps):
    def step(k, idx):
        k2 = (k + jumps[idx]) % r
        if k2 == 0: k2 = 1
        return r-k2 if k2 > N else k2
    def trans(state):
        prev, cur = state; x = xs[cur]
        h = ((x * 0x9E3779B97F4A7C15) >> 56) % J
        cand = step(cur, h)
        if cand == prev:
            idx = (h+1) % J if variant == "index+1" else (x >> 40) % J
            cand = step(cur, idx)
        return (cur, cand)
    ids, states, nxt = {}, [], []
    def get_id(s):
        if s not in ids: ids[s] = len(states); states.append(s); nxt.append(-1)
        return ids[s]
    init = [get_id((0, k)) for k in range(1, N+1)]
    stack = list(init)
    while stack:
        u = stack.pop()
        if nxt[u] != -1: continue
        v = get_id(trans(states[u])); nxt[u] = v
        if nxt[v] == -1: stack.append(v)
    M = len(states)
    indeg = [0]*M
    for u in range(M): indeg[nxt[u]] += 1
    dq = deque([u for u in range(M) if indeg[u] == 0]); removed = [False]*M
    while dq:
        u = dq.popleft(); removed[u] = True
        v = nxt[u]; indeg[v] -= 1
        if indeg[v] == 0: dq.append(v)
    rev = [[] for _ in range(M)]
    for u in range(M): rev[nxt[u]].append(u)
    cyc_id = [0]*M; cycles = []
    for u in range(M):
        if not removed[u] and cyc_id[u] == 0:
            cyc, w = [], u
            while cyc_id[w] == 0:
                cyc_id[w] = len(cycles)+1; cyc.append(w); w = nxt[w]
            cycles.append(cyc)
    owner = cyc_id[:]; dq = deque([u for u in range(M) if cyc_id[u]])
    while dq:
        u = dq.popleft()
        for w in rev[u]:
            if owner[w] == 0: owner[w] = owner[u]; dq.append(w)
    basin_init = [0]*(len(cycles)+1)
    for u in init: basin_init[owner[u]] += 1
    best = max(range(1, len(cycles)+1), key=lambda i: basin_init[i])
    mv = max(v2(xs[states[u][1]]) for u in cycles[best-1])
    out = {"J": J, "variant": variant, "aug_states": M, "cycles": len(cycles),
           "largest_basin_cycle_len": len(cycles[best-1]),
           "basin_init_frac": round(basin_init[best]/N, 6), "max_v2_on_cycle": mv}
    for DB in sorted({8, mv+1}):
        dist = [-1]*M; dq = deque()
        for u in range(M):
            if v2(xs[states[u][1]]) >= DB: dist[u] = 0; dq.append(u)
        while dq:
            u = dq.popleft()
            for w in rev[u]:
                if dist[w] < 0: dist[w] = dist[u]+1; dq.append(w)
        trapped = sum(1 for u in init if dist[u] < 0)
        caps = {}
        for m in [1,2,4,8,16]:
            cap = m * (1 << DB)
            e = sum(cap if dist[u] < 0 else min(dist[u], cap) for u in init)/N
            caps[str(m)] = {"cap": cap, "E_min_T_cap": round(e,2),
                            "E_over_inv_theta": round(e/2**DB,4)}
        out[f"DB{DB}"] = {"trapped_init_frac": round(trapped/N,6), "caps": caps}
    return out

summary = {}
for res in data["results"]:
    got = analyze(res["J"], res["variant"], res["jumps"])
    for k, v in got.items():
        assert res[k] == v, (res["J"], res["variant"], k, res[k], v)
    dbstar = res["max_v2_on_cycle"] + 1
    key = f"J{res['J']}_{res['variant']}"
    summary[key] = {
        "cycles": res["cycles"], "basin_init_frac": res["basin_init_frac"],
        "DB_star": dbstar,
        "trapped_frac_DBstar": res[f"DB{dbstar}"]["trapped_init_frac"],
        "trapped_frac_DB8": res["DB8"]["trapped_init_frac"],
        "E_over_inv_theta_cap16_DBstar": res[f"DB{dbstar}"]["caps"]["16"]["E_over_inv_theta"],
    }
print(json.dumps({"curve_r": r, "N_classes": N, "rows": summary}, sort_keys=True))
