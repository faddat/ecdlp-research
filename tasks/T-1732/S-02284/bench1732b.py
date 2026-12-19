import json, random
from collections import deque
exec(open("bench1732.py").read().split("def analyze")[0])

# xs, p, r, P, N, v2 available
def step(k, jumps, idx):
    k2 = (k + jumps[idx]) % r
    if k2 == 0: k2 = 1
    if k2 > N: k2 = r - k2
    return k2

def analyze_aug(J, variant):
    srng = random.Random(9000+J)
    jumps = [srng.randrange(1, r) for _ in range(J)]
    def trans(state):
        prev, cur = state
        x = xs[cur]
        h = ((x * 0x9E3779B97F4A7C15) >> 56) % J
        cand = step(cur, jumps, h)
        if cand == prev:
            idx = (h+1) % J if variant == "index+1" else (x >> 40) % J
            cand = step(cur, jumps, idx)
        return (cur, cand)
    # reachable augmented states from initial (0,k)
    ids = {}; states = []; nxt = []
    def get_id(s):
        if s not in ids:
            ids[s] = len(states); states.append(s); nxt.append(-1)
        return ids[s]
    init = [get_id((0, k)) for k in range(1, N+1)]
    stack = list(init)
    while stack:
        u = stack.pop()
        if nxt[u] != -1: continue
        v = get_id(trans(states[u])); nxt[u] = v
        if nxt[v] == -1: stack.append(v)
    M = len(states)
    # cycles
    indeg = [0]*M
    for u in range(M): indeg[nxt[u]] += 1
    dq = deque([u for u in range(M) if indeg[u] == 0])
    removed = [False]*M
    while dq:
        u = dq.popleft(); removed[u] = True
        v = nxt[u]; indeg[v] -= 1
        if indeg[v] == 0: dq.append(v)
    rev = [[] for _ in range(M)]
    for u in range(M): rev[nxt[u]].append(u)
    cyc_id = [0]*M; cycles = []
    for u in range(M):
        if not removed[u] and cyc_id[u] == 0:
            cyc = []; w = u
            while cyc_id[w] == 0:
                cyc_id[w] = len(cycles)+1; cyc.append(w); w = nxt[w]
            cycles.append(cyc)
    # basin over initial starts: owner propagation
    owner = cyc_id[:]; dq = deque([u for u in range(M) if cyc_id[u]])
    while dq:
        u = dq.popleft()
        for w in rev[u]:
            if owner[w] == 0: owner[w] = owner[u]; dq.append(w)
    basin_init = [0]*(len(cycles)+1)
    for u in init: basin_init[owner[u]] += 1
    best = max(range(1, len(cycles)+1), key=lambda i: basin_init[i])
    cyc = cycles[best-1]
    mv = max(v2(xs[states[u][1]]) for u in cyc)
    out = {"J": J, "variant": variant, "aug_states": M, "cycles": len(cycles),
           "largest_basin_cycle_len": len(cyc), "basin_init_frac": round(basin_init[best]/N, 6),
           "max_v2_on_cycle": mv, "jumps": jumps}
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
    print(json.dumps({k:v for k,v in out.items() if k != "jumps"}))
    return out

results = [analyze_aug(J, v) for J in [8,16,32] for v in ["index+1","highbits"]]
json.dump({"p":p,"r":r,"P":list(P),"N_classes":N,"results":results},
          open("data1732.json","w"), indent=1)
print("saved")
