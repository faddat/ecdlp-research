import itertools, json, math, sys

def pinned_count(elems, r):
    """number of distinct secrets n pinned by some pair of elements (a,b),(a',b') with b != b':  a+bn = a'+b'n"""
    pins = set()
    el = list(elems)
    for i in range(len(el)):
        a, b = el[i]
        for j in range(i + 1, len(el)):
            a2, b2 = el[j]
            if b != b2:
                pins.add(((a2 - a) * pow(b - b2, -1, r)) % r)
    return len(pins)

def expand(state, r):
    el = sorted(state); out = set()
    for x in el:
        for y in el:
            s = ((x[0] + y[0]) % r, (x[1] + y[1]) % r)
            if s not in state: out.add(frozenset(state | {s}))
            d = ((x[0] - y[0]) % r, (x[1] - y[1]) % r)
            if d != (0, 0) or True:
                if d not in state: out.add(frozenset(state | {d}))
    return out

def search(r, tmax):
    start = frozenset({(1, 0), (0, 1)})   # P = 1 + 0 n, Q = 0 + 1 n
    layer = {start}; res = []
    for t in range(0, tmax + 1):
        best = max(pinned_count(s, r) for s in layer)
        succ = min(r, best + 1)
        res.append({"t": t, "states": len(layer), "max_pinned": best, "opt_num": succ, "opt": f"{succ}/{r}", "generic_bound": min(r, math.comb(t + 2, 2) + 1)})
        if succ == r: break
        nxt = set()
        for s in layer: nxt |= expand(s, r)
        layer = nxt
    return res

if __name__ == "__main__":
    out = {}
    for r in (5, 7, 11, 13):
        out[r] = search(r, 6); print(r, [(x["t"], x["opt"], x["generic_bound"], x["states"]) for x in out[r]], flush=True)
    json.dump(out, open("agm_results.json", "w"), indent=1)
