import itertools, json, os, re, random
p = 31
S = [0, 1, 13, 23, 25, 27, 28]
d = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(d, "Main.lean")).read()
body = re.sub(r"/-.*?-/", "", src, flags=re.S)
for bad in ("sorry", "native_decide", "admit", "axiom ", "#eval", "unsafe", "implemented_by"):
    assert bad not in body, bad
for name in ("correct_card_le_six", "avoiding31", "sharp_optimum", "uniform_optimum_six_sevenths", "attain_card", "allOK_true"):
    assert name in src, name
# 1. avoidance: all 5040 ordered sextuples of distinct labels violate (d-a)(e-c)(f-b) = (e-a)(d-b)(f-c)
bad = 0
for a, b, c, dd, e, f in itertools.permutations(S, 6):
    if ((dd - a) * (e - c) * (f - b) - (e - a) * (dd - b) * (f - c)) % p == 0:
        bad += 1
assert bad == 0
# 2. attaining fixed strategy: forms 0, X+6, -X, 1-X; history = coincidence pattern of each query vs earlier ones
forms = [(0, 0), (6, 1), (0, p - 1), (1, p - 1)]
def hist(x):
    vals = [(a + b * x) % p for a, b in forms]
    return tuple(tuple(vals[k] == vals[j] for j in range(k)) for k in range(4))
by_hist = {}
for x in S:
    by_hist.setdefault(hist(x), []).append(x)
# decoder names one label per history; best possible is the number of distinct histories
assert len(by_hist) == 6
assert sorted(len(v) for v in by_hist.values()) == [1, 1, 1, 1, 1, 2]
# 3. random adaptive search never beats 6 on S (sanity, the proof is the Lean file)
random.seed(1)
best = 0
for _ in range(20000):
    fs = [(random.randrange(p), random.randrange(p)) for _ in range(4)]
    hs = {}
    for x in S:
        vals = [(a + b * x) % p for a, b in fs]
        h = tuple(tuple(vals[k] == vals[j] for j in range(k)) for k in range(4))
        hs.setdefault(h, []).append(x)
    best = max(best, len(hs))
assert best <= 6
print(json.dumps({"ok": True, "avoiding_sextuples_checked": 5040, "histories_fixed_forms": len(by_hist), "random_best": best}))
