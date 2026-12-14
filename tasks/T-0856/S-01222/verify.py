"""Verifier (< 60 s): rebuilds the 36-bit curve from its seed (checks p, r, [r]P = O), replays the first chunk
(20 starts) of three cells and checks that every replayed capacity occurs in the stored sample, then recomputes
the headline statistics from results.json."""
import json, math, random
from g6cycle import make_curve, cube_root_unity, capacity, mul
import stats
def main():
    res = json.load(open("results.json"))
    c0 = res["curves"][0]
    rng = random.Random(424242 + c0["bits"])
    p, b, n, P = make_curve(c0["bits"], rng)
    beta = cube_root_unity(p, rng)
    curve_ok = (p, n, b, list(P), beta) == (c0["p"], c0["r"], c0["b"], c0["P"], c0["beta"]) and mul(n, P, p) is None
    member_ok = True; checked = 0
    for L, la in ((16, False), (32, False), (16, True)):
        seed = 9000 + 97 * 0 + 13 * L + 5 * la + 1000003 * 0
        caps = capacity((p, n, b, P, beta, L, la, seed, 20, int(2.5 * math.sqrt(n))))
        cell = [c for c in res["cells"] if c["curve"] == 0 and c["L"] == L and c["lookahead"] == la][0]["caps"]
        from collections import Counter
        have = Counter(cell); need = Counter(caps)
        member_ok = member_ok and all(have[k] >= v for k, v in need.items()); checked += len(caps)
    st = stats.stats(res, boots=50)
    by = {(s["bits"], s["L"], s["lookahead"]): s for s in st}
    claims_ok = by[(36, 16, False)]["short_frac"] == 1.0 and by[(36, 1024, True)]["short_frac"] < 0.05 and by[(40, 16, True)]["short_frac"] > 0.5
    print(json.dumps({"ok": bool(curve_ok and member_ok and claims_ok), "curve_ok": curve_ok, "replay_member_ok": member_ok, "replayed": checked, "claims_ok": claims_ok}))
main()
