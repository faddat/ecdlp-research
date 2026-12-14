import json, math, time, random
import emb, analyze
t0 = time.time()
j0, spf = emb.j0_census()                       # also asserts p = t-1 (mod r) and (t-2)^2 + 3 v^2 = 0 (mod r) on every curve
G = analyze.load_generic(); assert len(G) == 5200
spf2 = emb.spf_sieve(1 << 23)
for b, p, a, bb, N in G:
    assert spf2[p] == p and spf2[N] == N and abs(N - (p + 1)) <= 2 * math.isqrt(p) + 1 and (4 * a ** 3 + 27 * bb * bb) % p
# independent pure-Python recount of 15 generic 20-bit curves
rng = random.Random(3)
for b, p, a, bb, N in rng.sample([g for g in G if g[0] == 20], 15):
    qr = bytearray(p)
    for y in range(1, p): qr[y * y % p] = 1
    cnt = 1
    for x in range(p):
        v = (x * x * x + a * x + bb) % p; cnt += 1 if v == 0 else (2 if qr[v] else 0)
    assert cnt == N, (p, a, bb)
res = analyze.build(j0, spf2, G); S = json.load(open("analysis.json"))
for key, v in res.items():
    s = S[key]; assert v['n'] == s['n'] and abs(v['prim'] - s['prim']) < 1e-12 and abs(v['qr'] - s['qr']) < 1e-12 and abs(v['small'] - s['small']) < 1e-12, key
a = res["j0_all"]
assert a['prim_ci'][1] < a['prim_pred'] and a['qr_ci'][0] > 0.5            # CM curves: slightly fewer primitive roots, more QR
assert res["generic_all"]['prim_ci'][0] <= res["generic_all"]['prim_pred'] <= res["generic_all"]['prim_ci'][1]
print(json.dumps({"ok": True, "j0_curves": len(j0), "congruence_checked": len(j0), "generic_curves": len(G), "j0_prim_fraction": round(a['prim'], 4), "j0_prim_predicted": round(a['prim_pred'], 4), "j0_qr_fraction": round(a['qr'], 4)}))
assert time.time() - t0 < 110
