import json, math
res = json.load(open("results.json"))
P = [3,5,7,11,13,17,19,23,29,31,37,41,43,47]
def coll(r, pts):
    assert len(set(pts)) == len(pts) and (1, 0) in pts and (0, 1) in pts
    assert all(0 <= a < r and 0 <= b < r for a, b in pts)
    S = set()
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            da = (pts[i][0] - pts[j][0]) % r; db = (pts[i][1] - pts[j][1]) % r
            if db: S.add((-da * pow(db, -1, r)) % r)   # a_i + b_i n = a_j + b_j n
    return S
def minlb(need):  # least t with t(t-1)/2 >= need
    t = 2
    while t * (t - 1) // 2 < need: t += 1
    return t
table = []
for r in P:
    c0 = res["mode0_all_n"][str(r)]; assert coll(r, [tuple(p) for p in c0]) == set(range(r))
    T0 = len(c0); lb0 = minlb(r); assert T0 == lb0     # pair bound C(t,2) >= r  => optimal
    lb_task = math.ceil((1 + math.sqrt(8 * r - 7)) / 2); assert lb_task == minlb(r - 1)
    c1 = res["mode1_nonzero_n"].get(str(r), c0)
    assert coll(r, [tuple(p) for p in c1]) >= set(range(1, r)); T1 = len(c1); assert T1 == minlb(r - 1)
    bsgs = 2 * math.isqrt(r - 1) + 2 if math.isqrt(r) ** 2 != r else 2 * math.isqrt(r)
    table.append((r, T0, T1, lb_task, bsgs, round(T0 / math.sqrt(r), 3)))
print(json.dumps({"ok": True, "primes": len(table), "all_attain_pair_bound": True, "T_star": {r: t0 for r, t0, *_ in table}}))
