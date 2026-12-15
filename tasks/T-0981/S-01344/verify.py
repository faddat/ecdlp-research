import os, re, math, time
t0 = time.time()
try: d = os.path.dirname(os.path.abspath(__file__))
except NameError: d = os.getcwd()
src = open(os.path.join(d, "Main.lean")).read()
body = re.sub(r"/-.*?-/", "", src, flags=re.S)
for bad in ("sorry", "native_decide", "axiom", "#eval", "#check", "#print", "macro", "admit", "unsafe", "implemented_by"):
    assert bad not in body, bad
for name in ("ParStrategy", "elapsed_lower_bound", "par_full_range_elapsed", "par_interval_elapsed", "inst_par_7", "inst_par_11", "inst_par_13", "inst_par_17", "round_local"):
    assert name in src, name
assert src.count("theorem ") >= 36
# numeric sanity of the stated inequalities: smallest t allowed by 2(|S|-1) <= mt(mt-1) against t >= (sqrt(2|S|)-1)/m
rows = 0
for S in range(2, 400):
    for m in (1, 2, 3, 4, 8, 16, 64):
        t = 0
        while 2 * (S - 1) > m * t * (m * t - 1): t += 1
        assert t >= (math.sqrt(2 * S) - 1) / m - 1e-12 and 2 * S <= (m * t) ** 2 + 2
        rows += 1
# the four instances
assert 2 * 7 > (2 * 1) ** 2 + 2 and 2 * 13 > (2 * 2) ** 2 + 2 and math.comb(3, 2) + 1 == 4 and math.comb(2 * 2, 2) + 1 == 7 and math.comb(4, 2) + 1 == 7
print("static lint ok, %d numeric (S,m) cases ok, %.2fs" % (rows, time.time() - t0))
