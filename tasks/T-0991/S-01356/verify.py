import itertools, json, os, sys, time
d = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, d)
t0 = time.time()
import inv_lib as m
# histogram of the number of realizable one-point deletions, computed by C (hist.c, cubic criterion, 30 canonical orderings)
C_TABLE = {
 7: [0,0,0,0,0,0,0,1], 11: [0,0,0,0,0,330,0,0], 13: [0,0,0,0,0,0,0,1716],
 17: [0,0,0,1496,0,14960,0,2992], 19: [0,741,0,13338,0,33345,0,2964],
 23: [0,4301,34408,51612,68816,81719,0,4301],
 29: [0,121394,280140,504252,429548,196098,0,29348],
 31: [23250,286750,465000,953250,627750,246450,0,27125],
 37: [289044,1390164,3220776,3055608,1610388,701964,0,27528],
 41: [918400,4419800,6715800,6945400,2697800,665840,0,118900],
 43: [1470084,6726748,10958808,9154614,2806524,935508,0,171828],
 47: [3722964,16620375,21185438,14537288,5584446,1196667,0,44321],
 53: [14378052,46631520,50647012,30828616,9326304,2331576,0,0],
 59: [43527840,113807165,111177358,54772532,13602450,4262101,0,0],
 61: [59383500,149733650,137286600,70656300,14292300,4851330,0,67100],
}
for p, h in C_TABLE.items():
    assert sum(h) == __import__("math").comb(p, 7) and h[6] == 0, p
# independent recomputation: a six-set is realizable iff an involution of PGL2(F_p) swaps it in three pairs
done = []
for p in (7, 11, 13, 17, 19, 23, 29, 31, 37):
    R = m.realizable_sets(p)
    h = m.histogram(p, R)
    assert h == C_TABLE[p], (p, h)
    done.append(p)
# F_31 anchor: the 23250 supports with zero realizable deletions are the avoiding supports of S-01352; {0,1,13,23,25,27,28} is one
R31 = m.realizable_sets(31)
S = (0, 1, 13, 23, 25, 27, 28)
assert all(S[:i] + S[i + 1:] not in R31 for i in range(7))
print(json.dumps({"ok": True, "primes_recomputed": done, "bin6_zero_up_to": 61, "seconds": round(time.time() - t0, 1)}))
