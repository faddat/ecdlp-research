#!/usr/bin/env python3
"""T-1795: exact enumeration of the tz-descent class function on certified curves.

Construction: cyclic group of order r, generator G; states are scalars k in Z_r
(state = k*G). Class function:
    f(k) = (k + 2^tz(k)) mod r,   tz(k) = trailing zeros of k, tz(0) = +inf.
- Trapping-free: tz(f(k)) >= tz(k)+1 pre-wrap (k = 2^t*w, w odd => f = 2^t*(w+1),
  w+1 even), so every cycle lies inside the DP set {tz >= DB}.
- Non-injective: explicit collisions (k, k') with k' = k + 2^tz(k) - 2^tz(k')
  for suitable tz pairs share the image f(k) = f(k').

DP set: {tz >= DB}. Cycle = trap iff it contains no DP point.
Trap measure = fraction of states whose eventual cycle is a trap.
Birthday-productivity sample: for pairs of random distinct starts, walk both
f-paths (bounded), measure the probability they share a state and the merge
step; compare against the sqrt(pi/(2A)) birthday scale with A = DP density * r.

Stdlib only, deterministic. Prints one JSON line per curve (pass curve json).
"""
import json, math, random, sys
from math import isqrt

def tz(k):
    return (k & -k).bit_length() - 1 if k else 10**9

def analyze(r, DB, seed, pairs=3000):
    # build f
    tzlist = [0]*r
    for k in range(r):
        tzlist[k] = tz(k)
    incr = [0]*r
    for k in range(1, r):
        incr[k] = 1 << tzlist[k]
    state = [(k + incr[k]) % r for k in range(r)]
    # tz-monotonicity violations (wraparound effect)
    viol = sum(1 for k in range(1, r) if tzlist[state[k]] < tzlist[k])
    # image size (non-injectivity measure)
    image = set(state)
    dup = r - len(image)
    # explicit collision pair: find k with image shared
    seen = {}
    pair = None
    for k in range(r):
        s = state[k]
        if s in seen:
            k1 = seen[s]
            pair = {"k1": k1, "k2": k, "f(k1)": s, "f(k2)": state[k],
                    "tz(k1)": tzlist[k1], "tz(k2)": tzlist[k]}
            break
        seen[s] = k
    del seen

    # functional graph: cycles + trap propagation
    doom = [0]*r          # 0 unknown, 1 doomed (DP-free cycle), 2 safe
    color = [0]*r         # 0/1/2
    ncycles = ndp = ntrap = 0
    cyclic_pts = 0; trap_pts = 0
    cyc_lengths = []
    for start in range(r):
        if color[start] != 0:
            continue
        path = []
        k = start
        while color[k] == 0:
            color[k] = 1
            path.append(k)
            k = state[k]
        doomed_end = 0
        if color[k] == 1:
            # new cycle within this path
            cyc = []
            j = k
            while True:
                cyc.append(j)
                j = state[j]
                if j == k: break
            ncycles += 1
            has_dp = any(tzlist[c] >= DB for c in cyc)
            cyc_lengths.append(len(cyc))
            if has_dp: ndp += 1
            else: ntrap += 1
            doomed_end = 0 if has_dp else 1
            for c in cyc:
                cyclic_pts += 1
                doom[c] = 2 if has_dp else 1
                if not has_dp: trap_pts += 1
        else:
            doomed_end = doom[k]   # 2 = safe, 1 = doomed
        # propagate along path (reverse): all path states lead to same terminal
        d = doomed_end
        for k2 in reversed(path):
            if doom[k2] == 0:
                doom[k2] = d
                if d == 1: trap_pts += 1
            color[k2] = 2
    trap_measure = sum(1 for k in range(r) if doom[k] == 1)/r

    # birthday-productivity sampling: pairs of random distinct starts,
    # walk both paths up to 2*sqrt(r) steps or first DP; measure shared states
    rng = random.Random(seed)
    sV = isqrt(r)
    merges = 0; trials = pairs
    steps_to_merge = []
    walk_steps_total = 0
    for t in range(pairs):
        k1 = rng.randrange(r); k2 = rng.randrange(r)
        if k1 == k2: k2 = (k2+1) % r
        bound = 2*sV
        x1, x2 = k1, k2
        seen1 = {}
        merged_at = None
        for i in range(bound):
            if tzlist[x1] >= DB or tzlist[x2] >= DB: break
            if x1 == x2:
                merged_at = i; break
            if x1 in seen1:
                merged_at = i; break   # x2 walked into x1's past (or self-loop)
            seen1[x1] = i
            walk_steps_total += 1
            x1 = state[x1]
            x2 = state[x2]
            walk_steps_total += 1
            if tzlist[x1] >= DB or tzlist[x2] >= DB: break
            if x1 == x2:
                merged_at = i+1; break
            if x2 in seen1:
                merged_at = i+1; break
            seen1[x2] = i
        if merged_at is not None:
            merges += 1
            steps_to_merge.append(merged_at)
    res = {
        "r": r, "DB": DB, "dp_density": 2.0**(-DB),
        "cycles_total": ncycles,
        "cycles_with_dp": ndp,
        "cycles_trap": ntrap,
        "cyclic_points": cyclic_pts,
        "trap_points": trap_pts,
        "trap_measure": round(trap_measure, 6),
        "mean_cycle_length": round(sum(cyc_lengths)/max(len(cyc_lengths),1), 1),
        "max_cycle_length": max(cyc_lengths) if cyc_lengths else 0,
        "tz_monotone_violations": viol,
        "image_coverage": round(len(image)/r, 6),
        "duplicate_preimages": dup,
        "explicit_collision_pair": pair,
        "birthday_pairs": trials,
        "birthday_merges": merges,
        "birthday_merge_rate": round(merges/pairs, 4),
        "median_steps_to_merge": (sorted(steps_to_merge)[len(steps_to_merge)//2]
                                  if steps_to_merge else None),
        "walk_steps_total_sample": walk_steps_total,
        "baseline_sqrt_pi_2A_scale": round(math.sqrt(math.pi/2 * (2.0**(-DB)*r)), 1),
    }
    return res

def main():
    cj = sys.argv[1] if len(sys.argv) > 1 else "curve1788.json"
    c = json.load(open(cj))
    r = c["r"]
    DB = max(8, int(math.log2(isqrt(r))))
    seed = 0x1795
    out = {"curve": {"p": c["p"], "r": c["r"], "h": c["h"]}, "DB": DB}
    res = analyze(r, DB, seed)
    out["enumeration"] = res
    print(json.dumps(out))

if __name__ == "__main__":
    main()
