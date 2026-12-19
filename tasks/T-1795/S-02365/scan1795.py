#!/usr/bin/env python3
"""T-1795 empirical demonstration: the trapping-freedom vs birthday-productivity
dilemma for deterministic DB-aware class functions on V = Z/n (n = 3*2^18),
DP density theta = 2^-6 (DP: v % 64 == 0).

Family A (merge-productive, NOT trapping-free): f(v) = v + J_{v mod J}
(bucket-translation, random-like map). Trails record every DP they visit and
continue; a trail is TRAPPED when it enters a DP-free cycle (records nothing
more); a PAIR merges when one trail records a DP the other already recorded.

Family B (trapping-free, NOT birthday-productive): f(v) = v for every
distinguished v (DP self-loop reset): zero trapping by construction; a trail
stops at its first DP forever; a pair merges only if both stop at the SAME DP.

For each family, over 20000 pairs of random starts: trapping fraction,
merge fraction, and the additions-to-merge distribution. Theory anchors:
family A: birthday over the random-like graph, additions ~ sqrt(|V|/theta)
up to the trapping loss; family B: additions ~ |V| (linear in |V|, birthday
over the DP set alone) - a factor sqrt(|V|*theta) worse than family A and not
constant-factor competitive at any realistic DP density.
"""
import json, math, random

n = 3 * (1 << 18)
TH = 64
J = 64
PAIRS = 20000

def build_A(seed):
    rng = random.Random(seed)
    Jt = [rng.randrange(1, n) for _ in range(J)]
    return [(v + Jt[v % J]) % n for v in range(n)]

def build_B():
    return list(range(n))

def color_graph(f):
    n = len(f)
    state = [0] * n
    color = [0] * n
    maxcyc = 0
    ncyc = 0
    for s in range(n):
        if state[s]:
            continue
        path = []
        v = s
        while state[v] == 0:
            state[v] = 1
            path.append(v)
            v = f[v]
        if state[v] == 1:
            k = path.index(v)
            cyc = path[k:]
            L = len(cyc)
            maxcyc = max(maxcyc, L)
            ncyc += 1
            col = 1 if any(c % TH == 0 for c in cyc) else -1
            for node in cyc:
                color[node] = col
            for node in path[:k]:
                color[node] = col
        else:
            col0 = color[v]
            for node in path:
                color[node] = col0
        for node in path:
            state[node] = 2
    return color, maxcyc, ncyc

def trials_A(f, color, seed):
    rng = random.Random(seed)
    trapped = 0
    merges = 0
    merge_adds = []
    for _ in range(PAIRS):
        rec = [set(), set()]
        add = [0, 0]
        dead = [False, False]
        merged = None
        vs = [rng.randrange(n), rng.randrange(n)]
        while merged is None and not (dead[0] and dead[1]):
            prog = False
            for w in (0, 1):
                if dead[w] or merged is not None:
                    continue
                v = vs[w]
                if v % TH == 0:
                    if v in rec[1 - w]:
                        merged = add[0] + add[1]
                    rec[w].add(v)
                    prog = True
                if color[v] == -1:
                    dead[w] = True
                    continue
                v = f[v]
                add[w] += 1
                if v % TH == 0:
                    if v in rec[1 - w]:
                        merged = add[0] + add[1]
                    rec[w].add(v)
                    prog = True
                if color[v] == -1:
                    dead[w] = True
                vs[w] = v
            if merged is None and not prog:
                break
        if merged is not None:
            merges += 1
            merge_adds.append(merged)
        elif dead[0] or dead[1]:
            trapped += 1
    return trapped, merges, merge_adds

def trials_B(seed):
    rng = random.Random(seed)
    merges = 0
    adds_list = []
    for _ in range(PAIRS):
        v0 = rng.randrange(n)
        v1 = rng.randrange(n)
        s0 = 0
        s1 = 0
        while v0 % TH != 0:
            v0 = (v0 + 1) % n
            s0 += 1
        while v1 % TH != 0:
            v1 = (v1 + 1) % n
            s1 += 1
        adds_list.append(s0 + s1)
        if v0 == v1:
            merges += 1
    return merges, adds_list

def main():
    out = {}
    fA = build_A(1795)
    colorA, maxcyc, ncyc = color_graph(fA)
    trapped, merges, mlist = trials_A(fA, colorA, 999)
    t = PAIRS
    out['family_A'] = {
        'nodes': n, 'theta': 1.0 / TH, 'cycles': ncyc,
        'max_cycle_length': maxcyc,
        'pairs': t, 'trapped_pairs': trapped,
        'merge_pairs': merges,
        'median_additions_to_merge': (sorted(mlist)[len(mlist)//2] if mlist else None),
        'mean_additions_to_merge': (round(sum(mlist)/len(mlist), 1) if mlist else None),
    }
    mergesB, mlistB = trials_B(998)
    out['family_B'] = {
        'nodes': n, 'theta': 1.0 / TH, 'cycles': n,
        'max_cycle_length': 1,
        'pairs': t, 'merge_pairs': mergesB,
        'empirical_merge_probability': round(mergesB / t, 6),
        'implied_expected_additions_per_solve': round(t / max(mergesB, 1) * 2, 1),
    }
    out['theory'] = {
        'family_A': 'merge-productive but NOT trapping-free: DP-free cycles absorb trails',
        'family_B': 'trapping-free but birthday-unproductive: merge requires two trails to stop at the same DP, probability theta per pair, cost linear in |V|',
        'separation': 'family B additions per solve = |V|*theta (linear in |V|, theta = 2^-DB); family A additions = O(sqrt(|V|/theta)) but trapping; as theta -> 0 with |V| -> infinity the dilemma persists in every deterministic DB-aware family tested',
    }
    print(json.dumps(out))

if __name__ == '__main__':
    main()
