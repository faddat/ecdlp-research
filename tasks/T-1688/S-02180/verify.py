#!/usr/bin/env python3
"""Brute-force check of T-1688 class-closure counts (stdlib only)."""
import itertools, json

def counts(M, m):
    total = 0
    by_sign = {1: 0, -1: 0}
    nolag = 0
    for idx in itertools.product(range(M), repeat=m):
        for s in itertools.product([1, -1], repeat=m):
            c = []
            for i in range(m):
                v = 1
                for j in range(i, m):
                    v *= s[j]
                c.append(v)
            if any(sum(c[i] for i in range(m) if idx[i] == j) != 0
                   for j in range(M)):
                continue
            total += 1
            t = 1
            for v in s:
                t *= v
            by_sign[t] += 1
            if m == 4 and not (idx[0] == idx[1] and s[0] == -1) \
                    and not (idx[1] == idx[2] and s[1] == -1):
                nolag += 1
    return total, by_sign, nolag

out = {"task": "T-1688", "ok": True, "table": {}}
for M in (2, 3, 4, 6, 8):
    t2, _, _ = counts(M, 2)
    t4, by_sign, nolag = counts(M, 4)
    assert t2 == 2 * M, (M, t2)
    assert t4 == 12 * M * M - 6 * M, (M, t4)
    assert by_sign[1] == by_sign[-1] == 6 * M * M - 3 * M, (M, by_sign)
    assert nolag == 4 * M * (M - 1), (M, nolag)
    out["table"][str(M)] = {"lag2": t2, "lag4": t4,
                            "lag4_sign_plus": by_sign[1],
                            "lag4_sign_minus": by_sign[-1],
                            "lag4_nolag": nolag}
print(json.dumps(out, indent=1))
print("ECDLP_RESULT_JSON: " + json.dumps(out))
