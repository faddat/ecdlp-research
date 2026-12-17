"""Verify normalized secant and tangent conditions by directly pairing six labels."""

import json
from itertools import combinations
from math import prod

from check_incidence import Field


def centers(field, seven, multiplicative):
    results = []
    for x in seven:
        six = set(seven) - {x}
        a = min(six)
        choices = []
        for b in six - {a}:
            k = field.mul[a][b] if multiplicative else field.add[a][b]
            remaining = set(six)
            while remaining:
                v = remaining.pop()
                if multiplicative:
                    partner = field.mul[v].index(k)
                else:
                    partner = field.add[field.neg[v]][k]
                if partner not in remaining:
                    break
                remaining.remove(partner)
            else:
                choices.append(k)
        if not choices:
            return None
        results.append(choices)
    return results


def multiply_all(field, sequence):
    out = 1
    for v in sequence:
        out = field.mul[out][v]
    return out


def main():
    rows = []
    for f in (Field(7), Field(8, 0b1011), Field(11), Field(13), Field(16, 0b10011)):
        count_s, count_t = 0, 0
        for seven in combinations(range(f.q), 7):
            if 0 not in seven and centers(f, seven, True):
                count_s += 1
                p = multiply_all(f, seven)
                if any(multiply_all(f, [v]*7) != p for v in seven):
                    raise ArithmeticError("Distinct seventh powers in a secant example")
            if centers(f, seven, False):
                count_t += 1
                if f.q in (8, 16):
                    total = 0
                    for v in seven:
                        total = f.add[total][v]
                    h = {0} | {f.add[total][v] for v in seven}
                    if len(h) != 8 or any(f.add[v][w] not in h for v in h for w in h):
                        raise ArithmeticError("Translated set fails the subgroup condition")
                elif f.q != 7:
                    raise ArithmeticError("Unexpected tangent configuration")
        rows.append([f.q, count_s, count_t])
    f = Field(29)
    heptagon = [v for v in range(1,29) if pow(v,7,29) == 1]
    if len(heptagon) != 7 or not centers(f, heptagon, True):
        raise ArithmeticError("Missing odd-characteristic secant example")
    if prod(heptagon) % 29 != 1 or rows != [[7,0,1],[8,1,8],[11,0,0],[13,0,0],[16,0,240]]:
        raise ArithmeticError(("Unexpected control counts", rows))
    print(json.dumps({"ok": True, "exhaustive_fields": 5, "gf29_secant": heptagon,
                      "counts_q_secant_tangent": rows}, separators=(",", ":")))


if __name__ == "__main__":
    main()
