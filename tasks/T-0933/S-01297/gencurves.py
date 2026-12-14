import json, random
import escape
out = []
for bits in (20, 24, 28, 32, 36):
    for k in range(2):
        rng = random.Random(910000 + 17 * bits + k)
        p, a, b, r, P = escape.make_general(bits, rng)
        assert escape.mul_a(r, P, a, p) is None
        out.append(dict(bits=bits, k=k, p=p, a=a, b=b, r=r, P=list(P)))
json.dump(out, open("curves.json", "w"))
print([(c['bits'], c['r']) for c in out])
