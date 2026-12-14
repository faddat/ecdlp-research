import json, escape
out = []
for bits in (36, 40):
    for k in range(2):
        cv = escape.Curve("G6", bits, 953000 + 100 * bits + k)
        out.append(dict(bits=bits, k=k, p=cv.p, b=cv.b, r=cv.r, P=list(cv.P), beta=cv.beta, lam=cv.lam))
json.dump(out, open("curves.json", "w"))
print([(c['bits'], c['r']) for c in out])
