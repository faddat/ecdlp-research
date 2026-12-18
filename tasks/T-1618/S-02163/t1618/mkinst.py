import json
insts = json.load(open('instances.json'))
out = []
for k, it in enumerate(insts):
    p, r, b = it["p"], it["r"], it["b"]
    # cube root of unity mod p
    w = None
    for h in range(2, 200):
        x = pow(h, (p-1)//3, p)
        if x != 1 and pow(x, 3, p) == 1: w = x; break
    # primitive 6th root mod r: lambda^3 = -1
    lam = None
    for h in range(2, 200):
        x = pow(h, (r-1)//6, r)
        if pow(x, 3, r) == (r - 1) % r and x != 1 and x != (r - 1) % r and pow(x, 6, r) == 1: lam = x; break
    assert w and lam
    # sanity: P order r, Q = n P
    def eadd(A,B):
        if A is None: return B
        if B is None: return A
        x1,y1=A;x2,y2=B
        if x1==x2 and (y1+y2)%p==0: return None
        if A==B: l=(3*x1*x1)*pow(2*y1,-1,p)%p
        else: l=(y2-y1)*pow((x2-x1)%p,-1,p)%p
        x3=(l*l-x1-x2)%p; return (x3,(l*(x1-x3)-y1)%p)
    def emul(k, A):
        R=None;Q=A
        while k:
            if k&1: R=eadd(R,Q)
            k>>=1
            if k: Q=eadd(Q,Q)
        return R
    P=tuple(it["P"]); Q=tuple(it["Q"]); n=it["n"]
    assert emul(r, P) is None, "P order != r"
    assert emul(n, P) == Q, "Q != nP"
    # lam acts: canonical alpha: (w x, -y); alpha(P) should equal lam*P? alpha acts on E[r] as SOME
    # primitive 6th root; check consistency: alpha(P) == lam_j P for lam_j in {lam, lam^5}? record which
    Px, Py = P
    ax, ay = (w*Px) % p, (p - Py) % p
    cand = None
    for j in range(6):
        L = pow(lam, j, r)
        if emul(L, P) == (ax, ay): cand = j; break
    if cand == 5:
        lam = pow(lam, 5, r); cand = 1
    assert cand == 1, "alpha not lambda for " + it["id"]
    out.append({"id": it["id"], "p": p, "b": b, "r": r, "w": w, "lam": lam,
                "s": cand, "P": list(P), "Q": list(Q), "n": n})
    print(it["id"], "p", p, "r", r, "w", w, "lam", lam, "alpha(P)=lam^", cand)
json.dump(out, open('instances2.json','w'))
with open('instfile.txt','w') as f:
    for it in out:
        f.write(f"#I {it['id']} {it['p']} {it['b']} {it['r']} {it['w']} {it['lam']} {it['P'][0]} {it['P'][1]} {it['Q'][0]} {it['Q'][1]}\n")
        f.write(f"#n {it['n']}\n")
