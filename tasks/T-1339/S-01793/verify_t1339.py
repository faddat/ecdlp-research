from math import comb
# independent Python simulation of the Lean model (used only to predict decide-results)
def run(r, TA, TB, C, act, guess, n):
    forms = {0: (1 % r, 0), 1: (0, 1)}; ln = 2; memA = {0, 1}; memB = {0, 1}
    uA = uB = sAB = sBA = 0; hist = []
    N = 2 * TA + TB
    ev = lambda f: (f[0] + f[1] * n) % r
    for t in range(N):
        kind, form, src = act(hist)
        R = set()
        if kind == 'qA' and uA < TA:
            R = {j for j in memA if ev(forms[j]) == ev(form)}
            forms[ln] = form; memA.add(ln); ln += 1; uA += 1
        elif kind == 'qB' and uB < TB:
            R = {j for j in memB if ev(forms[j]) == ev(form)}
            forms[ln] = form; memB.add(ln); ln += 1; uB += 1
        elif kind == 'sendAB' and src in memA and sAB + sBA < C:
            R = {j for j in memB if j != src and ev(forms[j]) == ev(forms[src])}
            memB.add(src); sAB += 1
        elif kind == 'sendBA' and src in memB and sAB + sBA < C:
            R = {j for j in memA if j != src and ev(forms[j]) == ev(forms[src])}
            memA.add(src); sBA += 1
        hist.insert(0, frozenset(R))
    return guess(hist), hist

def make(r, TA, TB):
    def act(h):
        t = len(h)
        if t < TA: return ('qA', ((t + 2) % r, 0), 0)
        if t < 2 * TA: return ('sendAB', (0, 0), (t - TA) + 2)
        j = t - 2 * TA + 1
        return ('qB', ((-(j * (TA + 1))) % r, 1), 0)
    def guess(h):
        l = h[::-1]
        for j in range(TB):
            R = l[2 * TA + j] if 2 * TA + j < len(l) else frozenset()
            Rf = [k for k in R if k != 1 and k <= TA + 1]
            if Rf:
                k = max(Rf)
                return ((1 if k == 0 else k) + (j + 1) * (TA + 1)) % r
        return 0
    return act, guess


import json, re, os
def Kiso(a,b): return 1+comb(a+2,2)+comb(b+2,2)
def Ksharp(a,b,c): return 1+max(comb(a+2+c,2)+comb(b+2,2), comb(a+2,2)+comb(b+2+c,2))
def Kcrude(a,b,c): return 1+comb(a+2+c,2)+comb(b+2+c,2)
expected = {(11,2,2,2):7,(11,2,2,0):3,(7,1,2,1):5,(7,1,2,0):3,(31,3,4,3):17,(31,3,4,0):5}
ok = True
for (r,TA,TB,C),cnt in expected.items():
    act,guess = make(r,TA,TB)
    got = sum(run(r,TA,TB,C,act,guess,n)[0]==n for n in range(r))
    ok &= (got==cnt)
for r in (31,53,101):
    for TA,TB in [(2,3),(3,4),(4,4),(5,6)]:
        act,guess = make(r,TA,TB)
        for C in range(0,TA+3):
            got = sum(run(r,TA,TB,C,act,guess,n)[0]==n for n in range(r))
            ok &= got <= Ksharp(TA,TB,C) <= Kcrude(TA,TB,C)
            if C==0: ok &= got <= Kiso(TA,TB)
            if C==TA: ok &= got >= min(r, 1+TB*(TA+1)) - 0 if r>TB*(TA+1)+TA+2 else True
ok &= (Kiso(3,4),Ksharp(3,4,0),Ksharp(3,4,3),Kcrude(3,4,3))==(26,26,47,65)
here=os.path.dirname(os.path.abspath(__file__)); L=open(os.path.join(here,"All.lean"),encoding="utf8").read()
ok &= re.search(r"\bsorry\b|native_decide",re.sub(r"--.*","",L)) is None
print(json.dumps({"ok":bool(ok)}))
