import json,random,math
R=json.load(open("rawA.json"))+json.load(open("rawB.json"))
def stats(L):
    ad=sum(x["adds"] for x in L);dp=sum(x["dps"] for x in L);cy=sum(sum(x["cyc"]) for x in L)
    return ad,dp,cy
for b in (28,32,36,40):
    for f in("g3","g6"):
        L=[x for x in R if x["bits"]==b and x["fold"]==f];ad,dp,cy=stats(L)
        r=L[0]["r"];J=L[0]["J"];DB=L[0]["DB"];th=2.0**-DB
        by={}
        for x in L: by.setdefault(x["curve"],[]).append(x)
        cs=list(by)
        def g(cl):
            S=[sum(v) for v in zip(*[stats(by[c]) for c in cl])];return S
        def est(cl):
            ad,dp,cy=g(cl);return cy/dp*J/r**0.25, dp/ad*r**0.5/4*1, ad/len([1 for c in cl for _ in by[c]])/r**0.5
        e=est(cs);bs=[est([random.choice(cs) for _ in cs]) for _ in range(1000)]
        ci=[ (sorted(v[i] for v in bs)[25],sorted(v[i] for v in bs)[974]) for i in range(3)]
        print(b,f,len(L),sum(x["ok"] for x in L),"J",J,"DB",DB,"restarts/DP",round(cy/dp,4),"gamma",round(e[0],4),[round(c,4) for c in ci[0]],"theta_eff/nominal",round(e[1],3),[round(c,3) for c in ci[1]],"ops/sqrt r",round(e[2],3))
