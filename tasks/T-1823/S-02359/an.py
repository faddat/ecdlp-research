import json,math,random,sys
R=json.load(open("raw.json"));rnd=random.Random(2)
def W(rule,DB,J=64,A=2):
    L=2.0**DB;mu=1/(A*J)
    if rule=="I":return 0.0
    if rule=="R":return L*mu*L/(1+mu*L)
    T={"D1":128,"D2":256}[rule];return L*math.exp(-T/L)
def cost(rows):   # (adds+11*restarts)/sqrt r over solved
    ok=[x for x in rows if x["ok"]];return sum((x["adds"]+11*x["restarts"])/x["r"]**0.5 for x in ok)/len(ok)
cells={}
for x in R: cells.setdefault((x["rule"],x["DB"]),{}).setdefault(x["curve"],[]).append(x)
for DB in (9,10,12):
    B=None
    for rule in ("I","R","D1","D2"):
        d=cells[(rule,DB)];cs=list(d);L=[x for c in cs for x in d[c]]
        def est(sel):
            rows=[x for c in sel for x in d[c]];return cost(rows)
        v=est(cs);bs=sorted(est([rnd.choice(cs) for _ in cs]) for _ in range(300))
        if rule=="I":B=v
        w=W(rule,DB)
        print(DB,rule,"solved",sum(x["ok"] for x in L),len(L),"cost",round(v,3),[round(bs[7],3),round(bs[292],3)],"W",round(w,1),"K=(c-B)/W",round((v-B)/w,5) if w else "-")
