import json,random
R=json.load(open("raw.json"));rnd=random.Random(1);WV=[1,4,12,50,200,1000,3000,100000];J=64
by={}
for x in R: by.setdefault(x["arm"],{}).setdefault(x["curve"],[]).append(x)
def ae(rows,q):
    ad=sum(x["adds"] for x in rows);l2=sum(x["cyc"][1]-(x["rw2"][q] if q is not None else 0) for x in rows);return ad/(J*l2)
for arm in ("random","index1","restart"):
    d=by[arm];cs=sorted(d);rows=[x for c in cs for x in d[c]]
    print(arm,"solved",sum(x["ok"] for x in rows),len(rows),"lag2/1e5",round(1e5*sum(x["cyc"][1] for x in rows)/sum(x["adds"] for x in rows),1),"lag3",sum(x["cyc"][2] for x in rows),"lag4",sum(x["cyc"][3] for x in rows))
    for q in [None]+list(range(8)):
        v=ae(rows,q);bs=sorted(ae([x for c in [rnd.choice(cs) for _ in cs] for x in d[c]],q) for _ in range(500))
        print("  W",WV[q] if q is not None else "raw","A_eff",round(v,3),[round(bs[12],3),round(bs[487],3)])
