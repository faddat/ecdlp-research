import json,random,math
R=json.load(open("raw.json"));WV=[1,2,3,4,6,8,12,16]
def cell(w,J):
    rows=[x for x in R if x["walk"]==w and x["J"]==J]
    by={}
    for x in rows:
        d=by.setdefault(x["curve"],[0]*(3+16+1)); d[0]+=x["adds"]; d[1]+=x["cyc"][1]; d[2]+=sum(x["cyc"][1:])
        for q in range(8): d[3+q]+=x["rw2"][q]; d[11+q]+=x["rwa"][q]
        d[19]+=x["restarts"]
    return by
def tot(by,cs,i): return sum(by[c][i] for c in cs)
for J in (64,256):
    n=cell("neg",J); g=cell("g6",J); cs=list(n)
    adds_n=tot(n,cs,0); adds_g=tot(g,cs,0)
    rn=tot(n,cs,1)/adds_n; rg=tot(g,cs,1)/adds_g
    rhon=tot(n,cs,2)/adds_n; rhog=tot(g,cs,2)/adds_g
    print("J",J,"raw",rn/rg,"rate n,g",rn,rg,"rho",rhon,rhog,"1/AJ",1/(2*J),1/(6*J))
    for q,W in enumerate(WV):
        fn=(tot(n,cs,1)-tot(n,cs,3+q))/adds_n; fg=(tot(g,cs,1)-tot(g,cs,3+q))/adds_g
        pred=(rn/rg)*((1-rhon)/(1-rhog))**(W-1)
        pred2=(rn/rg)*((1-1/(2*J))/(1-1/(6*J)))**(W-1)
        print("  W",W,"fresh",round(fn/fg,4),"pred(meas rho,W-1)",round(pred,4),"pred(1/AJ,W-1)",round(pred2,4))
