import sys, time, json, math
from z3 import *
def sym_search(W, tot, lo, hi, mode):
    """exists A,B subset [lo,hi] with |A|+|B|<=tot covering [0,W) by (A-B) [mode bip] or (A-B)u(-A-B) [sym]"""
    xs={i:Bool(f"x{i}") for i in range(lo,hi+1)}; ys={i:Bool(f"y{i}") for i in range(lo,hi+1)}
    s=Solver(); s.set("timeout",600000)
    for w in range(W):
        terms=[]
        for a in range(lo,hi+1):
            b=a-w
            if lo<=b<=hi: terms.append(And(xs[a],ys[b]))
            if mode=="sym":
                b=-a-w
                if lo<=b<=hi: terms.append(And(xs[a],ys[b]))
        s.add(Or(terms) if terms else False)
    s.add(Sum([If(v,1,0) for v in xs.values()])+Sum([If(v,1,0) for v in ys.values()])<=tot)
    r=s.check()
    if r==sat:
        m=s.model(); A=[i for i in xs if is_true(m.eval(xs[i]))]; B=[i for i in ys if is_true(m.eval(ys[i]))]
        return "sat",sorted(A),sorted(B)
    return str(r),None,None
def diff_search(W, m, lo, hi):
    xs={i:Bool(f"x{i}") for i in range(lo,hi+1)}
    s=Solver(); s.set("timeout",600000)
    for w in range(1,W):
        s.add(Or([And(xs[a],xs[a-w]) for a in range(lo,hi+1) if lo<=a-w])) 
    s.add(Sum([If(v,1,0) for v in xs.values()])<=m)
    r=s.check()
    if r==sat:
        mo=s.model(); return "sat",sorted(i for i in xs if is_true(mo.eval(xs[i])))
    return str(r),None
if __name__=="__main__":
    kind=sys.argv[1]; Ws=[5,7,11,13,17,23,31,41]
    out={}
    for W in Ws:
        t0=time.time()
        if kind in("bip","sym"):
            lb=math.ceil(2*math.sqrt(W)) if kind=="bip" else math.ceil(math.sqrt(2*W))
            tot=lb
            while True:
                r,A,B=sym_search(W,tot,-W,W,kind)
                print(kind,W,"tot",tot,r,A,B,round(time.time()-t0,1),flush=True)
                if r=="sat": out[W]=(tot,A,B); break
                if r!="unsat": out[W]=("unk",tot); break
                tot+=1
        else:
            m=2
            while True:
                r,A=diff_search(W,m,0,2*W)
                print(kind,W,"m",m,r,A,round(time.time()-t0,1),flush=True)
                if r=="sat": out[W]=(m,A); break
                if r!="unsat": out[W]=("unk",m); break
                m+=1
    json.dump(out,open(f"res_{kind}.json","w"))
