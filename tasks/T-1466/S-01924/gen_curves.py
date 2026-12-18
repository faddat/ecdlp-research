import json, math, random
exec(open('gen_curves1456.py').read().split('rng=random.Random')[0])
rng=random.Random(1466)
def try_curve(p):
    seen=set()
    for b in range(1,200):
        N=count_order(p,0,b,rng)
        if N is None or N in seen: continue
        seen.add(N)
        for cf in (1,2,3,6):
            if N%cf==0 and isprime(N//cf):
                r=N//cf
                for _ in range(50):
                    G=find_point(p,0,b,rng); P=mul(cf,G,p,0)
                    if P is not None and mul(r,P,p,0) is None:
                        return b,N,r,cf,P
    return None
out=[]
for k in (36,40,44):
    c=3
    while True:
        p=(1<<k)-c
        if isprime(p):
            got=try_curve(p)
            if got: break
        c+=3
    b,N,r,cof,P=got
    out.append({"bits":k,"arm":"sparse","p":p,"c":c,"a":0,"b":b,"r":r,"cof":cof,"N":N,"P":[P[0],P[1]]})
    print(out[-1],flush=True)
    while True:
        p=rng.randrange(1<<(k-1),1<<k)|1
        if p%3!=1 or not isprime(p): continue
        got=try_curve(p)
        if got: break
    b,N,r,cof,P=got
    out.append({"bits":k,"arm":"generic","p":p,"c":(1<<k)-p,"a":0,"b":b,"r":r,"cof":cof,"N":N,"P":[P[0],P[1]]})
    print(out[-1],flush=True)
json.dump(out,open('curves1466.json','w'),indent=1)
