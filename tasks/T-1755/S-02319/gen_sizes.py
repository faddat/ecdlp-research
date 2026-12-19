import json,sys,random
sys.argv=[sys.argv[0]]+sys.argv[1:]
import gen0
from gen0 import isprime,mul,gen
def finish(c,rng):
    p,r,P=c["p"],c["r"],tuple(c["P"])
    while True:
        g=rng.randrange(2,p); beta=pow(g,(p-1)//3,p)
        if beta!=1: break
    while True:
        g=rng.randrange(2,r); lam=pow(g,(r-1)//3,r)
        if lam!=1: break
    for l in (lam,lam*lam%r):
        for bt in (beta,beta*beta%p):
            if mul(l,P,p)==(bt*P[0]%p,P[1]): c["beta"]=bt;c["lam"]=l;return c
    raise RuntimeError
bits=int(sys.argv[1]);cnt=int(sys.argv[2]);seed=int(sys.argv[3])
cs=gen(bits,cnt,seed); rng=random.Random(seed)
cs=[finish(c,rng) for c in cs]
for c in cs: assert isprime(c["p"]) and isprime(c["r"]) and c["p"]%3==1 and mul(c["r"],tuple(c["P"]),c["p"]) is None and c["p"].bit_length()==bits
json.dump(cs,open("curves%d.json"%bits,"w")); print(bits,len(cs),cs[0]["r"].bit_length())
