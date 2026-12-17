"""Counts of ordered pairs of distinct projective-line involutions in PGL2(q)."""
from collections import Counter
from math import lcm


def divisors_phi(n):
    remaining=n
    prime=2
    factors=[]
    while prime*prime<=remaining:
        e=0
        while remaining%prime==0:
            remaining//=prime
            e+=1
        if e: factors.append((prime,e))
        prime=3 if prime==2 else prime+2
    if remaining>1: factors.append((remaining,1))
    out=[(1,1)]
    for prime,e in factors:
        base=out.copy()
        for j in range(1,e+1):
            power=prime**j
            out.extend((d*power,phi*(power-power//prime)) for d,phi in base)
    return sorted(out)


def counts(q,p):
    """Keys are (type of h, type of g, type of hg, order of hg). Types S,N,U."""
    group=q*(q*q-1)
    out={}
    for torus,eps in (("S",1),("N",-1)):
        n=q-eps
        for d,phi in divisors_phi(n):
            if d==1: continue
            total=group*phi//2
            if p==2:
                out["U","U",torus,d]=total
            else:
                same=n%(2*d)==0
                for h in ("S","N"):
                    g=h if same else ("N" if h=="S" else "S")
                    out[h,g,torus,d]=total//2
    if p==2:
        if q>2: out["U","U","U",2]=(q*q-1)*(q-2)
    else:
        out["S","S","U",p]=group
    return out


def verify(p,modulus):
    from itertools import product
    from t1000_independent import Arithmetic
    f=Arithmetic(p,modulus)
    q,add,mul,neg=f.q,f.add,f.mul,f.neg
    inv=[None]+[mul[x].index(1) for x in range(1,q)]
    perms=[]
    get_type=lambda n: {0:"N",1:"U",2:"S"}[n]
    for a,b,c in product(range(q),repeat=3):
        d=neg[a]
        if mul[a][d]==mul[b][c] or (a==d and b==0 and c==0):continue
        if next(x for x in (a,b,c,d) if x)!=1:continue
        perm=[]
        for x in range(q+1):
            y,z=(a,c) if x==q else (add[mul[a][x]][b],add[mul[c][x]][d])
            perm.append(q if z==0 else mul[y][inv[z]])
        assert all(perm[perm[y]]==y for y in range(q+1))
        perms.append((get_type(sum(i==y for i,y in enumerate(perm))),tuple(perm)))
    def order(v):
        unseen=set(range(q+1))
        n=1
        while unseen:
            i=next(iter(unseen))
            k=0
            while i in unseen:
                unseen.remove(i)
                k+=1
                i=v[i]
            n=lcm(n,k)
        return n
    class_size=Counter(t for t,_ in perms)
    # Test every ordered pair independently; do not assume there are only 1/2 h-orbits.
    actual=Counter()
    for t,h in perms:
        for u,g in perms:
            if h!=g:
                x=tuple(h[z] for z in g)
                tx=get_type(sum(a==b for a,b in enumerate(x)))
                actual[t,u,tx,order(x)]+=1
    assert dict(actual)==counts(q,p),(q,actual,counts(q,p))
    return q,class_size,sum(actual.values())


if __name__=="__main__":
    for p,m in [(2,[0,1]),(3,[0,1]),(2,[1,1,1]),(5,[0,1]),(7,[0,1]),
                (2,[1,1,0,1]),(3,[1,0,1]),(11,[0,1]),(13,[0,1]),(2,[1,1,0,0,1])]:
        print(verify(p,m))
