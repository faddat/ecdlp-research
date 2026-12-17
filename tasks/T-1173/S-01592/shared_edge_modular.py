"""Specialization and fiber audit of the shared-edge chart over finite characteristic."""
from collections import Counter
from functools import cache, lru_cache
from itertools import combinations
import json
from pathlib import Path
import sys

from shared_edge_elimination import equations, remove_forbidden_b, resultant_b
from seven_matching_type import matching_type


class Prime:
    def __init__(self,p):
        self.p = self.size = p
        self.zero, self.one = 0, 1
    def add(self,x,y): return (x+y)%self.p
    def neg(self,x): return -x%self.p
    def mul(self,x,y): return x*y%self.p
    def inv(self,x): return pow(x,-1,self.p)
    def const(self,x): return x%self.p
    def frob_inverse(self,x): return x


class Poly:
    def __init__(self,f):
        self.f = f
        self.one = (f.one,)
    def trim(self,p):
        p = list(p)
        while p and p[-1] == self.f.zero: p.pop()
        return tuple(p)
    def add(self,u,v):
        f = self.f
        return self.trim(f.add(u[j] if j<len(u) else f.zero, v[j] if j<len(v) else f.zero)
                         for j in range(max(len(u),len(v))))
    def neg(self,u): return tuple(self.f.neg(a) for a in u)
    def mul(self,u,v):
        if not u or not v: return ()
        f = self.f
        out = [f.zero]*(len(u)+len(v)-1)
        for i,x in enumerate(u):
            if x == f.zero: continue
            for j,y in enumerate(v):
                out[i+j] = f.add(out[i+j],f.mul(x,y))
        return self.trim(out)
    def divmod(self,u,v):
        assert v
        f = self.f
        u = list(u)
        inv = f.inv(v[-1])
        out = [f.zero]*max(0,len(u)-len(v)+1)
        while len(u)>=len(v):
            i = len(u)-len(v)
            c = f.mul(u[-1],inv)
            out[i]=c
            for j,y in enumerate(v):
                u[i+j] = f.add(u[i+j], f.neg(f.mul(c,y)))
            while u and u[-1]==f.zero: u.pop()
        return self.trim(out),tuple(u)
    def quotient(self,u,v):
        q,r=self.divmod(u,v)
        assert not r
        return q
    def monic(self,u):
        if not u: return ()
        c=self.f.inv(u[-1])
        return tuple(self.f.mul(c,x) for x in u)
    def gcd(self,u,v):
        while v: u,v=v,self.divmod(u,v)[1]
        return self.monic(u)
    def lcm(self,u,v):
        if not u or not v: return ()
        return self.monic(self.mul(self.quotient(u,self.gcd(u,v)),v))
    def radical(self,u):
        u=self.monic(u)
        if len(u)<2: return u
        f=self.f
        du=self.trim(f.mul(f.const(i),u[i]) for i in range(1,len(u)))
        if not du:
            return self.radical(tuple(f.frob_inverse(u[i]) for i in range(0,len(u),f.p)))
        g=self.gcd(u,du)
        return self.lcm(self.quotient(u,g),self.radical(g)) if len(g)>1 else u
    def powmod(self,v,n,mod):
        out=self.one
        while n:
            if n&1: out=self.divmod(self.mul(out,v),mod)[1]
            v=self.divmod(self.mul(v,v),mod)[1]
            n//=2
        return out


class Extension:
    def __init__(self,r,mod):
        self.r,self.mod=r,mod
        self.p=r.f.p
        self.size=self.p**(len(mod)-1)
        self.zero=()
        self.one=r.one
        self.a=r.divmod((0,1),mod)[1]
    @lru_cache(32768)
    def add(self,u,v): return self.r.add(u,v)
    @lru_cache(32768)
    def neg(self,u): return self.r.neg(u)
    @lru_cache(32768)
    def mul(self,u,v): return self.r.divmod(self.r.mul(u,v),self.mod)[1]
    @lru_cache(8192)
    def inv(self,x):
        assert x
        return self.r.powmod(x,self.size-2,self.mod)
    def const(self,x): return (x%self.p,) if x%self.p else ()
    def frob_inverse(self,x): return self.r.powmod(x,self.size//self.p,self.mod)
    def evaluate_a(self,coef): return self.r.divmod(self.r.trim(x%self.p for x in coef),self.mod)[1]


def prime_irreducibles(r,f):
    """Berlekamp factorization of a square-free polynomial over the prime field."""
    f=r.radical(f)
    n=len(f)-1
    if n<=0: return []
    if n==1: return [f]
    p=r.f.p
    xp=r.powmod((0,1),p,f)
    col=r.one
    mat=[[0]*n for _ in range(n)]
    for j in range(n):
        for i,c in enumerate(col): mat[i][j]=c
        mat[j][j]=(mat[j][j]-1)%p
        col=r.divmod(r.mul(col,xp),f)[1]
    pivots=[]
    for j in range(n):
        i=len(pivots)
        candidate=next((k for k in range(i,n) if mat[k][j]),None)
        if candidate is None: continue
        mat[i],mat[candidate]=mat[candidate],mat[i]
        scale=pow(mat[i][j],-1,p)
        mat[i]=[x*scale%p for x in mat[i]]
        for k in range(n):
            if i!=k and mat[k][j]:
                t=mat[k][j]
                mat[k]=[(x-t*y)%p for x,y in zip(mat[k],mat[i])]
        pivots.append(j)
    free=sorted(set(range(n))-set(pivots))
    parts=[f]
    for col in free:
        if len(parts)==len(free): break
        h=[0]*n
        h[col]=1
        for row,j in enumerate(pivots): h[j]=-mat[row][col]%p
        h=r.trim(h)
        if len(h)<=1: continue
        for scalar in range(p):
            trial=r.add(h,((-scalar)%p,))
            new=[]
            for part in parts:
                d=r.gcd(part,trial)
                if 1<len(d)<len(part): new.extend((d,r.quotient(part,d)))
                else: new.append(part)
            parts=new
            if len(parts)==len(free): break
    assert len(parts)==len(free)
    return sorted(parts)


@cache
def constraints():
    rows=equations()
    reduced={i:[remove_forbidden_b(f) for _,f in group] for i,group in rows.items()}
    return rows,reduced


@cache
def integer_resultant(group1,i,group2,j):
    fs=constraints()[1]
    return resultant_b(fs[group1][i], fs[group2][j])


def candidates(r):
    p=r.f.p
    curves=[]
    @cache
    def necessary(g,i,h,j):
        u=integer_resultant(g,i,h,j)
        v=r.radical(r.trim(x%p for x in u))
        if not v: return ()
        forb=r.trim((0,(-1)%p,0,1))
        return r.quotient(v,r.gcd(v,forb))

    all_allowed=r.one
    def remove_nonunique_curve(chosen):
        primitive=[]
        contents=[]
        for g,i in chosen:
            row=[r.trim(x%p for x in c) for c in constraints()[1][g][i]]
            while row and not row[-1]: row.pop()
            content=()
            for c in row: content=r.gcd(content,c)
            assert content
            contents.append(content)
            primitive.append(tuple(r.quotient(c,content) for c in row))
        assert all(v==primitive[0] for v in primitive), (p,chosen,primitive)
        const,lead=primitive[0]
        assert r.gcd(const,lead)==r.one
        numerator=r.neg(const)
        # Clear the denominator in every raw determinant at b=-const/lead.
        # Coprime const,lead imply no base-point hole in the affine chart.
        forced=[]
        for g,row in constraints()[0].items():
            hits=[]
            for j,(_,poly) in enumerate(row):
                val=()
                lpower=r.one
                for c in reversed(poly):
                    val=r.add(r.mul(val,numerator),r.mul(r.trim(x%p for x in c),lpower))
                    lpower=r.mul(lpower,lead)
                if not val: hits.append(j)
            forced.append(hits)
        assert all(forced) and max(map(len,forced))>1, (p,chosen,forced)
        curves.append({"b_numerator":numerator,"b_denominator":lead,"forced":forced})
        # An admissible point outside the curve makes all chosen contents vanish.
        allowed=()
        for c in contents: allowed=r.gcd(allowed,c)
        allowed=r.radical(allowed)
        return r.quotient(allowed,r.gcd(allowed,r.trim((0,(-1)%p,0,1))))
    for i in range(15):
        for j in range(15):
            cap=necessary(0,i,1,j)
            for g in (4,3,5):
                if cap==r.one: break
                union=r.one
                for k in range(15):
                    w=r.gcd(necessary(0,i,g,k),necessary(1,j,g,k))
                    union=r.lcm(union,w)
                    if not union: break
                cap=r.gcd(cap,union)
            if not cap:
                # Retain exact indices and test every pair of equations.
                def refine(chosen, left, cur):
                    if cur==r.one: return cur
                    if not left:
                        return cur if cur else remove_nonunique_curve(chosen)
                    g=left[0]
                    union=r.one
                    for k in range(15):
                        c=cur
                        for h,n in chosen:
                            c=r.gcd(c,necessary(h,n,g,k))
                            if c==r.one: break
                        union=r.lcm(union,refine(chosen+[(g,k)],left[1:],c))
                        if not union: break
                    return union
                cap=refine([(0,i),(1,j)],[3,4,5],())
            all_allowed=r.lcm(all_allowed,cap)
    assert all_allowed
    return prime_irreducibles(r,all_allowed),curves


@cache
def mtype(rows):
    x=matching_type(rows)
    return x["canonical_rows"]


def fibers(r,apoly):
    E=Extension(r,apoly)
    S=Poly(E)
    a=E.a
    ai=E.inv(a)
    forbidden=[E.zero,E.one,a,ai,E.mul(ai,ai)]
    rows=constraints()[0]
    values=[]
    common=()
    for g in range(7):
        row=[S.trim(E.evaluate_a(c) for c in eq) for _,eq in rows[g]]
        values.append(row)
        if all(row):
            if common:
                h=S.one
                for b in row: h=S.lcm(h,S.gcd(b,common))
            else:
                h=S.one
                for b in row: h=S.lcm(h,b)
            common=S.gcd(common,h)
        if common==S.one: return []
    assert common, (E.p,apoly,"unconstrained b-fiber")
    common=S.radical(common)
    for z in forbidden:
        common=S.quotient(common,S.gcd(common,(E.neg(z),E.one)))
    if common==S.one: return []
    parts=[(common,tuple())]
    for g in range(7):
        stage=[(h,tags,[]) for h,tags in parts]
        for j,v in enumerate(values[g]):
            nxt=[]
            for h,tags,selected in stage:
                vanish=S.gcd(h,v)
                rest=S.quotient(h,vanish)
                if len(vanish)>1:nxt.append((vanish,tags,selected+[j]))
                if len(rest)>1:nxt.append((rest,tags,selected))
            stage=nxt
        parts=[(h,tags+(tuple(selected),)) for h,tags,selected in stage]
        assert all(tags[-1] for _,tags in parts)
    output=[]
    for h,tags in parts:
        hit={"b_gcd":h,"matches":tags,"geometric_count": (len(apoly)-1)*(len(h)-1)}
        if all(len(tag)==1 for tag in tags):
            hit["type"]=mtype(tuple(rows[g][tag[0]][0] for g,tag in enumerate(tags)))
        output.append(hit)
    return output


def run(p):
    r=Poly(Prime(p))
    a,curves=candidates(r)
    out=[]
    types=Counter()
    positives=0
    for apoly in a:
        hits=fibers(r,apoly)
        for h in hits:
            positives+=h["geometric_count"]
            if "type" in h: types[h["type"]]+=h["geometric_count"]
        if hits: out.append({"a":apoly,"fibers":hits})
    return {"prime":p,"necessary_irreducibles":a,"nonunique_positive_curves":curves,
            "positive_chart_pairs_over_candidate_a":positives,
            "exact_chart_pairs_by_type":dict(sorted(types.items())), "positive_fibers":out}


if __name__=="__main__":
    primes=list(map(int,sys.argv[1:])) or [2,3,5,7,11,13,17,19,23,29,31,37,43,73,103,109,157,163]
    for p in primes:
        out=run(p)
        path=Path(__file__).with_name(f"shared_edge_modular_{p}.json")
        path.write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
        print(json.dumps({k:v for k,v in out.items() if k not in ("necessary_irreducibles","positive_fibers")}),
              flush=True)
