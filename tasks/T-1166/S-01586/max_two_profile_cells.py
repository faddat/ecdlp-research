"""All seven-point sorted profiles with maximum two, via a marked two-center face."""
from collections import Counter, defaultdict
from itertools import product
from math import isqrt
import json
from pathlib import Path

from shared_edge_six_extensions import FORBIDDEN, ONE, POINTS, divide, poly_gcd, primitive, quotient
from shared_edge_six_extensions_mod import PrimePolynomial, integer_data, reduced_atoms, root_groups


def divisors(n):
    div = {i for i in range(1,isqrt(abs(n))+1) if n%i==0}
    return sorted(div | {abs(n)//i for i in div})


def integral_factors(f):
    """Gauss lemma and rational-root enumeration; atoms have degree at most four."""
    f=primitive(f)
    if len(f)<=2: return [f]
    for a,b,sign in product(divisors(f[0]),divisors(f[-1]),(-1,1)):
        g=(sign*a,b)
        if primitive(g)!=g: continue
        h,rem=divide(f,g)
        if not rem: return [g,*integral_factors(primitive(h))]
    if len(f)==5:
        # Mignotte's coefficient bound for integer factors is ≤ 2^deg(f) ||f||_2.
        bound=16*(1+isqrt(sum(c*c for c in f)))
        for a,b,sign in product(divisors(f[0]),divisors(f[-1]),(-1,1)):
            for h in range(-bound,bound+1):
                g=(sign*a,h,b)
                if primitive(g)!=g: continue
                v,rem=divide(f,g)
                if not rem: return [g,primitive(v)]
    return [f]


def fiber(candidates,components):
    old=set(components[:6])
    assert len(old)==6
    counts=defaultdict(Counter)
    witness={}
    for i,(row,_) in enumerate(candidates):
        j=components[6+i]
        if j not in old:
            counts[j][row]+=1
            witness.setdefault(j,i)
    profiles=Counter()
    model={}
    for j,c in counts.items():
        if max(c.values())<=2:
            code="".join(map(str,sorted([2,*[c[i] for i in range(6)]])))
            profiles[code]+=1
            model.setdefault(code,witness[j])
    # A w outside all these directions contributes 0000002; test field size separately.
    return {"distinct_candidates":len(counts),"profiles":dict(sorted(profiles.items()))},model


def analyze(candidates,comparisons,atoms,p):
    if p:
        ring=PrimePolynomial(p)
        modular_atoms=reduced_atoms(ring,atoms)
        normalize=lambda c:ring.monic(ring.reduce(c))
        divides=lambda f,g: len(f)>=len(g) and not ring.divide(f,g)[1]
    else:
        modular_atoms=list(atoms)
        normalize=primitive
        divides=lambda f,g: len(f)>=len(g) and not divide(f,g)[1]
    by_poly=defaultdict(list)
    for comp,edges in comparisons.items():
        by_poly[normalize(comp)].extend(edges)
    permanent=by_poly.pop((),[])
    data={}
    cells=[]
    witnesses={}
    for atom in [None,*modular_atoms]:
        collisions=permanent.copy()
        if atom:
            for cp,edges in by_poly.items():
                if divides(cp,atom): collisions.extend(edges)
        desc,model=fiber(candidates,root_groups(96,collisions))
        serial=json.dumps(desc,sort_keys=True)
        if serial not in data: data[serial]=(len(data),desc)
        idx=data[serial][0]
        cells.append({"atom":atom,"fiber":idx})
        if atom:
            if p: fields={d:g for d,g in ring.degree_factors(atom)}
            else:
                fields={}
                for g in integral_factors(atom): fields.setdefault(len(g)-1,g)
        else:
            fields={0:None}
        for code,i in model.items():
            recs=witnesses.setdefault(code,{})
            for d,g in fields.items():
                recs.setdefault(d,[g,i])
    all_fibers=[d for _,d in data.values()]
    return {"cells":cells,"fibers":all_fibers,"model_by_t_degree":witnesses}


def field_counts(data, p, m):
    """Exact (t,w) chart counts over F_(p^m); works at good and exceptional p."""
    if p==2: return {}
    q=p**m
    ring=PrimePolynomial(p)
    table=data["exceptional"].get(str(p),data["char_zero"])
    def roots(f):
        f=ring.radical(ring.reduce(f))
        return sum(len(g)-1 for d,g in ring.degree_factors(f) if m%d==0)
    generic= q-roots(FORBIDDEN)
    table_counts=Counter()
    def add_fiber(n,idx):
        if not n: return
        v=table["fibers"][idx]
        outside=q-5-v["distinct_candidates"]
        assert outside>=0
        if outside: table_counts["0000002"]+=n*outside
        for profile,num in v["profiles"].items(): table_counts[profile]+=n*num
    for cell in table["cells"][1:]:
        count=roots(cell["atom"])
        generic-=count
        add_fiber(count,cell["fiber"])
    assert generic>=0
    add_fiber(generic,table["cells"][0]["fiber"])
    return dict(sorted(table_counts.items()))


def raw_counts(data,p,m):
    q=p**m
    result={}
    for profile,n in field_counts(data,p,m).items():
        number,rem=divmod(n*q*(q*q-1),16*profile.count("2"))
        assert not rem
        result[profile]=number
    return result


def main():
    candidates,comparisons,atoms,primes=integer_data()
    data={"char_zero":analyze(candidates,comparisons,atoms,0),"exceptional":{},
          "candidate_positions":candidates}
    base=set(data["char_zero"]["model_by_t_degree"])
    print("char0",sorted(base),flush=True)
    for p in primes:
        if p==2: continue
        v=analyze(candidates,comparisons,atoms,p)
        data["exceptional"][str(p)]=v
        types=set(v["model_by_t_degree"])
        if types!=base: print("p=",p,"add",sorted(types-base),"lose",sorted(base-types),flush=True)
    dest=Path(__file__).with_name("max_two_profile_cells.json")
    dest.write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf-8")
    return data


if __name__=="__main__":
    import sys
    if len(sys.argv)==3:
        p,m=map(int,sys.argv[1:])
        data=json.loads(Path(__file__).with_name("max_two_profile_cells.json").read_text())
        print(json.dumps({"chart_pairs":field_counts(data,p,m),"raw_heptads":raw_counts(data,p,m)}))
    else:
        main()
