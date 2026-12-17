"""Verify binary subspace counts by chord determinants, without using the subspace-polynomial test."""
from collections import Counter
from itertools import combinations
from fractions import Fraction
from math import gcd
import json

from odd_stabilizer import pairings as matchings


def verify(m, modulus):
    q=2**m
    def multiply(x,y):
        ans=0
        while y:
            if y&1: ans ^= x
            x <<= 1
            if x&q: x ^= modulus
            y >>= 1
        return ans
    mt=[[multiply(x,y) for y in range(q)] for x in range(q)]
    inv=[0]+[mt[x].index(1) for x in range(1,q)]
    spaces=set()
    for a,b in combinations(range(2,q),2):
        if a^b == 1: continue
        spaces.add(tuple(sorted((1,a,b,1^a,1^b,a^b,1^a^b))))
    extra_at_one={}
    all_pairs=list(matchings(tuple(range(6))))
    for V in spaces:
        rest=V[1:]
        assert V[0]==1
        chords={(i,j):(mt[rest[i]][rest[j]], rest[i]^rest[j])
                for i,j in combinations(range(6),2)}
        n=0
        for e,f,g in all_pairs:
            x,y=chords[e]
            u,v=chords[f]
            a,b=chords[g]
            n += (mt[x^a][v^b] ^ mt[u^a][y^b]) == 0
        assert n in (1,3)
        extra_at_one[V]=n==3
    normalized=Counter()
    for V in spaces:
        extra=sum(extra_at_one[tuple(sorted(mt[inv[d]][x] for x in V))] for d in V)
        normalized[extra]+=1
    raw={}
    for extra,count in sorted(normalized.items()):
        raw[extra], rem=divmod(count*(q-1),7)
        assert rem==0
    formula=(q-1)*(Fraction((q-2)*(q-4),168) - Fraction(q-2**gcd(2,m),6)
                   + (m%4==0) + Fraction(6*int(m%3==0),7))
    assert formula==raw.get(0,0)
    return {"m":m,"N0":int(formula),"raw_by_extra_deletions":raw}


if __name__=="__main__":
    for m,modulus in [(3,0xb),(4,0x13),(5,0x25),(6,0x43),(7,0x83),(8,0x11b)]:
        print(json.dumps(verify(m,modulus)))
