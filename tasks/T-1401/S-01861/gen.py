import random, json, subprocess, math, sys, os
import numpy as np
from lib import *
def gen(bits, seed):
    rng=random.Random(seed)
    while True:
        p=rng.randrange(1<<(bits-1),1<<bits)|1
        if not is_prime(p) or p<=3: continue
        a=rng.randrange(1,p); b=rng.randrange(1,p)
        if (4*a**3+27*b*b)%p==0: continue
        N=count_points(p,a,b)
        if N==p or not is_prime(N): continue
        # find point
        st=sqrt_table(p)
        while True:
            x=rng.randrange(p); f=(x*x*x+a*x+b)%p
            y=int(st[f])
            if y>0: break
        return dict(bits=bits,p=p,a=a,b=b,r=N,x0=x,y0=y,seed=seed)
if __name__=="__main__":
    curves=[]
    for bits in (16,18,20,22):
        for rep in (0,1):
            c=gen(bits, 1000*bits+rep); curves.append(c); print(c,flush=True)
    json.dump(curves,open("curves.json","w"),indent=1)
