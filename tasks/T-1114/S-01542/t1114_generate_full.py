import random, time, json
import t1114_gen as g

def gen_general(bits, n, seed):
    rng=random.Random(seed)
    p=g.next_prime_below(1<<bits, 1)
    out=[]; trials=0
    while len(out)<n:
        a=rng.randrange(1,p); b=rng.randrange(1,p); trials+=1
        N=g.curve_order(p,a,b)
        if g.is_prime(N):
            out.append({"family":"general","bits":bits,"p":p,"a":a,"b":b,"r":N})
            print('general',bits,len(out),p,a,b,N,'trials',trials,flush=True)
    return out

def find_j0(bits, need_p, per_p, seed):
    rng=random.Random(seed)
    p=(1<<bits)-1
    if p%2==0: p-=1
    out=[]; ps=0
    while len(out)<need_p*per_p:
        # find next p ==1 mod3 prime
        while p>(1<<(bits-1)):
            if p%3==1 and g.is_prime(p): break
            p-=2
        if p<=(1<<(bits-1)): raise RuntimeError('no p')
        seen=set(); got=[]
        for _ in range(60):
            b=rng.randrange(1,p); N=g.curve_order(p,0,b); seen.add(N)
            if g.is_prime(N):
                # accept this b (ensure b not used)
                got.append((b,N))
                if len(got)>=per_p: break
        if got:
            ps+=1
            for b,N in got[:per_p]:
                out.append({"family":"j0","bits":bits,"p":p,"a":0,"b":b,"r":N})
                print('j0',bits,len(out),p,b,N,'ps',ps,flush=True)
        p-=2
    return out

if __name__=='__main__':
    t0=time.time(); allc=[]
    for bits in (12,15,18):
        allc += gen_general(bits,10,1114+bits)
    print('general done',len(allc),'time',time.time()-t0,flush=True)
    for bits in (12,15,18):
        allc += find_j0(bits, 5, 2, 7777+bits)
    print('all done',len(allc),'time',time.time()-t0,flush=True)
    json.dump(allc,open('t1114_curves.json','w'))
