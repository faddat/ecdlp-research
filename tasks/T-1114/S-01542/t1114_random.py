import json, math, random, time
import t1114_lattice as L

def pct(xs, q):
    ys=sorted(xs); n=len(ys)
    if n==1: return ys[0]
    pos=(n-1)*q; lo=int(math.floor(pos)); hi=min(lo+1,n-1); f=pos-lo
    return ys[lo]*(1-f)+ys[hi]*f

def mann_whitney(a,b):
    """One-sided p for a being stochastically smaller than b (normal approximation, tie corrected)."""
    n1=len(a); n2=len(b); n=n1+n2
    vals=a+b
    # ranks
    idx=sorted(range(n), key=lambda i: vals[i])
    ranks=[0.0]*n; i=0; ties=[]
    while i<n:
        j=i+1
        while j<n and vals[idx[j]]==vals[idx[i]]: j+=1
        r=(i+j+1)/2.0
        for k in range(i,j): ranks[idx[k]]=r
        ties.append(j-i); i=j
    r1=sum(ranks[:n1]); U=r1-n1*(n1+1)/2
    mu=n1*n2/2.0
    tiecorr=sum(t*t*t-t for t in ties)/(n*(n-1)) if n>1 else 0
    var=n1*n2/12.0*((n+1)-tiecorr)
    z=(U-mu)/math.sqrt(var) if var>0 else 0
    p_one=0.5*(1+math.erf(z/math.sqrt(2)))  # P(Z<=z), small U -> small p
    return {'U':U,'z':z,'p_one_sided_smaller':p_one,'p_two_sided':2*min(p_one,1-p_one)}

def gh(k):
    return math.gamma(k/2+1.0)**(1.0/k)/math.sqrt(math.pi)

def main():
    data=json.load(open('t1114_lattice_results.json'))
    rng=random.Random(2026121114)
    per=5
    rand={4:[],6:[],8:[]}
    t0=time.time(); cnt=0
    for rec in data:
        carry=rec['curve']; r=carry['r']; fam=carry['family']; bits=carry['bits']
        for k in (4,6,8):
            for j in range(per):
                while True:
                    u=[rng.randrange(0,r) for _ in range(k)]
                    if u[-1]%r!=0 and any(u): break
                B=L.modular_lattice_basis(u,r)
                R=L.lll(B)
                sq,coef,nodes=L.svp_enum(R)
                cvec=[sum(coef[i]*R[i][t] for i in range(k)) for t in range(k)]
                assert sum(cvec[i]*u[i] for i in range(k))%r==0
                rho=math.sqrt(sq)/(r**(1.0/k))
                rand[k].append({'r':r,'family':fam,'bits':bits,'rho':rho,'sq':sq})
                cnt+=1
        if cnt%100==0:
            print('random done',cnt,'time',round(time.time()-t0,1),flush=True)
    json.dump(rand,open('t1114_random_results.json','w'))
    print('done',cnt,'time',round(time.time()-t0,1))

if __name__=='__main__':
    main()
