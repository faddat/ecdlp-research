import numpy as np, math, random, json
def build(r,lam,group):
    """return (reps, idx, nstate): states = canonical classes of Z/r under G6=<-1,lam> (group=6) or <-1> (group=2), plus class {0} as last state."""
    a=np.arange(r,dtype=np.int64); l2=lam*lam%r
    if group==6: ims=[a,lam*a%r,l2*a%r,(-a)%r,(-lam*a)%r,(-l2*a)%r]
    else: ims=[a,(-a)%r]
    rep=np.min(np.stack(ims),axis=0)
    reps=np.unique(rep[1:])
    idx=np.zeros(r,dtype=np.int64); mp=-np.ones(r,dtype=np.int64); mp[reps]=np.arange(len(reps))
    idx[1:]=mp[rep[1:]]; idx[0]=len(reps)
    allreps=np.concatenate([reps,[0]])
    return allreps,idx,rep
def succ(allreps,idx,r,m):
    return idx[(allreps[:,None]+np.asarray(m)[None,:])%r]     # (n,s) successor states
def dense_T(J):
    n,s=J.shape;T=np.zeros((n,n));np.add.at(T,(np.repeat(np.arange(n),s),J.ravel()),1.0/s);return T
def stationary(J,iters=5000,tol=1e-15):
    n,s=J.shape;u=np.full(n,1.0/n)
    for _ in range(iters):
        v=np.bincount(J.ravel(),weights=np.repeat(u/s,s),minlength=n)
        v=0.5*u+0.5*v   # lazy step removes periodicity, same stationary law
        if np.abs(v-u).sum()<tol: u=v;break
        u=v
    return u/u.sum()
def lam2_arnoldi(J,pi,m=50,restarts=60,tol=1e-9,seed=0):
    n,s=J.shape
    def W(u):
        v=np.bincount(J.ravel(),weights=np.repeat(u/s,s),minlength=n)
        return v-pi*u.sum()
    rng=np.random.default_rng(seed);v=rng.standard_normal(n);best=0.0
    for _ in range(restarts):
        V=np.zeros((m+1,n));H=np.zeros((m+1,m));V[0]=v/np.linalg.norm(v)
        k=m
        for j in range(m):
            w=W(V[j])
            for _ in range(2):
                h=V[:j+1]@w;w=w-h@V[:j+1];H[:j+1,j]+=h
            nw=np.linalg.norm(w);H[j+1,j]=nw
            if nw<1e-13: k=j+1;break
            V[j+1]=w/nw
        ev,evec=np.linalg.eig(H[:k,:k]);i=int(np.argmax(np.abs(ev)));lam=ev[i]
        res=abs(H[k,k-1] if k<=m and k<H.shape[0] else 0)*abs(evec[-1,i])
        v=(V[:k].T@evec[:,i]).real if abs(lam.imag)<1e-12 else (V[:k].T@evec[:,i]).real+0.3*(V[:k].T@evec[:,i]).imag
        best=abs(lam)
        if res<tol: break
    return best
def lam2_dense(J):
    T=dense_T(J);ev=np.linalg.eigvals(T);ev=ev[np.argsort(-np.abs(ev))]
    return abs(ev[1]),abs(ev[0])
def tmix(J,pi,starts,eps=0.25,cap=3000):
    n,s=J.shape
    X=np.zeros((len(starts),n));X[np.arange(len(starts)),starts]=1.0
    for t in range(1,cap+1):
        Y=np.zeros_like(X)
        for k in range(s):   # X T
            for r_ in range(len(starts)):
                pass
        break
    # vectorised: for each row use bincount
    for t in range(1,cap+1):
        Y=np.stack([np.bincount(J.ravel(),weights=np.repeat(x/s,s),minlength=n) for x in X]);X=Y
        if 0.5*np.abs(X-pi[None,:]).sum(1).max()<=eps: return t
    return None
def collision_len(allreps,rep,r,m,s,starts,seed):
    """deterministic walk: selector h(rho)=((rho*2654435761)>>7)%s on the canonical rep; returns (steps until first repeated rep, cycle length) per start.
    starts: python random.Random(seed) chooses start classes among nonzero classes."""
    rng=random.Random(seed);mm=list(map(int,m));rp=rep.tolist() if hasattr(rep,"tolist") else rep;pool=list(map(int,allreps[:-1]));out=[]
    for _ in range(starts):
        a=rng.choice(pool);seen={};t=0
        while a not in seen:
            seen[a]=t;h=((a*2654435761)>>7)%s;a=rp[(a+mm[h])%r];t+=1
        out.append((t,t-seen[a]))
    return out
if __name__=="__main__":
    import time
    cs=json.load(open("curves.json"));c=cs[0];r,lam=c["r"],c["lam"]
    for group in (6,2):
        allreps,idx,rep=build(r,lam,group);print(group,len(allreps))
        rng=random.Random(5);m=rng.sample(range(1,r),16);J=succ(allreps,idx,r,m)
        pi=stationary(J);t=time.time();l2d,l1=lam2_dense(J);td=time.time()-t
        t=time.time();l2a=lam2_arnoldi(J,pi);ta=time.time()-t
        print("dense",l2d,l1,td,"arnoldi",l2a,ta,"neff",1/(pi**2).sum(),len(pi),"tmix",tmix(J,pi,np.arange(0,len(pi),max(1,len(pi)//40))))
