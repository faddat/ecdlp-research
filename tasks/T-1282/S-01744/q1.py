import numpy as np, itertools, sys
def ens(r,pts,alpha):
    # rho_n = sum_c |phi_c><phi_c|, phi_c = sum_{(a,b) in S, a+bn=c} alpha |ab>
    d=len(pts); rhos=[]
    for n in range(r):
        R=np.zeros((d,d),complex)
        for c in range(r):
            v=np.array([alpha[i] if (a+b*n)%r==c else 0 for i,(a,b) in enumerate(pts)],complex)
            R+=np.outer(v,v.conj())
        rhos.append(R)
    return rhos
def opt(rhos,iters=400):
    r=len(rhos); d=rhos[0].shape[0]
    # JRF iteration for max sum Tr(E_n rho_n)/r
    E=[np.eye(d)/r*1.0 for _ in range(r)]
    best=0
    for it in range(iters):
        Lam=sum(rho@Ei for rho,Ei in zip(rhos,E))/r
        Lam=(Lam+Lam.conj().T)/2
        w,V=np.linalg.eigh(Lam)
        w=np.clip(w,1e-14,None)
        Linv=V@np.diag(w**-0.5)@V.conj().T
        newE=[]
        for rho in rhos:
            R=rho@Linv/r*0+ rho/r
            newE.append(Linv@ (rho/r) @ Linv.conj().T) if False else None
        # standard: E_n = Lam^-1/2 rho_n/... use R_n = rho_n/r  E_n <- Lam^-1 R_n E_n R_n Lam^-1 ... use simple version
        newE=[]
        Li=np.linalg.pinv(Lam,hermitian=True)
        for rho,Ei in zip(rhos,E):
            Rn=rho/r
            M=Li@Rn@Ei@Rn@Li
            newE.append((M+M.conj().T)/2)
        S=sum(newE); w,V=np.linalg.eigh(S); w=np.clip(w,1e-14,None)
        Si=V@np.diag(w**-0.5)@V.conj().T
        E=[Si@M@Si for M in newE]
        # normalise to resolution on support: sum E = I
    val=sum(np.trace(rho@Ei).real for rho,Ei in zip(rhos,E))/r
    return val
def best(r,d,trials,seed=0):
    rng=np.random.default_rng(seed); bv=0;bs=None
    allp=[(a,b) for a in range(r) for b in range(r)]
    for t in range(trials):
        idx=rng.choice(len(allp),d,replace=False); pts=[allp[i] for i in idx]
        al=np.ones(d)/np.sqrt(d)
        v=opt(ens(r,pts,al),150)
        if v>bv: bv=v;bs=pts
    return bv,bs
if __name__=="__main__":
    r=int(sys.argv[1]); 
    for d in map(int,sys.argv[2:]):
        print(r,d,best(r,d,200))
