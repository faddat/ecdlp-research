import numpy as np
def jrf(rhos,iters=300):
    """rhos: list of PSD with weights included (sum trace=1). returns (value, dual_gap)"""
    r=len(rhos)
    tot=sum(rhos); w,V=np.linalg.eigh(tot); keep=w>1e-10
    Vk=V[:,keep]; rh=[Vk.conj().T@x@Vk for x in rhos]; m=Vk.shape[1]
    T=sum(rh); wt,Vt=np.linalg.eigh(T); Ti=Vt@np.diag(np.clip(wt,1e-12,None)**-.5)@Vt.conj().T
    E=[Ti@a@Ti for a in rh]
    for _ in range(iters):
        L=sum(a@e for a,e in zip(rh,E)); L=(L+L.conj().T)/2
        wl,Vl=np.linalg.eigh(L); wl=np.clip(wl,1e-9*max(wl.max(),1e-300),None)
        Li=Vl@np.diag(1/wl)@Vl.conj().T
        N=[Li@a@e@a@Li for a,e in zip(rh,E)]
        N=[(x+x.conj().T)/2 for x in N]
        S=sum(N); ws,Vs=np.linalg.eigh(S); ws=np.clip(ws,1e-14,None)
        Si=Vs@np.diag(ws**-.5)@Vs.conj().T
        E=[Si@x@Si for x in N]
    val=sum(np.trace(a@e).real for a,e in zip(rh,E))
    # dual: Y=sum rho_n E_n (should be hermitian); upper bound Tr(Y)+ max(0,-lambda_min of min_n (Y-rho_n))*m
    Y=sum(a@e for a,e in zip(rh,E)); Y=(Y+Y.conj().T)/2
    lam=min(np.linalg.eigvalsh(Y-a)[0] for a in rh)
    ub=np.trace(Y).real - min(lam,0)*m
    return val,ub
