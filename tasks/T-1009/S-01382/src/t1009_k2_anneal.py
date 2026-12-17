import json,random,math,time
from t1009_explore import pat_count

def solve_coeffs(u,v,r,L):
    # W rows[n]=[1,n,n^2,h(n)] ; solve W*c = L_j via Gaussian elimination mod r
    def hval(n): return ((u[0]*n*n+u[1]*n+u[2])*(v[0]*n*n+v[1]*n+v[2]))%r
    # build transposed equations: for each n, sum c_j W_j(n)=L[n]
    A=[[1, n%r, n*n%r, hval(n), L[n]] for n in range(r)]
    # first 4 independent rows gaussian
    piv=[]; row=0
    for col in range(4):
        q=None
        for i in range(row,len(A)):
            if A[i][col]%r: q=i; break
        if q is None: return None
        A[row],A[q]=A[q],A[row]
        inv=pow(A[row][col]%r,-1,r)
        A[row]=[(x*inv)%r for x in A[row]]
        for i in range(len(A)):
            if i!=row and A[i][col]%r:
                f=A[i][col]%r; A[i]=[(A[i][k]-f*A[row][k])%r for k in range(5)]
        row+=1
    coeffs=[A[i][4]%r for i in range(4)]
    # verify all
    for n in range(r):
        val=(sum(coeffs[j]*([1,n%r,n*n%r,hval(n)][j]) for j in range(4)))%r
        if val!=L[n]%r: return None
    return coeffs

def eval_state(state,r):
    u,v,C=state
    h=[((u[0]*n*n+u[1]*n+u[2])*(v[0]*n*n+v[1]*n+v[2]))%r for n in range(r)]
    W=[[1]*r,[n%r for n in range(r)],[n*n%r for n in range(r)],h]
    L=[tuple(sum(C[j][k]*W[j][n] for j in range(4))%r for n in range(r)) for k in range(4)]
    return pat_count(L,r),L

def anneal(r,state0,seconds=45,seed=5):
    rng=random.Random(seed); state=state0; sc,L=eval_state(state,r); best=sc; beststate=state; t0=time.time(); n=0
    T=0.8
    while time.time()-t0<seconds:
        n+=1
        u,v,C=state; u=u[:];v=v[:];C=[row[:] for row in C]
        typ=rng.random()
        if typ<0.3: u[rng.randrange(3)]=rng.randrange(r)
        elif typ<0.6: v[rng.randrange(3)]=rng.randrange(r)
        else: C[rng.randrange(4)][rng.randrange(4)]=rng.randrange(r)
        st=(u,v,C); ns,_=eval_state(st,r)
        if ns>=sc or rng.random()<math.exp((ns-sc)/T):
            state=st; sc=ns
        if sc>best:
            best=sc;beststate=(u[:],v[:],[row[:] for row in C]); print('TIME',round(time.time()-t0,1),'iter',n,'newbest',best,flush=True)
            if best==r:
                json.dump({'u':u,'v':v,'C':C,'score':best},open('t1009_k2_full13.json','w')); return best,beststate
        T*=0.99997
        if n%5000==0: T=max(T,0.2)
    print('ANNEAL DONE best',best,'iter',n); json.dump({'u':beststate[0],'v':beststate[1],'C':beststate[2],'score':best},open('t1009_k2_anneal_best.json','w')); return best,beststate

if __name__=='__main__':
    import json, random
    r=13; rng=random.Random(20261223)
    u=[rng.randrange(r) for _ in range(3)]; v=[rng.randrange(r) for _ in range(3)]
    C=[[rng.randrange(r) for _ in range(4)] for _ in range(4)]
    st=(u,v,C); print('start',eval_state(st,r)[0],flush=True)
    best,bs=anneal(r,st,seconds=150,seed=20261222)
    print('FINAL',best)
    json.dump({'u':bs[0],'v':bs[1],'C':bs[2],'score':best},open('t1009_k2_anneal_best.json','w'))
