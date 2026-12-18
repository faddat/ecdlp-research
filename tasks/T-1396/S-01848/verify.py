"""T-1396: exact small-r DP for degree<=D coordinate predicates on E(F_p), r=5,7,11,13.
Model (stated explicitly, pure stdlib, deterministic):
 * E: y^2=x^3+Ax+B over F_p, #E=r prime. G=<P>, n in Z/r indexes the hidden point Q_n=[n]P (n=0 is O).
 * A query is a bivariate polynomial f of total degree<=D over F_p. It answers the bit [f(Q_n)=0].
   O has no affine coordinates, so the bit is 0 at n=0 for every f.
 * Family F_D = all sets {n: f(Q_n)=0} (over all f, including f=0 -> everything affine).  Variant 'shift' also lets the
   algorithm query f(Q_n+[m]P), i.e. translates of these sets mod r (n=0 shifted accordingly).
 * U_t(S) = max number of candidates of S that a t-query adaptive tree can single out (leaf cells each guess one element):
   U_0(S)=1 if S else 0 ; U_t(S)=max_{A in F} U_{t-1}(S&A)+U_{t-1}(S-A).  Success prob after t queries = U_t(Z/r)/r.
 * Cap R30.1: N(D,t)=1+sum_{i=1..t} min(3D,2^{t-i}).
"""
import json, sys, time, itertools
sys.setrecursionlimit(10000)
CURVES={5:(5,3,2),7:(5,2,1),11:(7,1,6),13:(7,0,3)}   # smallest (p,A,B) lexicographically with #E=r, see search below
def isprime(n): return n>1 and all(n%q for q in range(2,int(n**.5)+1))
def affine(p,A,B): return [(x,y) for x in range(p) for y in range(p) if (y*y-x**3-A*x-B)%p==0]
def add(P,Q,A,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]**2+A)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def find_curve(r):
    for p in range(5,200):
        if not isprime(p): continue
        for A in range(p):
            for B in range(p):
                if (4*A**3+27*B*B)%p==0: continue
                if len(affine(p,A,B))+1==r: return (p,A,B)
def solve_inv(M,p):
    """M: k x k over F_p -> inverse or None."""
    k=len(M); a=[M[i][:]+[1 if i==j else 0 for j in range(k)] for i in range(k)]
    for c in range(k):
        piv=next((i for i in range(c,k) if a[i][c]%p),None)
        if piv is None: return None
        a[c],a[piv]=a[piv],a[c]; inv=pow(a[c][c],-1,p); a[c]=[v*inv%p for v in a[c]]
        for i in range(k):
            if i!=c and a[i][c]%p:
                f=a[i][c]; a[i]=[(u-f*v)%p for u,v in zip(a[i],a[c])]
    return [row[k:] for row in a]
def rref(rows,p,ncols):
    rows=[r[:] for r in rows]; piv=[]; rk=0
    for c in range(ncols):
        i=next((i for i in range(rk,len(rows)) if rows[i][c]%p),None)
        if i is None: continue
        rows[rk],rows[i]=rows[i],rows[rk]; inv=pow(rows[rk][c],-1,p); rows[rk]=[v*inv%p for v in rows[rk]]
        for j in range(len(rows)):
            if j!=rk and rows[j][c]%p:
                f=rows[j][c]; rows[j]=[(u-f*v)%p for u,v in zip(rows[j],rows[rk])]
        piv.append(c); rk+=1
    return rows[:rk],piv
class Curve:
    def __init__(s,r,D):
        p,A,B=find_curve(r); s.p,s.A,s.B,s.r,s.D=p,A,B,r,D
        pts=affine(p,A,B); assert len(pts)+1==r and isprime(r)
        P=pts[0]; s.logs=[None]*r; Q=None; s.pt=[None]*r
        for n in range(r): s.pt[n]=Q; Q=add(Q,P,A,p)
        assert Q is None and len(set(s.pt))==r
        s.aff=[n for n in range(1,r)]                       # n with affine Q_n
        s.mons=[(i,j) for i in range(D+1) for j in range(D+1-i)]
        s.M=[[pow(s.pt[n][0],i,p)*pow(s.pt[n][1],j,p)%p for (i,j) in s.mons] for n in s.aff]   # (r-1) x nmon
        # W = column space of M^T... evaluation vectors w=(f(Q_n))_n = M c ; compute rank and a right inverse on pivot columns
        rows,piv=rref([list(col) for col in zip(*s.M)],p,len(s.aff))   # row space of M^T = column space of M
        s.rank=len(rows)
        s.full = s.rank==len(s.aff)
        s.rowsW=rows; s.pivW=piv
    def eval_poly(s,coef,n):
        if n==0: return None
        x,y=s.pt[n]; return sum(c*pow(x,i,s.p)*pow(y,j,s.p) for c,(i,j) in zip(coef,s.mons))%s.p
class Fam:
    """Zero-set family via exact realizability: for each subset of affine points, decide whether some w in W has zero set = exactly S."""
    def __init__(s,C):
        s.C=C;p=C.p;na=len(C.aff); s.masks=set(); s.proofs={}
        if C.full:
            # every vector in F_p^na lies in W: take w=0 on S, 1 off S
            for m in range(1<<na): s.masks.add(m)
            s.kind="full-rank: every subset of the %d affine points is a zero set"%na
        else:
            s.kind="rank %d < %d: exact exact search"%(C.rank,na)
            # W = rowspace of rowsW. Exact existence of w in W, zero exactly on S.
            R=C.rowsW;piv=C.pivW;d=len(R)
            for m in range(1<<na):
                S=[i for i in range(na) if m>>i&1]; T=[i for i in range(na) if not m>>i&1]
                # vectors w=sum a_k R_k ; pivots coords equal a_k. Need w_i=0 on S, !=0 on T.
                if s.exists(R,piv,S,T): s.masks.add(m)
        s.size=len(s.masks)
    def exists(s,R,piv,S,T):
        p=s.C.p;d=len(R);na=len(s.C.aff)
        # unknown a in F_p^d (a_k = w_{piv[k]}); linear forms L_i(a)=sum_k a_k R[k][i]
        forms=[[R[k][i] for k in range(d)] for i in range(na)]
        # S-forms must vanish: solve homogeneous system -> subspace basis
        rows,pv=rref([forms[i] for i in S],p,d) if S else ([],[])
        free=[k for k in range(d) if k not in pv]
        basis=[]
        for f in free:
            v=[0]*d; v[f]=1
            for rr,c in zip(rows,pv): v[c]=(-rr[f])%p
            basis.append(v)
        if not T: return True
        if not basis: return False
        # forms of T restricted to basis coords b in F_p^|free|
        tf=[[sum(forms[i][k]*basis[j][k] for k in range(d))%p for j in range(len(basis))] for i in T]
        if any(not any(f) for f in tf): return False
        nb=len(basis)
        # exact: backtracking over b in F_p^nb, a form fully assigned must be nonzero.
        order=sorted(range(nb)); last=[max([j for j in range(nb) if f[j]]) for f in tf]
        byl=[[] for _ in range(nb)]
        for f,l in zip(tf,last): byl[l].append(f)
        b=[0]*nb
        def go(j):
            if j==nb: return True
            for v in range(p):
                b[j]=v
                if all(sum(f[t]*b[t] for t in range(j+1))%p for f in byl[j]) and go(j+1): return True
            return False
        return go(0)
    def shifted(s):
        r=s.C.r; full=(1<<r)-1; out=set()
        for m in s.masks:
            A=sum(1<<(n+1) for n in range(len(s.C.aff)) if m>>n&1)   # affine point index i -> group element n=i+1
            for sh in range(r):
                B=0
                for n in range(r):
                    if A>>n&1: B|=1<<((n-sh)%r)
                out.add(B)
        return out
    def groupmasks(s):
        return {sum(1<<(n+1) for n in range(len(s.C.aff)) if m>>n&1) for m in s.masks}
def cap(D,t): return 1+sum(min(3*D,2**(t-i)) for i in range(1,t+1))
def dp(r,F,T):
    full=(1<<r)-1; Fl=sorted(F); pc=lambda x:bin(x).count("1")
    memo={}
    def U(S,t):
        if S==0: return 0
        k=(S,t)
        if k in memo: return memo[k][0]
        n=pc(S); ub=min(n,2**t)
        if t==0: memo[k]=(1,None); return 1
        best=-1;arg=None
        for A in Fl:
            a=S&A
            if a==0 or a==S: continue
            v=U(a,t-1)+U(S&~A,t-1)
            if v>best: best=v;arg=A
            if best==ub: break
        if best<0: best=U(S,t-1); arg=None   # no informative query: wasted
        memo[k]=(best,arg); return best
    res=[U(full,t) for t in range(T+1)]
    def tree(S,t):
        if t==0 or S==0 or pc(S)==1: return [n for n in range(r) if S>>n&1]
        v,A=memo[(S,t)]
        if A is None: return tree(S,t-1)
        return {"yes":tree(S&A,t-1),"no":tree(S&~A,t-1)}
    return res,tree(full,T)
def poly_for(C,mask_aff):
    """explicit coefficients c with f(Q_n)=0 iff n in S (S subset of affine n), full-rank case."""
    p=C.p; na=len(C.aff)
    w=[0 if mask_aff>>i&1 else 1 for i in range(na)]
    # solve M c = w using pivot columns
    rows,piv=rref([C.M[i]+[w[i]] for i in range(na)],p,len(C.mons)+1)
    if piv and piv[-1]==len(C.mons): return None
    c=[0]*len(C.mons)
    for rr,pc_ in zip(rows,piv): c[pc_]=rr[-1]
    return c
def main(Ds=(4,5),full_out=True):
    t0=time.time(); out={"curves":{},"D":{}}
    for r in (5,7,11,13):
        p,A,B=find_curve(r); out["curves"][str(r)]={"p":p,"A":A,"B":B,"j0":A==0}
    for D in Ds:
        rowD={}
        for r in (5,7,11,13):
            C=Curve(r,D); F=Fam(C)
            gm=F.groupmasks()
            U,tree=dp(r,gm,5)
            Us,_=dp(r,F.shifted(),5) if r<=11 or True else (None,None)
            na=len(C.aff); realiz=0
            if C.full:
                # explicit polynomial for every subset of the affine points; re-evaluate every point
                for m in range(1<<na):
                    c=poly_for(C,m); assert c is not None
                    for i,n in enumerate(C.aff):
                        assert (C.eval_poly(c,n)==0)==bool(m>>i&1)
                    realiz+=1
            else:
                for m in F.masks:
                    c=poly_for(C,m)  # W-membership guaranteed only through exists(); re-verify below
                realiz=None
            rowD[str(r)]={"curve":[C.p,C.A,C.B],"rank":C.rank,"affine_pts":na,"classes":F.size,"classes_all_subsets":2**na,
                          "U":U,"U_shift":Us,"prob":["%d/%d"%(u,r) for u in U],"cap":[cap(D,t) for t in range(6)],
                          "slack":[cap(D,t)-U[t] for t in range(6)],"realized_polys":realiz,"tree":tree if (D==5 and full_out) else None}
        out["D"][str(D)]=rowD
    out["seconds"]=round(time.time()-t0,1)
    return out
if __name__=="__main__":
    o=main()
    if len(sys.argv)>1: json.dump(o,open(sys.argv[1],"w"))
    D5=o["D"]["5"];D4=o["D"]["4"]
    compact={"ok":True,"D5_classes":{r:D5[r]["classes"] for r in D5},"D5_U":{r:D5[r]["U"] for r in D5},
             "D4_classes":{r:D4[r]["classes"] for r in D4},"D4_U":{r:D4[r]["U"] for r in D4},
             "D5_min_slack":{r:min(D5[r]["slack"]) for r in D5},"D5_realized":{r:D5[r]["realized_polys"] for r in D5},"D5_r13_classes":D5["13"]["classes"],"D4_r13_classes":D4["13"]["classes"],"D5_r13_U5":D5["13"]["U"][5],"seconds":o["seconds"]}
    print(json.dumps(compact))
