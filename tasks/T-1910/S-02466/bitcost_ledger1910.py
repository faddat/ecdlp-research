#!/usr/bin/env python3
"""Operation ledger for Pollard rho on prime-field curves y^2=x^3+a x+b.

Every formula sequence below is executed with M/S/I counters and checked
against plain affine reference arithmetic on several curves.  Additions,
subtractions, negations and multiplications by small constants (2,3,4,8)
are not counted as M (standard EFD convention); they are O(m) bit ops
against Theta(m^2) schoolbook multiplication and are flagged in the report.
"""
import json, math, random

class Cnt:
    def __init__(self): self.M=self.S=self.I=0
    def mul(self,x,y,p): self.M+=1; return x*y%p
    def sqr(self,x,p): self.S+=1; return x*x%p
    def inv(self,x,p): self.I+=1; return pow(x,-1,p)
    def tup(self): return (self.M,self.S,self.I)

# ---------- affine reference (uncounted, for verification) ----------
def ref_add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    if P==Q: lam=(3*x1*x1+a)*pow(2*y1,-1,p)%p
    else: lam=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(lam*lam-x1-x2)%p; y3=(lam*(x1-x3)-y1)%p
    return (x3,y3)

def ref_mul(k,P,a,p):
    R=None
    while k:
        if k&1: R=ref_add(R,P,a,p)
        P=ref_add(P,P,a,p); k>>=1
    return R

# ---------- counted affine formulas ----------
def aff_add(P,Q,a,p,c):
    x1,y1=P; x2,y2=Q
    lam=c.mul((y2-y1)%p, c.inv((x2-x1)%p,p), p)          # 1I+1M
    x3=(c.sqr(lam,p)-x1-x2)%p                            # 1S
    y3=(c.mul(lam,(x1-x3)%p,p)-y1)%p                     # 1M
    return (x3,y3)                                       # 1I+2M+1S

def aff_dbl(P,a,p,c):
    x1,y1=P
    lam=c.mul((3*c.sqr(x1,p)+a)%p, c.inv(2*y1%p,p), p)   # 1S+1I+1M
    x3=(c.sqr(lam,p)-2*x1)%p                             # 1S
    y3=(c.mul(lam,(x1-x3)%p,p)-y1)%p                     # 1M
    return (x3,y3)                                       # 1I+2M+2S

# ---------- counted Jacobian formulas (x=X/Z^2, y=Y/Z^3) ----------
def jac_to_aff(J,p):
    X,Y,Z=J; zi=pow(Z,-1,p); zi2=zi*zi%p
    return (X*zi2%p, Y*zi2%p*zi%p)

def jac_add(J1,J2,a,p,c):  # EFD add-2007-bl shape, P != +-Q
    X1,Y1,Z1=J1; X2,Y2,Z2=J2
    Z1Z1=c.sqr(Z1,p); Z2Z2=c.sqr(Z2,p)                   # 2S
    U1=c.mul(X1,Z2Z2,p); U2=c.mul(X2,Z1Z1,p)             # 2M
    S1=c.mul(c.mul(Y1,Z2,p),Z2Z2,p)                      # 2M
    S2=c.mul(c.mul(Y2,Z1,p),Z1Z1,p)                      # 2M
    H=(U2-U1)%p; I=c.sqr(2*H%p,p)                        # 1S
    J=c.mul(H,I,p); r=2*(S2-S1)%p; V=c.mul(U1,I,p)       # 2M
    X3=(c.sqr(r,p)-J-2*V)%p                              # 1S
    Y3=(c.mul(r,(V-X3)%p,p)-2*c.mul(S1,J,p))%p           # 2M
    Z3=c.mul((c.sqr((Z1+Z2)%p,p)-Z1Z1-Z2Z2)%p,H,p)       # 1S+1M
    return (X3,Y3,Z3)                                    # 11M+5S

def jac_madd(J1,Q,a,p,c):  # mixed, Q affine (Z2=1), EFD madd-2007-bl shape
    X1,Y1,Z1=J1; x2,y2=Q
    Z1Z1=c.sqr(Z1,p)                                     # 1S
    U2=c.mul(x2,Z1Z1,p)                                  # 1M
    S2=c.mul(c.mul(y2,Z1,p),Z1Z1,p)                      # 2M
    H=(U2-X1)%p; HH=c.sqr(H,p); I=4*HH%p                 # 1S
    J=c.mul(H,I,p); r=2*(S2-Y1)%p; V=c.mul(X1,I,p)       # 2M
    X3=(c.sqr(r,p)-J-2*V)%p                              # 1S
    Y3=(c.mul(r,(V-X3)%p,p)-2*c.mul(Y1,J,p))%p           # 2M
    Z3=(c.sqr((Z1+H)%p,p)-Z1Z1-HH)%p                     # 1S
    return (X3,Y3,Z3)                                    # 7M+4S

def jac_dbl_general(J,a,p,c):
    X,Y,Z=J
    A=c.sqr(X,p); B=c.sqr(Y,p); C=c.sqr(B,p)              # 3S
    D=2*((c.sqr((X+B)%p,p)-A-C)%p)%p                     # 1S ; D=4 X Y^2
    Z2=c.sqr(Z,p); Z4=c.sqr(Z2,p)                        # 2S
    E=(3*A+c.mul(a,Z4,p))%p                              # 1M
    F=c.sqr(E,p)                                         # 1S
    X3=(F-2*D)%p
    Y3=(c.mul(E,(D-X3)%p,p)-8*C)%p                       # 1M
    Z3=(c.sqr((Y+Z)%p,p)-B-Z2)%p                         # 1S ; =2 Y Z
    return (X3,Y3,Z3)                                    # 2M+8S

def jac_dbl_a0(J,a,p,c):
    X,Y,Z=J
    A=c.sqr(X,p); B=c.sqr(Y,p); C=c.sqr(B,p)              # 3S
    D=2*((c.sqr((X+B)%p,p)-A-C)%p)%p                     # 1S
    E=3*A%p; F=c.sqr(E,p)                                # 1S
    X3=(F-2*D)%p
    Y3=(c.mul(E,(D-X3)%p,p)-8*C)%p                       # 1M
    Z3=2*c.mul(Y,Z,p)%p                                  # 1M
    return (X3,Y3,Z3)                                    # 2M+5S

def jac_dbl_am3(J,a,p,c):  # a=-3: E=3(X-Z^2)(X+Z^2)
    X,Y,Z=J
    B=c.sqr(Y,p); C=c.sqr(B,p)                           # 2S
    D=2*((c.sqr((X+B)%p,p)-c.sqr(X,p)-C)%p)%p             # 2S
    Z2=c.sqr(Z,p)                                        # 1S
    E=3*c.mul((X-Z2)%p,(X+Z2)%p,p)%p                     # 1M
    F=c.sqr(E,p)                                         # 1S
    X3=(F-2*D)%p
    Y3=(c.mul(E,(D-X3)%p,p)-8*C)%p                       # 1M
    Z3=(c.sqr((Y+Z)%p,p)-B-Z2)%p                         # 1S
    return (X3,Y3,Z3)                                    # 2M+7S in this sequence

def batch_inv(xs,p,c):
    """Montgomery trick: exactly 3(w-1)M + 1I for w>=1."""
    w=len(xs)
    if w==1: return [c.inv(xs[0],p)]
    pref=[xs[0]]
    for x in xs[1:]: pref.append(c.mul(pref[-1],x,p))    # w-1 M
    inv_all=c.inv(pref[-1],p)                            # 1I
    out=[None]*w
    for i in range(w-1,0,-1):
        out[i]=c.mul(inv_all,pref[i-1],p)                # 1M
        inv_all=c.mul(inv_all,xs[i],p)                   # 1M
    out[0]=inv_all
    return out                                            # 3(w-1)M+1I

def find_point(a,b,p,rng):
    for _ in range(10000):
        x=rng.randrange(p); rhs=(x*x*x+a*x+b)%p
        if pow(rhs,(p-1)//2,p)==1:
            y=pow(rhs,(p+1)//4,p) if p%4==3 else None
            if y is not None and y*y%p==rhs: return (x,y)
    raise RuntimeError("no point")

def main():
    rng=random.Random(1910)
    p=2**127-1  # Mersenne prime, p=3 mod 4; test field only
    counts={}
    trials=0
    for a in [0,1,p-3,12345]:
        b=7
        while (4*a**3+27*b*b)%p==0: b+=1
        P=find_point(a,b,p,rng)
        Q=ref_mul(rng.randrange(2,10**6),P,a,p)
        R=ref_mul(rng.randrange(2,10**6),P,a,p)
        def jac(Pt,t):
            x,y=Pt; return (x*t*t%p, y*t*t*t%p, t)
        t1,t2=rng.randrange(2,p),rng.randrange(2,p)
        checks=[
            ("affine_add", lambda c: aff_add(Q,R,a,p,c), ref_add(Q,R,a,p), False),
            ("affine_dbl", lambda c: aff_dbl(Q,a,p,c), ref_add(Q,Q,a,p), False),
            ("jacobian_add_11M5S", lambda c: jac_to_aff(jac_add(jac(Q,t1),jac(R,t2),a,p,c),p), ref_add(Q,R,a,p), True),
            ("jacobian_mixed_add_7M4S", lambda c: jac_to_aff(jac_madd(jac(Q,t1),R,a,p,c),p), ref_add(Q,R,a,p), True),
        ]
        if a==0:
            checks.append(("jacobian_dbl_a0", lambda c: jac_to_aff(jac_dbl_a0(jac(Q,t1),a,p,c),p), ref_add(Q,Q,a,p), True))
        elif a==p-3:
            checks.append(("jacobian_dbl_am3", lambda c: jac_to_aff(jac_dbl_am3(jac(Q,t1),a,p,c),p), ref_add(Q,Q,a,p), True))
        else:
            checks.append(("jacobian_dbl_general", lambda c: jac_to_aff(jac_dbl_general(jac(Q,t1),a,p,c),p), ref_add(Q,Q,a,p), True))
        for name,fn,expected,_ in checks:
            c=Cnt(); got=fn(c); trials+=1
            assert got==expected,(name,a)
            if name in counts: assert counts[name]==c.tup(),(name,counts[name],c.tup())
            counts[name]=c.tup()
    # batch inversion exact counts
    batch={}
    for w in [1,2,16,64,256]:
        xs=[rng.randrange(1,p) for _ in range(w)]
        c=Cnt(); invs=batch_inv(xs,p,c)
        assert all(x*i%p==1 for x,i in zip(xs,invs))
        assert c.tup()==(3*(w-1) if w>1 else 0,0,1),(w,c.tup())
        batch[str(w)]=list(c.tup())
    # ---- rho pricing (model parameters, not measurements) ----
    sigma=0.8  # S = sigma*M, flagged model parameter
    def meq(M,S,I=0.0): return M+sigma*S+I
    arms={}
    for w in [16,64,256]:
        # affine add 2M+1S with the single inversion replaced by batch share
        per_step_M=2+3*(w-1)/w; per_step_S=1; per_step_I=1/w
        arms[f"affine_batch_w{w}"]={"M":per_step_M,"S":per_step_S,"I":per_step_I,
            "M_eq_alpha20":round(meq(per_step_M,per_step_S,20/w),4)}
    arms["jacobian_mixed_before_DP_test"]={"M":7,"S":4,"I":0,"M_eq":round(meq(7,4),4)}
    arms["jacobian_mixed_plus_naive_DP_conversion"]={"M":8,"S":5,"I":1,
        "M_eq_alpha20":round(meq(8,5,20),4)}  # +1M+1S+1I for x=X/Z^2
    # bit-cost baseline: steps=sqrt(pi r/2); M(m)=c_M*m^2 schoolbook (c_M=1 norm)
    table={}
    for m in [128,256,384]:
        log2_steps=0.5*m+0.5*math.log2(math.pi/2)  # r ~ 2^m
        per_step=arms["affine_batch_w64"]["M_eq_alpha20"]
        table[str(m)]={
            "log2_steps":round(log2_steps,3),
            "log2_bitops_schoolbook_cM1":round(log2_steps+math.log2(per_step)+2*math.log2(m),2),
            "log2_bitops_karatsuba_cM1":round(log2_steps+math.log2(per_step)+math.log2(3)*math.log2(m),2),
        }
    sens={f"alpha{a}_w64":round(meq(2+3*63/64,1,a/64),4) for a in [6,20,50,100]}
    out={"ok":True,"trials":trials,"alpha_sensitivity_affine_batch_M_eq":sens,
         "counts_MSI":{k:list(v) for k,v in sorted(counts.items())},
         "batch_inv_counts_MSI":batch,"sigma_S_over_M":sigma,"rho_arms":arms,
         "bitcost_table_r_approx_2_to_m":table}
    print(json.dumps(out,indent=1,sort_keys=True))

if __name__=="__main__":
    main()
