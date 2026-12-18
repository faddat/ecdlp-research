import sympy as sp
x=sp.symbols('x')

def norm(coeffs, p):
    return [int(c)%p for c in coeffs]
def padd(a,b,p):
    n=max(len(a),len(b));return norm([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)],p)
def pmulmod(a,b,f,p):
    d=len(f)-1;res=[0]*(len(a)+len(b)-1)
    for i,ai in enumerate(a):
        if ai:
            for j,bj in enumerate(b):res[i+j]=(res[i+j]+ai*bj)%p
    for k in range(len(res)-1,d-1,-1):
        c=res[k]%p
        if c:
            for i in range(d):res[k-d+i]=(res[k-d+i]-c*f[i])%p
    return norm(res[:d],p)
def pmod(a,f,p):
    d=len(f)-1;res=norm(list(a),p)
    for k in range(len(res)-1,d-1,-1):
        c=res[k]%p
        if c:
            for i in range(d):res[k-d+i]=(res[k-d+i]-c*f[i])%p
    return norm(res[:d],p)
def pinv(a,f,p):
    A=sp.Poly(list(reversed(a)),x,modulus=p); F=sp.Poly(list(reversed(f)),x,modulus=p)
    inv=sp.invert(A,F)
    return norm(list(reversed(inv.all_coeffs())),p)
def pdeg(a):return len(a)-1
def psub(a,b,p):return padd(a,[(-z)%p for z in b],p)
def factor_coeff_low(expr,p):
    P=sp.Poly(expr,x,modulus=p).monic()
    return norm(list(reversed(P.all_coeffs())),p)
def trace_root(a,f,p):
    """Sum a(alpha) over all roots of monic f."""
    d=len(f)-1; a=list(a)+[0]*(max(0,d-len(a)));a=a[:d]
    # Newton sums via recurrence from coefficients
    fc=list(reversed(f)) # high order [1,c_{d-1},...,c0]
    s=[0]*(d+1) if d>=1 else []
    # s[k] from Newton identities
    for k in range(1,d+1):
        val=(-k * (fc[k] if k<len(fc) else 0)) % p
        # sum_{i=1}^{k-1} fc[i]*s[k-i]
        for i in range(1,k):
            # fc[i] coefficient x^{d-i}
            val=(val - (fc[i] if i<len(fc) else 0)*s[k-i])%p
        s[k]=val%p # Newton: s_k + c1 s_{k-1}+...+c_{k-1}s1 + k c_k=0
    return (d*a[0] + sum(a[i]*s[i] for i in range(1,d)))%p

def velu_from_factor(f, p, B, xp, yp):
    """f low-list monic kernel polynomial x-coords; degree d. Returns dict or None."""
    d=len(f)-1
    # t(alpha)=3 alpha^2 as polynomial vector [0,0,3]
    ta=[0,0,3] if d>2 else ([0,0,3] if d==2 else None)
    ua=pmulmod([2*B%p,0,0,2], [1],f,p) # 2*(alpha^3+B) using mod f
    ua=pmod([2*B%p,0,0,2],f,p)
    invden=pinv(psub([xp%p], [0,1],p),f,p) # xp - alpha
    inv2=pmulmod(invden,invden,f,p); inv3=pmulmod(inv2,invden,f,p)
    def tr(v):return trace_root(v,f,p)
    # Ensure lengths
    def mul(a,b):return pmulmod(a,b,f,p)
    # pad ta
    ta=(ta+[0]*d)[:d]; ua=(ua+[0]*d)[:d]
    st1=tr(mul(ta,invden)); su2=tr(mul(ua,inv2)); st2=tr(mul(ta,inv2)); su3=tr(mul(ua,inv3))
    rx=(xp+2*(st1+su2))%p
    rp=(1-2*st2-4*su3)%p
    t_total=2*tr(ta)%p
    term=padd(ua,mul(ta,[0,1]+[0]*(d-2)) if d>=2 else [0]*d,p)
    w_total=2*tr(term)%p
    Bp=(B-7*w_total)%p
    yp2=rp*yp%p
    return {'f':f,'Bp':Bp,'xP':rx,'yP':yp2,'t_total':t_total,'w_total':w_total,
            'traces':[st1,su2,st2,su3]}
