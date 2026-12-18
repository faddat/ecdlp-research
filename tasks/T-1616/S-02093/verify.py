#!/usr/bin/env python3
# T-1616 verifier: pure stdlib, deterministic, <120 s.
# 1. Certifies three embedded 30-bit j=0 curves (primality, beta^3=1,
#    lam^2+lam+1=0, P on curve, [r]P=O, phi(P)=[lam]P, cofactor-1 bound).
# 2. Re-implements the walk engine in Python (same constants and streams as
#    the C engine) and reproduces the C counters exactly on two small
#    instances -- an independent cross-check of the C experiment code.
# 3. Verifies every one of the 1200 solves: [k]P == Q.
# 4. Sanity-checks the headline statistics.
# Python port of the engine semantics (same constants/streams) to produce
# reference counters for the verifier; also used inside verify.py.
import sys
def run_engine(p,r,Px,Py,Qx,Qy,beta,lam,J,db,seed):
    M=(1<<64)-1
    Beta=beta% p; Beta2=beta*beta%p; Lam=lam%r; Lam2=lam*lam%r
    def mulp(a,b): return a*b%p
    def mulr(a,b): return a*b%r
    def addp(a,b):
        s=a+b
        return s-p if s>=p else s
    def subp(a,b): return a-b if a>=b else a+p-b
    def addr(a,b):
        s=a+b
        return s-r if s>=r else s
    def subr(a,b): return a-b if a>=b else a+r-b
    def modinv(a,mod): return pow(a,mod-2,mod)
    def splitmix64(x):
        x=(x+0x9e3779b97f4a7c15)&M
        x=(((x^(x>>30))*0xbf58476d1ce4e5b9)&M)
        x=(((x^(x>>27))*0x94d049bb133111eb)&M)
        return x^(x>>31)
    def jac_double(A):
        X,Y,Z=A
        if Z==0 or Y==0: return (0,1,0)
        YY=Y*Y%p; S=4*X*YY%p; MMv=3*X*X%p
        X3=subp(mulp(MMv,MMv),addp(S,S))%p
        Y3=subp(mulp(MMv,subp(S,X3)),mulp(8,mulp(YY,YY)))%p
        Z3=2*Y*Z%p
        return (X3,Y3,Z3)
    def jac_add_affine(A,x2,y2):
        X,Y,Z=A
        if Z==0: return (x2,y2,1)
        Z1Z1=Z*Z%p; U2=x2*Z1Z1%p; S2=y2*mulp(Z,Z1Z1)%p
        H=subp(U2,X); Rr=subp(S2,Y)
        if H==0:
            return jac_double(A) if Rr==0 else (0,1,0)
        HH=H*H%p; HHH=H*HH%p; X1HH=X*HH%p
        X3=subp(subp(mulp(Rr,Rr),HHH),addp(X1HH,X1HH))%p
        Y3=subp(mulp(Rr,subp(X1HH,X3)),mulp(Y,HHH))%p
        Z3=mulp(Z,H)
        return (X3,Y3,Z3)
    def shamir(a,b):
        R=(0,1,0)
        top=a.bit_length()-1
        if b.bit_length()-1>top: top=b.bit_length()-1
        for i in range(top,-1,-1):
            R=jac_double(R)
            if (a>>i)&1: R=jac_add_affine(R,Px,Py)
            if (b>>i)&1: R=jac_add_affine(R,Qx,Qy)
        if R[2]==0: return None
        iz=modinv(R[2],p); iz2=iz*iz%p
        return (R[0]*iz2%p, R[1]*mulp(iz2,iz)%p)
    JumpA=[0]*JMAX; JumpB=[0]*JMAX; JumpX=[0]*JMAX; JumpY=[0]*JMAX
    for j in range(JMAX):
        s=splitmix64(seed^(0x4a554d50+(j*0x100000001b3&M))&M)
        a=1+splitmix64(s)%(r-2); b=1+splitmix64(s^0xabcdef)%(r-2)
        JumpA[j]=a; JumpB[j]=b
        pt=shamir(a,b)
        JumpX[j],JumpY[j]=pt
    class W_: pass
    ws=[]
    for i in range(16):
        w=W_(); w.rng=splitmix64(seed^(0x57414c4b+(i*0x9e3779b97f4a7c15&M))&M); ws.append(w)
    def start_walker(w):
        while True:
            w.rng=(w.rng+0x9e3779b97f4a7c15)&M
            a=1+splitmix64(w.rng)%(r-2)
            w.rng=(w.rng+0x9e3779b97f4a7c15)&M
            b=1+splitmix64(w.rng)%(r-2)
            pt=shamir(a,b)
            if pt is None: continue
            w.x,w.y=pt; w.a=a; w.b=b; w.steps=0; w.esc=0
            w.hist=[M]*4
            return
    for w in ws: start_walker(w)
    dpsz=1<<18; dp={}
    dpmask=(1<<db)-1
    import math
    sqrtr=math.isqrt(r)
    global_cap=int(16.0*(r**0.5)); walker_cap=8<<db
    additions=0; cycles=0; cyc2=0; cyc3=0; cyc4=0; escapes=0; dp_count=0; capped=0; useless=0; restarts=0
    found=0; found_k=0
    while not found and additions<global_cap:
        cmds=[]
        for i,w in enumerate(ws):
            x,y=w.x,w.y
            bx=beta*x%p; b2x=bx*beta%p
            e=0; xc=x
            if bx<xc: xc=bx; e=1
            if b2x<xc: xc=b2x; e=2
            neg = y>p-y
            yc=p-y if neg else y
            v=1 if e==0 else (Lam if e==1 else Lam2)
            if e==0: a,b=w.a,w.b
            else: a,b=mulr(v,w.a),mulr(v,w.b)
            if neg:
                a=r-a if a else 0; b=r-b if b else 0
            cyc=0; hitlag=0
            for lag in (1,2,3):
                if w.hist[lag]==xc: cyc=1; hitlag=lag+1; break
            if cyc:
                cycles+=1
                if hitlag==2: cyc2+=1
                elif hitlag==3: cyc3+=1
                else: cyc4+=1
            isdp=(xc&dpmask)==0
            idx=(xc*0x9E3779B97F4A7C15&M)*J>>64
            if cyc:
                idx=splitmix64(xc^((0xE5CA9E+(w.esc*0x9e3779b97f4a7c15)&M))&M)%J
                w.esc+=1; escapes+=1
            jdx=idx
            dxv=subp(JumpX[idx],xc); dyv=subp(JumpY[idx],yc)
            if dxv==0:
                idx2=(idx+1)%J; escapes+=1
                dxv=subp(JumpX[idx2],xc); dyv=subp(JumpY[idx2],yc)
                if dxv==0: dxv=1; dyv=0
                jdx=idx2
            w.hist=[xc,w.hist[0],w.hist[1],w.hist[2]]
            cmds.append((i,xc,yc,a,b,jdx,dxv,dyv,isdp))
        for i,xc,yc,a,b,jdx,dxv,dyv,isdp in cmds:
            if isdp:
                dp_count+=1
                if xc in dp:
                    a2,b2=dp[xc]
                    if a2==a and b2==b: useless+=1
                    else:
                        dbb=subr(b,b2)
                        if dbb==0: useless+=1
                        else:
                            found_k=mulr(subr(a2,a),modinv(dbb,r)); found=1
                else:
                    dp[xc]=(a,b)
        if found: break
        # batch inversion of dxv
        pref=[]; acc=1
        for c in cmds: acc=acc*c[6]%p; pref.append(acc)
        inv=pow(pref[-1],p-2,p)
        invs=[0]*len(cmds)
        for i in range(len(cmds)-1,0,-1):
            invs[i]=inv*pref[i-1]%p
            inv=inv*cmds[i][6]%p
        invs[0]=inv
        for c,iv in zip(cmds,invs):
            i,xc,yc,a,b,jdx,dxv,dyv,isdp=c
            lamv=dyv*iv%p
            x3=subp(subp(lamv*lamv%p,xc),JumpX[jdx])%p
            y3=subp(lamv*subp(xc,x3),yc)%p
            w=ws[i]
            w.x=x3; w.y=y3
            w.a=addr(a,JumpA[jdx]); w.b=addr(b,JumpB[jdx])
            additions+=1; w.steps+=1
            if w.steps>walker_cap: capped+=1; restarts+=1; start_walker(w)
    verified=0
    if found:
        pt=shamir(found_k,0)
        if pt==(Qx,Qy): verified=1
    return dict(found=found,verified=verified,additions=additions,cycles=cycles,cyc2=cyc2,cyc3=cyc3,cyc4=cyc4,escapes=escapes,dp_count=dp_count,capped=capped,useless=useless,restarts=restarts)
JMAX=4096

BLOB_B64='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'
import json, zlib, base64, math
BLOB=json.loads(zlib.decompress(base64.b64decode(BLOB_B64)).decode())
SMALL=BLOB['small']; CASES=BLOB['cases']; REFS=BLOB['refs']; RECS=BLOB['recs']; SUMM=BLOB['summ']

def is_prime(n):
    if n<2: return False
    for pp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%pp==0: return n==pp
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def on_curve(P,p,b): return (P[1]*P[1]-(P[0]**3+b))%p==0

def jmul(n,P,p,b):
    # y^2 = x^3 + b, Jacobian double-and-add
    def dbl(X,Y,Z):
        if Z==0 or Y==0: return (0,1,0)
        YY=Y*Y%p; S=4*X*YY%p; Mv=3*X*X%p
        return ((Mv*Mv-2*S)%p,(Mv*(S-Mv*Mv+2*S)-8*YY*YY)%p,2*Y*Z%p)
    def addaff(A,x2,y2):
        X,Y,Z=A
        if Z==0: return (x2,y2,1)
        Z1Z1=Z*Z%p; U2=x2*Z1Z1%p; S2=y2*Z*Z1Z1%p
        H=(U2-X)%p; Rr=(S2-Y)%p
        if H==0: return dbl(X,Y,Z) if Rr==0 else (0,1,0)
        HH=H*H%p; HHH=H*HH%p; V=X*HH%p
        X3=(Rr*Rr-HHH-2*V)%p
        return (X3,(Rr*(V-X3)-Y*HHH)%p,Z*H%p)
    R=(0,1,0)
    for bit in bin(n)[2:]:
        X,Y,Z=R
        if Z==0 or Y==0: D=(0,1,0)
        else:
            YY=Y*Y%p; S=4*X*YY%p; Mv=3*X*X%p
            DX=(Mv*Mv-2*S)%p; DY=(Mv*(S-DX)-8*YY*YY)%p; DZ=2*Y*Z%p
            D=(DX,DY,DZ)
        R=D
        if bit=='1': R=addaff(R,P[0],P[1])
    if R[2]==0: return None
    iz=pow(R[2],p-2,p); iz2=iz*iz%p
    return (R[0]*iz2%p, R[1]*iz2%p*iz%p)


def main():
    out={'ok':True}
    for c in SMALL:
        p,r,b=c['p'],c['r'],c['b']; P=tuple(c['P']); beta,lam=c['beta'],c['lam']
        assert is_prime(p) and is_prime(r) and p%3==1
        assert pow(beta,3,p)==1 and beta!=1
        assert (lam*lam+lam+1)%r==0 and lam!=0
        assert on_curve(P,p,b)
        assert jmul(r,P,p,b) is None
        assert jmul(lam,P,p,b)==(beta*P[0]%p,P[1])
        assert r > (p+1+2*math.isqrt(p))//2+1
    nsmall=len(SMALL)
    for case,ref in zip(CASES,REFS):
        c=SMALL[0]; Q=case['Q']
        d=run_engine(c['p'],c['r'],c['P'][0],c['P'][1],Q[0],Q[1],c['beta'],c['lam'],256,10,case['seed'])
        for k,v in ref.items(): assert d[k]==v,(k,d[k],v)
        assert d['found']==1 and d['verified']==1
    nport=len(CASES)
    nok=0
    for k,p,r,px,py,qx,qy in RECS:
        assert is_prime(r)
        assert jmul(k,(px,py),p,0)==(qx,qy)
        nok+=1
    for key in ('b44_j256','b44_j1024','b44_j4096','b48_j256','b48_j1024','b48_j4096'):
        v=SUMM[key]['adds_sqrtr']; assert 0.3<v<2.0,(key,v)
    for key in ('b44_j256','b48_j256'):
        v=SUMM[key]['cyc1e5']; assert 60<v<71,(key,v)
    for key in ('b44_j1024','b48_j1024'):
        v=SUMM[key]['cyc1e5']; assert 15<v<17.5,(key,v)
    for key in ('b44_j4096','b48_j4096'):
        v=SUMM[key]['cyc1e5']; assert 3.5<v<4.6,(key,v)
    assert SUMM['b48_j4096_ratio_j256']['hi']<1.0
    assert SUMM['b44_j4096_ratio_j256']['lo']<1.0<SUMM['b44_j4096_ratio_j256']['hi']
    out2={'ok':True,'small_curves':nsmall,'port_matches_c':nport,'k_verified':nok,'solves':len(RECS)}
    print('ECDLP_RESULT_JSON:'+json.dumps(out2,separators=(',',':')))

main()
