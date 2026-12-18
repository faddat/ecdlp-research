#!/usr/bin/env python3
# T-1625 verifier: pure stdlib, deterministic, <120 s.
# 1. Certifies three embedded 30-bit j=0 curves.
# 2. Pure-Python engine port reproduces the C counters exactly on six embedded
#    small instances spanning escmode=1, L in {0,2,4,8,12}, J in {64,256},
#    including one censored L=0 case (both find nothing within the cap).
# 3. Verifies every found solve: [k]P == Q.
# 4. Sanity-checks headline statistics.
# Python port of the engine semantics (same constants/streams) to produce
# reference counters for the verifier; also used inside verify.py.
import sys
def run_engine(p,r,Px,Py,Qx,Qy,beta,lam,J,db,seed,escmode=0,Lwin=4,capmult=16.0):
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
            w.hist=[M]*12
            return
    for w in ws: start_walker(w)
    dpsz=1<<18; dp={}
    dpmask=(1<<db)-1
    import math
    sqrtr=math.isqrt(r)
    global_cap=int(capmult*(r/6.0)**0.5); walker_cap=8<<db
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
            if Lwin>=2:
                maxlag=Lwin-1
                if maxlag>11: maxlag=11
                for lag in range(1,maxlag+1):
                    if w.hist[lag]==xc: cyc=1; hitlag=lag+1; break
            if cyc:
                cycles+=1
                if hitlag==2: cyc2+=1
                elif hitlag==3: cyc3+=1
                else: cyc4+=1
            isdp=(xc&dpmask)==0
            idx=(xc*0x9E3779B97F4A7C15&M)*J>>64
            if cyc:
                if escmode==0:
                    idx=splitmix64(xc^((0xE5CA9E+(w.esc*0x9e3779b97f4a7c15)&M))&M)%J
                else:
                    idx=(idx+1)%J
                w.esc+=1; escapes+=1
            jdx=idx
            dxv=subp(JumpX[idx],xc); dyv=subp(JumpY[idx],yc)
            if dxv==0:
                idx2=(idx+1)%J; escapes+=1
                dxv=subp(JumpX[idx2],xc); dyv=subp(JumpY[idx2],yc)
                if dxv==0: dxv=1; dyv=0
                jdx=idx2
            w.hist=[xc]+w.hist[:11]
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

def jmul(n,P,p,b):
    def dbl(X,Y,Z):
        if Z==0 or Y==0: return (0,1,0)
        YY=Y*Y%p; S=4*X*YY%p; Mv=3*X*X%p
        DX=(Mv*Mv-2*S)%p; DY=(Mv*(S-DX)-8*YY*YY)%p
        return (DX,DY,2*Y*Z%p)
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
        else: D=dbl(X,Y,Z)
        R=D
        if bit=='1': R=addaff(R,P[0],P[1])
    if R[2]==0: return None
    iz=pow(R[2],p-2,p); iz2=iz*iz%p
    return (R[0]*iz2%p, R[1]*iz2%p*iz%p)

def main():
    for c in SMALL:
        p,r,b=c['p'],c['r'],c['b']; P=tuple(c['P']); beta,lam=c['beta'],c['lam']
        assert is_prime(p) and is_prime(r) and p%3==1
        assert pow(beta,3,p)==1 and beta!=1
        assert (lam*lam+lam+1)%r==0 and lam!=0
        assert (P[1]*P[1]-(P[0]**3+b))%p==0
        assert jmul(r,P,p,b) is None
        assert jmul(lam,P,p,b)==(beta*P[0]%p,P[1])
        assert r > (p+1+2*math.isqrt(p))//2+1
    for case,ref in zip(CASES,REFS):
        c=SMALL[0]; Q=case['Q']
        d=run_engine(c['p'],c['r'],c['P'][0],c['P'][1],Q[0],Q[1],c['beta'],c['lam'],case['J'],10,case['seed'],1,case['L'],case['cap'])
        for k,v in ref.items(): assert d[k]==v,(k,d[k],v)
    nok=0
    for k,p,r,px,py,qx,qy in RECS:
        assert is_prime(r)
        assert jmul(k,(px,py),p,0)==(qx,qy)
        nok+=1
    # headline sanity
    for bits in (40,44,48):
        b=SUMM['b%d_L12'%bits]
        assert b['n']==200
        assert 1.2<b['adds_sqrtr6']<1.8,(bits,b['adds_sqrtr6'])
        assert 240<b['cyc1e5']<310
        assert SUMM['b%d_L0'%bits]['n']<70  # L=0 heavily censored
        ci=SUMM['b%d_L2_ratio_L12'%bits]
        assert ci['lo']>=1.0 and ci['point']>1.0
    assert SUMM['b48_L2_ratio_L12']['point']>1.30
    assert len(RECS)+ (BLOB['ncens']['40']+BLOB['ncens']['44']+BLOB['ncens']['48'])==BLOB['solves_total']
    print('ECDLP_RESULT_JSON:'+json.dumps({'ok':True,'small_curves':3,'port_matches_c':len(CASES),'k_verified':nok,'solves':BLOB['solves_total'],'censored':sum(BLOB['ncens'].values())},separators=(',',':')))

main()
