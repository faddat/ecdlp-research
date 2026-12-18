#!/usr/bin/env python3
"""T-1416 exhaustive differential-addition test on j=0 curves.
For each curve, enumerate every unordered pair of distinct nonzero points P={iP0},Q={jP0}
with P+Q != O (P=Q and P=-Q are excluded because the input/output tuple is undefined).
For each of the three quotient coordinates q in {x, y, x^3}, check whether the triple
(q(P),q(Q),q(P-Q)) determines q(P+Q).  Also exhaustively check the x-only biquadratic
differential-addition formula.  Pure Python stdlib, deterministic.
"""
import json,time
CURVES=[(1063,3,1129,(1,2)),(1039,6,1033,(1,79)),(2053,2,2137,(1,111))]
def is_prime(n):
    if n<2:return False
    d=2
    while d*d<=n:
        if n%d==0:return False
        d+=1
    return True
def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0:return None
        l=3*x1*x1*pow(2*y1,-1,p)%p
    else:l=(y2-y1)*pow((x2-x1)%p,-1,p)%p
    x3=(l*l-x1-x2)%p
    return (x3,(l*(x1-x3)-y1)%p)
def analyze(p,b,r,P):
    assert is_prime(p) and is_prime(r)
    assert pow(P[1],2,p)==(pow(P[0],3,p)+b)%p
    pts=[None]*r; cur=P
    for n in range(1,r): pts[n]=cur; cur=add(cur,P,p)
    assert cur is None
    xs=[0]*r; ys=[0]*r; us=[0]*r
    for n in range(1,r):
        x,y=pts[n];xs[n]=x;ys[n]=y;us[n]=pow(x,3,p)
    out={'p':p,'b':b,'r':r,'P0':P,'domain_unordered_pairs':0,'coords':{}}
    for name,val in [('x',xs),('y',ys),('u',us)]:
        seen={}; ck=set(); first=None; pa=0
        for i in range(1,r):
            vi=val[i]
            for j in range(i+1,r):
                if i+j==r: continue
                key=(vi*p+val[j])*p+val[(i-j)%r]
                su=val[(i+j)%r]
                prev=seen.get(key)
                if prev is None: seen[key]=su
                elif prev!=su:
                    ck.add(key)
                    if first is None:
                        # find an earlier representative pair for reporting
                        for ii in range(1,r):
                            if first is not None: break
                            vv=val[ii]
                            for jj in range(ii+1,r):
                                if ii+jj==r: continue
                                k2=(vv*p+val[jj])*p+val[(ii-jj)%r]
                                if k2==key and val[(ii+jj)%r]==prev:
                                    first={'triple':[vi,val[j],val[(i-j)%r]],'pairs':[[ii,jj,prev],[i,j,su]]};break
                pa+=1
        out['coords'][name]={'domain_unordered_pairs':pa,'distinct_triples':len(seen),'conflicting_triples':len(ck),'first_conflict':first}
        if name=='x': out['domain_unordered_pairs']=pa
    # Verify the x-only biquadratic differential-addition formula for all pairs:
    # (xP*xQ)^2 - 4b[xP+xQ] = (xP-xQ)^2 * xPmQ * xPplusQ.
    bad=0; formula_checked=0
    for i in range(1,r):
        xp=xs[i]
        for j in range(i+1,r):
            if i+j==r: continue
            xq=xs[j]; xd=xs[(i-j)%r]; xsum=xs[(i+j)%r]
            num=(pow(xp*xq%p,2,p)-4*b*(xp+xq))%p
            den=pow((xp-xq)%p,2,p)*xd%p
            got=num*pow(den,-1,p)%p
            if got!=xsum: bad+=1
            formula_checked+=1
    out['x_formula_bad']=bad; out['x_formula_checked']=formula_checked
    # Full fiber for the first u counterexample: all unordered pairs with the same u-triple.
    if out['coords']['u']['first_conflict']:
        tri=out['coords']['u']['first_conflict']['triple']
        fiber=[]; sums={}
        for i in range(1,r):
            for j in range(i+1,r):
                if i+j==r: continue
                if [us[i],us[j],us[(i-j)%r]]==tri:
                    ss=us[(i+j)%r];fiber.append([i,j,ss]);sums[ss]=sums.get(ss,0)+1
        out['u_conflict_fiber']={'triple':tri,'unordered_pairs':len(fiber),'distinct_sums':sums,'sample_pairs':fiber[:12]}
    # Similar full fiber for the first y conflict.
    if out['coords']['y']['first_conflict']:
        tri=out['coords']['y']['first_conflict']['triple'];fiber=[];sums={}
        for i in range(1,r):
            for j in range(i+1,r):
                if i+j==r: continue
                if [ys[i],ys[j],ys[(i-j)%r]]==tri:
                    ss=ys[(i+j)%r];fiber.append([i,j,ss]);sums[ss]=sums.get(ss,0)+1
        out['y_conflict_fiber']={'triple':tri,'unordered_pairs':len(fiber),'distinct_sums':sums,'sample_pairs':fiber[:12]}
    return out
def main():
    t0=time.time();res=[]
    for p,b,r,P in CURVES: res.append(analyze(p,b,r,P))
    print(json.dumps({'ok':True,'curves':3,'results':res,'seconds':round(time.time()-t0,2)},separators=(',',':')))
if __name__=='__main__':main()
