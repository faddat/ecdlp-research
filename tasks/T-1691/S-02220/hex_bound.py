#!/usr/bin/env python3
"""T-1691: exact phi-decomposition bound and hexagonal BSGS constant.
For every admissible r <= 2000 (r prime, r = 1 mod 3, lambda a root of x^2+x+1 mod r):
  (1) verify the claimed decomposition bound |n1|,|n2| <= (2/sqrt(3)) * sqrt(r):
      every n in [0,r) is congruent to n1 + lambda*n2 with a pair inside the box;
  (2) compute the empirical tight bounds B*(r) (max-coordinate metric) and
      R*(r) (Euclidean metric) = min B such that the box resp. Euclidean ball of
      radius B covers all residues;
  (3) derive the hexagonal-vs-square meet-in-the-middle constant ratio from the
      measured covering areas.
Deterministic, stdlib only, < 120 s."""
import json, math

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def lam_root(r):
    g=2
    while True:
        lam=pow(g,(r-1)//3,r)
        if lam!=1 and (lam*lam+lam+1)%r==0: return lam
        g+=1

def covers(r, lam, B):
    """all residues covered by box |n1|,|n2| <= B ?"""
    Bi=int(math.floor(B+1e-9))
    seen=bytearray(r)
    for n1 in range(-Bi,Bi+1):
        v=n1%r
        for n2 in range(-Bi,Bi+1):
            seen[(v+n2*lam)%r]=1
    return all(seen)

def covers_euc(r, lam, R):
    """all residues covered by Euclidean ball n1^2+n2^2 <= R^2 ?"""
    Bi=int(math.ceil(R))
    seen=bytearray(r)
    for n1 in range(-Bi,Bi+1):
        v=n1%r
        m2=R*R-n1*n1
        if m2<0: continue
        hi=int(math.floor(math.sqrt(m2)+1e-9))
        for n2 in range(-hi,hi+1):
            seen[(v+n2*lam)%r]=1
    return all(seen)

def main():
    C_HEX = 2.0/math.sqrt(3.0)
    res=dict(claim_ok=True, r_list=[], max_Bstar_over_sqrtr=0.0, max_Rstar_over_sqrtr=0.0,
             Bstar_sq_mean=0.0, Rstar_euc_mean=0.0, n_admissible=0)
    bs=[]; rs=[]
    for r in range(7,2001):
        if r%3!=1 or not is_prime(r): continue
        res['n_admissible']+=1
        lam=lam_root(r)
        s=math.sqrt(r)
        B=C_HEX*s
        ok=covers(r,lam,B)
        if not ok: res['claim_ok']=False; res.setdefault('claim_fail',[]).append(r)
        # tight square bound
        Blo=int(math.floor(s))
        while not covers(r,lam,float(Blo)): Blo+=1
        Bstar=Blo
        # tight Euclidean bound (bisect on reals via integer grid search radius)
        Rlo=max(1.0,0.5*s)
        while not covers_euc(r,lam,Rlo): Rlo+=1.0
        # refine down
        while Rlo>1.0 and covers_euc(r,lam,Rlo-0.25): Rlo-=0.25
        bstar=Bstar/s; rstar=Rlo/s
        bs.append(bstar); rs.append(rstar)
        res['r_list'].append(dict(r=r,lam=str(lam),Bstar=Bstar,Bstar_over_sqrtr=round(bstar,4),
                                  claimB=round(B,3),claim_ok=ok,Rstar=round(Rlo,3),Rstar_over_sqrtr=round(rstar,4)))
        res['max_Bstar_over_sqrtr']=max(res['max_Bstar_over_sqrtr'],round(bstar,4))
        res['max_Rstar_over_sqrtr']=max(res['max_Rstar_over_sqrtr'],round(rstar,4))
    res['Bstar_sq_mean']=round(sum(bs)/len(bs),4)
    res['Rstar_euc_mean']=round(sum(rs)/len(rs),4)
    # constants: square-region MITM area ratio measured = (B_box_hex/B_box_sq)^2 where
    # square BSGS needs box ~ Bstar_sq (measured tight) and the claimed hexagonal bound uses C_HEX*sqrt(r)
    mean_sqrtr=math.sqrt(1150)  # representative mid r ~ 1150 (mean of range)
    res['hex_over_sq_constant_measured']=round(res['Bstar_sq_mean'] and (C_HEX*mean_sqrtr)/( (sum(b*math.sqrt(rr['r']) for b,rr in zip(bs,res['r_list'])))/max(1,len(bs)) ),4) if res['r_list'] else None
    print("ECDLP_RESULT_JSON:"+json.dumps(res))

if __name__=='__main__':
    main()
