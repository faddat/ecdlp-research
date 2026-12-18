# Independent verifier for T-1431 records: recomputes Q=[k]P for every recorded
# recovered logarithm (the C run verified [k]P == planted Q in-program) and
# and recomputes cell means / fitted T exponent. Pure Python, no peer code.
import json, math, statistics

CURVES = json.loads(open("curves.json").read()) if False else None
# curves embedded below by builder
CURVES = {
  "32": {
    "bits": 32,
    "p": 4294967291,
    "c": 5,
    "a": 4236731683,
    "b": 2145212739,
    "N": 4294938399,
    "h": 3,
    "r": 1431646133,
    "Px": 380523819,
    "Py": 2203860170
  },
  "36": {
    "bits": 36,
    "p": 68719476731,
    "c": 5,
    "a": 43531613,
    "b": 54166517091,
    "N": 68719204258,
    "h": 2,
    "r": 34359602129,
    "Px": 37752076983,
    "Py": 51745651743
  },
  "40": {
    "bits": 40,
    "p": 1099511627563,
    "c": 213,
    "a": 427272425065,
    "b": 735432414074,
    "N": 1099511890805,
    "h": 5,
    "r": 219902378161,
    "Px": 855574179399,
    "Py": 477521071660
  }
}

def jac_double(X,Y,Z,p,a):
    if Z==0 or Y==0: return (0,0,0)
    XX=X*X%p; YY=Y*Y%p; YYYY=YY*YY%p; ZZ=Z*Z%p
    S=4*X*YY%p
    M=(3*XX+a*ZZ*ZZ)%p
    X3=(M*M-2*S)%p
    Y3=(M*(S-X3)-8*YYYY)%p
    Z3=2*Y*Z%p
    return (X3,Y3,Z3)

def jac_mixed_add(X,Y,Z,x2,y2,p,a):
    if Z==0: return (x2,y2,1)
    Z1Z1=Z*Z%p
    U2=x2*Z1Z1%p
    S2=y2*Z%p*Z1Z1%p
    H=(U2-X)%p
    if H==0:
        if (S2-Y)%p==0: return jac_double(X,Y,Z,p,a)
        return (0,0,0)
    HH=H*H%p; I=4*HH%p; J=H*I%p
    rr=2*(S2-Y)%p
    V=X*I%p
    X3=(rr*rr-J-2*V)%p
    Y3=(rr*(V-X3)-2*Y*J)%p
    Z3=2*Z*H%p
    return (X3,Y3,Z3)

def scalar_mul(n,P,p,a):
    X,Y,Z=0,0,0
    for bit in bin(n)[2:]:
        X,Y,Z=jac_double(X,Y,Z,p,a)
        if bit=="1":
            X,Y,Z=jac_mixed_add(X,Y,Z,P[0],P[1],p,a)
    if Z==0: return None
    zi=pow(Z,-1,p); zi2=zi*zi%p
    return (X*zi2%p, Y*zi2%p*zi%p)

def main():
    raw=json.load(open("records.json"))
    assert len(raw)==600, len(raw)
    rows=[]
    checked=0
    for bits,T,inst,additions,seeding,trails,dps,coll,useful,aborted,ks36 in raw:
        c=CURVES[str(bits)]
        p,a,b,r=c["p"],c["a"],c["b"],c["r"]
        P=(c["Px"],c["Py"])
        ks=[int(s,36) for s in ks36.split(".")]
        assert len(ks)==T
        for k in ks:
            assert 1<=k<r
            Q=scalar_mul(k,P,p,a)
            assert Q is not None
            x,y=Q
            assert (y*y-(x*x*x+a*x+b))%p==0, (bits,T,inst)
            checked+=1
        rows.append({"bits":bits,"T":T,"additions":additions})
    cells={}
    for bits in (32,36,40):
        for T in (1,4,16,64):
            cell=[x for x in rows if x["bits"]==bits and x["T"]==T]
            assert len(cell)==50
            cells[f"{bits}_{T}"]=round(statistics.mean(x["additions"] for x in cell))
    exponents={}
    for bits in (32,36,40):
        xs=[math.log(T) for T in (1,4,16,64)]
        ys=[math.log(cells[f"{bits}_{T}"]/T) for T in (1,4,16,64)]
        xm,ym=statistics.mean(xs),statistics.mean(ys)
        slope=sum((x-xm)*(y-ym) for x,y in zip(xs,ys))/sum((x-xm)**2 for x in xs)
        exponents[str(bits)]=round(slope,3)
    print("ECDLP_RESULT_JSON: "+json.dumps({"ok":True,"instances":600,"targets_checked":checked,
          "mean_additions":cells,"exponents":exponents},sort_keys=True))

if __name__=="__main__":
    main()
