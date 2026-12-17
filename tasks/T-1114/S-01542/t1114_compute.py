import json, math, time, random
import t1114_gen as G
import t1114_lattice as L

def beta_for(p):
    for g in range(2,p):
        b=pow(g,(p-1)//3,p)
        if b!=1 and pow(b,3,p)==1:
            return b
    raise ValueError('no cube root')

def first_points(curve, limit=8):
    p=curve['p']; a=curve['a']; b=curve['b']; fam=curve['family']
    beta=beta_for(p) if fam=='j0' else None
    out=[]; seen_orb=set()
    e=(p-1)//2
    for x in range(p):
        rhs=(x*x%p*x + a*x + b) % p
        if rhs==0: continue  # no 2-torsion in prime odd-order group
        if pow(rhs,e,p)!=1: continue
        y=G.sqrt_mod(rhs,p)
        if y>p-y: y=p-y
        if fam=='j0':
            orb={x, beta*x%p, beta*beta%p*x%p}
            if min(orb)!=x: continue
        out.append((x,y))
        if len(out)>=limit: break
    if len(out)<limit: raise RuntimeError('not enough points')
    return out, beta

def dlogs(curve, pts):
    p=curve['p']; a=curve['a']; r=curve['r']
    P=pts[0]
    ds=[1]
    for i in range(1,len(pts)):
        d=G.bsgs(P,pts[i],a,p,r)
        assert G.ec_mul(d,P,a,p)==pts[i]
        ds.append(d)
    return P, ds

def all_for_curve(c):
    t0=time.time()
    pts,beta=first_points(c,8)
    P,ds=dlogs(c,pts)
    res={'curve':c,'P':P,'points':pts,'dlogs':ds,'beta':beta,'k':{}}
    for k in (4,6,8):
        d=ds[:k]
        B=L.modular_lattice_basis(d,c['r'])
        R=L.lll(B)
        # verify LLL preserves determinant magnitude
        # (determinant of modular basis is r by construction; check reduced rows span same lattice via determinant)
        sq,coef,nodes=L.svp_enum(R)
        cvec=[sum(coef[i]*R[i][t] for i in range(k)) for t in range(k)]
        assert any(cvec)
        assert sum(cvec[i]*d[i] for i in range(k))%c['r']==0
        assert sum(x*x for x in cvec)==sq
        rho=math.sqrt(sq)/(c['r']**(1.0/k))
        res['k'][str(k)]={'sq':sq,'cvec':cvec,'rho':rho,'nodes':nodes}
    res['seconds']=round(time.time()-t0,3)
    return res

if __name__=='__main__':
    curves=json.load(open('t1114_curves.json'))
    print('curves',len(curves),flush=True)
    out=[]; t0=time.time()
    for i,c in enumerate(curves):
        r=all_for_curve(c); out.append(r)
        print(i,c['family'],c['bits'],c['p'],c['r'],[round(r['k'][str(k)]['rho'],3) for k in (4,6,8)],flush=True)
    json.dump(out,open('t1114_lattice_results.json','w'))
    print('done',len(out),'time',time.time()-t0,flush=True)
