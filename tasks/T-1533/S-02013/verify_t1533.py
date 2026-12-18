#!/usr/bin/env python3
"""T-1533 verifier: reconstruct the 60 instances, check [k]P=Q for all 360 runs,
recompute size x J aggregates, bootstrap intervals, J* and the verdict."""
import json,statistics,random,math
from t1533_analysis import boot_ci,GX

def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if x1==x2 and (y1+y2)%p==0:return None
    m=(3*x1*x1*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(m*m-x1-x2)%p
    return x3,(m*(x1-x3)-y1)%p
def mul(k,P,p):
    R=None
    while k:
        if k&1:R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R

def main():
    sel=json.load(open('t1533_selected.json')); S=json.load(open('t1533_summary.json'))
    assert len(sel)==60 and sum(1 for x in sel if x['bits']==40)==20 and sum(1 for x in sel if x['bits']==44)==20 and sum(1 for x in sel if x['bits']==48)==20
    inst=[]
    for l in open('t1533_instances.txt'):
        z=list(map(int,l.split())); inst.append(z)
    assert len(inst)==60
    for i,s in enumerate(sel):
        z=inst[i]; assert z[0]==i and z[1]==s['p'] and z[3]==s['r'] and z[2]==s['b']
        p=z[1]; b=z[2]; P=(z[4],z[5]); Q=(z[6],z[7]); k=s['k']
        assert (P[1]**2-P[0]**3-b)%p==0 and mul(k,P,p)==Q
        assert pow(z[8],3,p)==1 and z[8]!=1 and pow(z[9]**2+z[9]+1,s['r'],s['r'])==0
        assert mul(z[9],P,p)==(z[8]*P[0]%p,P[1])
    rows=[]
    for l in open('t1533_sweep.txt'):
        t=l.split(); rows.append(dict(idx=int(t[0]),J=int(t[2]),r=int(t[5]),adds=int(t[6]),esc=int(t[7]),bad=int(t[10]),secs=float(t[11]),found=int(t[12])))
    assert len(rows)==360
    for i,s in enumerate(sel):
        rs=[r for r in rows if r['idx']==i]; assert sorted(r['J'] for r in rs)==list(GX)
        assert all(r['found']==s['k'] and r['bad']==0 and r['esc']==0 for r in rs)
    # summary aggregate check
    for b in (40,44,48):
        for J in GX:
            rs=[r for r in rows if sel[r['idx']]['bits']==b and r['J']==J]
            ad=[r['adds'] for r in rs]; sc=[r['secs'] for r in rs]
            out=S['rows'][f'{b}|{J}']
            assert out['mean_adds']==round(statistics.mean(ad),1)
            assert out['ci_adds']==boot_ci(ad)
            assert out['mean_secs']==round(statistics.mean(sc),4) and out['ci_secs']==boot_ci(sc)
            assert out['ns_per_step']==round(1e9*sum(sc)/sum(ad),1)
        assert S[f'Jstar_secs_{b}']==min(GX,key=lambda J:S['rows'][f'{b}|{J}']['mean_secs'])
        assert S[f'Jstar_adds_{b}']==min(GX,key=lambda J:S['rows'][f'{b}|{J}']['mean_adds'])
    for b in (40,44,48):
        a=[r['adds'] for r in sorted([r for r in rows if sel[r['idx']]['bits']==b and r['J']==20],key=lambda x:x['idx'])]
        c=[r['adds'] for r in sorted([r for r in rows if sel[r['idx']]['bits']==b and r['J']==4096],key=lambda x:x['idx'])]
        q=S[f'ratio_20_4096_{b}']; assert q['ratio']==round(sum(a)/sum(c),4)
        rr=random.Random(600+b); bs=[]
        for _ in range(2000):
            ind=[rr.randrange(20) for _ in range(20)]; bs.append(sum(a[i] for i in ind)/sum(c[i] for i in ind))
        bs.sort(); assert q['ci']==[round(bs[50],4),round(bs[1949],4)]
    # bootstrap argmin probabilities and pooled J20/J4096 additions/sqrt(r) ratio (revision)
    for b in (40,44,48):
        vec={J:([x['secs'] for x in rows if sel[x['idx']]['bits']==b and x['J']==J],
                [x['adds'] for x in rows if sel[x['idx']]['bits']==b and x['J']==J]) for J in GX}
        rr=random.Random(9000+b); cs={J:0 for J in GX}; ca={J:0 for J in GX}
        for _ in range(2000):
            ind=[rr.randrange(20) for _ in range(20)]
            cs[min(GX,key=lambda J:sum(vec[J][0][i] for i in ind))]+=1
            ca[min(GX,key=lambda J:sum(vec[J][1][i] for i in ind))]+=1
        assert S[f'argmin_secs_freq_{b}']=={str(k):v for k,v in cs.items()} and S[f'argmin_adds_freq_{b}']=={str(k):v for k,v in ca.items()}
    aa=[];cc=[]
    for i,s in enumerate(sel):
        sq=math.sqrt(s['r'])
        aa.append(next(x['adds'] for x in rows if x['idx']==i and x['J']==20)/sq)
        cc.append(next(x['adds'] for x in rows if x['idx']==i and x['J']==4096)/sq)
    q=S['pooled_ratio_20_4096']
    assert q['mean20_over_sqrtr']==round(statistics.mean(aa),4) and q['mean4096_over_sqrtr']==round(statistics.mean(cc),4) and q['ratio']==round(statistics.mean(aa)/statistics.mean(cc),4)
    rr=random.Random(15330); bs=[]
    for _ in range(4000):
        ind=[rr.randrange(60) for _ in range(60)]; bs.append(sum(aa[i] for i in ind)/sum(cc[i] for i in ind))
    bs.sort(); assert q['ci']==[round(bs[100],4),round(bs[3899],4)]
    for b in (40,44,48):
        a=[x['adds'] for x in rows if sel[x['idx']]['bits']==b and x['J']==20]
        c=[x['adds'] for x in rows if sel[x['idx']]['bits']==b and x['J']==4096]
        mm=statistics.mean(a)/statistics.mean(c)
        se=mm*math.sqrt(statistics.variance(a)/(20*statistics.mean(a)**2)+statistics.variance(c)/(20*statistics.mean(c)**2))
        assert S['power'][str(b)]['ratio']==round(mm,4) and S['power'][str(b)]['se_delta']==round(se,4) and S['power'][str(b)]['mde80_two_sided']==round(1+(1.959964+0.841621)*se,3)
    assert S['Jstar_secs_spread']==16 and S['Jstar_adds_spread']==64 and S['verdict'].startswith('inconclusive')
    print(json.dumps({'ok':True,'instances':60,'runs':360,'verified_k':360,'Jstar_secs':[S[f'Jstar_secs_{b}'] for b in (40,44,48)],'Jstar_adds':[S[f'Jstar_adds_{b}'] for b in (40,44,48)],'ratios':[S[f'ratio_20_4096_{b}']['ratio'] for b in (40,44,48)],'pooled_ratio':S['pooled_ratio_20_4096']['ratio'],'verdict':'inconclusive'},separators=(',',':')))
if __name__=='__main__': main()
