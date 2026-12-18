#!/usr/bin/env python3
import json,statistics,random
GX=(8,20,64,256,1024,4096)
def boot_ci(vals,B=2000,seed=1533):
    n=len(vals); rng=random.Random(seed); o=[]
    for _ in range(B):
        o.append(sum(vals[rng.randrange(n)] for _ in range(n))/n)
    o.sort(); return [round(o[int(.025*B)],4),round(o[int(.975*B)],4)]
def main():
    sel=json.load(open('t1533_selected.json')); bits=[s['bits'] for s in sel]; ks=[s['k'] for s in sel]
    rows=[]
    for l in open('t1533_sweep.txt'):
        t=l.split(); rows.append(dict(idx=int(t[0]),J=int(t[2]),DB=int(t[4]),r=int(t[5]),adds=int(t[6]),esc=int(t[7]),resc=int(t[8]),bad=int(t[10]),secs=float(t[11]),found=int(t[12])))
    assert len(rows)==360 and all(r['found']==ks[r['idx']] for r in rows) and sum(r['bad'] for r in rows)==0
    out={'sizes':[40,44,48],'J':list(GX),'instances':20,'rows':{},'total_valid_k':360}
    for b in (40,44,48):
        for J in GX:
            rs=[r for r in rows if bits[r['idx']]==b and r['J']==J]
            ad=[r['adds'] for r in rs]; sc=[r['secs'] for r in rs]
            out['rows'][f'{b}|{J}']={'mean_adds':round(statistics.mean(ad),1),'ci_adds':boot_ci(ad),
                'mean_secs':round(statistics.mean(sc),4),'ci_secs':boot_ci(sc),
                'ns_per_step':round(1e9*sum(sc)/sum(ad),1)}
        star_s=min(GX,key=lambda J:out['rows'][f'{b}|{J}']['mean_secs'])
        star_a=min(GX,key=lambda J:out['rows'][f'{b}|{J}']['mean_adds'])
        out[f'Jstar_secs_{b}']=star_s; out[f'Jstar_adds_{b}']=star_a
    for b in (40,44,48):
        a=[r['adds'] for r in sorted([r for r in rows if bits[r['idx']]==b and r['J']==20],key=lambda x:x['idx'])]
        c=[r['adds'] for r in sorted([r for r in rows if bits[r['idx']]==b and r['J']==4096],key=lambda x:x['idx'])]
        ratio=sum(a)/sum(c); rr=random.Random(600+b); bs=[]
        for _ in range(2000):
            ind=[rr.randrange(20) for _ in range(20)]; bs.append(sum(a[i] for i in ind)/sum(c[i] for i in ind))
        bs.sort(); out[f'ratio_20_4096_{b}']={'ratio':round(ratio,4),'ci':[round(bs[50],4),round(bs[1949],4)],'within5':bool(0.95<=ratio<=1.05)}

    # Bootstrap argmin probabilities and pooled J=20 vs J=4096 ratio (revision).
    import math
    for b in (40,44,48):
        vec={J:([x['secs'] for x in rows if bits[x['idx']]==b and x['J']==J],
                [x['adds'] for x in rows if bits[x['idx']]==b and x['J']==J]) for J in GX}
        rr=random.Random(9000+b); cnt={J:0 for J in GX}; cnta={J:0 for J in GX}
        for _ in range(2000):
            ind=[rr.randrange(20) for _ in range(20)]
            cnt[min(GX,key=lambda J:sum(vec[J][0][i] for i in ind))]+=1
            cnta[min(GX,key=lambda J:sum(vec[J][1][i] for i in ind))]+=1
        out[f'argmin_secs_freq_{b}']=cnt; out[f'argmin_adds_freq_{b}']=cnta
    aa=[]; cc=[]
    for i,s in enumerate(sel):
        sq=math.sqrt(s['r'])
        aa.append(next(x['adds'] for x in rows if x['idx']==i and x['J']==20)/sq)
        cc.append(next(x['adds'] for x in rows if x['idx']==i and x['J']==4096)/sq)
    rr=random.Random(15330); bs=[]
    for _ in range(4000):
        ind=[rr.randrange(60) for _ in range(60)]; bs.append(sum(aa[i] for i in ind)/sum(cc[i] for i in ind))
    bs.sort(); out['pooled_ratio_20_4096']={'mean20_over_sqrtr':round(statistics.mean(aa),4),'mean4096_over_sqrtr':round(statistics.mean(cc),4),'ratio':round(statistics.mean(aa)/statistics.mean(cc),4),'ci':[round(bs[100],4),round(bs[3899],4)]}
    for b in (40,44,48):
        q=out[f'ratio_20_4096_{b}']; q['ci_within5']=bool(q['ci'][0]>=.95 and q['ci'][1]<=1.05)
    out['Jstar_secs_spread']=max(out[f'Jstar_secs_{b}'] for b in (40,44,48))//min(out[f'Jstar_secs_{b}'] for b in (40,44,48))
    out['Jstar_adds_spread']=max(out[f'Jstar_adds_{b}'] for b in (40,44,48))//min(out[f'Jstar_adds_{b}'] for b in (40,44,48))
    out['power']={}
    for b in (40,44,48):
        aa=[r['adds'] for r in rows if bits[r['idx']]==b and r['J']==20]
        cc=[r['adds'] for r in rows if bits[r['idx']]==b and r['J']==4096]
        mm=statistics.mean(aa)/statistics.mean(cc)
        se=mm*math.sqrt(statistics.variance(aa)/(20*statistics.mean(aa)**2)+statistics.variance(cc)/(20*statistics.mean(cc)**2))
        out['power'][str(b)]={'ratio':round(mm,4),'se_delta':round(se,4),'mde80_two_sided':round(1+(1.959964+0.841621)*se,3)}
    out['verdict']='inconclusive: with 20 instances/cell the 5% band is inside noise; only 48-bit J20/J4096 CI excluded band but no multiplicity correction and independent 200-run check did not reproduce it; one-octave arm unresolved (J=1024 plausible at all sizes); no accept/refute at this sample size.'
    print(json.dumps({k:out[k] for k in out if k.startswith('Jstar') or k.startswith('ratio')},indent=1))
    json.dump(out,open('t1533_summary.json','w'),separators=(',',':'))
if __name__=='__main__': main()
