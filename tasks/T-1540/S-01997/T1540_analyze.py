#!/usr/bin/env python3
"""T-1540 analysis: paired 100-instance T-1540 additions sweep."""
import json, statistics, random, math
GX=(8,20,64,256,1024,4096); SIZES=(40,44,48); B=4000
def ci(vals,B=B,seed=0):
    n=len(vals); rr=random.Random(seed); bs=[]
    for _ in range(B):
        ind=[rr.randrange(n) for _ in range(n)]
        bs.append(sum(vals[i] for i in ind)/n)
    bs.sort(); return [round(bs[int(.025*B)],4),round(bs[int(.975*B)],4)]
def load():
    sel=json.load(open('t1540_meta.json')); rows=[]
    for l in open('t1540_sweep.txt'):
        t=l.split(); rows.append(dict(idx=int(t[0]),J=int(t[2]),r=int(t[5]),adds=int(t[6]),secs=float(t[11]),found=int(t[12])))
    assert len(rows)==1800 and len({x['idx'] for x in rows})==300
    assert all(x['found']==sel[x['idx']]['k'] for x in rows)
    return sel,rows
def main():
    sel,rows=load(); out={'sizes':list(SIZES),'J':list(GX),'instances_per_size':100,'base_curves_per_size':20,
        'total_runs':1800,'valid_k':sum(1 for x in rows if x['found']==sel[x['idx']]['k']),'rows':{}}
    by={}
    for b in SIZES:
        ix=[i for i,s in enumerate(sel) if s['bits']==b]
        assert len(ix)==100
        for J in GX:
            rs=[r for r in rows if r['idx'] in ix and r['J']==J]
            assert len(rs)==100
            ad=[r['adds'] for r in rs]; sc=[r['secs'] for r in rs]
            ratio=[r['adds']/math.sqrt(r['r']) for r in rs]
            sp=[math.sqrt(math.pi*r['r']/2) for r in rs]
            rr=random.Random(4000+b*100+J); bs=[]
            for _ in range(B):
                ind=[rr.randrange(100) for _ in range(100)]; bs.append(sum(sp[i] for i in ind)/sum(ad[i] for i in ind))
            bs.sort(); spci=[round(bs[int(.025*B)],4),round(bs[int(.975*B)-1],4)]
            out['rows'][f'{b}|{J}']={'mean_adds':round(statistics.mean(ad),1),'ci_adds':ci(ad,seed=1000+b*100+J),
                'mean_adds_over_sqrt_r':round(statistics.mean(ratio),4),'ci_adds_over_sqrt_r':ci(ratio,seed=2000+b*100+J),
                'mean_secs':round(statistics.mean(sc),4),'ci_secs':ci(sc,seed=3000+b*100+J),
                'ns_per_step':round(1e9*sum(sc)/sum(ad),1),'speedup_vs_plain':round(statistics.mean(sp)/statistics.mean(ad),4),
                'ci_speedup_vs_plain':spci}
    out['Jstar_adds']={str(b):min(GX,key=lambda J:out['rows'][f'{b}|{J}']['mean_adds']) for b in SIZES}
    out['Jstar_secs']={str(b):min(GX,key=lambda J:out['rows'][f'{b}|{J}']['mean_secs']) for b in SIZES}
    # paired bootstrap argmin frequencies, same resampled instances across J
    for b in SIZES:
        ix=[i for i,s in enumerate(sel) if s['bits']==b]
        va={J:[next(x['adds'] for x in rows if x['idx']==i and x['J']==J) for i in ix] for J in GX}
        vs={J:[next(x['secs'] for x in rows if x['idx']==i and x['J']==J) for i in ix] for J in GX}
        rr=random.Random(5000+b); ca={J:0 for J in GX}; cs={J:0 for J in GX}
        for _ in range(10000):
            ind=[rr.randrange(100) for _ in range(100)]
            ca[min(GX,key=lambda J:sum(va[J][i] for i in ind))]+=1
            cs[min(GX,key=lambda J:sum(vs[J][i] for i in ind))]+=1
        out[f'argmin_adds_{b}']=ca; out[f'argmin_secs_{b}']=cs
    # ratio 20/4096 paired bootstrap, ratio 64/1024 contrast; differences too
    for b in SIZES:
        ix=[i for i,s in enumerate(sel) if s['bits']==b]
        arr={J:[next(x['adds'] for x in rows if x['idx']==i and x['J']==J) for i in ix] for J in GX}
        a=arr[20]; c=arr[4096]; rr=random.Random(6000+b); bs=[]
        for _ in range(B):
            ind=[rr.randrange(100) for _ in range(100)]; bs.append(sum(a[i] for i in ind)/sum(c[i] for i in ind))
        bs.sort(); out[f'ratio_20_4096_{b}']={'ratio':round(sum(a)/sum(c),4),'ci':[round(bs[int(.025*B)],4),round(bs[int(.975*B)-1],4)]}
        a=arr[64]; c=arr[1024]; rr=random.Random(7000+b); bs=[]
        for _ in range(B):
            ind=[rr.randrange(100) for _ in range(100)]; bs.append(sum(a[i] for i in ind)/sum(c[i] for i in ind))
        bs.sort(); rr2=random.Random(17000+b); bd=[]
        for _ in range(B):
            ind=[rr2.randrange(100) for _ in range(100)]; bd.append(sum(a[i]-c[i] for i in ind)/100)
        bd.sort(); out[f'ratio_64_1024_{b}']={'ratio':round(sum(a)/sum(c),4),'ci':[round(bs[int(.025*B)],4),round(bs[int(.975*B)-1],4)],
            'mean_difference':round(statistics.mean(a)-statistics.mean(c),1),'difference_ci':[round(bd[int(.025*B)],1),round(bd[int(.975*B)-1],1)]}
        best=min(GX,key=lambda J:out['rows'][f'{b}|{J}']['mean_adds'])
        a=arr[best]; c=arr[64]; rr=random.Random(8000+b); bs=[]
        for _ in range(B):
            ind=[rr.randrange(100) for _ in range(100)]; bs.append(sum(a[i] for i in ind)/sum(c[i] for i in ind))
        bs.sort(); out[f'best_vs_64_{b}']={'best_J':best,'ratio':round(sum(a)/sum(c),4),'ci':[round(bs[int(.025*B)],4),round(bs[int(.975*B)-1],4)]}
    out['argmin_adds_95_set']={}
    for b in SIZES:
        d={int(k):v for k,v in out[f'argmin_adds_{b}'].items()}; cum=0; ss=[]
        for J,n in sorted(d.items(),key=lambda kv:-kv[1]):
            ss.append(J); cum+=n
            if cum>=9500: break
        out['argmin_adds_95_set'][str(b)]=ss
    # simultaneous one-octave event under independent within-size bootstrap draws
    rr={b:random.Random(8000+b) for b in SIZES}
    va={b:{J:[next(x['adds'] for x in rows if x['idx']==i and x['J']==J) for i in [q for q,s in enumerate(sel) if s['bits']==b]] for J in GX} for b in SIZES}
    ok=0
    for _ in range(10000):
        ams=[]
        for b in SIZES:
            ind=[rr[b].randrange(100) for _ in range(100)]
            ams.append(min(GX,key=lambda J:sum(va[b][J][i] for i in ind)))
        if max(ams)<=2*min(ams): ok+=1
    out['one_octave_bootstrap_frequency']=ok/10000
    out['one_octave_span_ratio']=max(out['Jstar_adds'].values())/min(out['Jstar_adds'].values())
    out['one_octave_verdict']='unresolved'
    out['one_octave_note']='point argmins span16x, but common J=64 is in all 95% argmin sets and best-vs64 paired CIs include0; claim not rejected'
    # pooled normalized additions/sqrt(r) ratio (same as prior T1533 pooled statistic)
    aa=[]; cc=[]
    arow={i:next(x for x in rows if x['idx']==i and x['J']==20) for i in range(300)}
    crow={i:next(x for x in rows if x['idx']==i and x['J']==4096) for i in range(300)}
    aa=[arow[i]['adds']/math.sqrt(arow[i]['r']) for i in range(300)]
    cc=[crow[i]['adds']/math.sqrt(crow[i]['r']) for i in range(300)]
    rr=random.Random(9000); bs=[]
    for _ in range(B):
        ind=[rr.randrange(300) for _ in range(300)]; bs.append(sum(aa[i] for i in ind)/sum(cc[i] for i in ind))
    bs.sort(); out['pooled_ratio_20_4096_norm']={'ratio':round(statistics.mean(aa)/statistics.mean(cc),4),'ci':[round(bs[int(.025*B)],4),round(bs[int(.975*B)-1],4)]}
    json.dump(out,open('T1540_summary.json','w'),separators=(',',':'))
    print(json.dumps({k:out[k] for k in ['Jstar_adds','Jstar_secs','one_octave_bootstrap_frequency','one_octave_span_ratio','one_octave_verdict']},indent=1))
    for b in SIZES: print(b,out[f'argmin_adds_{b}'],out[f'argmin_secs_{b}'])
if __name__=='__main__': main()
