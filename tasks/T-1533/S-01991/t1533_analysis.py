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
    print(json.dumps({k:out[k] for k in out if k.startswith('Jstar') or k.startswith('ratio')},indent=1))
    json.dump(out,open('t1533_summary.json','w'),separators=(',',':'))
if __name__=='__main__': main()
