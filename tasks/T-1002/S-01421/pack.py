"""Packs the rich analysis outputs (census.json, hk_compare.json, cm_results.json, cn_raw.txt) into the compact
files read by verify.py (body-size limit). Usage: python3 pack.py <outdir>. Thresholds are reduced to the 23 of verify.py."""
import json,sys,os
sys.path.insert(0,'.')
import cmsearch
OUT=sys.argv[1]
TH=[11,13,17,19,23,29,31,37,41,53,67,97,127,199,307,503,997,1999,4001,9973,19997,39989,99991]
HI=[B for B in TH if B>41]
census=json.load(open('census.json'))      # sample order (main bins then safe subset)
hk=json.load(open('hk_compare.json'));cm=json.load(open('cm_results.json'))
# census
C={"bmin":[e['bmin'] for e in census],"winner":[e['winner'] for e in census],
   "unif_hi":[[e['unif'][str(B)] for B in HI] for e in census]}
qb={}
for e in census:
    d=qb.setdefault(str(e['bits']),{})
    for B in TH:
        v=e['qc_mean'].get(str(B))
        if v is not None:d.setdefault(str(B),[]).append(v)
C["qbar"]={b:{B:round(sum(v)/len(v),3) for B,v in d.items()} for b,d in qb.items()}
json.dump(C,open(os.path.join(OUT,'data_census.json'),'w'),separators=(',',':'))
# hk
H={"r":[o['r'] for o in hk],"p_hk":[[float('%.7g'%o['p_hk'][str(B)]) for B in TH] for o in hk],
   "q_hk":[[ (round(o['q_hk'][str(B)],3) if str(B) in o['q_hk'] else None) for B in TH] for o in hk]}
json.dump(H,open(os.path.join(OUT,'data_hk.json'),'w'),separators=(',',':'))
# cm
discs=cmsearch.load_discs(cm['discs'])
open(os.path.join(OUT,'cn_used.txt'),'w').write('\n'.join(f"{D} {h}" for h,D in discs)+'\n')
rows=[]
for e in cm['results']:
    hits=[];idx=[]
    for B in TH:
        f=e['first'][str(B)]
        if not f:idx.append(-1);continue
        key=[f['tried'],f['D'],f['t'],1 if f['N']>e['r']+1 else -1]
        if key not in hits:hits.append(key)
        idx.append(hits.index(key))
    rows.append([hits,idx])
json.dump({"discs":cm['discs'],"rows":rows},open(os.path.join(OUT,'data_cm.json'),'w'),separators=(',',':'))
for f in ('data_census.json','data_hk.json','data_cm.json','cn_used.txt'):
    print(f,os.path.getsize(os.path.join(OUT,f)))
