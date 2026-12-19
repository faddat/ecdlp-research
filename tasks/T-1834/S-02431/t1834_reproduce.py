import json, sys
# Deterministic summary of the escape-age profile from the shipped rows.
A={}
for line in open('t1834_rows.jsonl'):
    line=line.strip()
    if not line.startswith('{'): continue
    try: r=json.loads(line)
    except: continue
    if 'lag2age' not in r: continue
    w='neg' if r['walk']==0 else 'g6'
    a=A.setdefault((w,r['J']), dict(adds=0,lag2=0,fresh=0,lag2age=[0]*12,freshage=[0]*12))
    a['adds']+=r['adds']; a['lag2']+=r['lag2']; a['fresh']+=r['lag2_fresh']
    for i in range(12):
        a['lag2age'][i]+=r['lag2age'][i]; a['freshage'][i]+=r['freshage'][i]
out={}
for (w,J),v in sorted(A.items()):
    base=sum(v['freshage'][5:12])/7.0
    out[f"{w}_J{J}"]={"adds":v['adds'],"lag2":v['lag2'],"fresh":v['fresh'],
        "fresh_rate_per_add":round(v['fresh']/v['adds'],8),
        "excess_pct_e3":round((v['freshage'][3]/base-1)*100,2),
        "excess_pct_e4":round((v['freshage'][4]/base-1)*100,2)}
print(json.dumps(out, sort_keys=True))
