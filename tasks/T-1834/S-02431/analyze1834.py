#!/usr/bin/env python3
"""T-1834: escape-age (e) profile of fresh lag-2 events from instrumented rho_e rows.
Aggregates freshage/detage/lag2age per (walk, J), computes the per-age excess of the
fresh lag-2 rate over the e>=5 flat baseline, and the renewal-model prediction.
Deterministic stdlib-only."""
import json, sys, math
def main(path):
    A = {}
    for line in open(path):
        line=line.strip()
        if not line.startswith('{'): continue
        try: r=json.loads(line)
        except: continue
        if 'lag2age' not in r: continue
        w='neg' if r['walk']==0 else 'g6'
        k=(w, r['J'])
        a=A.setdefault(k, dict(adds=0,lag2=0,fresh=0,esc=0,n=0,lag2age=[0]*16,detage=[0]*16,freshage=[0]*16))
        a['adds']+=r['adds']; a['lag2']+=r['lag2']; a['fresh']+=r['lag2_fresh']; a['esc']+=r['escapes']; a['n']+=1
        for i in range(16):
            a['lag2age'][i]+=r['lag2age'][i]; a['detage'][i]+=r['detage'][i]; a['freshage'][i]+=r['freshage'][i]
    out={}
    for k,v in sorted(A.items()):
        Aord={'neg':2,'g6':6}[k[0]]; law=1/(Aord*k[1])
        base=sum(v['freshage'][5:16])/11.0
        exc={e: round((v['freshage'][e]/base-1)*100,3) for e in range(1,12) if base}
        # renewal prediction: deferred mass from the e=1 structural block re-enters over the
        # detection-window lifetime (L=12): excess(e) ~ (rho_esc/r0)*(1 - e/12) for e<=12
        rho_esc = v['esc']/v['adds']; r0 = law
        pred = {e: round((rho_esc/r0)*(1-e/12)*100,3) for e in range(2,12)}
        out[f"{k[0]}_J{k[1]}"] = dict(n=v['n'], adds=v['adds'],
            raw_rate_law=round(v['lag2']/v['adds']/law,4),
            fresh_rate_law=round(v['fresh']/v['adds']/law,4),
            esc_rate_law=round(rho_esc/law,4),
            freshage=v['freshage'][:16], detage=v['detage'][:16],
            excess_pct_measured=exc, excess_pct_renewal_pred=pred)
    print(json.dumps(out, indent=1))
    json.dump(out, open('eprofile.json','w'), indent=1)
if __name__=='__main__':
    main(sys.argv[1] if len(sys.argv)>1 else 't1834_rows.jsonl')
