import json,os,statistics,math
from collections import defaultdict
data=json.load(open('data.json' if os.path.exists('data.json') and 'samples' in json.load(open('data.json')) else 'data1473.json'))
def hash64(x):
    x&=(1<<64)-1; x^=x>>33; x=x*0xff51afd7ed558ccd%(1<<64); x^=x>>33; x=x*0xc4ceb9fe1a85ec53%(1<<64); x^=x>>33; return x
samp=0
for lg,rows in data['samples'].items():
    assert all(hash64(k^0xabcdef1234567)==v for k,v in rows); samp+=len(rows)
g=defaultdict(list); ins=defaultdict(list)
for t in data['timing']:
    g[(t['lg_slots'],t['mode'])].append(t['ns_per_op']); ins[t['lg_slots']].append(t['insert_ns_per_entry'])
med={k:statistics.median(v) for k,v in g.items()}
insmed={k:statistics.median(v) for k,v in ins.items()}
if os.environ.get('TABLE'):
    for lg in range(10,24):
        print(lg,f"{(1<<lg)*16//1024}KiB","dep %.1f [%.1f,%.1f] hit %.1f miss %.1f ins %.1f"%(
          med[(lg,'dep')],min(g[(lg,'dep')]),max(g[(lg,'dep')]),med[(lg,'hit')],med[(lg,'miss')],insmed[lg]))
# DP-rho translation: S-01910 densities, stored DPs approx; slots = next pow2 >= 2*stored (load 1/2)
cases={36:{'A':(4,17500),'B':(7,2300)},40:{'A':(6,17000),'B':(9,2200)},44:{'A':(8,16500),'B':(11,2300)}}
trans={}
for bits,dd in cases.items():
    for dens,(d,stored) in dd.items():
        lg=math.ceil(math.log2(2*stored)); lat=med[(lg,'dep')]
        per_add=lat/(2**d)
        trans[f"b{bits}{dens}"]={"d":d,"stored":stored,"lg_slots":lg,"table_kib":(1<<lg)*16//1024,
            "dep_latency_ns":round(lat,1),"lookup_ns_per_addition":round(per_add,3),
            "share_of_28ns_step_pct":round(100*per_add/28,2)}
if os.environ.get('TABLE'): print(json.dumps(trans,indent=1))
out={"ok":True,"samples_checked":samp,"timing_records":len(data['timing'])}
for lg in (10,14,17,19,20,21,23):
    out[f"lg{lg}_dep_ns"]=round(med[(lg,'dep')],1)
    out[f"lg{lg}_hit_ns"]=round(med[(lg,'hit')],1)
    out[f"lg{lg}_miss_ns"]=round(med[(lg,'miss')],1)
    out[f"lg{lg}_insert_ns"]=round(insmed[lg],1)
for k,v in trans.items():
    out[k+"_lookup_ns_per_addition"]=v["lookup_ns_per_addition"]
    out[k+"_share_pct"]=v["share_of_28ns_step_pct"]
print(json.dumps(out))
