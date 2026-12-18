import json,subprocess,statistics,platform
def run(args):
    out=subprocess.run(['./bench1473']+args,capture_output=True,text=True,timeout=300)
    assert out.returncode==0,(args,out.stderr)
    return out.stdout.strip()
def hash64(x):
    x&= (1<<64)-1; x^=x>>33; x=x*0xff51afd7ed558ccd%(1<<64); x^=x>>33; x=x*0xc4ceb9fe1a85ec53%(1<<64); x^=x>>33; return x
records={"timing":[],"samples":{}}
for lg in range(10,24):
    lines=run([str(lg),'sample']).splitlines()
    samp=[[int(x) for x in ln.split()] for ln in lines]
    assert all(hash64(k^0xabcdef1234567)==v for k,v in samp),lg
    records["samples"][str(lg)]=samp[:5]
print("samples verified",flush=True)
jobs=[(lg,mode,1000000 if mode=='dep' else 2000000) for lg in range(10,24) for mode in ('dep','hit','miss')]
for rep in range(7):
    order=jobs[rep%len(jobs):]+jobs[:rep%len(jobs)]
    for lg,mode,iters in order:
        dt,chk,ins=run([str(lg),mode,str(iters)]).split()
        records["timing"].append({"lg_slots":lg,"slots":1<<lg,"bytes":(1<<lg)*16,"mode":mode,"rep":rep,
            "iters":iters,"ns_per_op":float(dt)/iters,"insert_ns_per_entry":float(ins),"chk":int(chk)})
    print("rep",rep,flush=True)
caches={}
for i in range(4):
    try:
        base=f'/sys/devices/system/cpu/cpu0/cache/index{i}/'
        caches[f'index{i}']={k:open(base+k).read().strip() for k in ('level','type','size','shared_cpu_list')}
    except Exception as e: caches[f'index{i}']=str(e)
records["env"]={"gcc":subprocess.run(['gcc','--version'],capture_output=True,text=True).stdout.splitlines()[0],
 "cpu":next((ln.split(':',1)[1].strip() for ln in open('/proc/cpuinfo') if ln.startswith('model name')),'unknown'),
 "caches":caches,"platform":platform.platform()}
json.dump(records,open('data1473.json','w'),indent=1)
from collections import defaultdict
g=defaultdict(list); ins=defaultdict(list)
for t in records["timing"]:
    g[(t['lg_slots'],t['mode'])].append(t['ns_per_op']); ins[t['lg_slots']].append(t['insert_ns_per_entry'])
for lg in range(10,24):
    print(lg,f"{(1<<lg)*16//1024}KiB","dep %.1f hit %.1f miss %.1f ins %.1f"%(
      statistics.median(g[(lg,'dep')]),statistics.median(g[(lg,'hit')]),statistics.median(g[(lg,'miss')]),statistics.median(ins[lg])))
print(records["env"])
