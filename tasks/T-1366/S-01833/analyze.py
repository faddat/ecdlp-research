import json,statistics as st,sys,itertools
def sat(ranks):
    return next(i for i,x in enumerate(ranks) if x==ranks[-1])
def first_fall(rows,ranks):
    cr=0
    for d,(r,k) in enumerate(zip(rows,ranks)):
        cr+=r
        if k<cr: return d
    return None
def summarize(res):
    S=res['systems']; out=[]
    for s in S:
        g=s['groups']
        if s['variant']=='closed':
            sat_w=[sat(g[str(w)]['ranks']) for w in range(3)]
            ff=[first_fall(g[str(w)]['rows'],g[str(w)]['ranks']) for w in range(3)]
            full=max(sat_w); rk=[g[str(w)]['ranks'][-1] for w in range(3)]
            out.append(dict(s=s,sat_w=sat_w,full=full,quot=sat_w[0],vero=[(sat_w[w]-w)//3 for w in range(3)],ff=ff,
                            dims=[g[str(w)]['dim'] for w in range(3)],rk=rk))
        else:
            gg=g['full']; out.append(dict(s=s,full=sat(gg['ranks']),quot=None,ff=[first_fall(gg['rows'],gg['ranks'])],dims=[gg['dim']],rk=[gg['ranks'][-1]]))
    return out
if __name__=="__main__":
    res=json.load(open('results.json')); O=summarize(res)
    for variant in ('closed','random'):
        for m in (6,9,12):
            for kind in ('planted','null'):
                sel=[o for o in O if o['s']['variant']==variant and o['s']['m']==m and o['s']['kind']==kind]
                if not sel: continue
                full=[o['full'] for o in sel]
                line="%s m=%d %s n=%d full-sat mean %.2f [%d..%d]"%(variant,m,kind,len(sel),st.mean(full),min(full),max(full))
                if variant=='closed':
                    q=[o['quot'] for o in sel]; vmax=[max(o['vero']) for o in sel]; v0=[o['vero'][0] for o in sel]
                    line+=" quot(sec0) mean %.2f [%d..%d]  full-quot diff mean %.2f max %d | vero0 mean %.2f vs vero-max mean %.2f eq %d/%d"%(st.mean(q),min(q),max(q),st.mean(f-qq for f,qq in zip(full,q)),max(f-qq for f,qq in zip(full,q)),st.mean(v0),st.mean(vmax),sum(a==b for a,b in zip(v0,vmax)),len(sel))
                print(line)
