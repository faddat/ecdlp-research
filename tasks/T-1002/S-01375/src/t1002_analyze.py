import json,math,random,statistics
from pathlib import Path
base=Path('dsflash-ed1c55')
C=json.loads((base/'t1002_census.json').read_text()); E=json.loads((base/'t1002_safe_subset.json').read_text())
S=json.loads((base/'t1002_curve_samples.json').read_text()); T=json.loads((base/'t1002_threshold_counts.json').read_text())
ts=[50,100,200,500,1000,2000,5000]; bins=sorted(set(x['bin'] for x in C))
Sby={x['r']:x for x in S}

def quant_lin(a,q):
    a=sorted(a); pos=(len(a)-1)*q; i=int(math.floor(pos)); j=min(i+1,len(a)-1); f=pos-i
    return a[i]*(1-f)+a[j]*f

def fit_cep(rr,yy):
    return sum(a*b for a,b in zip(rr,yy))/sum(a*a for a in rr)
def fit_aff(xx,yy):
    mx=sum(xx)/len(xx); my=sum(yy)/len(yy)
    b=sum((x-mx)*(y-my) for x,y in zip(xx,yy))/sum((x-mx)**2 for x in xx)
    return my-b*mx,b

rall=[x['r'] for x in C]; ly=[math.log(x['Bmin']) for x in C]
cepx=[math.sqrt(math.log(r)*math.log(math.log(r))) for r in rall]; lrx=[math.log(r) for r in rall]
cep0=fit_cep(cepx,ly); cepaff=fit_aff(cepx,ly); power=fit_aff(lrx,ly); loglog=fit_aff([math.log(x) for x in lrx],ly)
# bootstrap 4000 stratified
rng=random.Random(20261219); B=4000
bins_indices=[[i for i,x in enumerate(C) if x['bin']==b] for b in bins]
boot={'cep0':[],'cepaff_slope':[],'power_slope':[],'power_intercept':[],'loglog_slope':[]}
for t in range(B):
    idx=[]
    for ind in bins_indices: idx += [rng.choice(ind) for _ in range(len(ind))]
    yy=[ly[i] for i in idx]; cx=[cepx[i] for i in idx]; lx=[lrx[i] for i in idx]; ll=[math.log(v) for v in lx]
    boot['cep0'].append(fit_cep(cx,yy)); ca=fit_aff(cx,yy); boot['cepaff_slope'].append(ca[1]); pa=fit_aff(lx,yy); boot['power_slope'].append(pa[1]); boot['power_intercept'].append(pa[0]); boot['loglog_slope'].append(fit_aff(ll,yy)[1])
fits={}
fits['cep_through_origin']={'c':cep0,'ci':[quant_lin(boot['cep0'],.025),quant_lin(boot['cep0'],.975)],'R2':1-sum((y-cep0*x)**2 for x,y in zip(cepx,ly))/sum((y-statistics.mean(ly))**2 for y in ly),'rmse_log':math.sqrt(sum((y-cep0*x)**2 for x,y in zip(cepx,ly))/len(ly))}
fits['cep_affine']={'intercept':cepaff[0],'slope':cepaff[1],'slope_ci':[quant_lin(boot['cepaff_slope'],.025),quant_lin(boot['cepaff_slope'],.975)]}
fits['power_law']={'intercept_log':power[0],'slope_loglogr':power[1],'slope_ci':[quant_lin(boot['power_slope'],.025),quant_lin(boot['power_slope'],.975)],'intercept_ci':[quant_lin(boot['power_intercept'],.025),quant_lin(boot['power_intercept'],.975)],'R2':1-sum((y-(power[0]+power[1]*x))**2 for x,y in zip(lrx,ly))/sum((y-statistics.mean(ly))**2 for y in ly),'rmse_log':math.sqrt(sum((y-(power[0]+power[1]*x))**2 for x,y in zip(lrx,ly))/len(ly))}
fits['power_law_in_loglogr']={'intercept_log':loglog[0],'slope':loglog[1],'slope_ci':[quant_lin(boot['loglog_slope'],.025),quant_lin(boot['loglog_slope'],.975)]}
# per-bin census and threshold stats
smooth={}
for b in bins:
    cg=[x for x in C if x['bin']==b]; sg=[x for x in S if x['bin']==b]
    bs=sorted(x['Bmin'] for x in cg)
    d={'n':len(cg),'Bmin_min':bs[0],'Bmin_median':statistics.median(bs),'Bmin_mean':sum(bs)/len(bs),'Bmin_max':bs[-1],
       'uniform5000':sum(x['n_Bmax_smooth']/(x['hi']-x['lo']+1) for x in cg)/len(cg),
       'random5000':sum(x['n_smooth']/x['n'] for x in sg)/len(sg),
       'uniform_by_B':{},'random_by_B':{}}
    d['diff5000']=d['random5000']-d['uniform5000']; d['ratio5000']=d['random5000']/d['uniform5000']
    for t in ts:
        d['uniform_by_B'][str(t)]=sum(T[i][str(t)]/(C[i]['hi']-C[i]['lo']+1) for i in range(len(C)) if C[i]['bin']==b)/len(cg)
        d['random_by_B'][str(t)]=sum(x['smooth_counts'][str(t)] for x in sg)/sum(x['n'] for x in sg)
    smooth[b]=d
# bootstrap per-bin and pooled differences/ratios at 5000 (stratified by bin)
mb={}
for b in bins:
    cg=[x for x in C if x['bin']==b]; sg=[x for x in S if x['bin']==b]
    p=[x['n_smooth']/x['n'] for x in sg]; q=[x['n_Bmax_smooth']/(x['hi']-x['lo']+1) for x in cg]
    bd=[];br=[]
    for _ in range(B):
        pp=[p[rng.randrange(len(p))] for _ in range(len(p))]; qq=[q[rng.randrange(len(q))] for _ in range(len(q))]
        bd.append(sum(pp)/len(pp)-sum(qq)/len(qq)); br.append((sum(pp)/len(pp))/(sum(qq)/len(qq)))
    mb[b]={'diff_ci':[quant_lin(bd,.025),quant_lin(bd,.975)],'ratio_ci':[quant_lin(br,.025),quant_lin(br,.975)]}
# pooled by-prime average, stratified bootstrap
w=[sum(1 for x in C if x['bin']==b) for b in bins]
obs=sum(w[i]*(sum(x['n_smooth']/x['n'] for x in S if x['bin']==b)/w[i]) for i,b in enumerate(bins))/sum(w)
un=sum(w[i]*(sum(x['n_Bmax_smooth']/(x['hi']-x['lo']+1) for x in C if x['bin']==b)/w[i]) for i,b in enumerate(bins))/sum(w)
bd=[];br=[]
pps=[[x['n_smooth']/x['n'] for x in S if x['bin']==b] for b in bins]
qqs=[[x['n_Bmax_smooth']/(x['hi']-x['lo']+1) for x in C if x['bin']==b] for b in bins]
for _ in range(B):
    pp=[];qq=[]
    for i,n in enumerate(w):
        pp.append(sum(pps[i][rng.randrange(n)] for _ in range(n))/n)
        qq.append(sum(qqs[i][rng.randrange(n)] for _ in range(n))/n)
    bd.append(sum(w[i]*(pp[i]-qq[i]) for i in range(len(bins)))/sum(w))
    br.append(sum(w[i]*pp[i] for i in range(len(bins)))/sum(w[i]*qq[i] for i in range(len(bins))))
pooled={'obs':obs,'uniform':un,'diff':obs-un,'diff_ci':[quant_lin(bd,.025),quant_lin(bd,.975)],'ratio':obs/un,'ratio_ci':[quant_lin(br,.025),quant_lin(br,.975)],'bootstrap':B}

# simple normalized search-vs-query proxy (equal cost units; worst-case PH query count = B log2 r)
cost={}
for b in bins:
    cg=[x for x in C if x['bin']==b]; r=statistics.median(x['r'] for x in cg); Lr=math.log2(r)
    Cb=4*r**0.25
    out={}
    for lab,key in [('uniform','uniform_by_B'),('random','random_by_B')]:
        ws=[]
        for t in ts:
            p=smooth[b][key][str(t)]
            ws.append((Cb/p + t*Lr) if p>0 else None)
        j=min((i for i in range(len(ts)) if ws[i] is not None),key=lambda i:ws[i])
        out[lab]={'Bstar':ts[j],'Wstar':ws[j],'boundary':j in (0,len(ts)-1)}
    cost[b]={'r_median':r,'C_bsgs':Cb,'rows':out}
summary={'n_census':len(C),'n_safe_subset':len(E),'n_curve_samples':sum(len(x['orders']) for x in S),'bin_counts':{b:sum(1 for x in C if x['bin']==b) for b in bins},'Bmin_overall':{'min':min(x['Bmin'] for x in C),'max':max(x['Bmin'] for x in C)},'fits':fits,'smoothness':smooth,'bootstrap_ci_5000':mb,'pooled_smoothness':pooled,'cost_proxy':cost,'safe_subset_bmin_range':[min(x['Bmin'] for x in E),max(x['Bmin'] for x in E)]}
json.dump(summary,open(base/'t1002_summary.json','w'),indent=1)
print('saved'); print('fits',json.dumps(fits,indent=1)); print('pooled',pooled)
for b in bins: print(b,'diffCI', [round(x,5) for x in mb[b]['diff_ci']], 'ratioCI',[round(x,3) for x in mb[b]['ratio_ci']])
print(json.dumps(cost,indent=1))
