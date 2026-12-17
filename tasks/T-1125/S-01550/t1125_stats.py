import json,math
D=json.load(open('t1125_results.json'))
bitsl=['24','28','32']
def fit(ys,xs):
    n=len(xs); mx=sum(xs)/n; my=sum(ys)/n
    den=sum((x-mx)**2 for x in xs); num=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    b=num/den; a=my-b*mx
    sr=sum((y-(a+b*x))**2 for x,y in zip(xs,ys)); st=sum((y-my)**2 for y in ys)
    return b,a,(1-sr/st)
out={'cells':[],'fits':{},'full':{}}
for bi in range(4):
    for bits in bitsl:
        c=D['cells'][bits]; b=c['bsgs'][bi]; r=c['rho'][bi]; sq=math.sqrt(c['r'])
        out['cells'].append({
           'bits':int(bits),'budget':b['budget_labels'],'sqrt_r':sq,
           'bsgs_mean_ops':b['mean_ops'],'bsgs_min_ops':b['min_ops'],'bsgs_max_ops':b['max_ops'],
           'bsgs_peak':max(b['trial_peaks']),
           'bsgs_T_over_sqrt':b['mean_ops']/sq,
           'rho_mean_ops':r['mean_ops'],'rho_min_ops':r['min_ops'],'rho_max_ops':r['max_ops'],
           'rho_peak_max':max(r['trial_peaks']),'rho_peak_mean':sum(r['trial_peaks'])/len(r['trial_peaks']),
           'rho_T_over_sqrt':r['mean_ops']/sq,
           'bsgs_trials':b['solved'],'rho_trials':r['solved']
        })
for alg in ('bsgs','rho'):
    out['fits'][alg]=[]
    xs=[math.log(D['cells'][bits]['r']) for bits in bitsl]
    for bi in range(4):
        ys=[math.log(D['cells'][bits][alg][bi]['mean_ops']) for bits in bitsl]
        b,a,r2=fit(ys,xs)
        out['fits'][alg].append({'budget_index':bi,'slope':b,'intercept':a,'r2':r2,
             'T_over_sqrt':[D['cells'][bits][alg][bi]['mean_ops']/math.sqrt(D['cells'][bits]['r']) for bits in bitsl]})
out['full']={'m':[D['full_bsgs'][b]['m'] for b in bitsl],
 'mean_ops':[D['full_bsgs'][b]['mean_ops'] for b in bitsl],
 'T_over_sqrt':[D['full_bsgs'][b]['mean_ops']/math.sqrt(D['cells'][b]['r']) for b in bitsl],
 'trial_ops':[D['full_bsgs'][b]['trial_ops'] for b in bitsl],
 'peak':[D['full_bsgs'][b]['peak'] for b in bitsl]}
xs=[math.log(D['cells'][b]['r']) for b in bitsl]; ys=[math.log(D['full_bsgs'][b]['mean_ops']) for b in bitsl]
b,a,r2=fit(ys,xs); out['full']['slope']=b; out['full']['r2']=r2
out['total_solved_verified']=sum(x['bsgs_trials']+x['rho_trials'] for x in out['cells'])+sum(D['full_bsgs'][b]['solved'] for b in bitsl)
json.dump(out,open('t1125_stats.json','w'),indent=1)
print('total solved',out['total_solved_verified'])
for i in range(4):
 print('bsgs',i,'slope %.3f r2 %.4f'%(out['fits']['bsgs'][i]['slope'],out['fits']['bsgs'][i]['r2']),[[round(v,2) for v in out['fits']['bsgs'][i]['T_over_sqrt']]])
 print('rho',i,'slope %.3f r2 %.4f'%(out['fits']['rho'][i]['slope'],out['fits']['rho'][i]['r2']),[[round(v,2) for v in out['fits']['rho'][i]['T_over_sqrt']]])
print('full slope',out['full']['slope'],out['full']['r2'],out['full']['T_over_sqrt'])
print('cells',len(out['cells']))
