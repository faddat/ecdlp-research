#!/usr/bin/env python3
import json,math,random,statistics
R=[json.loads(l) for l in open('t1289_real_rows.jsonl') if l.strip()]
RR={24:16768657,28:268419667,32:4295002441}
BASE={24:2139.1,28:9031.3,32:32223.6}
B=2000
out=[]
for z in R:
 b=z['bits'];S=z['S'];T=z['T'];k=z['successes'];n=100
 rate=k/n; p=1-math.exp(-6*S*T/RR[b]); zval=(rate-p)/math.sqrt(max(p*(1-p)/n,1e-30)); ci=[max(0,rate-1.96*math.sqrt(rate*(1-rate)/n)),min(1,rate+1.96*math.sqrt(rate*(1-rate)/n))]
 # Use a simple deterministic Bernoulli-bootstrap percentile interval (B=2000)
 br=random.Random(0x1289a0b0+b*100003+S*101+T*17); bs=[]
 for _ in range(B):bs.append(sum(1 for _ in range(n) if br.random()<rate)/n)
 bs.sort();bci=[bs[int(.025*B)],bs[int(.975*B)-1]]
 aa=2*b*S; uk=1+3*T*(T-1)
 bound=1.0 if (aa*math.log(2)+math.log(uk) >= math.log(RR[b])) else (2**aa*uk)/RR[b]
 out.append({**z,'n':n,'rate':rate,'ci95_bootstrap':bci,'poisson_pred':p,'first_moment_bound':min(1.0,6*S*T/RR[b]),'z_poisson':zval,'advice_bits_2kS':aa,'r22_1_bound_prob':bound,'baseline':BASE[b],'total_steps_SplusT':S+T})
by={}
for b in (24,28,32):
 q=[r for r in out if r['bits']==b];by[str(b)]={'cells':len(q),'trials':sum(r['n'] for r in q),'successes':sum(r['successes'] for r in q),'max_rate':max(r['rate'] for r in q),'best_under_baseline':max([r['rate'] for r in q if r['S']+r['T']<=r['baseline']]) if any(r['S']+r['T']<=r['baseline'] for r in q) else None,'min_total_at_least_half':min([r['S']+r['T'] for r in q if r['rate']>=.5],default=None)}
summary={'ok':True,'cells':len(out),'trials_per_cell':100,'total_trials':sum(r['n'] for r in out),'total_successes':sum(r['successes'] for r in out),'total_verified':sum(r['verified'] for r in out),'total_hits':sum(r['hits'] for r in out),'by_bits':by,'boot_ci_cover_poisson':sum(r['ci95_bootstrap'][0]<=r['poisson_pred']<=r['ci95_bootstrap'][1] for r in out),'max_abs_rate_minus_poisson':max(abs(r['rate']-r['poisson_pred']) for r in out),'max_abs_z':max(abs(r['z_poisson']) for r in out),'r22_bound_nontrivial':sum(r['r22_1_bound_prob']<1 for r in out),'r22_bound_violations':sum(r['rate']>r['r22_1_bound_prob'] for r in out),'cells_zero':sum(r['successes']==0 for r in out),'rows':out}
json.dump(summary,open('t1289_real_summary.json','w'),separators=(',',':'))
print(json.dumps({k:v for k,v in summary.items() if k!='rows'},separators=(',',':')))
