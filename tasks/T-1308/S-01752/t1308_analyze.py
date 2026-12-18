#!/usr/bin/env python3
import json,collections
D=json.load(open('t1308_census.json'));S=D['statistics']
suc=[];both=0;exp=0.0
for rec in D['rows']:
 p=rec['p']
 for xk,n,t in rec['tests']:
  if isinstance(t,list):
   vp,vq,zP,zQ=t
   if vp==1 and vq==1:
    both+=1; exp+=1/p
    cand=(zQ//p)*pow((zP//p)%p,-1,p)%p
    if cand==n:suc.append({'p':p,'b':rec['b'],'r':rec['r'],'t':rec['t'],'xk':xk,'n':n,'cand':cand,'k':rec['k'],'c':rec['c']})
byp=collections.Counter(rec['p'] for rec in D['rows'])
s={**S,'curves':len(D['rows']),'primes':D['primes'],'curves_per_prime':dict(sorted(byp.items())),
   'both_v1_attempts':both,'expected_random_matches':exp,'actual_lucky_matches':len(suc),
   'lucky_matches':suc,'null_rate':exp/both if both else 0}
print(json.dumps(s,separators=(',',':')))
