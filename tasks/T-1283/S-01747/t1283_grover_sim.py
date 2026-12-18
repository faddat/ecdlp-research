#!/usr/bin/env python3
"""T-1283: exact state-vector simulation of levelized Grover with classical low-bit advice.
Advice = low S bits of the hidden n: cell C={a+j*2^S<r}, M=|C|.  We use q=ceil(log2 M)
qubits and the standard levelized Grover circuit (H init; then oracle phase reflection +
diffusion `2|s><s|-I`). The oracle predicate for index x is the ideal membership query
[x]P==Q; it is counted as one query layer per iteration. Pure Python stdlib.
"""
import json, math

CURVES = {
 'C967':  dict(p=1009,  b=11, r=967,  P=[1, 711]),
 'C3847': dict(p=3907,  b=2,  r=3847, P=[2, 2903]),
 'C16633':dict(p=16381, b=11, r=16633,P=[1, 256]),
}

def grover_cell(M, mark):
    q = 0
    while (1 << q) < M: q += 1
    N = 1 << q
    amp = [1.0 / math.sqrt(N)] * N
    t50 = t99 = None; p50 = p99 = None
    best_p = 0.0; best_t = 0
    tmax = min(4 * math.ceil(math.sqrt(N)) + 20, 5000)
    for t in range(1, tmax + 1):
        amp[mark] = -amp[mark]
        avg = sum(amp) / N
        amp = [2.0 * avg - x for x in amp]
        p = amp[mark] ** 2
        if p > best_p: best_p = p; best_t = t
        if t50 is None and p >= 0.5: t50 = t; p50 = p
        if t99 is None and p >= 0.99: t99 = t; p99 = p
    return dict(M=M, mark=mark, q=q, N=N, t50=t50, t99=t99, p50=p50, p99=p99,
                best_p=best_p, best_t=best_t,
                norm_error=abs(sum(x*x for x in amp)-1.0))

def classical_bound(r,S):
    need = math.ceil(r/(1<<S)); T=1
    while T*(T-1)//2+1 < need: T+=1
    return T

def main():
    out={'curves':{}, 'model':'Grover over low-S-bit advice cell; q=ceil(log2 M); standard diffusion; ideal membership oracle query layer'}
    for cname,cv in CURVES.items():
        p,b,r,P = cv['p'],cv['b'],cv['r'],cv['P']
        n = (3*r)//7
        curve={'p':p,'b':b,'r':r,'P':P,'n':n,'rows':[]}
        for S in range(0,7):
            a = n % (1<<S)
            M = (r-1-a)//(1<<S) + 1
            mark=(n-a)//(1<<S)
            g=grover_cell(M,mark)
            row={'S':S,'a':a,'M':M,'q':g['q'],'N':g['N'],'t50':g['t50'],'t99':g['t99'],
                 'p99':g['p99'],'best_p':g['best_p'],'best_t':g['best_t'],
                 'T_classical_union':classical_bound(r,S),'norm_error':g['norm_error'],
                 'layers99':2*g['t99']+1 if g['t99'] else None,
                 'gates99':g['q'] + g['t99']*(4*g['q']+2) if g['t99'] else None}
            curve['rows'].append(row)
        out['curves'][cname]=curve
    json.dump(out,open('t1283_results.json','w'),separators=(',',':'))
    for cn,cv in out['curves'].items():
        print(cn,cv['r'],cv['n'])
        for row in cv['rows']: print(' S',row['S'],'M',row['M'],'q',row['q'],'t50',row['t50'],'t99',row['t99'],'p99',round(row['p99'],4),'Tclass',row['T_classical_union'])
if __name__=='__main__': main()
