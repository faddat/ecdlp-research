#!/usr/bin/env python3
"""Fresh real-EC T-1263 rerun using the blind pthread G6 engine (parallel_g6_opt.c)."""
import json, subprocess, random, sys, time, math
sys.path.insert(0, '.')
import T1264_prev_verify_t1264 as M

CUR=M.CURVES
BITS=(24,28,32); MODES=[('m1_sh',0,1),('m1_ind',2,1),('m4_sh',0,4),('m4_ind',2,4),('m16_sh',0,16),('m16_ind',2,16)]
N=100; DPB=2; CAP=65536

def main():
    t0=time.time(); rows=[]
    for bits in BITS:
        c=CUR[bits]; p=c['p']; b=c['b']; r=c['r']; P=c['P']; beta=c['beta']; lam=c['lam']
        for i in range(N):
            seed=0x500000 + bits*1000 + i
            d=1+random.Random(seed).randrange(r-1)
            Q=M.ec_mul(d,P,p)
            for tag,mode,m in MODES:
                cmd=['./parallel_g6_opt','pthread',str(p),str(b),str(r),str(P[0]),str(P[1]),str(Q[0]),str(Q[1]),str(beta),str(lam),str(mode),str(m),str(DPB),str(CAP),str(seed)]
                raw=subprocess.check_output(cmd,timeout=120).decode().strip()
                z=json.loads(raw)
                assert z['ok']==1 and z['k']==d, (bits,i,tag,z,d)
                assert M.ec_mul(z['k'],P,p)==Q
                rows.append({'bits':bits,'config':tag,'mode':'shared' if mode==0 else 'indep','m':m,
                             'seed':seed,'d':str(d),'found':str(z['k']),'verified':True,
                             'elapsed_ns':z['elapsed_ns'],'total_steps':z['total_steps'],
                             'max_worker_steps':z['max_worker_steps'],'dp_count':z['dp_count'],
                             'total_wait_ns':z['total_wait_ns'],'restarts':z['restarts']})
        print('finished',bits,round(time.time()-t0,1),flush=True)
    out={'n_per_cell':N,'bits':list(BITS),'configs':[x[0] for x in MODES],'dpb':DPB,'cap':CAP,
         'engine':'parallel_g6_opt.c (blind affine F_p EC G6 class walk, 256 jumps)','records':rows}
    json.dump(out,open('t1263_real_raw.json','w'),separators=(',',':'))
    print('DONE',len(rows),round(time.time()-t0,1))
if __name__=='__main__':main()
