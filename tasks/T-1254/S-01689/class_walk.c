/* T-1254: G6 equivalence-class DP rho on j=0 CM curves.
 * Scalar-group model of E(Fp) with E(Fp)=Z/r and phi acting as lambda (lambda^2+lambda+1=0 mod r).
 * A state is the canonical representative of its G6 orbit {u*x : u in {+-1,+-lam,+-lam^2}}
 * where x=a+b*d mod r is the scalar coefficient. After every addition the state is
 * canonicalised and its coefficients (a,b) multiplied by the matching unit.
 * Fixed protocol: DP iff low 2 bits of canonical x are zero; 32-entry random jump table;
 * lag-2,3,4 short-cycle escape: if new canonical state equals the state 2,3 or 4 steps back,
 * go back to the pre-step state and take jump j+1 (one extra addition, counted).
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
#define L 32
#define DPBITS 2
static u64 R, LAM, LAM2;
static inline u64 addm(u64 a,u64 b){u64 s=a+b;return s>=R?s-R:s;}
static inline u64 mulm(u64 a,u64 b){return (u64)((u128)a*b%R);}
static u64 powm(u64 a,u64 e){u64 x=1;while(e){if(e&1)x=mulm(x,a);a=mulm(a,a);e>>=1;}return x;}
static u64 sm64(u64*s){u64 z=(*s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline u64 h64(u64 x){x+=0x9E3779B97F4A7C15ULL;x=(x^(x>>30))*0xBF58476D1CE4E5B9ULL;x=(x^(x>>27))*0x94D049BB133111EBULL;return x^(x>>31);}
typedef struct {u64 key,a,b;} Ent;
static Ent *tab; static u64 CAP, MASK;
static u64 canon(u64 x,u64*a,u64*b){
    u64 v[6],u[6];
    v[0]=x;u[0]=1;
    v[1]=(x==0?0:R-x);u[1]=R-1;
    v[2]=mulm(LAM,x);u[2]=LAM;
    v[3]=(v[2]==0?0:R-v[2]);u[3]=R-LAM;
    v[4]=mulm(LAM2,x);u[4]=LAM2;
    v[5]=(v[4]==0?0:R-v[4]);u[5]=R-LAM2;
    int mi=0; for(int i=1;i<6;i++) if(v[i]<v[mi]) mi=i;
    if(mi){*a=mulm(*a,u[mi]);*b=mulm(*b,u[mi]);}
    return v[mi];
}
static int tab_insert_check(u64 key,u64 a,u64 b,u64 d){
    u64 kp=key+1; u64 i=h64(key)&MASK;
    for(;;){
        Ent*e=&tab[i];
        if(!e->key){e->key=kp;e->a=a;e->b=b;return 0;}
        if(e->key==kp){
            if(e->a!=a||e->b!=b){
                if(e->b!=b){
                    u64 den=(e->b+R-b)%R, num=(a+R-e->a)%R;
                    u64 cand=mulm(num,powm(den,R-2));
                    if(cand==d) return 1; /* solved */
                }
            }
            return 0;
        }
        i=(i+1)&MASK;
    }
}
static double now_sec(void){struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec;}

static u64 solve_one(u64 d,u64 seed,u64 *escapes_out,double *sec_out){
    u64 C[L]; u64 rs=seed; for(int j=0;j<L;j++) C[j]=sm64(&rs)%R;
    memset(tab,0,CAP*sizeof(Ent));
    u64 steps=0, esc=0;
    u64 mask=(1ULL<<DPBITS)-1;
    double t0=now_sec();
    for(;;){
        /* fresh random walk start; canonicalise its initial class */
        u64 a=sm64(&rs)%R,b=sm64(&rs)%R;
        u64 x=(a+mulm(b,d))%R;
        u64 K=canon(x,&a,&b);
        u64 tail[4]; int tn=0;
        for(u64 trail=0;trail<(32ULL<<DPBITS);trail++){
            u64 j=(u64)(K*0x9E3779B97F4A7C15ULL)>>59;
            u64 x2=addm(K,C[j]); u64 a2=addm(a,C[j]); u64 b2=b;
            u64 K2=canon(x2,&a2,&b2);
            int hit=0;
            for(int q=0;q<tn;q++) if(tail[q]==K2) hit=1;
            if(hit){
                j=(j+1)&(L-1);
                x2=addm(K,C[j]); a2=addm(a,C[j]); b2=b;
                K2=canon(x2,&a2,&b2);
                steps++; esc++;
            }
            /* update tail: previous states (K is state t; tail[0]=state t-1 for next) */
            for(int ii=(tn<4?tn:3);ii>0;ii--) tail[ii]=tail[ii-1];
            tail[0]=K; if(tn<4) tn++;
            K=K2;a=a2;b=b2;steps++;
            if((K&mask)==0){
                if(tab_insert_check(K,a,b,d)){
                    double t1=now_sec(); *escapes_out=esc; *sec_out=t1-t0;
                    return steps;
                }
                break; /* after reaching a DP, start new random trail */
            }
        }
    }
}
int main(int argc,char**argv){
    if(argc<5){fprintf(stderr,"usage: %s r lam seed n [out]\n",argv[0]); return 2;}
    R=strtoull(argv[1],0,10); LAM=strtoull(argv[2],0,10); u64 seed=strtoull(argv[3],0,10); int n=atoi(argv[4]);
    if((LAM*LAM%R + LAM + 1)%R != 0){fprintf(stderr,"bad lam\n"); return 2;}
    LAM2=mulm(LAM,LAM);
    CAP=1; u64 sq=(u64)sqrt((double)R); while(CAP<4*sq) CAP<<=1; MASK=CAP-1;
    tab=calloc(CAP,sizeof(Ent)); if(!tab){fprintf(stderr,"calloc\n");return 2;}
    FILE *out=argc>5?fopen(argv[5],"w"):stdout;
    u64 rs=seed;
    fprintf(out,"{\"r\":%llu,\"lam\":%llu,\"cap\":%llu,\"dpbits\":%d,\"records\":[",(unsigned long long)R,(unsigned long long)LAM,(unsigned long long)CAP,DPBITS);
    for(int i=0;i<n;i++){
        u64 d=1+sm64(&rs)%(R-1); u64 esc=0; double sec;
        u64 st=solve_one(d,seed*1000003ULL+(u64)i*97+13,&esc,&sec);
        fprintf(out,"%s{\"i\":%d,\"d\":%llu,\"steps\":%llu,\"escapes\":%llu,\"seconds\":%.9f,\"ns_per_step\":%.2f}",i?",":"",i,(unsigned long long)d,(unsigned long long)st,(unsigned long long)esc,sec,sec*1e9/(double)st);
    }
    fprintf(out,"]}\n"); if(argc>5)fclose(out); free(tab); return 0;
}
