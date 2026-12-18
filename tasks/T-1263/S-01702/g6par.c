/* g6par.c -- T-1263 (R21.2), from-scratch scalar-group G6 class-walk benchmark.
 *
 * The walk is the T-1254 scalar-group protocol: state is the min integer in the
 * G6 orbit {+-x, +-lam*x, +-lam^2*x} mod r, DP iff low 2 bits of the canonical
 * x are zero, 32-entry splitmix jump table, lag-2..4 cycle escape, trail cap
 * 32*4=128, fresh random (a,b) after each DP.  For each walk we keep the
 * coefficient pair (a,b) with x = a+b*d mod r; canonicalisation multiplies
 * (a,b) by the matching unit.  A table hit with b_old != b_new gives
 * d=(a_new-a_old)/(b_old-b_new) mod r (candidate checked).
 *
 * Modes: shared (one locked table for all workers) or independent (one table
 * per worker); m in 1,4,16.  Per-solve wall time is measured from a reusable
 * barrier start to all workers finishing; thread creation is outside timing.
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <pthread.h>
#include <stdatomic.h>
#include <math.h>

typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 R, LAM, LAM2;
static u64 C[32];
static int NW; static volatile int MODE; /* 0 shared,1 independent */
static volatile int QUIT=0;
static _Atomic int STOP=0;
static u64 CURD=0;

typedef struct { u64 key,a,b; } Ent;
typedef struct {
  int id; u64 rng; u64 steps,escapes,dps,lookups,inserts,collisions;
  u64 lock_ns, lock_calls;
  Ent *tab; u64 cap,mask;
  u64 d;
} W;

static W *WS;
static Ent *STAB=0; static u64 SCAP=0, SMASK=0;
static pthread_mutex_t TLOCK=PTHREAD_MUTEX_INITIALIZER;

static inline u64 addm(u64 a,u64 b){u64 s=a+b;return s>=R?s-R:s;}
static inline u64 mulm(u64 a,u64 b){return (u64)((u128)a*b%R);}
static u64 sm64(u64*s){u64 z=(*s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline u64 h64(u64 x){x+=0x9E3779B97F4A7C15ULL;x=(x^(x>>30))*0xBF58476D1CE4E5B9ULL;x=(x^(x>>27))*0x94D049BB133111EBULL;return x^(x>>31);}
static u64 powm(u64 a,u64 e){u64 x=1;while(e){if(e&1)x=mulm(x,a);a=mulm(a,a);e>>=1;}return x;}
static double now_sec(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*(double)ts.tv_nsec;}

/* canonicalise x and multiply the coefficient pair by the matching unit */
static u64 canon(u64 x,u64*a,u64*b){
  u64 v[6],u[6]; v[0]=x;u[0]=1; v[1]=(x==0?0:R-x);u[1]=R-1;
  v[2]=mulm(LAM,x);u[2]=LAM; v[3]=(v[2]==0?0:R-v[2]);u[3]=R-LAM;
  v[4]=mulm(LAM2,x);u[4]=LAM2; v[5]=(v[4]==0?0:R-v[4]);u[5]=R-LAM2;
  int mi=0; for(int i=1;i<6;i++) if(v[i]<v[mi]) mi=i;
  if(mi){*a=mulm(*a,u[mi]);*b=mulm(*b,u[mi]);}
  return v[mi];
}

/* returns 1 if table hit yields d */
static int tab_check_insert(Ent*tab,u64 mask,u64 key,u64 a,u64 b,u64 d,W*w){
  u64 kp=key+1; u64 i=h64(key)&mask; w->lookups++;
  for(;;){
    Ent*e=&tab[i];
    if(!e->key){e->key=kp;e->a=a;e->b=b;w->inserts++;return 0;}
    if(e->key==kp){
      if(e->a!=a||e->b!=b){ w->collisions++;
        if(e->b!=b){
          u64 den=(e->b+R-b)%R, num=(a+R-e->a)%R;
          u64 cand=mulm(num,powm(den,R-2));
          if(cand==d) return 1;
        }
      }
      return 0; // same key already stored: continue, restart trail after DP anyway
    }
    i=(i+1)&mask;
  }
}

/* simple reusable barrier for main + NW workers */
typedef struct {pthread_mutex_t m; pthread_cond_t c; int n,count,gen;} Bar;
static Bar B;
static void bar_init(Bar*b,int n){pthread_mutex_init(&b->m,0);pthread_cond_init(&b->c,0);b->n=n;b->count=0;b->gen=0;}
static void bar_wait(Bar*b){pthread_mutex_lock(&b->m);int g=b->gen;if(++b->count>=b->n){b->count=0;b->gen++;pthread_cond_broadcast(&b->c);}else while(b->gen==g)pthread_cond_wait(&b->c,&b->m);pthread_mutex_unlock(&b->m);}

static void do_dp(W*w,u64 K,u64 a,u64 b){
  if(MODE==0){
    double t0=now_sec();
    pthread_mutex_lock(&TLOCK);
    double t1=now_sec(); w->lock_ns += (u64)((t1-t0)*1e9); w->lock_calls++;
    int hit=tab_check_insert(STAB,SMASK,K,a,b,w->d,w);
    pthread_mutex_unlock(&TLOCK);
    if(hit) atomic_store(&STOP,1);
  } else {
    int hit=tab_check_insert(w->tab,w->mask,K,a,b,w->d,w);
    if(hit) atomic_store(&STOP,1);
  }
}

static void *worker(void *arg){
  W *w=(W*)arg;
  for(;;){
    bar_wait(&B);                 /* start of a solve */
    if(QUIT) break;
    w->steps=w->escapes=w->dps=w->lookups=w->inserts=w->collisions=0;
    w->lock_ns=w->lock_calls=0;
    w->d=CURD;
    u64 rng=w->rng;              /* main set deterministic per solve/worker */
    while(!atomic_load(&STOP)){
      u64 a=sm64(&rng)%R, b=sm64(&rng)%R;
      u64 x=(a+mulm(b,w->d))%R;
      u64 K=canon(x,&a,&b);
      u64 tail[4]; int tn=0;
      for(u64 trail=0;trail<128 && !atomic_load(&STOP);trail++){
        u64 j=(K*0x9E3779B97F4A7C15ULL)>>59;
        u64 x2=addm(K,C[j]); u64 a2=addm(a,C[j]); u64 b2=b;
        u64 K2=canon(x2,&a2,&b2);
        int hit=0; for(int q=0;q<tn;q++) if(tail[q]==K2) hit=1;
        if(hit){
          j=(j+1)&31;
          x2=addm(K,C[j]); a2=addm(a,C[j]); b2=b;
          K2=canon(x2,&a2,&b2);
          w->steps++; w->escapes++;
        }
        for(int ii=(tn<4?tn:3);ii>0;ii--) tail[ii]=tail[ii-1];
        tail[0]=K; if(tn<4) tn++;
        K=K2; a=a2; b=b2; w->steps++;
        if((K&3ULL)==0){
          w->dps++;
          do_dp(w,K,a,b);
          break; /* new random trail after DP */
        }
      }
    }
    bar_wait(&B);                 /* end of solve */
  }
  return 0;
}

static int nsolve_cfg(int m,int mode,u64 *secrets,int nsolves,const char*outprefix){
  NW=m; MODE=mode; QUIT=0;
  SCAP=1; {u64 sq=(u64)sqrt((double)R); while(SCAP<4*sq) SCAP<<=1;} SMASK=SCAP-1;
  if(!STAB) STAB=calloc(SCAP,sizeof(Ent));
  WS=calloc(m,sizeof(W));
  for(int i=0;i<m;i++){
    WS[i].id=i; if(mode==1){WS[i].cap=SCAP;WS[i].mask=SMASK;WS[i].tab=calloc(SCAP,sizeof(Ent));} 
    else WS[i].tab=STAB;
  }
  bar_init(&B,m+1);
  pthread_t *th=calloc(m,sizeof(pthread_t));
  for(int i=0;i<m;i++) pthread_create(&th[i],0,worker,&WS[i]);
  double *et=calloc(nsolves,sizeof(double)); u64 *tot=calloc(nsolves,sizeof(u64)), *mx=calloc(nsolves,sizeof(u64)), *mn=calloc(nsolves,sizeof(u64));
  u64 *esc=calloc(nsolves,sizeof(u64)), *dp=calloc(nsolves,sizeof(u64)), *lok=calloc(nsolves,sizeof(u64)), *ins=calloc(nsolves,sizeof(u64)), *col=calloc(nsolves,sizeof(u64)), *lwait=calloc(nsolves,sizeof(u64));
  for(int i=0;i<nsolves;i++){
    CURD=secrets[i]; atomic_store(&STOP,0);
    if(mode==0) memset(STAB,0,SCAP*sizeof(Ent));
    else for(int q=0;q<m;q++) memset(WS[q].tab,0,SCAP*sizeof(Ent));
    for(int q=0;q<m;q++){
      /* every solve gets fresh per-worker start RNG, independent of timing */
      u64 s=0x9E3779B97F4A7C15ULL*(u64)(i+1)+0xD1B54A32D192ED03ULL*(u64)(q+1)+0xA0761D6478BD642FULL*R;
      WS[q].rng=s;
    }
    double t0=now_sec();
    bar_wait(&B);                 /* release workers */
    bar_wait(&B);                 /* all done */
    double t1=now_sec();
    et[i]=t1-t0;
    u64 s=0,mmax=0,msum_esc=0,msum_dp=0,msum_l=0,msum_ins=0,msum_col=0,msum_lw=0;
    for(int q=0;q<m;q++){ u64 st=WS[q].steps; s+=st; if(st>mmax)mmax=st; msum_esc+=WS[q].escapes; msum_dp+=WS[q].dps; msum_l+=WS[q].lookups; msum_ins+=WS[q].inserts; msum_col+=WS[q].collisions; msum_lw+=WS[q].lock_ns; }
    tot[i]=s; mx[i]=mmax; mn[i]=s; esc[i]=msum_esc; dp[i]=msum_dp; lok[i]=msum_l; ins[i]=msum_ins; col[i]=msum_col; lwait[i]=msum_lw;
  }
  QUIT=1; bar_wait(&B);
  for(int i=0;i<m;i++) pthread_join(th[i],0);
  for(int i=0;i<m;i++) if(mode==1) free(WS[i].tab);
  free(WS); free(th);
  char fn[256]; sprintf(fn,"%s_m%d_%s.json",outprefix,m,mode?"ind":"sh");
  FILE*f=fopen(fn,"w"); fprintf(f,"{\"r\":%llu,\"lam\":%llu,\"m\":%d,\"mode\":\"%s\",\"nsolves\":%d,\"records\":[",(unsigned long long)R,(unsigned long long)LAM,m,mode?"ind":"sh",nsolves);
  for(int i=0;i<nsolves;i++) fprintf(f,"%s{\"d\":%llu,\"seconds\":%.9g,\"total\":%llu,\"maxthread\":%llu,\"escapes\":%llu,\"dps\":%llu,\"lookups\":%llu,\"inserts\":%llu,\"collisions\":%llu,\"lock_ns\":%llu}",i?",":"",(unsigned long long)secrets[i],et[i],(unsigned long long)tot[i],(unsigned long long)mx[i],(unsigned long long)esc[i],(unsigned long long)dp[i],(unsigned long long)lok[i],(unsigned long long)ins[i],(unsigned long long)col[i],(unsigned long long)lwait[i]);
  fprintf(f,"]}\n"); fclose(f);
  free(et);free(tot);free(mx);free(mn);free(esc);free(dp);free(lok);free(ins);free(col);free(lwait);
  return 0;
}

int main(int argc,char**argv){
  if(argc<5){fprintf(stderr,"usage: %s r lam nsolves seed prefix\n",argv[0]);return 2;}
  R=strtoull(argv[1],0,10); LAM=strtoull(argv[2],0,10); int nsolves=atoi(argv[3]); u64 seed=strtoull(argv[4],0,10); const char*pre=argv[5];
  if((mulm(LAM,LAM)+LAM+1)%R!=0){fprintf(stderr,"bad lam\n");return 2;}
  LAM2=mulm(LAM,LAM);
  u64 rs=seed; for(int j=0;j<32;j++) C[j]=sm64(&rs)%R;
  u64 *secrets=malloc(sizeof(u64)*nsolves); u64 ss=seed*99991ULL+17;
  for(int i=0;i<nsolves;i++) secrets[i]=1+sm64(&ss)%(R-1);
  int ms[3]={1,4,16};
  for(int mi=0;mi<3;mi++){ int m=ms[mi]; nsolve_cfg(m,0,secrets,nsolves,pre); if(m>1) nsolve_cfg(m,1,secrets,nsolves,pre); }
  /* m=1 independent is the same as shared; not run separately */
  free(secrets);
  return 0;
}
