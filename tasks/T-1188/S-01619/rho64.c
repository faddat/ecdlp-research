// T-1188: parallel distinguished-point Pollard rho (r-adding walk, batch inversion, Montgomery 64-bit)
// instance I-006: y^2 = x^3 + a x + b over F_p, p ~ 2^63.5, P of prime order r, Q = kP.
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <sys/time.h>
#include <sys/resource.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static const u64 P_ = 12620201406972129989ULL, A_ = 12219958521592574080ULL, B_ = 1278488562713691084ULL;
static const u64 GX = 6671379121773678327ULL, GY = 5722309271444333696ULL;
static const u64 QX = 11179451187766664815ULL, QY = 1355459523490938014ULL;
static const u64 R_ = 3155050351689503713ULL;
static u64 pinv, R2, ONE, Am, Bm;
static inline u64 mm(u64 a, u64 b){ u128 t=(u128)a*b; u64 m=(u64)t*pinv; u64 hi=(u64)(((u128)m*P_)>>64); u64 th=(u64)(t>>64); u64 u=th-hi; if(th<hi) u+=P_; return u; }
static inline u64 ad(u64 a,u64 b){ u64 s=a+b; if(s<a||s>=P_) s-=P_; return s; }
static inline u64 sb(u64 a,u64 b){ u64 d=a-b; if(a<b) d+=P_; return d; }
static u64 tom(u64 x){ return mm(x%P_,R2); }
static u64 fromm(u64 x){ return mm(x,1); }
static u64 minv(u64 a){ u64 r=ONE,b=a,e=P_-2; while(e){ if(e&1) r=mm(r,b); b=mm(b,b); e>>=1;} return r; }
typedef struct { u64 x,y; int inf; } pt;
static pt padd(pt p, pt q){
  if(p.inf) return q; if(q.inf) return p;
  u64 l;
  if(p.x==q.x){ if(ad(p.y,q.y)==0){ pt o={0,0,1}; return o; }
    u64 n=ad(mm(mm(p.x,p.x),tom(3)),Am); l=mm(n,minv(ad(p.y,p.y))); }
  else l=mm(sb(q.y,p.y),minv(sb(q.x,p.x)));
  u64 x3=sb(sb(mm(l,l),p.x),q.x); u64 y3=sb(mm(l,sb(p.x,x3)),p.y); pt r={x3,y3,0}; return r; }
static pt pmul(u64 k, pt p){ pt r={0,0,1}; while(k){ if(k&1) r=padd(r,p); p=padd(p,p); k>>=1;} return r; }
static u64 mulr(u64 a,u64 b){ return (u64)(((u128)a*b)%R_); }
static u64 powr(u64 a,u64 e){ u64 r=1; while(e){ if(e&1) r=mulr(r,a); a=mulr(a,a); e>>=1;} return r; }
static u64 invr(u64 a){ return powr(a%R_,R_-2); }
static u64 addr(u64 a,u64 b){ u64 s=a+b; return s>=R_?s-R_:s; }
static u64 rng_next(u64*s){ u64 x=*s; x^=x<<13; x^=x>>7; x^=x<<17; *s=x; return x; }
// --- config
#define NJ 32
static int DBITS=16, NTH=10, WPT=128; static u64 DMASK;
static pt J[NJ]; static u64 Ja[NJ], Jb[NJ]; static pt G,Qp;
// --- DP table
typedef struct { u64 x,y,a,b; int used; } ent;
#define TBITS 22
static ent *tab; static pthread_mutex_t mu=PTHREAD_MUTEX_INITIALIZER;
static volatile int found=0; static u64 foundk=0; static u64 ndp=0, ncoll=0, nfalse=0;
static u64 total_steps=0; static pthread_mutex_t smu=PTHREAD_MUTEX_INITIALIZER;
static void try_solve(u64 a1,u64 b1,u64 y1,u64 a2,u64 b2,u64 y2){
  u64 cand[2]; int nc=0;
  u64 db=(b2>=b1)?b2-b1:b2+R_-b1; if(db){ u64 da=(a1>=a2)?a1-a2:a1+R_-a2; cand[nc++]=mulr(da,invr(db)); }
  u64 sbb=addr(b1,b2); if(sbb){ u64 sa=addr(a1,a2); cand[nc++]=(R_-mulr(sa,invr(sbb)))%R_; }
  for(int i=0;i<nc;i++){ pt t=pmul(cand[i],G); if(!t.inf && t.x==Qp.x && t.y==Qp.y){ foundk=cand[i]; found=1; return; } }
  nfalse++;
}
static void dp_insert(u64 x,u64 y,u64 a,u64 b){
  pthread_mutex_lock(&mu); ndp++;
  u64 h=(x*0x9E3779B97F4A7C15ULL)>>(64-TBITS);
  while(tab[h].used){ if(tab[h].x==x){ if(!(tab[h].a==a&&tab[h].b==b)){ ncoll++; try_solve(tab[h].a,tab[h].b,tab[h].y,a,b,y); } pthread_mutex_unlock(&mu); return; } h=(h+1)&((1u<<TBITS)-1); }
  tab[h].used=1; tab[h].x=x; tab[h].y=y; tab[h].a=a; tab[h].b=b; pthread_mutex_unlock(&mu); }
typedef struct { int id; u64 seed; } targ;
static void newstart(u64*s, pt*pt_, u64*a, u64*b){
  for(;;){ *a=rng_next(s)%R_; *b=rng_next(s)%R_; pt A=pmul(*a,G), B=pmul(*b,Qp); pt S=padd(A,B); if(!S.inf){ *pt_=S; return; } } }
static void* worker(void*vp){
  targ*t=(targ*)vp; u64 s=t->seed; int W=WPT;
  pt *w=malloc(W*sizeof(pt)); u64 *a=malloc(W*8),*b=malloc(W*8),*len=calloc(W,8);
  u64 *den=malloc(W*8),*pre=malloc(W*8),*invv=malloc(W*8); int *jj=malloc(W*4);
  for(int i=0;i<W;i++) newstart(&s,&w[i],&a[i],&b[i]);
  u64 steps=0; u64 maxlen=(u64)20<<DBITS;
  while(!found){
    for(int i=0;i<W;i++){ int j=(int)((w[i].x>>3)&(NJ-1)); jj[i]=j; u64 d=sb(J[j].x,w[i].x); if(d==0) d=ONE; den[i]=d; }
    u64 acc=ONE; for(int i=0;i<W;i++){ pre[i]=acc; acc=mm(acc,den[i]); }
    u64 iv=minv(acc);
    for(int i=W-1;i>=0;i--){ invv[i]=mm(iv,pre[i]); iv=mm(iv,den[i]); }
    for(int i=0;i<W;i++){
      int j=jj[i]; pt q=J[j];
      if(q.x==w[i].x){ newstart(&s,&w[i],&a[i],&b[i]); len[i]=0; continue; }
      u64 l=mm(sb(q.y,w[i].y),invv[i]); u64 x3=sb(sb(mm(l,l),w[i].x),q.x); u64 y3=sb(mm(l,sb(w[i].x,x3)),w[i].y);
      w[i].x=x3; w[i].y=y3; a[i]=addr(a[i],Ja[j]); b[i]=addr(b[i],Jb[j]); len[i]++;
      if((w[i].x&DMASK)==0){ dp_insert(w[i].x,w[i].y,a[i],b[i]); newstart(&s,&w[i],&a[i],&b[i]); len[i]=0; }
      else if(len[i]>maxlen){ newstart(&s,&w[i],&a[i],&b[i]); len[i]=0; }
    }
    steps+=W;
    if((steps&0xFFFFF)<(u64)W){ pthread_mutex_lock(&smu); pthread_mutex_unlock(&smu); }
  }
  pthread_mutex_lock(&smu); total_steps+=steps; pthread_mutex_unlock(&smu); return 0; }
static double now(){ struct timeval tv; gettimeofday(&tv,0); return tv.tv_sec+tv.tv_usec*1e-6; }
int main(int argc,char**argv){
  if(argc>1) NTH=atoi(argv[1]); if(argc>2) DBITS=atoi(argv[2]); if(argc>3) WPT=atoi(argv[3]); u64 seed0=argc>4?strtoull(argv[4],0,10):20261218ULL;
  DMASK=((u64)1<<DBITS)-1;
  u64 inv=1; for(int i=0;i<6;i++) inv*=2-P_*inv; pinv=inv; // p^{-1} mod 2^64
  u128 r2=(((u128)1<<64)%P_); r2=(r2*r2)%P_; R2=(u64)r2; ONE=tom(1); Am=tom(A_); Bm=tom(B_);
  G.x=tom(GX); G.y=tom(GY); G.inf=0; Qp.x=tom(QX); Qp.y=tom(QY); Qp.inf=0;
  // sanity: points on curve, rP=O
  { u64 l=mm(G.y,G.y), r=ad(ad(mm(mm(G.x,G.x),G.x),mm(Am,G.x)),Bm); if(l!=r){ fprintf(stderr,"P not on curve\n"); return 1; } }
  { pt t=pmul(R_,G); if(!t.inf){ fprintf(stderr,"[r]P != O\n"); return 1; } }
  u64 s=seed0; for(int i=0;i<NJ;i++){ Ja[i]=rng_next(&s)%R_; Jb[i]=rng_next(&s)%R_; J[i]=padd(pmul(Ja[i],G),pmul(Jb[i],Qp)); }
  tab=calloc((size_t)1<<TBITS,sizeof(ent));
  double t0=now(); pthread_t th[64]; targ ta[64];
  for(int i=0;i<NTH;i++){ ta[i].id=i; ta[i].seed=seed0*1000003ULL+i*7919+12345; pthread_create(&th[i],0,worker,&ta[i]); }
  for(int i=0;i<NTH;i++) pthread_join(th[i],0);
  double t1=now(); struct rusage ru; getrusage(RUSAGE_SELF,&ru);
  printf("{\"found\":%d,\"k\":\"%llu\",\"threads\":%d,\"dbits\":%d,\"walkers_per_thread\":%d,\"seed\":%llu,\"steps\":%llu,\"dps\":%llu,\"collisions\":%llu,\"false\":%llu,\"wall_s\":%.2f,\"steps_over_sqrt_r\":%.3f,\"maxrss_kb\":%ld}\n",
    found,(unsigned long long)foundk,NTH,DBITS,WPT,(unsigned long long)seed0,(unsigned long long)total_steps,(unsigned long long)ndp,(unsigned long long)ncoll,(unsigned long long)nfalse,t1-t0,(double)total_steps/__builtin_sqrt((double)R_),ru.ru_maxrss/1024.0);
  return 0; }
