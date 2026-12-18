// T-1222: cost of modular reduction methods for 62-bit moduli and one affine batch-inversion rho step.
// methods: 0 = compiler 128-bit remainder, 1 = Montgomery (R=2^64), 2 = fold (2^62 = c), 3 = Barrett (mu=floor(2^124/p)).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
#define M62 ((((u64)1)<<62)-1)
typedef struct { u64 p, c, pinv, r2, one_m, mu; int sparse; } F;
static F fld;
static u64 rngs;
static inline u64 rng(void){ rngs^=rngs>>12; rngs^=rngs<<25; rngs^=rngs>>27; return rngs*0x2545F4914F6CDD1DULL; }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
#define AI static inline __attribute__((always_inline))
AI u64 mul_rem(u64 a,u64 b){ return (u64)(((u128)a*b)%fld.p); }
AI u64 mul_mont(u64 a,u64 b){ u128 t=(u128)a*b; u64 m=(u64)t*fld.pinv; u64 hi=(u64)(((u128)m*fld.p)>>64); u64 th=(u64)(t>>64); u64 u=th-hi; if(th<hi) u+=fld.p; return u; }
AI u64 mul_fold(u64 a,u64 b){ u128 x=(u128)a*b; u64 lo=(u64)x&M62; u64 hi=(u64)(x>>62); u128 t=(u128)lo+(u128)hi*fld.c; u64 lo2=(u64)t&M62; u64 hi2=(u64)(t>>62); u64 r=lo2+hi2*fld.c; while(r>=fld.p) r-=fld.p; return r; }
AI u64 mul_barr(u64 a,u64 b){ u128 x=(u128)a*b; u64 q=(u64)((((u128)(u64)(x>>60))*fld.mu)>>64); u64 r=(u64)(x-(u128)q*fld.p); while(r>=fld.p) r-=fld.p; return r; }
#define MULM(m,a,b) ((m)==0?mul_rem(a,b):(m)==1?mul_mont(a,b):(m)==2?mul_fold(a,b):mul_barr(a,b))
AI u64 addp(u64 a,u64 b){ u64 s=a+b; if(s>=fld.p) s-=fld.p; return s; }
AI u64 subp(u64 a,u64 b){ return a>=b?a-b:a+fld.p-b; }
static void setup(u64 p,u64 c,int sparse){
  fld.p=p; fld.c=c; fld.sparse=sparse; u64 inv=1; for(int i=0;i<6;i++) inv*=2-p*inv; fld.pinv=inv;
  u128 r=((u128)1<<64)%p; fld.r2=(u64)((r*r)%p); fld.one_m=(u64)(((u128)1<<64)%p); fld.mu=(u64)(((u128)1<<124)/p); }
static inline u64 to_dom(int m,u64 x){ return m==1? mul_mont(x,fld.r2):x; }
static inline u64 from_dom(int m,u64 x){ return m==1? mul_mont(x,1):x; }
static inline u64 one_dom(int m){ return m==1?fld.one_m:1; }
// generic (templated by literal m) kernels
#define DEFK(m) \
static u64 chain_mul_##m(u64 a,u64 b,long n){ for(long i=0;i<n;i++) a=MULM(m,a,b)^0; return a; } \
static u64 chain_sqr_##m(u64 a,long n){ for(long i=0;i<n;i++) a=MULM(m,a,a); return a; } \
static u64 pw_##m(u64 a,u64 e){ u64 r=one_dom(m); while(e){ if(e&1) r=MULM(m,r,a); a=MULM(m,a,a); e>>=1; } return r; } \
static u64 inv_loop_##m(u64 a,long n){ u64 s=0; for(long i=0;i<n;i++){ u64 v=pw_##m(a,fld.p-2); s+=v; a=addp(a,one_dom(m)); } return s; } \
static void step_##m(u64*x,u64*y,u64*den,u64*pre,u64*inv,const u64*jx,const u64*jy,int B,int plainidx,int*jj){ \
  for(int i=0;i<B;i++){ int j= plainidx? (int)(from_dom(m,x[i])&31) : (int)(x[i]&31); jj[i]=j; u64 d=subp(jx[j],x[i]); if(d==0) d=one_dom(m); den[i]=d; } \
  u64 acc=one_dom(m); for(int i=0;i<B;i++){ pre[i]=acc; acc=MULM(m,acc,den[i]); } \
  u64 iv=pw_##m(acc,fld.p-2); \
  for(int i=B-1;i>=0;i--){ inv[i]=MULM(m,iv,pre[i]); iv=MULM(m,iv,den[i]); } \
  for(int i=0;i<B;i++){ int j=jj[i]; u64 l=MULM(m,subp(jy[j],y[i]),inv[i]); u64 x3=subp(subp(MULM(m,l,l),x[i]),jx[j]); u64 y3=subp(MULM(m,l,subp(x[i],x3)),y[i]); x[i]=x3; y[i]=y3; } }
DEFK(0) DEFK(1) DEFK(2) DEFK(3)
static u64 (*chain_mul[4])(u64,u64,long)={chain_mul_0,chain_mul_1,chain_mul_2,chain_mul_3};
static u64 (*chain_sqr[4])(u64,long)={chain_sqr_0,chain_sqr_1,chain_sqr_2,chain_sqr_3};
static u64 (*inv_loop[4])(u64,long)={inv_loop_0,inv_loop_1,inv_loop_2,inv_loop_3};
static void (*stepf[4])(u64*,u64*,u64*,u64*,u64*,const u64*,const u64*,int,int,int*)={step_0,step_1,step_2,step_3};
static u64 (*pwf[4])(u64,u64)={pw_0,pw_1,pw_2,pw_3};
// plain affine arithmetic (REM) for setup
static u64 ia,ib;
static u64 pinv_plain(u64 a){ return pw_0(a,fld.p-2); }
typedef struct { u64 x,y; int inf; } pt;
static pt padd(pt P,pt Q){ if(P.inf) return Q; if(Q.inf) return P; u64 l;
  if(P.x==Q.x){ if(addp(P.y,Q.y)==0){ pt o={0,0,1}; return o; } u64 n=addp(mul_rem(mul_rem(P.x,P.x),3),ia); l=mul_rem(n,pinv_plain(addp(P.y,P.y))); }
  else l=mul_rem(subp(Q.y,P.y),pinv_plain(subp(Q.x,P.x)));
  u64 x3=subp(subp(mul_rem(l,l),P.x),Q.x); u64 y3=subp(mul_rem(l,subp(P.x,x3)),P.y); pt R={x3,y3,0}; return R; }
static pt pmul(u64 k,pt P){ pt R={0,0,1}; while(k){ if(k&1) R=padd(R,P); P=padd(P,P); k>>=1; } return R; }
#define NB 256
static const int B_REF=8;
static void run_combo(int m,u64 p,u64 c,int sparse,int prime,const char*label,int reps,long Nmul,long Ninv,int steps){
  setup(p,c,sparse);
  rngs=0x9E3779B97F4A7C15ULL^p;
  // ---- cross-check: 1e6 random products and squares, checksum in plain domain
  u64 s1=0,x1=0,s2=0; u64 st=0x1234567ULL^p; (void)st; rngs=0xC0FFEE123456789ULL;
  for(long i=0;i<1000000;i++){ u64 a=rng()%p,b=rng()%p; u64 da=to_dom(m,a),db=to_dom(m,b);
    u64 r; switch(m){case 0:r=mul_rem(da,db);break;case 1:r=mul_mont(da,db);break;case 2:r=mul_fold(da,db);break;default:r=mul_barr(da,db);} r=from_dom(m,r); s1+=r; x1^=r*(u64)(i+1);
    switch(m){case 0:r=mul_rem(da,da);break;case 1:r=mul_mont(da,da);break;case 2:r=mul_fold(da,da);break;default:r=mul_barr(da,da);} r=from_dom(m,r); s2+=r; }
  // ---- timing
  double mulv[64],sqrv[64],invv[64],stepv[64]; u64 sink=0;
  for(int rep=0;rep<reps;rep++){
    rngs=0xABCDEF1234567ULL+rep; u64 a=to_dom(m,rng()%p),b=to_dom(m,rng()%p);
    double t=now(); sink+=chain_mul[m](a,b,Nmul); mulv[rep]=(now()-t)/Nmul*1e9;
    t=now(); sink+=chain_sqr[m](a,Nmul); sqrv[rep]=(now()-t)/Nmul*1e9;
    if(prime){ t=now(); sink+=inv_loop[m](a,Ninv); invv[rep]=(now()-t)/Ninv*1e9; } else invv[rep]=0;
  }
  // ---- walk step (prime only)
  u64 refx=0,refy=0,refa=0,refb=0;
  if(prime){
    rngs=0x5EED5EED1234ULL; u64 x0=rng()%p,y0=rng()%p; ia=rng()%p; ib=subp(subp(mul_rem(y0,y0),mul_rem(mul_rem(x0,x0),x0)),mul_rem(ia,x0));
    pt P0={x0,y0,0}; pt J[32]; for(int j=0;j<32;j++){ J[j]=pmul((rng()>>40)+2,P0); }
    static u64 X[NB],Y[NB],D[NB],PR[NB],IV[NB]; static int JJ[NB]; u64 jx[32],jy[32];
    for(int j=0;j<32;j++){ jx[j]=to_dom(m,J[j].x); jy[j]=to_dom(m,J[j].y); }
    pt start[NB]; for(int i=0;i<NB;i++){ start[i]=pmul((rng()>>20)+2,P0); }
    for(int rep=0;rep<reps;rep++){
      for(int i=0;i<NB;i++){ X[i]=to_dom(m,start[i].x); Y[i]=to_dom(m,start[i].y); }
      double t=now(); for(int s=0;s<steps;s++) stepf[m](X,Y,D,PR,IV,jx,jy,NB,0,JJ); double dt=now()-t;
      stepv[rep]=dt/((double)steps*NB)*1e9; sink+=X[0]+Y[1];
      // on-curve check in plain arithmetic for all walkers (done once, rep 0)
      if(rep==0) for(int i=0;i<NB;i++){ u64 x=from_dom(m,X[i]),y=from_dom(m,Y[i]); u64 l=mul_rem(y,y),r=addp(addp(mul_rem(mul_rem(x,x),x),mul_rem(ia,x)),ib); if(l!=r){ fprintf(stderr,"OFF CURVE m=%d %s\n",m,label); exit(2);} }
    }
    // reference walk: plain-domain jump index, B_REF walkers, 2000 steps
    for(int i=0;i<B_REF;i++){ X[i]=to_dom(m,start[i].x); Y[i]=to_dom(m,start[i].y); }
    for(int s=0;s<2000;s++) stepf[m](X,Y,D,PR,IV,jx,jy,B_REF,1,JJ);
    refx=from_dom(m,X[0]); refy=from_dom(m,Y[0]); refa=ia; refb=ib;
  }
  double ms[4]={0},sd[4]={0}; double *arr[4]={mulv,sqrv,invv,stepv};
  for(int k=0;k<4;k++){ int n=reps; for(int i=0;i<n;i++) ms[k]+=arr[k][i]; ms[k]/=n; for(int i=0;i<n;i++) sd[k]+=(arr[k][i]-ms[k])*(arr[k][i]-ms[k]); sd[k]=sqrt(sd[k]/(n-1)); }
  printf("{\"label\":\"%s\",\"p\":\"%llu\",\"c\":%llu,\"prime\":%d,\"method\":%d,\"reps\":%d,\"mul_ns\":[%.3f,%.3f],\"sqr_ns\":[%.3f,%.3f],\"inv_ns\":[%.1f,%.1f],\"step_ns\":[%.2f,%.2f],\"sum_mul\":\"%llu\",\"xor_mul\":\"%llu\",\"sum_sqr\":\"%llu\",\"ref\":[\"%llu\",\"%llu\",\"%llu\",\"%llu\"],\"sink\":%llu}\n",
    label,(unsigned long long)p,(unsigned long long)c,prime,m,reps,ms[0],sd[0],ms[1],sd[1],ms[2],sd[2],ms[3],sd[3],(unsigned long long)s1,(unsigned long long)x1,(unsigned long long)s2,
    (unsigned long long)refx,(unsigned long long)refy,(unsigned long long)refa,(unsigned long long)refb,(unsigned long long)(sink&1)); fflush(stdout); }
int main(int argc,char**argv){
  int reps=10; long Nmul=4000000, Ninv=3000; int steps=600; if(argc>1) reps=atoi(argv[1]); if(argc>2) Nmul=atol(argv[2]);
  u64 sparse_prime[5]={57,87,117,143,153}; u64 comp[4]={1,3,5,17};
  u64 gen[5]={4313131620621901241ULL,4251573027412019753ULL,4128114599783045321ULL,4107517403600081077ULL,3609388554042565961ULL};
  char lab[64];
  for(int i=0;i<5;i++){ u64 c=sparse_prime[i]; u64 p=((u64)1<<62)-c; sprintf(lab,"2^62-%llu",(unsigned long long)c); for(int m=0;m<4;m++) run_combo(m,p,c,1,1,lab,reps,Nmul,Ninv,steps); }
  for(int i=0;i<4;i++){ u64 c=comp[i]; u64 p=((u64)1<<62)-c; sprintf(lab,"2^62-%llu(composite)",(unsigned long long)c); for(int m=0;m<4;m++) run_combo(m,p,c,1,0,lab,reps,Nmul,Ninv,steps); }
  for(int i=0;i<5;i++){ sprintf(lab,"generic%d",i); for(int m=0;m<4;m++){ if(m==2) continue; run_combo(m,gen[i],0,0,1,lab,reps,Nmul,Ninv,steps);} }
  return 0; }
