// Single-target DP rho on a j=0 curve y^2=x^3+b with prime order r, six walk variants.
// variants: 0 g2_noesc, 1 g2_esc (2-cycle escape), 2 g6_noesc, 3 g6_esc4, 4 g6_esc6, 5 g6_phi (phi-twisted step, escape depth 4)
// Jump table T[j]=u_j*P (pure P multiples). A walk state is a point aP+bQ; canonicalisation multiplies (a,b) by a unit.
// usage: cyc p r beta lam Px Py b variant nsolves seed S
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 p, r, beta, lam, lam2, beta2; static u64 rs[2];
static u64 rng(){ u64 s0=rs[0], s1=rs[1]; u64 res=s0+s1; s1^=s0; rs[0]=((s0<<55)|(s0>>9))^s1^(s1<<14); rs[1]=(s1<<36)|(s1>>28); return res; }
static inline u64 mm(u64 a,u64 b){return (u64)((u128)a*b%p);}
static inline u64 mr(u64 a,u64 b){return (u64)((u128)a*b%r);}
static u64 invm(u64 a,u64 m){ __int128 t=0,nt=1; __int128 rr=m,nr=a; while(nr){ __int128 q=rr/nr; __int128 x=t-q*nt; t=nt; nt=x; x=rr-q*nr; rr=nr; nr=x;} if(t<0)t+=m; return (u64)t; }
typedef struct { u64 x,y; int inf; } Pt;
static Pt padd(Pt P, Pt Q){ Pt R; R.inf=0; if(P.inf) return Q; if(Q.inf) return P; u64 l;
  if(P.x==Q.x){ if((P.y+Q.y)%p==0){ R.inf=1;R.x=R.y=0; return R;} l=mm(3*mm(P.x,P.x)%p, invm(2*P.y%p,p)); }
  else l=mm((Q.y+p-P.y)%p, invm((Q.x+p-P.x)%p,p));
  u64 x3=(mm(l,l)+2*p-P.x-Q.x)%p; u64 y3=(mm(l,(P.x+p-x3)%p)+p-P.y)%p; R.x=x3;R.y=y3; return R; }
static Pt pmul(u64 k, Pt B){ Pt R; R.inf=1;R.x=R.y=0; while(k){ if(k&1) R=padd(R,B); B=padd(B,B); k>>=1;} return R; }
static int VOUT, CAPF=20, V, G6, LMAX, TWIST, S, DB;
static Pt canon(Pt P, u64 *h){
  if(!G6){ if(P.y > p-P.y){ P.y=p-P.y; *h=r-1; } else *h=1; return P; }
  u64 x=P.x,y=P.y; u64 bx[3]={x, mm(x,beta), mm(mm(x,beta),beta)}; u64 hs[3]={1,lam,lam2};
  Pt best; u64 bh=0; int first=1; best.x=best.y=0; best.inf=0;
  for(int i=0;i<3;i++) for(int sg=0;sg<2;sg++){ u64 yy=sg? (p-y)%p : y; u64 hh=sg? (r-hs[i])%r : hs[i];
    if(first || bx[i]<best.x || (bx[i]==best.x && yy<best.y)){ best.x=bx[i]; best.y=yy; best.inf=0; bh=hh; first=0; } }
  *h=bh; return best; }
static Pt TBp[1024]; static u64 TBu[1024];
static const u64 K1=0x9E3779B97F4A7C15ULL, K2=0xD6E8FEB86659FD93ULL, K3=0xA24BAED4963EE407ULL;
static inline int hidx(u64 x){ return (int)(((x*K1)>>40)%S); }
static inline int ehash(u64 x){ return TWIST? (int)(((x*K3)>>58)%3) : 0; }
static inline int isdp(u64 x){ return ((x*K2)>>(64-DB))==0; }
// plain successor of canonical point X with index j (point only); returns inf flag via Y.inf
static Pt stepP(Pt X,int j,u64 *h,int *e){ int ee=ehash(X.x); Pt Z=X; if(ee==1) Z.x=mm(X.x,beta); else if(ee==2) Z.x=mm(mm(X.x,beta),beta);
  *e=ee; Pt Y=padd(Z,TBp[j]); if(Y.inf) return Y; return canon(Y,h); }
static u64 nlook=0, nesc=0;
static int choose_index(Pt X){ int j=hidx(X.x); if(LMAX==0) return j;
  Pt Y=X; u64 h; int e; u64 maxo=0; int jj=j;
  for(int k=1;k<=LMAX;k++){ Y=stepP(Y,jj,&h,&e); nlook++; if(Y.inf) return j;
    if(Y.x==X.x){ if(X.x>maxo){ nesc++; return (j+1)%S; } return j; }
    if(Y.x>maxo) maxo=Y.x; jj=hidx(Y.x); }
  return j; }
typedef struct { u64 key,a,b; } Rec;
static Rec *H; static u64 HS=1<<20, ndp;
static long hfind(u64 x){ u64 h=((x*K1)>>22)&(HS-1); while(H[h].key){ if(H[h].key==x+1) return (long)h; h=(h+1)&(HS-1);} return -(long)h-1; }
static Pt PP,QQ; static u64 nsol;
static u64 st_starts, st_cap, st_waste, st_trn, st_trs, st_trmax, st_samp, st_cyc[8], st_fruit, st_coll, st_ops;
static u64 st_trq_hi, st_trq_lo; // sum of squares
static int found; static u64 rec_n;
static int dp_process(u64 x,u64 a,u64 b){ long f=hfind(x);
  if(f<0){ u64 h=(u64)(-f-1); H[h].key=x+1; H[h].a=a; H[h].b=b; ndp++; return 0; }
  Rec *o=&H[f]; st_coll++;
  if(o->b==b){ st_fruit++; return 0; }
  u64 db=(o->b+r-b)%r, da=(a+r-o->a)%r; rec_n=mr(da,invm(db,r)); found=1; return 1; }
static u64 walk(){ u64 a=1+rng()%(r-1), b=1+rng()%(r-1); st_starts++;
  Pt X=padd(pmul(a,PP),pmul(b,QQ)); u64 h; if(X.inf) return 0; X=canon(X,&h); a=mr(a,h); b=mr(b,h);
  u64 st=0, lim=(u64)CAPF<<DB;
  for(;;){ if(isdp(X.x)){ st_trn++; st_trs+=st; if(st>st_trmax) st_trmax=st; st_trq_lo+=st*st; dp_process(X.x,a,b); return st; }
    if(st>=lim){ st_cap++; st_waste+=st; return st; }
    if((st&7)==0){ // sampled raw (escape-free) cycle spectrum of the plain map from X
      Pt Y=X; int L=0; u64 hh; int e; st_samp++;
      for(int k=1;k<=6;k++){ Y=stepP(Y,hidx(Y.x),&hh,&e); if(Y.inf) break; if(Y.x==X.x){ L=k; break; } }
      st_cyc[L]++; }
    int j=choose_index(X); int e; Pt Y=stepP(X,j,&h,&e); st++; if(Y.inf){ st_waste+=st; return st; }
    // scalar bookkeeping: phi^e multiplies (a,b) by lam^e, then jump adds u_j to a, then canon unit h
    if(e==1){ a=mr(a,lam); b=mr(b,lam);} else if(e==2){ a=mr(a,lam2); b=mr(b,lam2);} 
    a=(a+TBu[j])%r; a=mr(a,h); b=mr(b,h); X=Y; } }
int main(int argc,char**argv){
  p=strtoull(argv[1],0,10); r=strtoull(argv[2],0,10); beta=strtoull(argv[3],0,10); lam=strtoull(argv[4],0,10);
  PP.x=strtoull(argv[5],0,10); PP.y=strtoull(argv[6],0,10); PP.inf=0; V=atoi(argv[8]); VOUT=V;  int ns=atoi(argv[9]); u64 seed=strtoull(argv[10],0,10); S=atoi(argv[11]);
  { static const int g6t[10]={0,0,1,1,1,1,0,1,0,0}, lmt[10]={0,2,0,4,6,4,0,0,4,6}, twt[10]={0,0,0,0,0,1,0,0,0,0}, capt[10]={20,20,20,20,20,20,4,4,20,20};
    G6=g6t[VOUT]; LMAX=lmt[VOUT]; TWIST=twt[VOUT]; CAPF=capt[VOUT]; }
  rs[0]=seed*0x9E3779B97F4A7C15ULL+1; rs[1]=seed^0xD1B54A32D192ED03ULL; for(int i=0;i<20;i++)rng();
  lam2=mr(lam,lam); beta2=mm(beta,beta);
  double N=(double)r/(G6?6.0:2.0); DB=(int)floor(log2(0.05*sqrt(N))+0.5); if(argc>12) DB+=atoi(argv[12]); if(DB<2) DB=2;
  H=malloc(sizeof(Rec)*HS);
  for(int s=0;s<ns;s++){
    for(int j=0;j<S;j++){ TBu[j]=1+rng()%(r-1); TBp[j]=pmul(TBu[j],PP); }
    u64 n=1+rng()%(r-1); QQ=pmul(n,PP);
    memset(H,0,sizeof(Rec)*HS); ndp=0; nlook=0; nesc=0; found=0;
    st_starts=st_cap=st_waste=st_trn=st_trs=st_trmax=st_samp=st_fruit=st_coll=st_trq_lo=0; memset(st_cyc,0,sizeof st_cyc);
    u64 ops=0, capops=(u64)(300.0*sqrt(N)+5000); int cens=0;
    while(!found){ ops+=walk(); if(ops>capops){ cens=1; break; } if(ndp>HS/2){ cens=2; break; } }
    int ver=0; if(found){ Pt C=pmul(rec_n,PP); ver=(!C.inf&&C.x==QQ.x&&C.y==QQ.y); }
    printf("{\"v\":%d,\"n\":%llu,\"Qx\":%llu,\"Qy\":%llu,\"rec\":%llu,\"ver\":%d,\"cens\":%d,\"ops\":%llu,\"look\":%llu,\"esc\":%llu,\"dps\":%llu,\"starts\":%llu,\"cap\":%llu,\"waste\":%llu,\"trn\":%llu,\"trs\":%llu,\"trq\":%llu,\"trmax\":%llu,\"coll\":%llu,\"fruit\":%llu,\"samp\":%llu,\"cyc\":[%llu,%llu,%llu,%llu,%llu,%llu,%llu],\"db\":%d}\n",
      VOUT,(unsigned long long)n,(unsigned long long)QQ.x,(unsigned long long)QQ.y,(unsigned long long)(found?rec_n:0),ver,cens,(unsigned long long)ops,(unsigned long long)nlook,(unsigned long long)nesc,(unsigned long long)ndp,(unsigned long long)st_starts,(unsigned long long)st_cap,(unsigned long long)st_waste,(unsigned long long)st_trn,(unsigned long long)st_trs,(unsigned long long)st_trq_lo,(unsigned long long)st_trmax,(unsigned long long)st_coll,(unsigned long long)st_fruit,(unsigned long long)st_samp,
      (unsigned long long)st_cyc[0],(unsigned long long)st_cyc[1],(unsigned long long)st_cyc[2],(unsigned long long)st_cyc[3],(unsigned long long)st_cyc[4],(unsigned long long)st_cyc[5],(unsigned long long)st_cyc[6],DB);
    fflush(stdout); }
  return 0; }
