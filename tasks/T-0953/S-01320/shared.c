// shared-table G6-class hit experiment on a j=0 curve y^2=x^3+b (A=0), prime order r.
// Table: disjoint plain class-walk trails (step R_j = u_j P) until Dmax distinct classes are stored (insertion order idx).
// Online: walk from Q for `budget` steps; record the minimal table index among visited classes (hit(D) <=> m < D),
// verify the recovered n by [n]P == Q, and record the capacity (distinct classes before the first self-repeat).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 p, r, beta, lam; static u64 rs[2];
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
static u64 lam2, b2; 
// canonical class representative and the multiplier h with canonical = [h] point
static Pt canon(Pt P, u64 *h){ u64 x=P.x,y=P.y; u64 bx[3]={x, mm(x,beta), mm(mm(x,beta),beta)}; u64 hs[3]={1,lam,lam2};
  Pt best; u64 bh=0; int first=1;
  for(int i=0;i<3;i++) for(int sg=0;sg<2;sg++){ u64 yy=sg? (p-y)%p : y; u64 hh=sg? (r-hs[i])%r : hs[i];
    if(first || bx[i]<best.x || (bx[i]==best.x && yy<best.y)){ best.x=bx[i]; best.y=yy; best.inf=0; bh=hh; first=0; } }
  *h=bh; return best; }
static int S; static Pt TBp[1024]; static u64 TBu[1024]; static u64 K1=0x9E3779B97F4A7C15ULL;
static inline int hidx(u64 x){ return (int)(((x*K1)>>40)%S); }
static int ESC=1;
// memoryless confluent escape: if X lies on a plain cycle of length 2..4 and has the largest x on it, use table index j+1
static int choose_index(Pt X){ int j=hidx(X.x); if(!ESC) return j;
  Pt Y=X; u64 h; u64 maxo=0;
  for(int k=1;k<=4;k++){ Y=padd(Y,TBp[hidx(Y.x)]); if(Y.inf) return j; Y=canon(Y,&h);
    if(Y.x==X.x){ return (X.x>maxo)? (j+1)%S : j; }
    if(Y.x>maxo) maxo=Y.x; }
  return j; }
// open-addressing table key=x+1 -> insertion idx and scalar
static u64 HS; static u64 *hk,*hc;
typedef uint32_t u32; static u32 *hidxv;
static void tins(u64 x,u64 c,u32 idx){ u64 h=(x*K1)>>20; h&=HS-1; while(hk[h]) h=(h+1)&(HS-1); hk[h]=x+1; hc[h]=c; hidxv[h]=idx; }
static long tfind(u64 x){ u64 h=(x*K1)>>20; h&=HS-1; while(hk[h]){ if(hk[h]==x+1) return (long)h; h=(h+1)&(HS-1);} return -1; }
int main(int argc,char**argv){
  p=strtoull(argv[1],0,10); r=strtoull(argv[2],0,10); beta=strtoull(argv[3],0,10); lam=strtoull(argv[4],0,10);
  u64 px=strtoull(argv[5],0,10), py=strtoull(argv[6],0,10); S=atoi(argv[7]); u64 seed=strtoull(argv[8],0,10);
  ESC=atoi(argv[12]); int ntr=atoi(argv[9]); u64 Dmax=strtoull(argv[10],0,10); u64 budget=strtoull(argv[11],0,10);
  rs[0]=seed*0x9E3779B97F4A7C15ULL+1; rs[1]=seed^0xD1B54A32D192ED03ULL; for(int i=0;i<20;i++)rng();
  lam2=mr(lam,lam); Pt P; P.x=px;P.y=py;P.inf=0;
  for(int j=0;j<S;j++){ TBu[j]=1+rng()%(r-1); TBp[j]=pmul(TBu[j],P); }
  HS=1; while(HS<4*Dmax) HS<<=1; hk=calloc(HS,8); hc=calloc(HS,8); hidxv=calloc(HS,4);
  // build table
  u64 D=0; long trails=0; u64 steps_b=0;
  while(D<Dmax){ trails++; u64 c0=1+rng()%(r-1); Pt X=pmul(c0,P); u64 h; X=canon(X,&h); u64 c=mr(c0,h);
    for(;;){ if(tfind(X.x)>=0) break; tins(X.x,c,(u32)D); D++; if(D>=Dmax) break;
      int j=choose_index(X); Pt Y=padd(X,TBp[j]); steps_b++; if(Y.inf) break; u64 c1=(c+TBu[j])%r; Y=canon(Y,&h); c=mr(c1,h); X=Y; } }
  fprintf(stderr,"table D=%llu trails=%ld\n",(unsigned long long)D,trails);
  // online trials
  u64 *vis=malloc(8*(1ULL<<21)); u64 *vk=calloc(1ULL<<21,8); u64 VS=1ULL<<21;
  for(int tr=0; tr<ntr; tr++){
    u64 n=1+rng()%(r-1); Pt Q=pmul(n,P); u64 a=0,b=1; // point = (a + b n) P
    Pt X=Q; u64 h; X=canon(X,&h); b=mr(b,h); a=mr(a,h);
    memset(vk,0,8*VS); long cap=-1; long best=-1; u64 bestn=0; int ver=0;
    for(u64 st=0; st<budget; st++){
      // capacity: first self-repeat
      u64 hh=(X.x*K1>>30)&(VS-1); int rep=0; while(vk[hh]){ if(vk[hh]==X.x+1){rep=1;break;} hh=(hh+1)&(VS-1);} if(!rep) vk[hh]=X.x+1; else if(cap<0) cap=st;
      long f=tfind(X.x);
      if(f>=0 && (best<0 || (long)hidxv[f]<best)){ best=hidxv[f]; u64 c=hc[f]; // a + b n = c  ->  n = (c - a)/b
        bestn=mr((c+r-a)%r, invm(b,r)); }
      int j=choose_index(X); Pt Y=padd(X,TBp[j]); if(Y.inf) break; a=(a+TBu[j])%r; Y=canon(Y,&h); a=mr(a,h); b=mr(b,h); X=Y; }
    if(cap<0) cap=budget;
    if(best>=0){ Pt C=pmul(bestn,P); ver=(!C.inf && C.x==Q.x && C.y==Q.y); }
    printf("{\"m\":%ld,\"ver\":%d,\"cap\":%ld,\"n\":%llu,\"rec\":%llu}\n",best,ver,cap,(unsigned long long)n,(unsigned long long)bestn);
  }
  return 0; }
