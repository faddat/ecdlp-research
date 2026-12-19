/* nwspec.c — g07 cycle-spectrum engine for T-1797 (lag 2..10 fold-parity rates).
   Negation walk (A = 2, canonical lower-y representative) on y^2 = x^3 + a*x + b over F_p,
   prime order r. Random jump table (J entries [a_i]P + [b_i]Q). Restart on ANY canonical-x
   repeat with lag <= 10 (shortest lag counted, history cleared on restart).
   Eligible steps for lag k = steps where the walker has >= k-1 history states.
   16 lockstep walkers, Montgomery arithmetic, batch inversion.
   usage: nwspec p a b r Px Py Qx Qy J seed maxadds
   output: adds ev2..ev10 el2..el10 restarts
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static u64 P_, PINV, R1, R2, A_M;
static inline u64 redc(u128 T){ u64 m=(u64)T*PINV; u128 t=(T+(u128)m*P_)>>64; u64 r=(u64)t; return r>=P_?r-P_:r; }
static inline u64 mm(u64 a,u64 b){ return redc((u128)a*b); }
static inline u64 ad(u64 a,u64 b){ u64 s=a+b; return s>=P_?s-P_:s; }
static inline u64 sb(u64 a,u64 b){ return a>=b?a-b:a+P_-b; }
static u64 mpow(u64 a,u64 e){ u64 r=R1; while(e){ if(e&1) r=mm(r,a); a=mm(a,a); e>>=1; } return r; }
static inline u64 minv(u64 a){ return mpow(a,P_-2); }
static inline u64 tom(u64 a){ return mm(a,R2); }

static u64 rs[4];
static inline u64 rotl(u64 x,int k){ return (x<<k)|(x>>(64-k)); }
static u64 rnd(void){ u64 r=rotl(rs[1]*5,7)*9, t=rs[1]<<17; rs[2]^=rs[0]; rs[3]^=rs[1]; rs[1]^=rs[2]; rs[0]^=rs[3]; rs[2]^=t; rs[3]=rotl(rs[3],45); return r; }
static void seedr(u64 s){ for(int i=0;i<4;i++){ s+=0x9E3779B97F4A7C15ULL; u64 z=s; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; rs[i]=z^(z>>31);} }

typedef struct { u64 x,y; int inf; } Pt;
static u64 nadd;
static Pt padd(Pt A,Pt B){
  nadd++;
  if(A.inf) return B; if(B.inf) return A;
  u64 l;
  if(A.x==B.x){
    if(ad(A.y,B.y)==0){ Pt O={0,0,1}; return O; }
    u64 x2=mm(A.x,A.x); u64 num=ad(ad(ad(x2,x2),x2),A_M); l=mm(num,minv(ad(A.y,A.y)));
  } else l=mm(sb(B.y,A.y),minv(sb(B.x,A.x)));
  Pt C; C.inf=0; C.x=sb(sb(mm(l,l),A.x),B.x); C.y=sb(mm(l,sb(A.x,C.x)),A.y); return C;
}
static Pt pmul(u64 k,Pt P){ Pt R={0,0,1}; while(k){ if(k&1) R=padd(R,P); P=padd(P,P); k>>=1; } return R; }

#define W 16
#define HMAX 10
static int NJ;
static Pt *S; static u64 *SA,*SB;
static Pt PP,QQ;
static u64 R_;
static inline u64 rndr(void){ return rnd()%R_; }

static inline u64 mm1(u64 a){ return mm(a,1); }
static inline void canon(u64 *x,u64 *y,u64 *a,u64 *b){
  u64 yt = mm1(*y);
  if(2*yt > P_){ *y = P_ - *y; *a = *a ? R_-*a : 0; *b = *b ? R_-*b : 0; }
}
static u64 adds, ev[HMAX+1], el[HMAX+1], restarts;

static u64 evf[HMAX+1];
static void reseed(Pt *X,u64 *a,u64 *b,u64 *hist,int *hn){
  for(;;){
    u64 ra=rndr(), rb=rndr();
    Pt R=padd(pmul(ra,PP),pmul(rb,QQ));
    if(R.inf) continue;
    canon(&R.x,&R.y,&ra,&rb);
    *X=R; *a=ra; *b=rb; *hn=0; restarts++;
    (void)hist;
    return;
  }
}

static inline u64 splitmix(u64 x){
  x+=0x9E3779B97F4A7C15ULL;
  x=(x^(x>>30))*0xBF58476D1CE4E5B9ULL;
  x=(x^(x>>27))*0x94D049BB133111EBULL;
  return x^(x>>31);
}

int main(int argc,char**argv){
  if(argc<12){ fprintf(stderr,"usage: nwspec p a b r Px Py Qx Qy J seed maxadds\n"); return 2; }
  u64 p=strtoull(argv[1],0,10), ca=strtoull(argv[2],0,10), r=strtoull(argv[4],0,10);
  u64 px=strtoull(argv[5],0,10), py=strtoull(argv[6],0,10);
  u64 qx=strtoull(argv[7],0,10), qy=strtoull(argv[8],0,10);
  NJ=atoi(argv[9]); u64 seed=strtoull(argv[10],0,10), maxadds=strtoull(argv[11],0,10);
  (void)argv[3];
  P_=p; R_=r;
  u64 inv=1; for(int i=0;i<7;i++) inv*=2-P_*inv; PINV=-inv;
  R1=(u64)(((u128)1<<64)%P_); R2=(u64)(((u128)R1*R1)%P_);
  seedr(seed);
  A_M=tom(ca);
  PP=(Pt){tom(px),tom(py),0};
  QQ=(Pt){tom(qx),tom(qy),0};
  S=malloc(sizeof(Pt)*NJ); SA=malloc(8*NJ); SB=malloc(8*NJ);
  for(int j=0;j<NJ;j++){
    for(;;){
      SA[j]=rndr()%R_; SB[j]=rndr()%R_;
      Pt X=padd(pmul(SA[j],PP),pmul(SB[j],QQ));
      if(X.inf) continue;
      u64 a=SA[j],b=SB[j];
      canon(&X.x,&X.y,&a,&b); SA[j]=a; SB[j]=b;
      S[j]=X; break;
    }
  }
  Pt X[W]; u64 Aa[W],Bs[W]; u64 hist[W][HMAX], ha[W][HMAX], hb[W][HMAX]; int hn[W];
  u64 *den=malloc(8*W),*pre=malloc(8*W),*iv=malloc(8*W); int *jj=malloc(sizeof(int)*W);
  for(u64 i=0;i<W;i++) reseed(&X[i],&Aa[i],&Bs[i],hist[i],&hn[i]);
  memset(ev,0,sizeof ev); memset(el,0,sizeof el);
  adds=0; restarts=0;
  while(adds<maxadds){
    for(int i=0;i<W;i++){
      u64 xo=X[i].x;
      jj[i]=(int)(splitmix(xo)&(u64)(NJ-1));
      u64 d=sb(S[jj[i]].x,X[i].x); if(d==0) d=R1;
      den[i]=d;
    }
    u64 acc=R1; for(int i=0;i<W;i++){ pre[i]=acc; acc=mm(acc,den[i]); }
    u64 ia=minv(acc);
    for(int ii=W-1;ii>=0;ii--){ iv[ii]=mm(ia,pre[ii]); ia=mm(ia,den[ii]); }
    for(int i=0;i<W;i++){
      if(adds>=maxadds) break;
      adds++;
      int j=jj[i];
      for(int k=2;k<=HMAX;k++) if(hn[i]>=k) el[k]++;
      u64 l,x3,y3;
      if(X[i].x==S[j].x){ l=1; x3=X[i].x; y3=ad(X[i].y,S[j].y); }  /* degenerate: reseed below */
      else {
        l=mm(sb(S[j].y,X[i].y),iv[i]);
        x3=sb(sb(mm(l,l),X[i].x),S[j].x); y3=sb(mm(l,sb(X[i].x,x3)),X[i].y);
      }
      u64 na=Aa[i], nb=Bs[i];
      na=ad(na,SA[j]); if(na>=R_) na-=R_;
      nb=ad(nb,SB[j]); if(nb>=R_) nb-=R_;
      if(x3==X[i].x){ reseed(&X[i],&Aa[i],&Bs[i],hist[i],&hn[i]); continue; }
      canon(&x3,&y3,&na,&nb);
      Aa[i]=na; Bs[i]=nb; X[i].x=x3; X[i].y=y3;
      /* repeat detection, shortest lag first */
      int hit=0;
      for(int k=2;k<=HMAX && k<=hn[i];k++){
        if(hist[i][k-1]==x3){ hit=k; break; }
      }
      if(hit){
        ev[hit]++;
        reseed(&X[i],&Aa[i],&Bs[i],hist[i],&hn[i]); continue;
      }
      /* shift history, append */
      for(int t=HMAX-1;t>=1;t--) hist[i][t]=hist[i][t-1];
      hist[i][0]=x3; ha[i][0]=Aa[i]; hb[i][0]=Bs[i];
      if(hn[i]<HMAX) hn[i]++;
    }
  }
  printf("%llu", (unsigned long long)adds);
  for(int k=2;k<=HMAX;k++) printf(" %llu",(unsigned long long)ev[k]);
  for(int k=2;k<=HMAX;k++) printf(" %llu",(unsigned long long)el[k]);
  printf(" %llu\n",(unsigned long long)restarts);
  return 0;
}
