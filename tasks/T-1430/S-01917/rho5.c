// T-1430: r-adding DP rho with and without the negation map (2-cycle escape), jump-table size s. Based on T-1432 engine: batch-affine DP rho (64 lockstep walkers, 32-adding plain walk) on y^2=x^3+ax+b over F_p, group <P> of prime order r (p<2^62).
// usage: rho2 p a b r Px Py trials seed dpbits
// Per solve: total additions = 64*rounds up to detection; exact collision time of the solving pair is found by replaying both trails.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef long long i64;
static u64 p,A_,B_,r,pinv,R2,ONE;
static inline u64 mm(u64 a,u64 b){u128 t=(u128)a*b;u64 m=(u64)t*pinv;u128 u=(t+(u128)m*p)>>64;u64 v=(u64)u;return v>=p?v-p:v;}
static inline u64 ad(u64 a,u64 b){u64 c=a+b;return c>=p?c-p:c;}
static inline u64 sb(u64 a,u64 b){return a>=b?a-b:a+p-b;}
static u64 tomont(u64 a){return mm(a%p,R2);}
static u64 inv_plain(u64 a,u64 m){i64 t=0,nt=1;i64 rr=(i64)m,nr=(i64)(a%m);while(nr){i64 q=rr/nr;i64 tmp=t-q*nt;t=nt;nt=tmp;tmp=rr-q*nr;rr=nr;nr=tmp;}if(t<0)t+=m;return (u64)t;}
static u64 minv(u64 a){return tomont(inv_plain(mm(a,1),p));}
static u64 mulr(u64 a,u64 c){return (u64)((u128)a*c%r);}
typedef struct{u64 x,y;int inf;} pt;
static pt INF={0,0,1};
static pt padd(pt A,pt C){
  if(A.inf)return C; if(C.inf)return A;
  u64 l;
  if(A.x==C.x){ if(ad(A.y,C.y)==0)return INF; u64 x2=mm(A.x,A.x);u64 n=ad(ad(ad(x2,x2),x2),A_); l=mm(n,minv(ad(A.y,A.y))); }
  else l=mm(sb(C.y,A.y),minv(sb(C.x,A.x)));
  u64 x3=sb(sb(mm(l,l),A.x),C.x); u64 y3=sb(mm(l,sb(A.x,x3)),A.y);
  pt R={x3,y3,0};return R;
}
static pt pmul(u64 k,pt P){pt R=INF;while(k){if(k&1)R=padd(R,P);P=padd(P,P);k>>=1;}return R;}
static u64 rng_s;
static u64 rnd(void){rng_s^=rng_s<<13;rng_s^=rng_s>>7;rng_s^=rng_s<<17;return rng_s;}
#define TS 32
#define W 64
static pt M[TS];static u64 Ma[TS],Mb[TS];
static inline unsigned hidx(u64 x){return (unsigned)((x*0x9E3779B97F4A7C15ULL)>>59);}
typedef struct{u64 x,y,a,b;u64 sx,sy,sa,sb_,sround,eround;} dprec;
static dprec *dpt;static u64 dpmask;static int dpused;
static pt stepf(pt X){unsigned j=hidx(X.x);return padd(X,M[j]);}   // replay step (affine, with inversion)
// replay: find first step index of B's trail that lies on A's trail; returns 1 and fills iA,iB
static int meet(dprec*a,dprec*b,u64*iA,u64*iB){
  u64 la=a->eround-a->sround, lb=b->eround-b->sround;
  u64 cap=1;while(cap<2*(la+2))cap<<=1;
  u64 *kx=(u64*)malloc(cap*8),*ky=(u64*)malloc(cap*8);i64 *ki=(i64*)malloc(cap*8);for(u64 i=0;i<cap;i++)ki[i]=-1;
  pt X={a->sx,a->sy,0};
  for(u64 i=0;i<=la;i++){u64 h=(X.x*0x9E3779B97F4A7C15ULL>>11)&(cap-1);while(ki[h]>=0&&!(kx[h]==X.x&&ky[h]==X.y))h=(h+1)&(cap-1);if(ki[h]<0){kx[h]=X.x;ky[h]=X.y;ki[h]=(i64)i;}if(i<la)X=stepf(X);}
  pt Y={b->sx,b->sy,0};int found=0;
  for(u64 j=0;j<=lb;j++){u64 h=(Y.x*0x9E3779B97F4A7C15ULL>>11)&(cap-1);while(ki[h]>=0){if(kx[h]==Y.x&&ky[h]==Y.y){*iA=(u64)ki[h];*iB=j;found=1;break;}h=(h+1)&(cap-1);}if(found)break;if(j<lb)Y=stepf(Y);}
  free(kx);free(ky);free(ki);return found;
}



#include <time.h>
static pt combP[6][256],combQ[6][256];
static void build_comb(pt (*cb)[256],pt base){pt bs=base;for(int i=0;i<6;i++){cb[i][0]=INF;for(int d=1;d<256;d++)cb[i][d]=padd(cb[i][d-1],bs);for(int k=0;k<8;k++)bs=padd(bs,bs);}}
static pt comb_mul(pt (*cb)[256],u64 a){pt R=INF;for(int i=0;i<6;i++){int d=(a>>(8*i))&255;if(d)R=padd(R,cb[i][d]);}return R;}
static u64 sm_s;static u64 splitmix(void){u64 z=(sm_s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline u64 canon_y(u64 y,int*flip){u64 ny=y?p-y:0;if(ny<y){*flip=1;return ny;}*flip=0;return y;}
typedef struct{u64 x,y,a,b;}ent;
// usage: rho5 p a b r Px Py trials seed dpbits sbits neg
int main(int argc,char**argv){
  if(argc<12){fprintf(stderr,"usage\n");return 1;}
  p=strtoull(argv[1],0,10);u64 a_=strtoull(argv[2],0,10);r=strtoull(argv[4],0,10);
  u64 Px=strtoull(argv[5],0,10),Py=strtoull(argv[6],0,10);int trials=atoi(argv[7]);u64 seed=strtoull(argv[8],0,10);int dpbits=atoi(argv[9]);int L=atoi(argv[10]);int neg=atoi(argv[11]);
  rng_s=seed*0x9E3779B97F4A7C15ULL+987654321ULL;for(int i=0;i<20;i++)rnd();
  u64 pi=1;for(int i=0;i<6;i++)pi*=2-p*pi;pinv=-pi;u128 R1=((u128)1<<64)%p;ONE=(u64)R1;R2=(u64)(((u128)R1*R1)%p);
  A_=tomont(a_);pt P={tomont(Px),tomont(Py),0};u64 dpm=(1ULL<<dpbits)-1;int NJ=1<<L;
  build_comb(combP,P);
  u64 tsz=1<<21,tmask=tsz-1;ent*tab=malloc(tsz*sizeof(ent));unsigned char*used=malloc(tsz);
  pt*Mj=malloc(NJ*sizeof(pt));u64*Mja=malloc(NJ*8),*Mjb=malloc(NJ*8);double sq=sqrt((double)r);
  for(int t=0;t<trials;t++){
    sm_s=seed*0xD1B54A32D192ED03ULL^((u64)(t+1)*0x9E3779B97F4A7C15ULL);   // instance stream: n and jump table (shared by plain and neg runs)
    u64 n=1+splitmix()%(r-1);pt Q=pmul(n,P);build_comb(combQ,Q);
    for(int j=0;j<NJ;j++){Mja[j]=1+splitmix()%(r-1);Mjb[j]=1+splitmix()%(r-1);Mj[j]=padd(pmul(Mja[j],P),pmul(Mjb[j],Q));}
    rng_s=(seed+1000003ULL*(t+1)+(u64)neg*77)*0x9E3779B97F4A7C15ULL+12345;for(int i=0;i<10;i++)rnd();
    memset(used,0,tsz);u64 dpcount=0;
    pt X[W];u64 Aa[W],Bs[W],steps[W];pt H1[W];int h1v[W];u64 bx[W],bnext[W];u64 longcyc=0;
    u64 maxlen=8ULL<<dpbits;u64 round=0,adds=0,cyc=0,aborts=0,useless=0;int solved=0;u64 nfound=0;
    struct timespec t0,t1;clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t0);
    #define RESTART(i) { Aa[i]=1+rnd()%(r-1);Bs[i]=1+rnd()%(r-1);X[i]=padd(comb_mul(combP,Aa[i]),comb_mul(combQ,Bs[i]));if(neg){int f;X[i].y=canon_y(X[i].y,&f);if(f){Aa[i]=(r-Aa[i])%r;Bs[i]=(r-Bs[i])%r;}}steps[i]=0;h1v[i]=0;bx[i]=X[i].x;bnext[i]=1; }
    for(int i=0;i<W;i++)RESTART(i);
    u64 num[W],prefix[W+1];int Lsh=64-L;
    while(!solved&&adds<(u64)(80.0*sq)){
      unsigned j[W];int need[W];prefix[0]=ONE;
      for(int i=0;i<W;i++){j[i]=(unsigned)((X[i].x*0x9E3779B97F4A7C15ULL)>>Lsh);u64 dx=sb(Mj[j[i]].x,X[i].x);if(dx==0||X[i].inf){need[i]=0;num[i]=ONE;}else{need[i]=1;num[i]=dx;}prefix[i+1]=mm(prefix[i],num[i]);}
      u64 invall=minv(prefix[W]);
      for(int i=W-1;i>=0;i--){
        u64 invdx=mm(invall,prefix[i]);invall=mm(invall,num[i]);
        if(!need[i]){aborts++;RESTART(i);continue;}
        u64 l=mm(sb(Mj[j[i]].y,X[i].y),invdx);u64 x3=sb(sb(mm(l,l),X[i].x),Mj[j[i]].x);u64 y3=sb(mm(l,sb(X[i].x,x3)),X[i].y);
        u64 a3=Aa[i]+Mja[j[i]];if(a3>=r)a3-=r;u64 b3=Bs[i]+Mjb[j[i]];if(b3>=r)b3-=r;
        if(neg){int f;y3=canon_y(y3,&f);if(f){a3=(r-a3)%r;b3=(r-b3)%r;}
          if(h1v[i]&&x3==H1[i].x){ // 2-cycle: X_t == X_{t-2}. Escape: double the point with the smaller x of {X_{t-1}, X_t}
            cyc++;pt C;u64 ca,cb;
            if(x3<X[i].x){C.x=x3;C.y=y3;C.inf=0;ca=a3;cb=b3;}else{C=X[i];ca=Aa[i];cb=Bs[i];}
            pt Dd=padd(C,C);adds++;
            u64 da=(2*ca)%r,db=(2*cb)%r;int f2;Dd.y=canon_y(Dd.y,&f2);if(f2){da=(r-da)%r;db=(r-db)%r;}
            X[i]=Dd;Aa[i]=da;Bs[i]=db;h1v[i]=0;steps[i]++;continue;}
          H1[i]=X[i];h1v[i]=1;}
        X[i].x=x3;X[i].y=y3;Aa[i]=a3;Bs[i]=b3;steps[i]++;
        if(x3==bx[i]&&(x3&dpm)!=0){longcyc++;RESTART(i);continue;}   /* Brent cycle detection: cycle of any length */
        if(steps[i]==bnext[i]){bx[i]=x3;bnext[i]<<=1;}
        if((x3&dpm)==0){
          dpcount++;u64 h=(x3*0x9E3779B97F4A7C15ULL>>30)&tmask;int found=0;
          while(used[h]){if(tab[h].x==x3&&tab[h].y==y3){found=1;break;}h=(h+1)&tmask;}
          if(found){
            u64 da=(tab[h].a+r-Aa[i])%r,db=(Bs[i]+r-tab[h].b)%r;
            if(db!=0){u64 cand=mulr(da,inv_plain(db,r));pt chk=pmul(cand,P);
              if(!chk.inf&&chk.x==Q.x&&chk.y==Q.y){solved=1;nfound=cand;break;}}
            useless++;
          } else {tab[h].x=x3;tab[h].y=y3;tab[h].a=Aa[i];tab[h].b=Bs[i];used[h]=1;if(dpcount*2>tsz){fprintf(stderr,"table full\n");return 2;}}
          RESTART(i);
        } else if(steps[i]>maxlen){aborts++;RESTART(i);}
      }
      adds+=W;round++;
    }
    clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t1);double ns=(t1.tv_sec-t0.tv_sec)*1e9+(t1.tv_nsec-t0.tv_nsec);
    pt chk=pmul(nfound,P);int ok=solved&&!chk.inf&&chk.x==Q.x&&chk.y==Q.y&&nfound==n;
    printf("{\"n\":%llu,\"found\":%llu,\"ok\":%d,\"adds\":%llu,\"cyc\":%llu,\"aborts\":%llu,\"longcyc\":%llu,\"dps\":%llu,\"useless\":%llu,\"ns\":%.0f}\n",n,nfound,ok,adds,cyc,aborts,longcyc,dpcount,useless,ns);fflush(stdout);
  }
  return 0;
}
