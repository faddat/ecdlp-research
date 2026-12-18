// T-1472: DP rho with checkpoint/restart under a Poisson crash process. Based on T-1432 engine: batch-affine DP rho (64 lockstep walkers, 32-adding plain walk) on y^2=x^3+ax+b over F_p, group <P> of prime order r (p<2^62).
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

// usage: rho6 p a b r Px Py trials seed dpbits ckpt mtbc
//   ckpt: checkpoint interval in additions (0 = no checkpoints); mtbc: mean additions between crashes (0 = no crashes)
// Crash model: crashes form a Poisson process in the addition count (exponential gaps, mean mtbc, a stream independent of the walk).
// A crash loses the DP table back to the last checkpoint (the table is append-only, so a checkpoint is the record count) and restarts all walkers.
typedef struct{u64 x,y,a,b;}rec;
static u64 usm;static double urand(void){u64 z=(usm+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;z^=z>>31;return ((z>>11)+0.5)/9007199254740992.0;}
int main(int argc,char**argv){
  if(argc<12){fprintf(stderr,"usage\n");return 1;}
  p=strtoull(argv[1],0,10);u64 a_=strtoull(argv[2],0,10);r=strtoull(argv[4],0,10);
  u64 Px=strtoull(argv[5],0,10),Py=strtoull(argv[6],0,10);int trials=atoi(argv[7]);u64 seed=strtoull(argv[8],0,10);int dpbits=atoi(argv[9]);
  u64 ckpt=strtoull(argv[10],0,10);double mtbc=atof(argv[11]);
  u64 pi=1;for(int i=0;i<6;i++)pi*=2-p*pi;pinv=-pi;u128 R1=((u128)1<<64)%p;ONE=(u64)R1;R2=(u64)(((u128)R1*R1)%p);
  A_=tomont(a_);pt P={tomont(Px),tomont(Py),0};u64 dpm=(1ULL<<dpbits)-1;const int NJ=32;
  build_comb(combP,P);
  u64 tsz=1<<21,tmask=tsz-1;rec*recs=malloc(tsz/2*sizeof(rec));int*idx=malloc(tsz*sizeof(int));
  pt Mj[32];u64 Mja[32],Mjb[32];double sq=sqrt((double)r);
  for(int t=0;t<trials;t++){
    sm_s=seed*0xD1B54A32D192ED03ULL^((u64)(t+1)*0x9E3779B97F4A7C15ULL);
    u64 n=1+splitmix()%(r-1);pt Q=pmul(n,P);build_comb(combQ,Q);
    for(int j=0;j<NJ;j++){Mja[j]=1+splitmix()%(r-1);Mjb[j]=1+splitmix()%(r-1);Mj[j]=padd(pmul(Mja[j],P),pmul(Mjb[j],Q));}
    rng_s=(seed+1000003ULL*(t+1))*0x9E3779B97F4A7C15ULL+12345;for(int i=0;i<10;i++)rnd();
    usm=seed*0x2545F4914F6CDD1DULL+(u64)(t+1)*0x9E3779B97F4A7C15ULL+99;
    double nextcrash=mtbc>0?-mtbc*log(urand()):1e300;u64 nextck=ckpt?ckpt:~0ULL;
    long cnt=0,ckcnt=0;memset(idx,-1,tsz*sizeof(int));
    pt X[W];u64 Aa[W],Bs[W],steps[W];u64 maxlen=25ULL<<dpbits;
    u64 adds=0,crashes=0,ckpts=0,sumck=0,dpcount=0,lostdp=0;int solved=0;u64 nfound=0;
    #define RESTART(i) { Aa[i]=1+rnd()%(r-1);Bs[i]=1+rnd()%(r-1);X[i]=padd(comb_mul(combP,Aa[i]),comb_mul(combQ,Bs[i]));steps[i]=0; }
    for(int i=0;i<W;i++)RESTART(i);
    u64 num[W],prefix[W+1];
    while(!solved&&adds<(u64)(300.0*sq)){
      unsigned j[W];int need[W];prefix[0]=ONE;
      for(int i=0;i<W;i++){j[i]=hidx(X[i].x);u64 dx=sb(Mj[j[i]].x,X[i].x);if(dx==0||X[i].inf){need[i]=0;num[i]=ONE;}else{need[i]=1;num[i]=dx;}prefix[i+1]=mm(prefix[i],num[i]);}
      u64 invall=minv(prefix[W]);
      for(int i=W-1;i>=0;i--){
        u64 invdx=mm(invall,prefix[i]);invall=mm(invall,num[i]);
        if(!need[i]){RESTART(i);continue;}
        u64 l=mm(sb(Mj[j[i]].y,X[i].y),invdx);u64 x3=sb(sb(mm(l,l),X[i].x),Mj[j[i]].x);u64 y3=sb(mm(l,sb(X[i].x,x3)),X[i].y);
        X[i].x=x3;X[i].y=y3;Aa[i]+=Mja[j[i]];if(Aa[i]>=r)Aa[i]-=r;Bs[i]+=Mjb[j[i]];if(Bs[i]>=r)Bs[i]-=r;steps[i]++;
        if((x3&dpm)==0){
          dpcount++;u64 h=(x3*0x9E3779B97F4A7C15ULL>>30)&tmask;int found=-1;
          while(idx[h]>=0){if(recs[idx[h]].x==x3&&recs[idx[h]].y==y3){found=idx[h];break;}h=(h+1)&tmask;}
          if(found>=0){
            u64 da=(recs[found].a+r-Aa[i])%r,db=(Bs[i]+r-recs[found].b)%r;
            if(db!=0){u64 cand=mulr(da,inv_plain(db,r));pt chk=pmul(cand,P);
              if(!chk.inf&&chk.x==Q.x&&chk.y==Q.y){solved=1;nfound=cand;break;}}
          } else {recs[cnt].x=x3;recs[cnt].y=y3;recs[cnt].a=Aa[i];recs[cnt].b=Bs[i];idx[h]=(int)cnt;cnt++;}
          RESTART(i);
        } else if(steps[i]>maxlen){RESTART(i);}
      }
      adds+=W;
      if(solved)break;
      if((double)adds>=nextcrash){   // crash: lose table back to the last checkpoint, restart all walkers
        crashes++;lostdp+=cnt-ckcnt;cnt=ckcnt;memset(idx,-1,tsz*sizeof(int));
        for(long q=0;q<cnt;q++){u64 h=(recs[q].x*0x9E3779B97F4A7C15ULL>>30)&tmask;while(idx[h]>=0)h=(h+1)&tmask;idx[h]=(int)q;}
        for(int i=0;i<W;i++)RESTART(i);
        nextcrash+=-mtbc*log(urand());
      }
      if(adds>=nextck){ckpts++;ckcnt=cnt;sumck+=cnt;nextck+=ckpt;}
    }
    pt chk=pmul(nfound,P);int ok=solved&&!chk.inf&&chk.x==Q.x&&chk.y==Q.y&&nfound==n;
    printf("{\"n\":%llu,\"ok\":%d,\"adds\":%llu,\"crashes\":%llu,\"ckpts\":%llu,\"sumck\":%llu,\"stored\":%ld,\"lostdp\":%llu}\n",n,ok,adds,crashes,ckpts,sumck,cnt,lostdp);fflush(stdout);
  }
  return 0;
}
