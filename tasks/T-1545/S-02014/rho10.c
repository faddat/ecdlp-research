// T-1545: plain r-adding DP rho (W=64 lockstep walkers, batch inversion) where a distinguished point stores (x, y, walker seed, step count)
// instead of (x, y, a, b). On a collision both trails are replayed from their seeds to recover the scalars; replay additions are counted.
// usage: rho10 p b r Px Py trials seed dpbits NJ capunits
//   capunits = 0: a walker restarts at every DP (one DP per trail); capunits = c > 0: a walker keeps walking after a DP (multi-DP trail)
//   and is restarted when its step count since the start reaches c * 2^dpbits.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef long long i64;
static u64 p,r,pinv,R2,ONE;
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
  if(A.x==C.x){ if(ad(A.y,C.y)==0)return INF; u64 x2=mm(A.x,A.x);u64 n=ad(ad(x2,x2),x2); l=mm(n,minv(ad(A.y,A.y))); }
  else l=mm(sb(C.y,A.y),minv(sb(C.x,A.x)));
  u64 x3=sb(sb(mm(l,l),A.x),C.x); u64 y3=sb(mm(l,sb(A.x,x3)),A.y);
  pt R={x3,y3,0};return R;
}
static pt pmul(u64 k,pt P){pt R=INF;while(k){if(k&1)R=padd(R,P);P=padd(P,P);k>>=1;}return R;}
#define W 64
static pt combP[6][256],combQ[6][256];
static void build_comb(pt (*cb)[256],pt base){pt bs=base;for(int i=0;i<6;i++){cb[i][0]=INF;for(int d=1;d<256;d++)cb[i][d]=padd(cb[i][d-1],bs);for(int k=0;k<8;k++)bs=padd(bs,bs);}}
static pt comb_mul(pt (*cb)[256],u64 a){pt R=INF;for(int i=0;i<6;i++){int d=(a>>(8*i))&255;if(d)R=padd(R,cb[i][d]);}return R;}
static u64 sm_s;static u64 splitmix(void){u64 z=(sm_s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline u64 mix(u64 z){z+=0x9E3779B97F4A7C15ULL;z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
typedef struct{u64 x,y,sd,st;}ent;
static int NJ;static pt*Mj;static u64*Mja,*Mjb;
static inline unsigned jidx(u64 xm){return (unsigned)((((u128)(xm*0x9E3779B97F4A7C15ULL))*(u128)NJ)>>64);}
static void start_scalars(u64 sd,u64*a,u64*b){*a=1+mix(sd^0xA5A5A5A5A5A5A5A5ULL)%(r-1);*b=1+mix(sd^0x5A5A5A5A5A5A5A5AULL)%(r-1);}
// replay a trail from its seed: returns point and scalars after `steps` steps
static int replay(u64 sd,u64 steps,pt*out,u64*a,u64*b){
  start_scalars(sd,a,b);pt X=padd(comb_mul(combP,*a),comb_mul(combQ,*b));
  for(u64 s=0;s<steps;s++){unsigned j=jidx(X.x);if(X.inf||X.x==Mj[j].x)return 0;
    u64 l=mm(sb(Mj[j].y,X.y),minv(sb(Mj[j].x,X.x)));u64 x3=sb(sb(mm(l,l),X.x),Mj[j].x);u64 y3=sb(mm(l,sb(X.x,x3)),X.y);
    X.x=x3;X.y=y3;*a+=Mja[j];if(*a>=r)*a-=r;*b+=Mjb[j];if(*b>=r)*b-=r;}
  *out=X;return 1;
}
int main(int argc,char**argv){
  if(argc<11){fprintf(stderr,"usage\n");return 1;}
  p=strtoull(argv[1],0,10);r=strtoull(argv[3],0,10);
  u64 Px=strtoull(argv[4],0,10),Py=strtoull(argv[5],0,10);
  int trials=atoi(argv[6]);u64 seed=strtoull(argv[7],0,10);int dpbits=atoi(argv[8]);NJ=atoi(argv[9]);u64 cap=strtoull(argv[10],0,10);
  u64 pi=1;for(int i=0;i<6;i++)pi*=2-p*pi;pinv=-pi;u128 R1=((u128)1<<64)%p;ONE=(u64)R1;R2=(u64)(((u128)R1*R1)%p);
  pt P={tomont(Px),tomont(Py),0};u64 dpm=(1ULL<<dpbits)-1;
  build_comb(combP,P);
  u64 tsz=1<<21,tmask=tsz-1;ent*tab=malloc(tsz*sizeof(ent));unsigned char*used=malloc(tsz);
  Mj=malloc(NJ*sizeof(pt));Mja=malloc(NJ*8);Mjb=malloc(NJ*8);double sq=sqrt((double)r);
  u64 maxlen=cap?(cap<<dpbits):(8ULL<<dpbits);
  for(int t=0;t<trials;t++){
    sm_s=seed*0xD1B54A32D192ED03ULL^((u64)(t+1)*0x9E3779B97F4A7C15ULL);
    u64 n=1+splitmix()%(r-1);pt Q=pmul(n,P);build_comb(combQ,Q);
    for(int j=0;j<NJ;j++){Mja[j]=1+splitmix()%(r-1);Mjb[j]=1+splitmix()%(r-1);Mj[j]=padd(pmul(Mja[j],P),pmul(Mjb[j],Q));}
    u64 sbase=splitmix();   // base of the walker-seed stream of this instance (seed of walker k = mix(sbase + k))
    memset(used,0,tsz);u64 dpcount=0,seedctr=0;
    pt X[W];u64 SD[W],steps[W],bx[W],bnext[W];
    u64 restarts=0,longcyc=0,aborts=0,useless=0,replays=0,repadds=0,sumst=0,maxst=0,adds=0;int solved=0;u64 nfound=0,cs1=0,cs2=0,csd1=0,csd2=0;
    #define RESTART(i) { restarts++;SD[i]=mix(sbase+(++seedctr));u64 a_,b_;start_scalars(SD[i],&a_,&b_);X[i]=padd(comb_mul(combP,a_),comb_mul(combQ,b_));steps[i]=0;bx[i]=X[i].x;bnext[i]=1; }
    for(int i=0;i<W;i++)RESTART(i);
    u64 num[W],prefix[W+1];
    while(!solved&&adds+11*restarts+repadds<(u64)(40.0*sq)){
      unsigned j[W];int need[W];prefix[0]=ONE;
      for(int i=0;i<W;i++){j[i]=jidx(X[i].x);u64 dx=sb(Mj[j[i]].x,X[i].x);if(dx==0||X[i].inf){need[i]=0;num[i]=ONE;}else{need[i]=1;num[i]=dx;}prefix[i+1]=mm(prefix[i],num[i]);}
      u64 invall=minv(prefix[W]);
      for(int i=W-1;i>=0;i--){
        u64 invdx=mm(invall,prefix[i]);invall=mm(invall,num[i]);
        if(!need[i]){aborts++;RESTART(i);continue;}
        u64 l=mm(sb(Mj[j[i]].y,X[i].y),invdx);u64 x3=sb(sb(mm(l,l),X[i].x),Mj[j[i]].x);u64 y3=sb(mm(l,sb(X[i].x,x3)),X[i].y);
        X[i].x=x3;X[i].y=y3;steps[i]++;
        if((x3&dpm)==0){
          dpcount++;u64 h=(x3*0x9E3779B97F4A7C15ULL>>30)&tmask;int found=0;
          while(used[h]){if(tab[h].x==x3&&tab[h].y==y3){found=1;break;}h=(h+1)&tmask;}
          if(found){
            if(tab[h].sd==SD[i]){useless++;}   // the same trail met itself: no replay needed, no information
            else{
              pt Y1,Y2;u64 a1,b1,a2,b2;replays++;repadds+=tab[h].st+steps[i]+22;
              int ok1=replay(tab[h].sd,tab[h].st,&Y1,&a1,&b1),ok2=replay(SD[i],steps[i],&Y2,&a2,&b2);
              if(!ok1||!ok2||Y1.x!=x3||Y2.x!=x3||Y1.y!=y3||Y2.y!=y3){fprintf(stderr,"replay mismatch\n");return 3;}
              u64 da=(a1+r-a2)%r,db=(b2+r-b1)%r;
              if(db!=0){u64 cand=mulr(da,inv_plain(db,r));pt chk=pmul(cand,P);
                if(!chk.inf&&chk.x==pmul(n,P).x&&chk.y==pmul(n,P).y){solved=1;nfound=cand;cs1=tab[h].st;cs2=steps[i];csd1=tab[h].sd;csd2=SD[i];break;}}
              useless++;
            }
          } else {tab[h].x=x3;tab[h].y=y3;tab[h].sd=SD[i];tab[h].st=steps[i];used[h]=1;sumst+=steps[i];if(steps[i]>maxst)maxst=steps[i];if(dpcount*2>tsz){fprintf(stderr,"table full\n");return 2;}}
          if(!cap){RESTART(i);continue;}
        }
        if(x3==bx[i]){longcyc++;RESTART(i);continue;}
        if(steps[i]==bnext[i]){bx[i]=x3;bnext[i]<<=1;}
        if(steps[i]>=maxlen){aborts++;RESTART(i);}
      }
      adds+=W;
    }
    pt chk=pmul(nfound,P);pt Pn=pmul(n,P);int ok=solved&&!chk.inf&&chk.x==Pn.x&&chk.y==Pn.y;
    printf("{\"n\":%llu,\"found\":%llu,\"ok\":%d,\"adds\":%llu,\"restarts\":%llu,\"dps\":%llu,\"replays\":%llu,\"repadds\":%llu,\"useless\":%llu,\"sumst\":%llu,\"maxst\":%llu,\"s1\":%llu,\"s2\":%llu,\"sd1\":%llu,\"sd2\":%llu,\"sbase\":%llu}\n",n,nfound,ok,adds,restarts,dpcount,replays,repadds,useless,sumst,maxst,cs1,cs2,csd1,csd2,sbase);fflush(stdout);
  }
  return 0;
}
