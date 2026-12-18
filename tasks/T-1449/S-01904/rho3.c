// T-1449: DP rho with time-varying / memory-capped DP density. Based on T-1432 engine: batch-affine DP rho (64 lockstep walkers, 32-adding plain walk) on y^2=x^3+ax+b over F_p, group <P> of prime order r (p<2^62).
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

// usage: rho3 p a b r Px Py trials seed mode dstart dlim step B
// mode 0: fixed d=dstart. mode 1: sparser, d=min(dstart+floor(t/(step*sqrt r)),dlim). mode 2: denser, d=max(dstart-floor(t/(step*sqrt r)),dlim).
// mode 3: memory-driven thinning: start d=dstart; when the table holds B entries and a new DP must be stored, d+=1 (capped at dlim) and entries with fewer than d trailing zero bits are dropped.
// Storage cap B (stored DPs) holds for every mode: in modes 0-2 a DP that would exceed B is not stored (still looked up); counted as dropped.
static int ctz64(u64 x){return x?__builtin_ctzll(x):64;}
int main(int argc,char**argv){
  if(argc<14){fprintf(stderr,"usage\n");return 1;}
  p=strtoull(argv[1],0,10);u64 a_=strtoull(argv[2],0,10),b_=strtoull(argv[3],0,10);r=strtoull(argv[4],0,10);
  u64 Px=strtoull(argv[5],0,10),Py=strtoull(argv[6],0,10);int trials=atoi(argv[7]);rng_s=strtoull(argv[8],0,10)*0x9E3779B97F4A7C15ULL+12345;
  int mode=atoi(argv[9]),dstart=atoi(argv[10]),dlim=atoi(argv[11]);double step=atof(argv[12]);int B=atoi(argv[13]);
  for(int i=0;i<20;i++)rnd();
  u64 pi=1;for(int i=0;i<6;i++)pi*=2-p*pi;pinv=-pi;u128 R1=((u128)1<<64)%p;ONE=(u64)R1;R2=(u64)(((u128)R1*R1)%p);
  A_=tomont(a_);(void)b_;pt P={tomont(Px),tomont(Py),0};
  u64 dsz=1;while(dsz<8ULL*(u64)B)dsz<<=1;dpmask=dsz-1;dpt=(dprec*)malloc(dsz*sizeof(dprec));double sq=sqrt((double)r);
  int dmaxall=dstart>dlim?dstart:dlim;u64 maxlen=25ULL<<dmaxall;
  for(int t=0;t<trials;t++){
    u64 n=1+rnd()%(r-1);pt Q=pmul(n,P);
    for(int j=0;j<TS;j++){Ma[j]=1+rnd()%(r-1);Mb[j]=1+rnd()%(r-1);M[j]=padd(pmul(Ma[j],P),pmul(Mb[j],Q));}
    memset(dpt,0,dsz*sizeof(dprec));dpused=0;
    pt X[W];u64 Aa[W],Bs[W],steps[W],sround[W],sx[W],sy[W],sa[W],sbb[W];
    u64 round=0,dpcount=0,useless=0,tdet=0,dropped=0,thinned=0,peak=0,sumst=0;int solved=0;u64 nfound=0;int dcur=dstart;
    #define RESTART(i) { Aa[i]=1+rnd()%(r-1);Bs[i]=1+rnd()%(r-1);X[i]=padd(pmul(Aa[i],P),pmul(Bs[i],Q));steps[i]=0;sround[i]=round;sx[i]=X[i].x;sy[i]=X[i].y;sa[i]=Aa[i];sbb[i]=Bs[i]; }
    for(int i=0;i<W;i++)RESTART(i);
    pt D[W];u64 num[W],prefix[W+1];u64 collround=0;int have=0;u64 iA_=0,iB_=0;
    while(!solved&&round<(u64)(60.0*sq)/W+100){
      if(mode==1){u64 k=(u64)((double)(round*W)/(step*sq));int d=dstart+(int)k;dcur=d>dlim?dlim:d;}
      else if(mode==2){u64 k=(u64)((double)(round*W)/(step*sq));int d=dstart-(int)k;dcur=d<dlim?dlim:d;}
      u64 dpm=(1ULL<<dcur)-1;
      unsigned j[W];int need[W];prefix[0]=ONE;
      for(int i=0;i<W;i++){j[i]=hidx(X[i].x);u64 dx=sb(M[j[i]].x,X[i].x);if(dx==0||X[i].inf){need[i]=0;num[i]=ONE;}else{need[i]=1;num[i]=dx;}prefix[i+1]=mm(prefix[i],num[i]);}
      u64 invall=minv(prefix[W]);
      for(int i=W-1;i>=0;i--){
        u64 invdx=mm(invall,prefix[i]);invall=mm(invall,num[i]);
        if(!need[i]){RESTART(i);continue;}
        u64 l=mm(sb(M[j[i]].y,X[i].y),invdx);u64 x3=sb(sb(mm(l,l),X[i].x),M[j[i]].x);u64 y3=sb(mm(l,sb(X[i].x,x3)),X[i].y);
        X[i].x=x3;X[i].y=y3;Aa[i]+=Ma[j[i]];if(Aa[i]>=r)Aa[i]-=r;Bs[i]+=Mb[j[i]];if(Bs[i]>=r)Bs[i]-=r;steps[i]++;
        if((X[i].x&dpm)==0){
          dpcount++;
          u64 h=(X[i].x*0x9E3779B97F4A7C15ULL>>30)&dpmask;int found=0;
          while(dpt[h].x){if(dpt[h].x==X[i].x&&dpt[h].y==X[i].y){found=1;break;}h=(h+1)&dpmask;}
          dprec cur={X[i].x,X[i].y,Aa[i],Bs[i],sx[i],sy[i],sa[i],sbb[i],sround[i],round+1};
          if(found){
            u64 da=(dpt[h].a+r-Aa[i])%r,db=(Bs[i]+r-dpt[h].b)%r;
            if(db!=0){u64 cand=mulr(da,inv_plain(db,r));pt chk=pmul(cand,P);
              if(!chk.inf&&chk.x==Q.x&&chk.y==Q.y){solved=1;nfound=cand;tdet=(round+1)*W;
                if(meet(&dpt[h],&cur,&iA_,&iB_)){u64 ra=dpt[h].sround+iA_,rb=cur.sround+iB_;collround=ra>rb?ra:rb;have=1;}
                break;}}
            useless++;
          } else {
            int store=1;
            if(dpused>=B){
              if(mode==3){
                while(dpused>=B&&dcur<dlim){dcur++;thinned++;
                  dprec*old=(dprec*)malloc(dsz*sizeof(dprec));memcpy(old,dpt,dsz*sizeof(dprec));memset(dpt,0,dsz*sizeof(dprec));dpused=0;
                  for(u64 q=0;q<dsz;q++)if(old[q].x&&ctz64(old[q].x)>=dcur){u64 hh=(old[q].x*0x9E3779B97F4A7C15ULL>>30)&dpmask;while(dpt[hh].x)hh=(hh+1)&dpmask;dpt[hh]=old[q];dpused++;}
                  free(old);}
                dpm=(1ULL<<dcur)-1;
                if(ctz64(cur.x)<dcur)store=0; else if(dpused>=B){store=0;dropped++;}
                if(store){h=(cur.x*0x9E3779B97F4A7C15ULL>>30)&dpmask;while(dpt[h].x)h=(h+1)&dpmask;}
              } else {store=0;dropped++;}
            }
            if(store){dpt[h]=cur;dpused++;if((u64)dpused>peak)peak=dpused;}
          }
          RESTART(i);
        } else if(steps[i]>maxlen){RESTART(i);}
      }
      sumst+=dpused;round++;
    }
    pt chk=pmul(nfound,P);int ok=solved&&!chk.inf&&chk.x==Q.x&&chk.y==Q.y&&nfound==n;
    printf("{\"n\":%llu,\"found\":%llu,\"ok\":%d,\"t_detect\":%llu,\"t_coll\":%llu,\"have_coll\":%d,\"stored\":%d,\"peak\":%llu,\"mean_stored\":%.1f,\"dps\":%llu,\"dropped\":%llu,\"thinned\":%llu,\"dfinal\":%d,\"useless\":%llu}\n",n,nfound,ok,solved?tdet:0ULL,have?collround*W:0ULL,have,dpused,peak,round?(double)sumst/round:0.0,dpcount,dropped,thinned,dcur,useless);fflush(stdout);
  }
  return 0;
}
