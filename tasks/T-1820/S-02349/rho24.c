// T-1487: DP rho on G6 classes (j=0 curve y^2=x^3+b, phi(x,y)=(beta x,y)=[lam]) with four fruitless-cycle rules.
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
static u64 OPS=0;
static pt padd(pt A,pt C){
  if(A.inf)return C; if(C.inf)return A;
  OPS++;
  u64 l;
  if(A.x==C.x){ if(ad(A.y,C.y)==0)return INF; u64 x2=mm(A.x,A.x);u64 n=ad(ad(ad(x2,x2),x2),A_); l=mm(n,minv(ad(A.y,A.y))); }
  else l=mm(sb(C.y,A.y),minv(sb(C.x,A.x)));
  u64 x3=sb(sb(mm(l,l),A.x),C.x); u64 y3=sb(mm(l,sb(A.x,x3)),A.y);
  pt R={x3,y3,0};return R;
}
static pt pmul(u64 k,pt P){pt R=INF;while(k){if(k&1)R=padd(R,P);P=padd(P,P);k>>=1;}return R;}
static u64 rng_s;
static u64 rnd(void){rng_s^=rng_s<<13;rng_s^=rng_s>>7;rng_s^=rng_s<<17;return rng_s;}
#ifndef W
#define W 16
#endif
#ifndef CAPX
#define CAPX 8.0
#endif
#include <time.h>
static pt combP[6][256],combQ[6][256];
static void build_comb(pt (*cb)[256],pt base){pt bs=base;for(int i=0;i<6;i++){cb[i][0]=INF;for(int d=1;d<256;d++)cb[i][d]=padd(cb[i][d-1],bs);for(int k=0;k<8;k++)bs=padd(bs,bs);}}
static pt comb_mul(pt (*cb)[256],u64 a){pt R=INF;for(int i=0;i<6;i++){int d=(a>>(8*i))&255;if(d)R=padd(R,cb[i][d]);}return R;}
static u64 sm_s;static u64 splitmix(void){u64 z=(sm_s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline u64 canon_y(u64 y,int*flip){u64 ny=y?p-y:0;if(ny<y){*flip=1;return ny;}*flip=0;return y;}
typedef struct{u64 x,y,a,b;}ent;

static int RULE=0,LOGJ=8,PB=40;static u64 hL[256],hH[256];
static u64 betaM,lam1,lam2,nl1,nl2,nm1; static int plain=0;
// canonical representative of the G6 class of (x,y), scalars (a,b) tracked: image phi^i, sign flip -> scalar multiplier (+-)lam^i
static inline void canon(u64*x,u64*y,u64*a,u64*b){
  if(plain)return;
  u64 x0=*x,x1=mm(x0,betaM),x2=mm(x1,betaM);int i=0;u64 bx=x0;u64 bp=mm(x0,1),p1=mm(x1,1),p2=mm(x2,1);   // smallest plain x among the orbit
  if(p1<bp){bp=p1;bx=x1;i=1;} if(p2<bp){bp=p2;bx=x2;i=2;}
  int f=0;u64 ny=*y?p-*y:0;if(ny<*y){*y=ny;f=1;}
  *x=bx;
  u64 u=0;int need=1;
  if(i==0&&!f)need=0; else if(i==0)u=nm1; else if(i==1)u=f?nl1:lam1; else u=f?nl2:lam2;
  if(need){*a=mulr(*a,u);*b=mulr(*b,u);}
}
typedef struct{u64 x,y,a,b;}st;
#define HD 12
static inline u64 ukey(u64 xm){u64 u=mm(mm(xm,xm),xm);return mm(u,1);}   // plain value of x^3 mod p, invariant on the orbit {x, beta x, beta^2 x}
static inline u64 dpval(u64 xm){return RULE==0?mm(xm,1):ukey(xm);}
static int NJG=256;static u64*TS=0;static u64 TM=0;static int TN=0;
static inline int trapq(u64 k){u64 h=(k*0x9E3779B97F4A7C15ULL>>20)&TM;while(TS[h]){if(TS[h]==k)return 1;h=(h+1)&TM;}return 0;}
static inline unsigned jsel(u64 xm){const u64 C=0x9E3779B97F4A7C15ULL;
  switch(RULE){case 0:{u64 xp=mm(xm,1);return (unsigned)((((xp*C)>>32)*(u64)NJG)>>32);}case 1:return (unsigned)((ukey(xm)*C)>>(64-LOGJ));default:return (unsigned)(ukey(xm)&((1u<<LOGJ)-1));}}
// usage (T-1540, plain walk only): rho9 p b r Px Py beta lam trials seed dpbits NJ   (rule 0 reseed, 1 random alt jump, 2 fixed index offset, 3 double cycle minimum)
int main(int argc,char**argv){
  if(argc<14){fprintf(stderr,"usage\n");return 1;}
  p=strtoull(argv[1],0,10);u64 b_=strtoull(argv[2],0,10);r=strtoull(argv[3],0,10);
  u64 Px=strtoull(argv[4],0,10),Py=strtoull(argv[5],0,10);u64 beta=strtoull(argv[6],0,10),lam=strtoull(argv[7],0,10);
  int trials=atoi(argv[8]);u64 seed=strtoull(argv[9],0,10);int dpbits=atoi(argv[10]);int L=0;int NJ_=atoi(argv[11]);int SB=atoi(argv[12]);RULE=atoi(argv[13]);int rule=argc>17?atoi(argv[17]):1;plain=0;int CLOSED=0;int LW=argc>14?atoi(argv[14]):12;int BR=argc>15?atoi(argv[15]):0;int PL=argc>16?atoi(argv[16]):0;NJG=NJ_;if(LW>HD)LW=HD;
  u64 SJ[256];int haveJ=0;
  if(argc>19){FILE*f=fopen(argv[18],"r");for(int j=0;j<256;j++)if(fscanf(f,"%llu",&SJ[j])!=1){fprintf(stderr,"jf\n");return 9;}fclose(f);haveJ=1;
    f=fopen(argv[19],"r");u64 cnt=0,v;u64*tmp=malloc(1<<24);u64 cap=(1<<24)/8;while(fscanf(f,"%llu",&v)==1){if(cnt<cap)tmp[cnt]=v;cnt++;}fclose(f);
    u64 sz=16;while(sz<4*cnt+4)sz<<=1;TS=calloc(sz,8);TM=sz-1;TN=(int)cnt;f=fopen(argv[19],"r");while(fscanf(f,"%llu",&v)==1){u64 h=(v*0x9E3779B97F4A7C15ULL>>20)&TM;while(TS[h])h=(h+1)&TM;TS[h]=v;}fclose(f);free(tmp);}
  rng_s=seed*0x9E3779B97F4A7C15ULL+987654321ULL;for(int i=0;i<20;i++)rnd();
  u64 pi=1;for(int i=0;i<6;i++)pi*=2-p*pi;pinv=-pi;u128 R1=((u128)1<<64)%p;ONE=(u64)R1;R2=(u64)(((u128)R1*R1)%p);
  (void)b_;A_=0;pt P={tomont(Px),tomont(Py),0};u64 dpm=(1ULL<<dpbits)-1;int NJ=NJ_;LOGJ=0;while((1<<LOGJ)<NJ)LOGJ++;PB=64-__builtin_clzll(p);
  betaM=tomont(beta);lam1=lam%r;lam2=mulr(lam1,lam1);nl1=(r-lam1)%r;nl2=(r-lam2)%r;nm1=r-1;
  build_comb(combP,P);
  u64 tsz=1<<21,tmask=tsz-1;ent*tab=malloc(tsz*sizeof(ent));unsigned char*used=malloc(tsz);
  pt*Mj=malloc(NJ*sizeof(pt));u64*Mja=malloc(NJ*8),*Mjb=malloc(NJ*8);double sq=sqrt((double)r);
  for(int t=0;t<trials;t++){
    sm_s=seed*0xD1B54A32D192ED03ULL^((u64)(t+1)*0x9E3779B97F4A7C15ULL);   // instance stream: n and jump table shared by all rules
    u64 n=1+splitmix()%(r-1);pt Q=pmul(n,P);build_comb(combQ,Q);
    u64 jm=(SB&&SB<62)?((1ULL<<SB)-1):(r-1);if(jm>r-1)jm=r-1;u64 ops0=OPS;
    if(!CLOSED){for(int j=0;j<NJ;j++){Mja[j]=1+splitmix()%jm;Mjb[j]=1+splitmix()%jm;Mj[j]=padd(pmul(Mja[j],P),pmul(Mjb[j],Q));}}
    else{int NB=NJ/3;for(int j=0;j<NB;j++){Mja[j]=1+splitmix()%jm;Mjb[j]=1+splitmix()%jm;Mj[j]=padd(pmul(Mja[j],P),pmul(Mjb[j],Q));}
      for(int j=NB;j<NJ;j++){int bs=j%NB,i=j/NB;u64 mu=i==1?lam1:lam2;Mja[j]=mulr(Mja[bs],mu);Mjb[j]=mulr(Mjb[bs],mu);Mj[j]=Mj[bs];Mj[j].x=mm(Mj[bs].x,betaM);if(i==2)Mj[j].x=mm(Mj[j].x,betaM);}}
    for(int tr=0;tr<PL;tr++){int i0=3*tr,i1=3*tr+1,i2=3*tr+2;Mja[i2]=(2*r-((Mja[i0]+Mja[i1])%r))%r;Mjb[i2]=(2*r-((Mjb[i0]+Mjb[i1])%r))%r;Mj[i2]=padd(pmul(Mja[i2],P),pmul(Mjb[i2],Q));}
    if(haveJ){for(int j=0;j<NJ;j++){Mja[j]=SJ[j];Mjb[j]=0;Mj[j]=pmul(SJ[j],P);}}
    u64 preops=OPS-ops0;
    rng_s=(seed+1000003ULL*(t+1))*0x9E3779B97F4A7C15ULL+12345;for(int i=0;i<10;i++)rnd();   // walker stream: same for all rules until first rule-dependent event
    memset(used,0,tsz);u64 dpcount=0;
    pt X[W];int after[W];u64 pdpH[512],pdpT=0;memset(pdpH,0,sizeof pdpH);u64 Aa[W],Bs[W],steps[W];u64 bx[W],bnext[W];st hist[W][HD];int hn[W];int ovr[W];u64 lastesc[W];
    u64 rdr=0;u64 longcyc=0,restarts=0,cycev[HD+1],retrap=0,dbl=0;memset(cycev,0,sizeof cycev);
    u64 maxlen=40ULL<<dpbits;u64 round=0,adds=0,aborts=0,useless=0,ab0=0;int solved=0;u64 nfound=0;
    struct timespec t0,t1;clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t0);
    #define RESTART(i) { restarts++;Aa[i]=1+rnd()%(r-1);Bs[i]=1+rnd()%(r-1);X[i]=padd(comb_mul(combP,Aa[i]),comb_mul(combQ,Bs[i]));canon(&X[i].x,&X[i].y,&Aa[i],&Bs[i]);steps[i]=0;hn[i]=0;ovr[i]=-1;lastesc[i]=0;after[i]=0;bx[i]=X[i].x;bnext[i]=1; }
    for(int i=0;i<W;i++)RESTART(i);
    u64 num[W],prefix[W+1];
    double capx=getenv("CAPX")?atof(getenv("CAPX")):30.0;while(!solved&&adds+11*restarts<(u64)(capx*sq)){
      unsigned j[W];int need[W];prefix[0]=ONE;
      for(int i=0;i<W;i++){j[i]=ovr[i]>=0?(unsigned)ovr[i]:jsel(X[i].x);if(after[i]){after[i]=0;pdpT++;pdpH[j[i]]++;}u64 dx=sb(Mj[j[i]].x,X[i].x);if(dx==0||X[i].inf){need[i]=0;num[i]=ONE;}else{need[i]=1;num[i]=dx;}prefix[i+1]=mm(prefix[i],num[i]);}
      u64 invall=minv(prefix[W]);
      for(int i=W-1;i>=0;i--){
        u64 invdx=mm(invall,prefix[i]);invall=mm(invall,num[i]);
        ovr[i]=-1;
        if(!need[i]){ab0++;RESTART(i);continue;}
        u64 l=mm(sb(Mj[j[i]].y,X[i].y),invdx);u64 x3=sb(sb(mm(l,l),X[i].x),Mj[j[i]].x);u64 y3=sb(mm(l,sb(X[i].x,x3)),X[i].y);
        u64 a3=Aa[i]+Mja[j[i]];if(a3>=r)a3-=r;u64 b3=Bs[i]+Mjb[j[i]];if(b3>=r)b3-=r;
        canon(&x3,&y3,&a3,&b3);
        // history of previous states (most recent first)
        memmove(&hist[i][1],&hist[i][0],(HD-1)*sizeof(st));hist[i][0]=(st){X[i].x,X[i].y,Aa[i],Bs[i]};if(hn[i]<HD)hn[i]++;
        X[i].x=x3;X[i].y=y3;Aa[i]=a3;Bs[i]=b3;steps[i]++;
        if(TN&&trapq(ukey(x3))){rdr++;RESTART(i);continue;}
        if((dpval(x3)&dpm)==0){
          dpcount++;u64 h=(x3*0x9E3779B97F4A7C15ULL>>30)&tmask;int found=0;
          while(used[h]){if(tab[h].x==x3&&tab[h].y==y3){found=1;break;}h=(h+1)&tmask;}
          if(found){
            u64 da=(tab[h].a+r-Aa[i])%r,db=(Bs[i]+r-tab[h].b)%r;
            if(db!=0){u64 cand=mulr(da,inv_plain(db,r));pt chk=pmul(cand,P);
              if(!chk.inf&&chk.x==Q.x&&chk.y==Q.y){solved=1;nfound=cand;break;}}
            useless++;RESTART(i);continue;
          } else {tab[h].x=x3;tab[h].y=y3;tab[h].a=Aa[i];tab[h].b=Bs[i];used[h]=1;if(dpcount*2>tsz){fprintf(stderr,"table full\n");return 2;}}
          after[i]=1;steps[i]=0;bx[i]=x3;bnext[i]=1;hn[i]=0;
        }
        // short fruitless cycle: current class equals the class k steps ago, k=1..4
        int k=0;for(int kk=2;kk<=LW&&kk<=hn[i];kk++){if(hist[i][kk-1].x==x3){k=kk;break;}}
        if(k){
          cycev[k]++;if(lastesc[i]&&steps[i]-lastesc[i]<=16)retrap++;
          if(rule==0){RESTART(i);continue;}
          lastesc[i]=steps[i];
          if(rule==1){ovr[i]=(int)((j[i]+1+rnd()%(NJ-1))%NJ);}
          else if(rule==2){ovr[i]=(int)((j[i]+1)%NJ);}
          else {  // double the member of the cycle with the smallest x (scalars tracked), cycle members: current state and hist[0..k-2]
            st C={x3,y3,a3,b3};for(int q=0;q<k-1;q++)if(hist[i][q].x<C.x)C=hist[i][q];
            pt Cp={C.x,C.y,0};pt Dd=padd(Cp,Cp);adds++;dbl++;
            u64 da=(2*C.a)%r,db=(2*C.b)%r;canon(&Dd.x,&Dd.y,&da,&db);
            X[i]=Dd;Aa[i]=da;Bs[i]=db;steps[i]++;}
          hn[i]=0;bx[i]=X[i].x;bnext[i]=steps[i]+1;
          continue;
        }
        if(BR&&x3==bx[i]){longcyc++;RESTART(i);continue;}   /* Brent: cycle of length > 4 */
        if(steps[i]==bnext[i]){bx[i]=x3;bnext[i]<<=1;}
        if(steps[i]>maxlen){aborts++;RESTART(i);}
      }
      adds+=W;round++;
    }
    clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t1);double ns=(t1.tv_sec-t0.tv_sec)*1e9+(t1.tv_nsec-t0.tv_nsec);
    u64 pmx=0;int pdist=0;for(int q=0;q<512;q++){if(pdpH[q]){pdist++;if(pdpH[q]>pmx)pmx=pdpH[q];}}
    pt chk=pmul(nfound,P);int ok=solved&&!chk.inf&&nfound==n;
    printf("{\"n\":%llu,\"found\":%llu,\"ok\":%d,\"adds\":%llu,\"restarts\":%llu,\"cyc\":[%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu],\"longcyc\":%llu,\"aborts\":%llu,\"retrap\":%llu,\"dbl\":%llu,\"dps\":%llu,\"useless\":%llu,\"ab0\":%llu,\"pre\":%llu,\"pdp\":%llu,\"pdpmax\":%llu,\"pdpdist\":%d,\"ns\":%.0f,\"rdr\":%llu}\n",n,nfound,ok,adds,restarts,cycev[1],cycev[2],cycev[3],cycev[4],cycev[5],cycev[6],cycev[7],cycev[8],cycev[9],cycev[10],cycev[11],cycev[12],longcyc,aborts,retrap,dbl,dpcount,useless,ab0,preops,pdpT,pmx,pdist,ns,rdr);fflush(stdout);
  }
  return 0;
}
