// T-1455: DP rho with hash-table vs batch sort-merge collision detection. Based on T-1432 engine: batch-affine DP rho (64 lockstep walkers, 32-adding plain walk) on y^2=x^3+ax+b over F_p, group <P> of prime order r (p<2^62).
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


// usage: rho4 p a b r Px Py trials seed dpbits B     (B=0: hash-table lookup per DP arrival; B>0: batch sort-merge with batch size B DPs)
static u64 cmpcount;
static int cmpx(const void*a,const void*b){cmpcount++;u64 x=((const dprec*)a)->x,y=((const dprec*)b)->x;return x<y?-1:(x>y?1:0);}
static pt combP[6][256],combQ[6][256];
static void build_comb(pt (*cb)[256],pt base){pt bs=base;for(int i=0;i<6;i++){cb[i][0]=INF;for(int d=1;d<256;d++)cb[i][d]=padd(cb[i][d-1],bs);for(int k=0;k<8;k++)bs=padd(bs,bs);}}
static pt comb_mul(pt (*cb)[256],u64 a){pt R=INF;for(int i=0;i<6;i++){int d=(a>>(8*i))&255;if(d)R=padd(R,cb[i][d]);}return R;}
static int try_pair(dprec*old,dprec*cur,pt P,pt Q,u64*nfound){
  if(old->x!=cur->x||old->y!=cur->y)return 0;
  u64 da=(old->a+r-cur->a)%r,db=(cur->b+r-old->b)%r;if(db==0)return 0;
  u64 cand=mulr(da,inv_plain(db,r));pt chk=pmul(cand,P);
  if(!chk.inf&&chk.x==Q.x&&chk.y==Q.y){*nfound=cand;return 1;}return 0;}
int main(int argc,char**argv){
  if(argc<11){fprintf(stderr,"usage\n");return 1;}
  p=strtoull(argv[1],0,10);u64 a_=strtoull(argv[2],0,10),b_=strtoull(argv[3],0,10);r=strtoull(argv[4],0,10);
  u64 Px=strtoull(argv[5],0,10),Py=strtoull(argv[6],0,10);int trials=atoi(argv[7]);rng_s=strtoull(argv[8],0,10)*0x9E3779B97F4A7C15ULL+12345;
  int dpbits=atoi(argv[9]);int Bsz=atoi(argv[10]);
  for(int i=0;i<20;i++)rnd();
  u64 pi=1;for(int i=0;i<6;i++)pi*=2-p*pi;pinv=-pi;u128 R1=((u128)1<<64)%p;ONE=(u64)R1;R2=(u64)(((u128)R1*R1)%p);
  A_=tomont(a_);(void)b_;pt P={tomont(Px),tomont(Py),0};u64 dpm=(1ULL<<dpbits)-1;
  build_comb(combP,P);
  u64 dsz=1<<20;dpmask=dsz-1;dpt=(dprec*)malloc(dsz*sizeof(dprec));double sq=sqrt((double)r);
  size_t tcap=1<<16,ntab=0;dprec*tab=malloc(tcap*sizeof(dprec)),*tmp=NULL;size_t tmpcap=0;dprec*buf=malloc((Bsz?Bsz:1)*sizeof(dprec));
  for(int t=0;t<trials;t++){
    u64 n=1+rnd()%(r-1);pt Q=pmul(n,P);build_comb(combQ,Q);
    for(int j=0;j<TS;j++){Ma[j]=1+rnd()%(r-1);Mb[j]=1+rnd()%(r-1);M[j]=padd(pmul(Ma[j],P),pmul(Mb[j],Q));}
    if(!Bsz)memset(dpt,0,dsz*sizeof(dprec));dpused=0;ntab=0;int nb=0;cmpcount=0;
    pt X[W];u64 Aa[W],Bs[W],steps[W],sround[W],sx[W],sy[W],sa[W],sbb[W];
    u64 maxlen=25ULL<<dpbits;u64 round=0,dpcount=0,useless=0,tdet=0,peak=0,probes=0,flushes=0,sortc=0,mergec=0,bsc=0;int solved=0;u64 nfound=0;
    #define RESTART(i) { Aa[i]=1+rnd()%(r-1);Bs[i]=1+rnd()%(r-1);X[i]=padd(comb_mul(combP,Aa[i]),comb_mul(combQ,Bs[i]));steps[i]=0;sround[i]=round;sx[i]=X[i].x;sy[i]=X[i].y;sa[i]=Aa[i];sbb[i]=Bs[i]; }
    for(int i=0;i<W;i++)RESTART(i);
    u64 num[W],prefix[W+1];u64 collround=0;int have=0;u64 iA_=0,iB_=0;dprec solA,solB;
    while(!solved&&round<(u64)(60.0*sq)/W+100){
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
          dprec cur={X[i].x,X[i].y,Aa[i],Bs[i],sx[i],sy[i],sa[i],sbb[i],sround[i],round+1};
          if(!Bsz){
            u64 h=(X[i].x*0x9E3779B97F4A7C15ULL>>30)&dpmask;int found=0;probes++;
            while(dpt[h].x){if(dpt[h].x==X[i].x&&dpt[h].y==X[i].y){found=1;break;}h=(h+1)&dpmask;probes++;}
            if(found){ if(try_pair(&dpt[h],&cur,P,Q,&nfound)){solved=1;tdet=(round+1)*W;solA=dpt[h];solB=cur;break;} useless++; }
            else{dpt[h]=cur;dpused++;if((u64)dpused>peak)peak=dpused;if(dpused*2>(int)dpmask){fprintf(stderr,"dp table full\n");return 2;}}
          } else {
            buf[nb++]=cur;
            if(nb==Bsz){
              flushes++;u64 c0=cmpcount;qsort(buf,nb,sizeof(dprec),cmpx);sortc+=cmpcount-c0;
              if(ntab+nb>tmpcap){tmpcap=(ntab+nb)*2;tmp=realloc(tmp,tmpcap*sizeof(dprec));}
              size_t a=0,b=0,o=0;int hit=0;
              // collisions inside the batch (adjacent equal keys after sort)
              for(int q=1;q<nb&&!hit;q++){mergec++;if(buf[q].x==buf[q-1].x&&try_pair(&buf[q-1],&buf[q],P,Q,&nfound)){hit=1;solA=buf[q-1];solB=buf[q];}}
              // merge-join with the stored sorted table
              while(a<ntab&&b<(size_t)nb){mergec++;
                if(tab[a].x<buf[b].x)tmp[o++]=tab[a++];
                else if(tab[a].x>buf[b].x)tmp[o++]=buf[b++];
                else{ if(!hit&&try_pair(&tab[a],&buf[b],P,Q,&nfound)){hit=1;solA=tab[a];solB=buf[b];} if(!hit)useless++; tmp[o++]=tab[a++]; b++; }
              }
              while(a<ntab)tmp[o++]=tab[a++];while(b<(size_t)nb)tmp[o++]=buf[b++];
              bsc+=(u64)nb*(u64)(ntab?(64-__builtin_clzll((u64)ntab)):1);
              if(o>tcap){tcap=o*2;tab=realloc(tab,tcap*sizeof(dprec));}
              memcpy(tab,tmp,o*sizeof(dprec));ntab=o;nb=0;
              if(hit){solved=1;tdet=(round+1)*W;break;}
            }
            if(ntab+nb>peak)peak=ntab+nb;
          }
          RESTART(i);
        } else if(steps[i]>maxlen){RESTART(i);}
      }
      round++;
    }
    if(solved&&meet(&solA,&solB,&iA_,&iB_)){u64 ra=solA.sround+iA_,rb=solB.sround+iB_;collround=ra>rb?ra:rb;have=1;}
    pt chk=pmul(nfound,P);int ok=solved&&!chk.inf&&chk.x==Q.x&&chk.y==Q.y&&nfound==n;
    printf("{\"n\":%llu,\"found\":%llu,\"ok\":%d,\"t_detect\":%llu,\"t_pair\":%llu,\"t_coll\":%llu,\"have_coll\":%d,\"dps\":%llu,\"peak\":%llu,\"flushes\":%llu,\"sort_cmp\":%llu,\"merge_cmp\":%llu,\"bs_cmp\":%llu,\"probes\":%llu,\"useless\":%llu}\n",n,nfound,ok,solved?tdet:0ULL,solved?(solA.eround>solB.eround?solA.eround:solB.eround)*W:0ULL,have?collround*W:0ULL,have,dpcount,peak,flushes,sortc,mergec,bsc,probes,useless);fflush(stdout);
  }
  return 0;
}
