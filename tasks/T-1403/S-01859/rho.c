// T-1403: r-adding distinguished-point Pollard rho on y^2=x^3+b over F_p (p<2^62), group <P> of prime order r. Plain walk (no negation map).
// usage: rho p b r Px Py trials seed dpbits
// Per instance: n random, Q=[n]P (harness only); solver sees p,b,r,P,Q. Output one JSON line per instance.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef long long i64;
static u64 p,B,r,pinv,R2,ONE; // Montgomery, R=2^64
static inline u64 mm(u64 a,u64 b){u128 t=(u128)a*b;u64 m=(u64)t*pinv;u128 u=(t+(u128)m*p)>>64;u64 v=(u64)u;return v>=p?v-p:v;}
static inline u64 ad(u64 a,u64 b){u64 c=a+b;return c>=p?c-p:c;}
static inline u64 sb(u64 a,u64 b){return a>=b?a-b:a+p-b;}
static u64 tomont(u64 a){return mm(a%p,R2);}
static u64 frommont(u64 a){return mm(a,1);}
static u64 inv_plain(u64 a,u64 m){i64 t=0,nt=1;i64 rr=(i64)m,nr=(i64)(a%m);while(nr){i64 q=rr/nr;i64 tmp=t-q*nt;t=nt;nt=tmp;tmp=rr-q*nr;rr=nr;nr=tmp;}if(t<0)t+=m;return (u64)t;}
static u64 minv(u64 a){return tomont(inv_plain(frommont(a),p));}  // inverse in Montgomery form
static u64 mulr(u64 a,u64 c){return (u64)((u128)a*c%r);}
typedef struct{u64 x,y;int inf;} pt;  // coordinates in Montgomery form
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
static u64 rng_s;
static u64 rnd(void){rng_s^=rng_s<<13;rng_s^=rng_s>>7;rng_s^=rng_s<<17;return rng_s;}
#define TS 32
#define W 64
static pt M[TS];static u64 Ma[TS],Mb[TS];
static inline unsigned hidx(u64 x){return (unsigned)((x*0x9E3779B97F4A7C15ULL)>>59);}
// visited table: key = x | (y&1)<<63 | 1<<62 marker (x<2^62)
static u64 *vt;static u64 vmask;
static inline u64 vkey(pt X){return X.x|((X.y&1)<<63)|(1ULL<<62);}
// DP table
typedef struct{u64 x,y;u64 a,b;} dprec;
static dprec *dpt;static u64 dpmask;static int dpused;
int main(int argc,char**argv){
  if(argc<9){fprintf(stderr,"usage\n");return 1;}
  p=strtoull(argv[1],0,10);B=strtoull(argv[2],0,10);r=strtoull(argv[3],0,10);
  u64 Px=strtoull(argv[4],0,10),Py=strtoull(argv[5],0,10);int trials=atoi(argv[6]);rng_s=strtoull(argv[7],0,10)*0x9E3779B97F4A7C15ULL+12345;int dpbits=atoi(argv[8]);
  for(int i=0;i<20;i++)rnd();
  // Montgomery constants
  u64 pi=1;for(int i=0;i<6;i++)pi*=2-p*pi;pinv=-pi; // p*pinv=-1... mm uses m=t*pinv with pinv=-p^{-1}
  u128 R1=((u128)1<<64)%p;ONE=(u64)R1;R2=(u64)(((u128)R1*R1)%p);
  pt P={tomont(Px),tomont(Py),0};
  u64 dpmaskbits=(1ULL<<dpbits)-1;
  double sq=sqrt((double)r);
  u64 vsz=1;while(vsz<(u64)(6.0*sq))vsz<<=1; vmask=vsz-1; vt=(u64*)malloc(vsz*8);
  u64 dsz=1<<16;dpmask=dsz-1;dpt=(dprec*)malloc(dsz*sizeof(dprec));
  for(int t=0;t<trials;t++){
    u64 n=1+rnd()%(r-1);pt Q=pmul(n,P);
    // sanity of curve eq for P
    // step table
    for(int j=0;j<TS;j++){Ma[j]=1+rnd()%(r-1);Mb[j]=1+rnd()%(r-1);M[j]=padd(pmul(Ma[j],P),pmul(Mb[j],Q));}
    memset(vt,0,vsz*8);memset(dpt,0,dsz*sizeof(dprec));dpused=0;
    pt X[W];u64 A[W],Bs[W];u64 steps[W],startround[W];u64 seg0A[W],seg0B[W];
    u64 maxlen=(u64)(25.0*(double)(1ULL<<dpbits));
    #define RESTART(i) { A[i]=1+rnd()%(r-1);Bs[i]=1+rnd()%(r-1);X[i]=padd(pmul(A[i],P),pmul(Bs[i],Q));steps[i]=0; }
    for(int i=0;i<W;i++)RESTART(i);
    u64 tcoll=0;int have_coll=0;u64 round=0;u64 dpcount=0;u64 restarts_cyc=0;
    int solved=0;u64 nfound=0;u64 tdetect=0;int useless=0;u64 failsteps=0;
    pt D[W];u64 num[W],prefix[W+1];
    while(!solved && round<(u64)(40.0*sq)/W+10){
      // choose entry and dx
      unsigned j[W];
      prefix[0]=ONE;int need[W];
      for(int i=0;i<W;i++){
        j[i]=hidx(X[i].x);
        u64 dx=sb(M[j[i]].x,X[i].x);
        if(dx==0 || X[i].inf){need[i]=0;num[i]=ONE;}else{need[i]=1;num[i]=dx;}
        prefix[i+1]=mm(prefix[i],num[i]);
      }
      u64 invall=minv(prefix[W]);
      for(int i=W-1;i>=0;i--){
        u64 invdx=mm(invall,prefix[i]); invall=mm(invall,num[i]);
        if(!need[i]){ // degenerate: restart walker
          RESTART(i);continue;}
        u64 l=mm(sb(M[j[i]].y,X[i].y),invdx);
        u64 x3=sb(sb(mm(l,l),X[i].x),M[j[i]].x);u64 y3=sb(mm(l,sb(X[i].x,x3)),X[i].y);
        X[i].x=x3;X[i].y=y3;
        A[i]+=Ma[j[i]];if(A[i]>=r)A[i]-=r;Bs[i]+=Mb[j[i]];if(Bs[i]>=r)Bs[i]-=r;
        steps[i]++;
        u64 g=round*W+(u64)(W-1-i)+1;  // global step index (order within round irrelevant for statistics)
        // visited
        if(!have_coll){
          u64 k=vkey(X[i]);u64 h=(k*0x9E3779B97F4A7C15ULL>>20)&vmask;
          while(vt[h]){if(vt[h]==k){have_coll=1;tcoll=g;break;}h=(h+1)&vmask;}
          if(!have_coll)vt[h]=k;
        }
        if((X[i].x&dpmaskbits)==0){
          dpcount++;
          u64 h=(X[i].x*0x9E3779B97F4A7C15ULL>>30)&dpmask;int found=0;
          while(dpt[h].x){
            if(dpt[h].x==X[i].x){ if(dpt[h].y==X[i].y){found=1;break;} }
            h=(h+1)&dpmask;
          }
          if(found){
            // A_p + B_p n = A + B n  -> (A_p-A) = (B-B_p) n
            u64 da=(dpt[h].a+r-A[i])%r, db=(Bs[i]+r-dpt[h].b)%r;
            if(db!=0){
              u64 cand=mulr(da,inv_plain(db,r));
              pt chk=pmul(cand,P);
              if(!chk.inf&&chk.x==Q.x&&chk.y==Q.y){solved=1;nfound=cand;tdetect=g;break;}
            }
            useless++; // same trail revisit or db==0
          } else { dpt[h].x=X[i].x;dpt[h].y=X[i].y;dpt[h].a=A[i];dpt[h].b=Bs[i];dpused++; if(dpused*2>(int)dpmask){fprintf(stderr,"dp table full\n");return 2;} }
          RESTART(i);
        } else if(steps[i]>maxlen){restarts_cyc++;RESTART(i);}
      }
      round++;
    }
    pt chk=pmul(nfound,P);int ok=solved&&!chk.inf&&chk.x==Q.x&&chk.y==Q.y&&nfound==n;
    printf("{\"p\":%llu,\"b\":%llu,\"r\":%llu,\"Px\":%llu,\"Py\":%llu,\"n\":%llu,\"found\":%llu,\"ok\":%d,\"t_detect\":%llu,\"t_coll\":%llu,\"dps\":%llu,\"useless\":%d,\"cyc_restarts\":%llu,\"dpbits\":%d}\n",
      p,B,r,Px,Py,n,nfound,ok,solved?tdetect:0ULL,tcoll,dpcount,useless,restarts_cyc,dpbits);
    fflush(stdout);
  }
  return 0;
}
