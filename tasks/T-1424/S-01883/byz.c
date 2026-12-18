// T-1424: parallel DP rho with W workers, fraction f Byzantine, three server policies. Plain (no-negation) r-adding walk on y^2=x^3+b, prime order r.
// usage: byz p b r Px Py trials seed dpbits f policy q     policy: 0=trust-all(evict-both on failed candidate) 1=verify-every-DP 2=spot-check(q)+always confirm both records of a collision
// worker types (cyclic over the Byzantine workers): 0 random-fabricate (F1), 1 copy-fabricate/poison (F2), 2 replay (R), 3 withhold (W).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef long long i64;
static u64 p,B,r,pinv,R2,ONE;
static inline u64 mm(u64 a,u64 b){u128 t=(u128)a*b;u64 m=(u64)t*pinv;u128 u=(t+(u128)m*p)>>64;u64 v=(u64)u;return v>=p?v-p:v;}
static inline u64 ad(u64 a,u64 b){u64 c=a+b;return c>=p?c-p:c;}
static inline u64 sb(u64 a,u64 b){return a>=b?a-b:a+p-b;}
static u64 tomont(u64 a){return mm(a%p,R2);}
static u64 inv_plain(u64 a,u64 m){i64 t=0,nt=1;i64 rr=(i64)m,nr=(i64)(a%m);while(nr){i64 q=rr/nr;i64 tmp=t-q*nt;t=nt;nt=tmp;tmp=rr-q*nr;rr=nr;nr=tmp;}if(t<0)t+=m;return (u64)t;}
static u64 minv(u64 a){return tomont(inv_plain(mm(a,1),p));}
static u64 mulr(u64 a,u64 c){return (u64)((u128)a*c%r);}
typedef struct{u64 x,y;int inf;} pt;
static pt INF={0,0,1};
static u64 g_adds=0;
static pt padd(pt A,pt C){
  if(A.inf)return C; if(C.inf)return A;
  u64 l;
  if(A.x==C.x){ if(ad(A.y,C.y)==0)return INF; u64 x2=mm(A.x,A.x);u64 n=ad(ad(x2,x2),x2); l=mm(n,minv(ad(A.y,A.y))); }
  else l=mm(sb(C.y,A.y),minv(sb(C.x,A.x)));
  g_adds++;
  u64 x3=sb(sb(mm(l,l),A.x),C.x); u64 y3=sb(mm(l,sb(A.x,x3)),A.y);
  pt R={x3,y3,0};return R;
}
static pt pmul(u64 k,pt P){pt R=INF;while(k){if(k&1)R=padd(R,P);P=padd(P,P);k>>=1;}return R;}
static u64 rng_s;
static u64 rnd(void){rng_s^=rng_s<<13;rng_s^=rng_s>>7;rng_s^=rng_s<<17;return rng_s;}
static double urand(void){return (rnd()>>11)*(1.0/9007199254740992.0);}
#define TS 32
#define W 64
#define NW 12   // 4-bit windows: up to 48-bit scalars
static pt M[TS];static u64 Ma[TS],Mb[TS];
static pt TP[NW][16],TQ[NW][16];static int nwin;
static inline unsigned hidx(u64 x){return (unsigned)((x*0x9E3779B97F4A7C15ULL)>>59);}
static void build_tab(pt T[NW][16],pt base){pt b=base;for(int i=0;i<nwin;i++){T[i][0]=INF;T[i][1]=b;for(int v=2;v<16;v++)T[i][v]=padd(T[i][v-1],b);b=padd(T[i][15],b);}}
static pt feval(pt T[NW][16],u64 s){pt R=INF;for(int i=0;i<nwin;i++){int d=(int)(s&15);s>>=4;if(d)R=padd(R,T[i][d]);}return R;}
// records
typedef struct{u64 x,y,a,b;int w;int alive;} rec;
static rec *R_;static int nrec,capr;
static int *tab;static u64 tmask; // open addressing on x -> index+1
static int find_slot(u64 x,u64 y,int *found){u64 h=(x*0x9E3779B97F4A7C15ULL>>25)&tmask;while(tab[h]){rec*q=&R_[tab[h]-1];if(q->x==x&&q->y==y){*found=1;return (int)h;}h=(h+1)&tmask;}*found=0;return (int)h;}
int main(int argc,char**argv){
  if(argc<12){fprintf(stderr,"usage\n");return 1;}
  p=strtoull(argv[1],0,10);B=strtoull(argv[2],0,10);r=strtoull(argv[3],0,10);
  u64 Px=strtoull(argv[4],0,10),Py=strtoull(argv[5],0,10);int trials=atoi(argv[6]);rng_s=strtoull(argv[7],0,10)*0x9E3779B97F4A7C15ULL+12345;int dpbits=atoi(argv[8]);
  double f=atof(argv[9]);int policy=atoi(argv[10]);double q=atof(argv[11]);int bmask=argc>12?atoi(argv[12]):15;int tl[4],ntl=0;for(int k=0;k<4;k++)if(bmask>>k&1)tl[ntl++]=k;
  for(int i=0;i<20;i++)rnd();
  u64 pi=1;for(int i=0;i<6;i++)pi*=2-p*pi;pinv=-pi;u128 R1=((u128)1<<64)%p;ONE=(u64)R1;R2=(u64)(((u128)R1*R1)%p);
  pt P={tomont(Px),tomont(Py),0};u64 dpmask=(1ULL<<dpbits)-1;double theta=1.0/(double)(1ULL<<dpbits);
  int bits=0;{u64 x=r;while(x){bits++;x>>=1;}}nwin=(bits+3)/4;
  int nbyz=(int)floor(f*W+0.5);
  capr=1<<16;R_=(rec*)malloc(capr*sizeof(rec));u64 tsz=1<<18;tmask=tsz-1;tab=(int*)calloc(tsz,sizeof(int));
  for(int t=0;t<trials;t++){
    u64 n=1+rnd()%(r-1);pt Q=pmul(n,P);
    for(int j=0;j<TS;j++){Ma[j]=1+rnd()%(r-1);Mb[j]=1+rnd()%(r-1);M[j]=padd(pmul(Ma[j],P),pmul(Mb[j],Q));}
    g_adds=0;
    if(policy!=0){build_tab(TP,P);build_tab(TQ,Q);}
    u64 setup_adds=g_adds;g_adds=0;
    memset(tab,0,tsz*sizeof(int));nrec=0;
    int wtype[W];for(int i=0;i<W;i++)wtype[i]=-1;          // -1 honest
    for(int k=0;k<nbyz;k++)wtype[W-1-k]=tl[k%ntl];                 // Byzantine workers take the last slots, types cycle over the allowed types F1,F2,R,W
    int blk[W];memset(blk,0,sizeof blk);
    pt X[W];u64 A[W],Bs[W];u64 steps[W];
    u64 maxlen=(u64)(25.0*(double)(1ULL<<dpbits));
    #define RESTART(i) { A[i]=1+rnd()%(r-1);Bs[i]=1+rnd()%(r-1);X[i]=padd(pmul(A[i],P),pmul(Bs[i],Q));steps[i]=0; }
    u64 g_save=g_adds;
    for(int i=0;i<W;i++) if(wtype[i]<0||wtype[i]==3) RESTART(i);
    g_adds=g_save; // worker start-up cost not counted (as in T-1403)
    u64 walk_adds=0,round=0,vadds=0,vrecs=0,finals=0,finalfail=0,evict=0,honest_sub=0,honest_lost=0,dups=0,fcoll=0;
    u64 sub[4]={0,0,0,0},acc[4]={0,0,0,0},det[4]={0,0,0,0},stored[4]={0,0,0,0};   // by byz type: submitted (arrived), accepted at arrival, rejected by verification
    u64 wsub[W];memset(wsub,0,sizeof wsub);int wdet[W];memset(wdet,0,sizeof wdet);
    int solved=0;u64 nfound=0;int byz_black=0,honest_black=0;
    pt D[W];u64 num[W],prefix[W+1];int act[W];
    while(!solved && round<(u64)(80.0*sqrt((double)r)/16)+1000){
      // ---- walkers (honest and withholders)
      int na=0;for(int i=0;i<W;i++)if(wtype[i]<0||wtype[i]==3)act[na++]=i;
      unsigned j[W];int need[W];prefix[0]=ONE;
      for(int a=0;a<na;a++){int i=act[a];j[a]=hidx(X[i].x);u64 dx=sb(M[j[a]].x,X[i].x);if(dx==0||X[i].inf){need[a]=0;num[a]=ONE;}else{need[a]=1;num[a]=dx;}prefix[a+1]=mm(prefix[a],num[a]);}
      u64 invall=minv(prefix[na]);
      // process in reverse as in the batch inversion, but record arrival order by worker index afterwards
      struct{int i;u64 x,y,a,b;} arr[W];int narr=0;
      for(int a=na-1;a>=0;a--){int i=act[a];u64 invdx=mm(invall,prefix[a]);invall=mm(invall,num[a]);
        if(!need[a]){RESTART(i);continue;}
        u64 l=mm(sb(M[j[a]].y,X[i].y),invdx);u64 x3=sb(sb(mm(l,l),X[i].x),M[j[a]].x);u64 y3=sb(mm(l,sb(X[i].x,x3)),X[i].y);
        X[i].x=x3;X[i].y=y3;A[i]+=Ma[j[a]];if(A[i]>=r)A[i]-=r;Bs[i]+=Mb[j[a]];if(Bs[i]>=r)Bs[i]-=r;steps[i]++;walk_adds++;
        if((X[i].x&dpmask)==0){arr[narr].i=i;arr[narr].x=X[i].x;arr[narr].y=X[i].y;arr[narr].a=A[i];arr[narr].b=Bs[i];narr++;RESTART(i);}
        else if(steps[i]>maxlen){RESTART(i);}
      }
      // ---- build this round's submission list: honest DPs (sorted by worker index) + Byzantine submissions
      struct{int w;u64 x,y,a,b;int kind;} sl[2*W];int ns=0;
      for(int a=narr-1;a>=0;a--){int i=arr[a].i;if(wtype[i]==3)continue; sl[ns].w=i;sl[ns].x=arr[a].x;sl[ns].y=arr[a].y;sl[ns].a=arr[a].a;sl[ns].b=arr[a].b;sl[ns].kind=-1;ns++;}
      for(int i=0;i<W;i++){int ty=wtype[i];if(ty<0||ty==3)continue;if(urand()>=theta)continue;
        sl[ns].w=i;sl[ns].kind=ty;
        if(ty==0||(nrec==0&&ty==1)){u64 x;do{x=rnd()%p;}while(0);x&=~dpmask;sl[ns].x=x%p;sl[ns].y=rnd()%p;sl[ns].a=1+rnd()%(r-1);sl[ns].b=1+rnd()%(r-1);sl[ns].kind=0;}
        else if(nrec==0){ns--;continue;}
        else{int k=(int)(rnd()%nrec);for(int tries=0;tries<50&&!R_[k].alive;tries++)k=(int)(rnd()%nrec);
          if(!R_[k].alive){ns--;continue;}
          if(ty==1){sl[ns].x=R_[k].x;sl[ns].y=R_[k].y;sl[ns].a=1+rnd()%(r-1);sl[ns].b=1+rnd()%(r-1);}
          else{sl[ns].x=R_[k].x;sl[ns].y=R_[k].y;sl[ns].a=R_[k].a;sl[ns].b=R_[k].b;}}
        ns++;}
      // ---- server
      for(int e=0;e<ns&&!solved;e++){
        int w=sl[e].w,kind=sl[e].kind;
        if(kind>=0){sub[kind]++;wsub[w]++;} else honest_sub++;
        if(blk[w])continue;
        pt Xr={sl[e].x,sl[e].y,0};
        int dov=(policy==1)||(policy==2&&urand()<q);
        if(dov){u64 g0=g_adds;pt c=padd(feval(TP,sl[e].a),feval(TQ,sl[e].b));vadds+=g_adds-g0;vrecs++;
          int ok=!c.inf&&c.x==Xr.x&&c.y==Xr.y;
          if(!ok){ if(kind>=0)det[kind]++;blk[w]=1;if(kind>=0){byz_black++;wdet[w]=1;}else honest_black++;
            for(int k=0;k<nrec;k++)if(R_[k].alive&&R_[k].w==w)R_[k].alive=0;continue;}}
        if(kind>=0)acc[kind]++;
        int fnd;int sl_=find_slot(sl[e].x,sl[e].y,&fnd);
        if(fnd&&R_[tab[sl_]-1].alive){
          rec*o=&R_[tab[sl_]-1];
          if(o->a==sl[e].a&&o->b==sl[e].b){dups++;continue;}
          if(policy==2){ // confirmation: verify both records of the collision
            int bad_new=0,bad_old=0;
            if(!dov){u64 g0=g_adds;pt c=padd(feval(TP,sl[e].a),feval(TQ,sl[e].b));vadds+=g_adds-g0;vrecs++;bad_new=!(!c.inf&&c.x==Xr.x&&c.y==Xr.y);}
            {u64 g0=g_adds;pt c=padd(feval(TP,o->a),feval(TQ,o->b));vadds+=g_adds-g0;vrecs++;bad_old=!(!c.inf&&c.x==o->x&&c.y==o->y);}
            if(bad_new){if(kind>=0)det[kind]++;blk[w]=1;if(kind>=0){byz_black++;wdet[w]=1;}else honest_black++;for(int k=0;k<nrec;k++)if(R_[k].alive&&R_[k].w==w)R_[k].alive=0;}
            if(bad_old){int ow=o->w;blk[ow]=1;if(wtype[ow]>=0){byz_black++;wdet[ow]=1;det[wtype[ow]]++;}else honest_black++;for(int k=0;k<nrec;k++)if(R_[k].alive&&R_[k].w==ow)R_[k].alive=0;}
            if(bad_new)continue;
            if(bad_old){ // replace stored by the new verified record
              if(nrec==capr){capr*=2;R_=(rec*)realloc(R_,capr*sizeof(rec));}
              R_[nrec]=(rec){sl[e].x,sl[e].y,sl[e].a,sl[e].b,w,1};tab[sl_]=nrec+1;nrec++;continue;}
          }
          u64 db=(sl[e].b+r-o->b)%r;
          if(db==0){ if(policy==0){evict++;if(wtype[o->w]<0)honest_lost++;o->alive=0;} continue;}
          u64 cand=mulr((o->a+r-sl[e].a)%r,inv_plain(db,r));
          u64 g0=g_adds;pt chk=pmul(cand,P);vadds+=g_adds-g0;finals++;
          if(!chk.inf&&chk.x==Q.x&&chk.y==Q.y){solved=1;nfound=cand;break;}
          finalfail++;fcoll++;
          if(policy==0){evict++;if(wtype[o->w]<0)honest_lost++;o->alive=0;} // evict both: drop stored, do not store new
          continue;
        }
        if(fnd){ // dead slot with same key: reuse
          if(nrec==capr){capr*=2;R_=(rec*)realloc(R_,capr*sizeof(rec));}
          R_[nrec]=(rec){sl[e].x,sl[e].y,sl[e].a,sl[e].b,w,1};tab[sl_]=nrec+1;nrec++;if(kind>=0)stored[kind]++;continue;}
        if(nrec>=(int)(tsz/2)){fprintf(stderr,"table full\n");return 2;}
        if(nrec==capr){capr*=2;R_=(rec*)realloc(R_,capr*sizeof(rec));}
        R_[nrec]=(rec){sl[e].x,sl[e].y,sl[e].a,sl[e].b,w,1};tab[sl_]=nrec+1;nrec++;if(kind>=0)stored[kind]++;
      }
      round++;
    }
    pt chk=pmul(nfound,P);int ok=solved&&!chk.inf&&chk.x==Q.x&&chk.y==Q.y&&nfound==n;
    printf("{\"p\":%llu,\"b\":%llu,\"r\":%llu,\"Px\":%llu,\"Py\":%llu,\"n\":%llu,\"found\":%llu,\"ok\":%d,\"rounds\":%llu,\"walk_adds\":%llu,\"vadds\":%llu,\"setup_adds\":%llu,\"vrecs\":%llu,\"finals\":%llu,\"finalfail\":%llu,\"evict\":%llu,\"honest_sub\":%llu,\"honest_lost\":%llu,\"dups\":%llu,\"sub\":[%llu,%llu,%llu,%llu],\"acc\":[%llu,%llu,%llu,%llu],\"det\":[%llu,%llu,%llu,%llu],\"stored\":[%llu,%llu,%llu,%llu],\"byz_black\":%d,\"honest_black\":%d,\"nbyz\":%d,\"f1m\":[",
      p,B,r,Px,Py,n,nfound,ok,round,walk_adds,vadds,setup_adds,vrecs,finals,finalfail,evict,honest_sub,honest_lost,dups,sub[0],sub[1],sub[2],sub[3],acc[0],acc[1],acc[2],acc[3],det[0],det[1],det[2],det[3],stored[0],stored[1],stored[2],stored[3],byz_black,honest_black,nbyz);
    int first=1,ndet=0;for(int i=0;i<W;i++)if(wtype[i]==0){printf("%s%llu",first?"":",",wsub[i]);first=0;ndet+=wdet[i];}
    printf("],\"f1det\":%d}\n",ndet);fflush(stdout);
  }
  return 0;
}
