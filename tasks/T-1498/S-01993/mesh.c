// mesh.c: parallel distinguished-point rho on a sqrt(p) x sqrt(p) mesh, one walker per cell, unit-bandwidth directed edges
// with FIFO queues, XY routing, one hop per step, collectors hashed by x.  One run records both the real (routed) detection step
// and the free-instantaneous-communication control (same trajectories).
// usage: mesh instances.txt first last P dbits [out]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef int64_t i64;
static u64 P_, PINV, R2, R1, A_M, R_;
static inline u64 redc(u128 T){ u64 m=(u64)T*PINV; u128 t=(T+(u128)m*P_)>>64; u64 r=(u64)t; return r>=P_?r-P_:r; }
static inline u64 mm(u64 a,u64 b){ return redc((u128)a*b); }
static inline u64 ad(u64 a,u64 b){ u64 s=a+b; return s>=P_?s-P_:s; }
static inline u64 sb(u64 a,u64 b){ return a>=b?a-b:a+P_-b; }
static inline u64 tom(u64 a){ return mm(a,R2); }
static u64 mpow(u64 a,u64 e){ u64 r=R1; while(e){ if(e&1) r=mm(r,a); a=mm(a,a); e>>=1;} return r; }
static inline u64 minv(u64 a){ return mpow(a,P_-2); }
static inline u64 addr(u64 a,u64 b){ u64 s=a+b; return s>=R_?s-R_:s; }
static inline u64 mulr(u64 a,u64 b){ return (u64)((u128)a*b%R_); }
static u64 powr(u64 a,u64 e){ u64 r=1; while(e){ if(e&1) r=mulr(r,a); a=mulr(a,a); e>>=1;} return r; }
static u64 invr(u64 a){ return powr(a,R_-2); }
static u64 rs[4];
static inline u64 rotl(u64 x,int k){ return (x<<k)|(x>>(64-k)); }
static u64 rnd(void){ u64 r=rotl(rs[1]*5,7)*9, t=rs[1]<<17; rs[2]^=rs[0]; rs[3]^=rs[1]; rs[1]^=rs[2]; rs[0]^=rs[3]; rs[2]^=t; rs[3]=rotl(rs[3],45); return r; }
static void seedr(u64 s){ for(int i=0;i<4;i++){ s+=0x9E3779B97F4A7C15ULL; u64 z=s; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; rs[i]=z^(z>>31);} }
static u64 rndr(void){ return rnd()%R_; }
typedef struct { u64 x,y; int inf; } Pt;
static Pt padd(Pt A,Pt B){
  if(A.inf) return B; if(B.inf) return A; u64 l;
  if(A.x==B.x){ if(ad(A.y,B.y)==0){ Pt O={0,0,1}; return O; } u64 x2=mm(A.x,A.x); u64 num=ad(ad(ad(x2,x2),x2),A_M); l=mm(num,minv(ad(A.y,A.y))); }
  else l=mm(sb(B.y,A.y),minv(sb(B.x,A.x)));
  Pt C; C.inf=0; C.x=sb(sb(mm(l,l),A.x),B.x); C.y=sb(mm(l,sb(A.x,C.x)),A.y); return C;
}
static Pt pmul(u64 k,Pt P){ Pt R={0,0,1}; while(k){ if(k&1) R=padd(R,P); P=padd(P,P); k>>=1;} return R; }
#define NJL 12
#define NJ (1<<NJL)
static Pt S[NJ]; static u64 SA[NJ],SB[NJ];
static inline int jidx(u64 x){ return (int)((x*0x9E3779B97F4A7C15ULL)>>(64-NJL)); }
static Pt PP,QQ;
static int verify_k(u64 k){ Pt X=pmul(k,PP); return !X.inf && X.x==QQ.x && X.y==QQ.y; }
static i64 tryk(u64 a1,u64 b1,u64 a2,u64 b2){ u64 db=(b1+R_-b2)%R_, da=(a2+R_-a1)%R_; if(db==0) return -1; u64 k=mulr(da,invr(db)); return verify_k(k)?(i64)k:-2; }
typedef struct { u64 x,y,a,b; int dest; } Pkt;
typedef struct { u64 x,y,a,b; int used; } Ent;
// edge queues: ring buffers of packet indices
typedef struct { int *buf; int cap,head,len; } Q;
static Pkt *pool; static int poolcap, poolcnt;
static void qpush(Q*q,int v){ if(q->len==q->cap){ int nc=q->cap?q->cap*2:16; int*nb=malloc(sizeof(int)*nc); for(int i=0;i<q->len;i++) nb[i]=q->buf[(q->head+i)%q->cap]; free(q->buf); q->buf=nb; q->cap=nc; q->head=0; } q->buf[(q->head+q->len)%q->cap]=v; q->len++; }
static int qpop(Q*q){ int v=q->buf[q->head]; q->head=(q->head+1)%q->cap; q->len--; return v; }
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int first=atoi(argv[2]),last=atoi(argv[3]); int PN=atoi(argv[4]); int DBITS=atoi(argv[5]);
  FILE*out=stdout; if(argc>6) out=fopen(argv[6],"a");
  int side=(int)(sqrt((double)PN)+0.5); if(side*side!=PN){ fprintf(stderr,"P must be square\n"); return 1; }
  char line[512];
  while(fgets(line,sizeof line,f)){
    long idx; u64 p,a,r,px,py,qx,qy,seed,b;
    if(sscanf(line,"%ld %llu %llu %llu %llu %llu %llu %llu %llu %llu",&idx,&p,&a,&r,&px,&py,&qx,&qy,&seed,&b)!=10) continue;
    if(idx<first||idx>=last) continue;
    P_=p; R_=r; u64 inv=1; for(int i=0;i<7;i++) inv*=2-P_*inv; PINV=-inv; R1=(u64)(((u128)1<<64)%P_); R2=(u64)(((u128)R1*R1)%P_);
    seedr(seed*7+PN*1000003ULL+12345); A_M=tom(a%p); PP=(Pt){tom(px),tom(py),0}; QQ=(Pt){tom(qx),tom(qy),0};
    // jump table is a function of the instance only (same for every P and theta)
    u64 save[4]; memcpy(save,rs,sizeof rs); seedr(seed*13+99);
    for(int j=0;j<NJ;j++){ for(;;){ SA[j]=rndr(); SB[j]=rndr(); Pt X=padd(pmul(SA[j],PP),pmul(SB[j],QQ)); if(!X.inf){ S[j]=X; break; } } }
    memcpy(rs,save,sizeof rs);
    u64 mask=((u64)1<<DBITS)-1;
    Pt *R=malloc(sizeof(Pt)*PN); u64 *WA=malloc(8*PN),*WB=malloc(8*PN),*den=malloc(8*PN),*pre=malloc(8*PN),*iv=malloc(8*PN); int*jj=malloc(sizeof(int)*PN),*spec=malloc(sizeof(int)*PN);
    for(int c=0;c<PN;c++) for(;;){ u64 aa=rndr(),bb=rndr(); Pt X=padd(pmul(aa,PP),pmul(bb,QQ)); if(!X.inf){ R[c]=X; WA[c]=aa; WB[c]=bb; break; } }
    Q *edges=calloc(4*PN,sizeof(Q));   // cell*4 + dir : 0=E,1=W,2=N(down in y),3=S
    poolcap=1<<16; pool=malloc(sizeof(Pkt)*poolcap); poolcnt=0; int *freel=malloc(sizeof(int)*poolcap); int nfree=0; int freecap=poolcap;
    double expdp=1.4*sqrt((double)r)/(double)((u64)1<<DBITS)+2000; size_t tsz=4096; while(tsz<16*expdp && tsz<(1ULL<<26)) tsz<<=1; Ent *tabC=calloc(tsz,sizeof(Ent)),*tabR=calloc(tsz,sizeof(Ent)); u64 tmask=tsz-1;
    i64 kC=-1,kR=-1; u64 stepC=0,stepR=0; u64 hops=0,hopsC=0; int maxq=0; u64 npk=0,npkC=0,delivered=0; u64 step=0; int doneC=0;
    while(kR<0){
      step++;
      // 1. walkers
      for(int c=0;c<PN;c++){ int j=jidx(R[c].x); jj[c]=j; u64 d=sb(R[c].x,S[j].x); spec[c]=(d==0); if(d==0) d=R1; den[c]=d; }
      u64 acc=R1; for(int c=0;c<PN;c++){ pre[c]=acc; acc=mm(acc,den[c]); }
      u64 ia=minv(acc); for(int c=PN-1;c>=0;c--){ iv[c]=mm(ia,pre[c]); ia=mm(ia,den[c]); }
      for(int c=0;c<PN;c++){
        int j=jj[c];
        if(spec[c]){ Pt X=padd(R[c],S[j]); if(X.inf){ // restart walker
            for(;;){ u64 aa=rndr(),bb=rndr(); Pt Y=padd(pmul(aa,PP),pmul(bb,QQ)); if(!Y.inf){ R[c]=Y; WA[c]=aa; WB[c]=bb; break; } } continue; } R[c]=X; }
        else { u64 l=mm(sb(R[c].y,S[j].y),iv[c]); u64 x3=sb(sb(mm(l,l),R[c].x),S[j].x); u64 y3=sb(mm(l,sb(R[c].x,x3)),R[c].y); R[c].x=x3; R[c].y=y3; }
        WA[c]=addr(WA[c],SA[j]); WB[c]=addr(WB[c],SB[j]);
        if((R[c].x&mask)==0){
          // control: instantaneous global table
          if(!doneC){ u64 s=((R[c].x*0xD6E8FEB86659FD93ULL)>>40)&tmask; while(tabC[s].used&&!(tabC[s].x==R[c].x&&tabC[s].y==R[c].y)) s=(s+1)&tmask;
            if(tabC[s].used){ if(!(tabC[s].a==WA[c]&&tabC[s].b==WB[c])){ i64 k=tryk(tabC[s].a,tabC[s].b,WA[c],WB[c]); if(k>=0){ kC=k; stepC=step; doneC=1; } } }
            else tabC[s]=(Ent){R[c].x,R[c].y,WA[c],WB[c],1}; npkC++; }
          // real: inject a packet at cell c
          int pi; if(nfree) pi=freel[--nfree]; else { if(poolcnt==poolcap){ poolcap*=2; pool=realloc(pool,sizeof(Pkt)*poolcap); } pi=poolcnt++; }
          int dest=(int)(((R[c].x*0x9E3779B97F4A7C15ULL)>>32)%(u64)PN);
          pool[pi]=(Pkt){R[c].x,R[c].y,WA[c],WB[c],dest}; npk++;
          if(dest==c){ // local delivery at the end of the step
            u64 s=((pool[pi].x*0xD6E8FEB86659FD93ULL)>>40)&tmask; while(tabR[s].used&&!(tabR[s].x==pool[pi].x&&tabR[s].y==pool[pi].y)) s=(s+1)&tmask;
            if(tabR[s].used){ if(!(tabR[s].a==pool[pi].a&&tabR[s].b==pool[pi].b)&&kR<0){ i64 k=tryk(tabR[s].a,tabR[s].b,pool[pi].a,pool[pi].b); if(k>=0){ kR=k; stepR=step; } } }
            else tabR[s]=(Ent){pool[pi].x,pool[pi].y,pool[pi].a,pool[pi].b,1};
            freel[nfree++]=pi; delivered++;
          } else {
            int cx=c%side, cy=c/side, dx=dest%side, dy=dest/side; int dir;
            if(cx!=dx) dir=(dx>cx)?0:1; else dir=(dy>cy)?3:2;   // XY routing
            qpush(&edges[c*4+dir],pi); if(edges[c*4+dir].len>maxq) maxq=edges[c*4+dir].len;
          }
        }
      }
      if(kR>=0) break;
      // 2. mesh transmission: each directed edge forwards its head packet one hop
      int mv[8192*4]; int mvn=0; int *mvd=NULL; (void)mv; (void)mvn; (void)mvd;
      static int *moved=NULL,*movedc=NULL; static int movedcap=0; int nm=0;
      if(movedcap<4*PN){ movedcap=4*PN; moved=realloc(moved,sizeof(int)*movedcap); movedc=realloc(movedc,sizeof(int)*movedcap); }
      for(int c=0;c<PN;c++) for(int d=0;d<4;d++){ Q*q=&edges[c*4+d]; if(q->len){ int pi=qpop(q); int cx=c%side, cy=c/side; if(d==0)cx++; else if(d==1)cx--; else if(d==2)cy--; else cy++; moved[nm]=pi; movedc[nm]=cy*side+cx; nm++; hops++; } }
      for(int m=0;m<nm;m++){
        int pi=moved[m], c=movedc[m];
        if(pool[pi].dest==c){
          u64 s=((pool[pi].x*0xD6E8FEB86659FD93ULL)>>40)&tmask; while(tabR[s].used&&!(tabR[s].x==pool[pi].x&&tabR[s].y==pool[pi].y)) s=(s+1)&tmask;
          if(tabR[s].used){ if(!(tabR[s].a==pool[pi].a&&tabR[s].b==pool[pi].b)&&kR<0){ i64 k=tryk(tabR[s].a,tabR[s].b,pool[pi].a,pool[pi].b); if(k>=0){ kR=k; stepR=step; } } }
          else tabR[s]=(Ent){pool[pi].x,pool[pi].y,pool[pi].a,pool[pi].b,1};
          if(nfree==freecap){ freecap*=2; freel=realloc(freel,sizeof(int)*freecap); } freel[nfree++]=pi; delivered++;
        } else {
          int cx=c%side, cy=c/side, dx=pool[pi].dest%side, dy=pool[pi].dest/side; int dir;
          if(cx!=dx) dir=(dx>cx)?0:1; else dir=(dy>cy)?3:2;
          qpush(&edges[c*4+dir],pi); if(edges[c*4+dir].len>maxq) maxq=edges[c*4+dir].len;
        }
      }
      if(step>50000000ULL) break;
      if((u64)(npk)*10 > (u64)tsz*7) { fprintf(stderr,"table overflow idx %ld\n",idx); break; }
    }
    // if the control had not yet detected (should not happen: control <= real), run flag
    fprintf(out,"%ld %d %d %llu %llu %llu %d %llu %llu %lld %lld %llu %llu\n",idx,PN,DBITS,(unsigned long long)r,(unsigned long long)stepR,(unsigned long long)hops,maxq,(unsigned long long)npk,(unsigned long long)stepC,(long long)kR,(long long)kC,(unsigned long long)npkC,(unsigned long long)delivered);
    fflush(out);
    for(int i=0;i<4*PN;i++) free(edges[i].buf);
    free(edges); free(pool); free(freel); free(tabC); free(tabR); free(R); free(WA); free(WB); free(den); free(pre); free(iv); free(jj); free(spec);
  }
  return 0;
}
