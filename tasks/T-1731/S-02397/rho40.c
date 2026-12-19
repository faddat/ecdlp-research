// rho2.c: r-adding DP rho on y^2=x^3+ax+b over F_p (p<2^62), general prime-order curves.
//   variant 0: plain walk; variant 1: negation-map walk (canonical y <= p/2, sign tracked lazily), optional 2-4 cycle escape.
// usage: rho2 instances.txt first last variant(0|1|2=both) njl esc(0|1) [W] [outfile]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef int64_t i64;
static u64 P_, PINV, R2, R1, A_M;
static inline u64 redc(u128 T){ u64 m=(u64)T*PINV; u128 t=(T+(u128)m*P_)>>64; u64 r=(u64)t; return r>=P_?r-P_:r; }
static inline u64 mm(u64 a,u64 b){ return redc((u128)a*b); }
static inline u64 ad(u64 a,u64 b){ u64 s=a+b; return s>=P_?s-P_:s; }
static inline u64 sb(u64 a,u64 b){ return a>=b?a-b:a+P_-b; }
static inline u64 tom(u64 a){ return mm(a,R2); }
static u64 mpow(u64 a,u64 e){ u64 r=R1; while(e){ if(e&1) r=mm(r,a); a=mm(a,a); e>>=1;} return r; }
static inline u64 minv(u64 a){ return mpow(a,P_-2); }
static u64 R_;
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
  if(A.inf) return B; if(B.inf) return A;
  u64 l;
  if(A.x==B.x){
    if(ad(A.y,B.y)==0){ Pt O={0,0,1}; return O; }
    u64 x2=mm(A.x,A.x); u64 num=ad(ad(ad(x2,x2),x2),A_M); l=mm(num,minv(ad(A.y,A.y)));
  } else l=mm(sb(B.y,A.y),minv(sb(B.x,A.x)));
  Pt C; C.inf=0; C.x=sb(sb(mm(l,l),A.x),B.x); C.y=sb(mm(l,sb(A.x,C.x)),A.y); return C;
}
static Pt pmul(u64 k,Pt P){ Pt R={0,0,1}; while(k){ if(k&1) R=padd(R,P); P=padd(P,P); k>>=1;} return R; }
static int NJL=10, NJ, ESC=1, CLASS, DB; static u64 ev[40]; static int LW=4; static u64 capc,escrs; static int ESCR=0;
static Pt *S; static u64 *SA,*SB,*JA,*JB; static u64 UNIT[2];
static u64 W=64;
typedef struct { u64 x,y,a,b; int used; } Ent;
static Ent *tab; static u64 tmask;
#define HN 32
typedef struct { Pt R; u64 a,b; u64 h[HN]; int hp; u64 steps; int esc; int mi; u64 nesc; u64 nev; } Wk;
static u64 pcap,pesc,pclean,popen_,tcap,tesc,tclean,tother; static int MODE=0; static u64 BRK=512, BRKP; static u64 totev,ntr,nbrk,ncyc; static Pt PP,QQ; static u64 adds,escapes,reseeds,dpcount,badcoll;
static inline int jidx(u64 x){ return (int)((x*0x9E3779B97F4A7C15ULL)>>(64-NJL)); }
static inline void canon(Wk*w){ u64 ny=P_-w->R.y; if(ny<w->R.y){ w->R.y=ny; w->mi^=1; } }
static void reseed(Wk*w){
  for(;;){
    u64 a=rndr(),b=rndr(); Pt R=padd(pmul(a,PP),pmul(b,QQ)); if(R.inf) continue;
    w->R=R; w->a=a; w->b=b; w->mi=0; w->steps=0; w->esc=0; w->nesc=0; w->nev=0; w->hp=0; for(int i=0;i<HN;i++) w->h[i]=~0ULL;
    if(CLASS) canon(w); w->h[0]=w->R.x; return;
  }
}
static int verify_k(u64 k){ Pt X=pmul(k,PP); return !X.inf && X.x==QQ.x && X.y==QQ.y; }
static i64 tryk(u64 a1,u64 b1,u64 a2,u64 b2){
  u64 db=(b1+R_-b2)%R_, da=(a2+R_-a1)%R_; if(db==0) return -1;
  u64 k=mulr(da,invr(db)); if(verify_k(k)) return (i64)k; return -2;
}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int first=atoi(argv[2]),last=atoi(argv[3]); int variant=atoi(argv[4]); NJL=atoi(argv[5]); LW=atoi(argv[6]);
  if(argc>7) W=atoi(argv[7]); if(getenv("ESCR")) ESCR=atoi(getenv("ESCR")); if(getenv("MODE")) MODE=atoi(getenv("MODE")); if(getenv("BRK")) BRK=atoll(getenv("BRK")); BRKP=(u64)(18446744073709551615.0/(double)BRK);
  FILE*out=stdout; if(argc>8) out=fopen(argv[8],"a");
  NJ=1<<NJL; S=malloc(sizeof(Pt)*NJ); SA=malloc(8*NJ); SB=malloc(8*NJ); JA=malloc(8*2*NJ); JB=malloc(8*2*NJ);
  char line[512];
  while(fgets(line,sizeof line,f)){
    long idx; u64 p,a,r,px,py,qx,qy,seed,b;
    if(sscanf(line,"%ld %llu %llu %llu %llu %llu %llu %llu %llu %llu",&idx,&p,&a,&r,&px,&py,&qx,&qy,&seed,&b)!=10) continue;
    if(idx<first||idx>=last) continue;
    for(int var=0;var<2;var++){
      if(variant!=2 && var!=variant) continue;
      P_=p; R_=r; u64 inv=1; for(int i=0;i<7;i++) inv*=2-P_*inv; PINV=-inv;
      R1=(u64)(((u128)1<<64)%P_); R2=(u64)(((u128)R1*R1)%P_);
      CLASS=var; seedr(seed*2+var+12345+NJL*1000003ULL);
      A_M=tom(a%p); PP=(Pt){tom(px),tom(py),0}; QQ=(Pt){tom(qx),tom(qy),0};
      UNIT[0]=1; UNIT[1]=(R_-1)%R_;
      double sq=sqrt((double)r);
      DB=(int)floor(log2(sq/3200.0)+0.5); if(CLASS) DB-=(0); if(DB<2) DB=2;   // same DP density for both (negation changes steps by ~1.4 only)
      if(getenv("DBF")) DB=atoi(getenv("DBF")); u64 mask=((u64)1<<DB)-1; u64 cap=getenv("CAPSTEPS")?(u64)atoll(getenv("CAPSTEPS")):40*((u64)1<<DB);
      size_t tsz=1<<20; tab=calloc(tsz,sizeof(Ent)); tmask=tsz-1;
      for(int j=0;j<NJ;j++){ for(;;){ SA[j]=rndr(); SB[j]=rndr(); Pt X=padd(pmul(SA[j],PP),pmul(SB[j],QQ)); if(!X.inf){ S[j]=X; break; } } }
      for(int mi=0;mi<2;mi++) for(int j=0;j<NJ;j++){ JA[mi*NJ+j]=mulr(UNIT[mi],SA[j]); JB[mi*NJ+j]=mulr(UNIT[mi],SB[j]); }   // (+-1)^-1 = +-1
      Wk*ws=malloc(sizeof(Wk)*W); u64*den=malloc(8*W),*pre=malloc(8*W),*iv=malloc(8*W); int*jj=malloc(sizeof(int)*W); int*spec=malloc(sizeof(int)*W);
      totev=ntr=nbrk=ncyc=0; adds=escapes=reseeds=dpcount=badcoll=capc=escrs=0; pcap=pesc=pclean=popen_=tcap=tesc=tclean=tother=0; memset(ev,0,sizeof ev);
      struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
      for(u64 i=0;i<W;i++) reseed(&ws[i]);
      i64 found=-1; int done=0; double capx=getenv("CAPX")?atof(getenv("CAPX")):1e18; u64 capadds=(u64)(capx*sq);
      while(!done){
        for(u64 i=0;i<W;i++){
          Wk*w=&ws[i]; int j=jidx(w->R.x);
          if(w->esc){ if(ESCR==0) j=(j+1+(int)(rnd()%(NJ-1)))%NJ; else if(ESCR==1) j=(j+1)%NJ; else if(ESCR==3) j=(j+NJ/2)%NJ; else j=(j+1+(int)(((w->R.x*0xD6E8FEB86659FD93ULL)>>40)%(u64)(NJ-1)))%NJ; w->esc=0; }
          jj[i]=j; u64 d=sb(w->R.x,S[j].x); spec[i]=(d==0); if(d==0) d=R1;
          den[i]=d;
        }
        u64 acc=R1; for(u64 i=0;i<W;i++){ pre[i]=acc; acc=mm(acc,den[i]); }
        u64 ia=minv(acc);
        for(i64 ii=W-1;ii>=0;ii--){ iv[ii]=mm(ia,pre[ii]); ia=mm(ia,den[ii]); }
        for(u64 i=0;i<W&&!done;i++){
          Wk*w=&ws[i]; int j=jj[i]; adds++; if(adds>capadds){ found=-3; done=1; break; }
          if(spec[i]){ Pt X=padd(w->R,S[j]); if(X.inf){ tother++; reseed(w); reseeds++; continue; } w->R=X; }
          else {
            u64 l=mm(sb(w->R.y,S[j].y),iv[i]);
            u64 x3=sb(sb(mm(l,l),w->R.x),S[j].x); u64 y3=sb(mm(l,sb(w->R.x,x3)),w->R.y);
            w->R.x=x3; w->R.y=y3;
          }
          w->a=addr(w->a,JA[w->mi*NJ+j]); w->b=addr(w->b,JB[w->mi*NJ+j]); w->steps++;
          if(CLASS){
            canon(w); u64 xn=w->R.x;
            if(LW>=2){ int hit=0; for(int g=2;g<=LW;g++){ if(w->h[(w->hp-(g-1))&(HN-1)]==xn){ hit=g; break; } }
              if(hit){ escapes++; w->nesc++; w->nev++; ncyc++; ev[hit]++; if(ESCR==2){ reseed(w); escrs++; continue; } else w->esc=1; } }
            w->hp=(w->hp+1)&(HN-1); w->h[w->hp]=xn;
          }
          if(MODE==1){ if(rnd()<BRKP){ w->esc=1; w->nev++; nbrk++; } }
          else if(MODE==2){ if(w->steps%BRK==0){ w->esc=1; w->nev++; nbrk++; } }
          if((w->R.x & mask)==0){
            dpcount++; totev+=w->nev; ntr++; w->nev=0; if(w->nesc){ pesc+=w->steps; tesc++; } else { pclean+=w->steps; tclean++; } w->steps=0; w->nesc=0;
            u64 ta=w->a,tb=w->b; if(w->mi){ ta=mulr(ta,UNIT[1]); tb=mulr(tb,UNIT[1]); }
            u64 hsh=(w->R.x*0xD6E8FEB86659FD93ULL)>>44; size_t s=hsh&tmask;
            while(tab[s].used && !(tab[s].x==w->R.x&&tab[s].y==w->R.y)) s=(s+1)&tmask;
            if(tab[s].used){
              if(!(tab[s].a==ta&&tab[s].b==tb)){
                i64 k=tryk(tab[s].a,tab[s].b,ta,tb);
                if(k>=0){ found=k; done=1; break; } else badcoll++;
              }
            } else { tab[s]=(Ent){w->R.x,w->R.y,ta,tb,1}; }
          } else if(w->steps>cap){ totev+=w->nev; ntr++; w->nev=0; pcap+=w->steps; tcap++; reseed(w); reseeds++; capc++; }
        }
      }
      for(u64 i=0;i<W;i++) popen_+=ws[i].steps; clock_gettime(CLOCK_MONOTONIC,&t1);
      double secs=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
      fprintf(out,"%ld %d %d %d %lu %lu %lu %lu %lu %lu %.6f %ld %lu",idx,NJL,ESCR,DB,(unsigned long)r,(unsigned long)adds,(unsigned long)escapes,(unsigned long)capc,(unsigned long)dpcount,(unsigned long)badcoll,secs,(long)found,(unsigned long)escrs);
      for(int g=2;g<=16;g++) fprintf(out," %lu",(unsigned long)ev[g]);
      fprintf(out," %lu %lu %lu %lu %lu %lu %lu %lu %lu %lu %lu %lu\n",(unsigned long)totev,(unsigned long)ntr,(unsigned long)nbrk,(unsigned long)ncyc,(unsigned long)pcap,(unsigned long)pesc,(unsigned long)pclean,(unsigned long)popen_,(unsigned long)tcap,(unsigned long)tesc,(unsigned long)tclean,(unsigned long)tother);
      fflush(out);
      free(tab); free(ws); free(den); free(pre); free(iv); free(jj); free(spec);
    }
  }
  return 0;
}
