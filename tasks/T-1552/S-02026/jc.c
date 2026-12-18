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
static u64 g_ops;
static Pt padd(Pt A,Pt B){
  if(A.inf) return B; if(B.inf) return A; u64 l; g_ops++;
  if(A.x==B.x){ if(ad(A.y,B.y)==0){ Pt O={0,0,1}; return O; } u64 x2=mm(A.x,A.x); u64 num=ad(ad(ad(x2,x2),x2),A_M); l=mm(num,minv(ad(A.y,A.y))); }
  else l=mm(sb(B.y,A.y),minv(sb(B.x,A.x)));
  Pt C; C.inf=0; C.x=sb(sb(mm(l,l),A.x),B.x); C.y=sb(mm(l,sb(A.x,C.x)),A.y); return C;
}
static Pt pmul(u64 k,Pt P){ Pt R={0,0,1}; while(k){ if(k&1) R=padd(R,P); P=padd(P,P); k>>=1;} return R; }

// jr.c: plain r-adding DP rho, J jumps, four jump-index rules, W lockstep walkers with Montgomery batch inversion.
// usage: jc instances.txt first last SBITS(0=full) J dbits W [out]   (rule 0: x mod J; 1: top digit floor(x*J/p); 2: top bits of x*C;
//        3: top bits of (x^y)*C).  x,y are the Montgomery words used also by the DP test (x & mask == 0).
// Walkers continue after a DP (no restart); a walker is reseeded only after 40*2^dbits steps without a DP.
static int NJ; static Pt *S; static u64 *SA,*SB; static int RULE;
static inline int jidx(u64 x,u64 y){
  switch(RULE){
    case 0: return (int)(x%(u64)NJ);
    case 1: return (int)(((u128)x*(u64)NJ)/P_);
    case 2: return (int)((((u128)(x*0x9E3779B97F4A7C15ULL))*(u128)NJ)>>64);
    default: return (int)((((u128)((x^y)*0x9E3779B97F4A7C15ULL))*(u128)NJ)>>64);
  }
}
static Pt PP,QQ;
static int verify_k(u64 k){ Pt X=pmul(k,PP); return !X.inf && X.x==QQ.x && X.y==QQ.y; }
static i64 tryk(u64 a1,u64 b1,u64 a2,u64 b2){ u64 db=(b1+R_-b2)%R_, da=(a2+R_-a1)%R_; if(db==0) return -1; u64 k=mulr(da,invr(db)); return verify_k(k)?(i64)k:-2; }
typedef struct { u64 x,y,a,b; int used; } Ent;
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int first=atoi(argv[2]),last=atoi(argv[3]); int SBITS=atoi(argv[4]); RULE=2; NJ=atoi(argv[5]); int DB=atoi(argv[6]); int W=atoi(argv[7]);
  FILE*out=stdout; if(argc>8) out=fopen(argv[8],"a");
  S=malloc(sizeof(Pt)*NJ); SA=malloc(8*NJ); SB=malloc(8*NJ);
  char line[512];
  while(fgets(line,sizeof line,f)){
    long idx; u64 p,a,r,px,py,qx,qy,seed,b;
    if(sscanf(line,"%ld %llu %llu %llu %llu %llu %llu %llu %llu %llu",&idx,&p,&a,&r,&px,&py,&qx,&qy,&seed,&b)!=10) continue;
    if(idx<first||idx>=last) continue;
    P_=p; R_=r; u64 inv=1; for(int i=0;i<7;i++) inv*=2-P_*inv; PINV=-inv; R1=(u64)(((u128)1<<64)%P_); R2=(u64)(((u128)R1*R1)%P_);
    seedr(seed*7+12345); A_M=tom(a%p); PP=(Pt){tom(px),tom(py),0}; QQ=(Pt){tom(qx),tom(qy),0};
    // jump table, walker starts and all other randomness depend only on the instance (common random numbers across rules)
    u64 smask=SBITS?(((u64)1<<SBITS)-1):0; g_ops=0;
    for(int j=0;j<NJ;j++){ for(;;){ u64 ra=rnd(),rb=rnd(); if(SBITS){ SA[j]=1+(ra&smask)%smask; SB[j]=1+(rb&smask)%smask; } else { SA[j]=1+ra%(R_-1); SB[j]=1+rb%(R_-1); } Pt X=padd(pmul(SA[j],PP),pmul(SB[j],QQ)); if(!X.inf){ S[j]=X; break; } } }
    u64 preops=g_ops;
    u64 mask=((u64)1<<DB)-1, cap=40*((u64)1<<DB);
    Pt *R=malloc(sizeof(Pt)*W); u64 *WA=malloc(8*W),*WB=malloc(8*W),*den=malloc(8*W),*pre=malloc(8*W),*iv=malloc(8*W),*stp=calloc(W,8); int*jj=malloc(sizeof(int)*W),*spec=malloc(sizeof(int)*W),*post=calloc(W,sizeof(int));
    for(int c=0;c<W;c++) for(;;){ u64 aa=rndr(),bb=rndr(); Pt X=padd(pmul(aa,PP),pmul(bb,QQ)); if(!X.inf){ R[c]=X; WA[c]=aa; WB[c]=bb; break; } }
    u64 *hist=calloc(NJ,8); u64 nposts=0;
    double expdp=1.6*sqrt((double)r)/(double)((u64)1<<DB)+2000; size_t tsz=4096; while(tsz<16*expdp && tsz<(1ULL<<26)) tsz<<=1; Ent*tab=calloc(tsz,sizeof(Ent)); u64 tmask=tsz-1;
    i64 found=-1; u64 adds=0,dps=0,reseeds=0,fakes=0,sameDP=0; int done=0;
    u64 capadds=(u64)(100.0*sqrt((double)r));
    while(!done){
      for(int c=0;c<W;c++){ int j=jidx(R[c].x,R[c].y); jj[c]=j; if(post[c]){ hist[j]++; nposts++; post[c]=0; } u64 d=sb(R[c].x,S[j].x); spec[c]=(d==0); if(d==0) d=R1; den[c]=d; }
      u64 acc=R1; for(int c=0;c<W;c++){ pre[c]=acc; acc=mm(acc,den[c]); }
      u64 ia=minv(acc); for(int c=W-1;c>=0;c--){ iv[c]=mm(ia,pre[c]); ia=mm(ia,den[c]); }
      for(int c=0;c<W&&!done;c++){
        int j=jj[c]; adds++; if(adds>capadds){ found=-3; done=1; break; }
        if(spec[c]){ Pt X=padd(R[c],S[j]); if(X.inf){ for(;;){ u64 aa=rndr(),bb=rndr(); Pt Y=padd(pmul(aa,PP),pmul(bb,QQ)); if(!Y.inf){ R[c]=Y; WA[c]=aa; WB[c]=bb; break; } } stp[c]=0; reseeds++; continue; } R[c]=X; }
        else { u64 l=mm(sb(R[c].y,S[j].y),iv[c]); u64 x3=sb(sb(mm(l,l),R[c].x),S[j].x); u64 y3=sb(mm(l,sb(R[c].x,x3)),R[c].y); R[c].x=x3; R[c].y=y3; }
        WA[c]=addr(WA[c],SA[j]); WB[c]=addr(WB[c],SB[j]); stp[c]++;
        if((R[c].x&mask)==0){
          dps++; stp[c]=0; post[c]=1;
          u64 hsh=(R[c].x*0xD6E8FEB86659FD93ULL)>>40; size_t s=hsh&tmask;
          while(tab[s].used && !(tab[s].x==R[c].x&&tab[s].y==R[c].y)) s=(s+1)&tmask;
          if(tab[s].used){
            if(tab[s].a==WA[c]&&tab[s].b==WB[c]) sameDP++;
            else { i64 k=tryk(tab[s].a,tab[s].b,WA[c],WB[c]); if(k>=0){ found=k; done=1; break; } else fakes++; }
          } else tab[s]=(Ent){R[c].x,R[c].y,WA[c],WB[c],1};
        } else if(stp[c]>cap){ for(;;){ u64 aa=rndr(),bb=rndr(); Pt Y=padd(pmul(aa,PP),pmul(bb,QQ)); if(!Y.inf){ R[c]=Y; WA[c]=aa; WB[c]=bb; break; } } stp[c]=0; reseeds++; }
      }
    }
    u64 hmax=0; for(int j=0;j<NJ;j++) if(hist[j]>hmax) hmax=hist[j];
    fprintf(out,"%ld %d %d %d %d %llu %llu %llu %llu %llu %llu %llu %llu %lld %llu\n",idx,SBITS,NJ,DB,W,(unsigned long long)r,(unsigned long long)adds,(unsigned long long)dps,(unsigned long long)reseeds,(unsigned long long)nposts,(unsigned long long)hmax,(unsigned long long)sameDP,(unsigned long long)fakes,(long long)found,(unsigned long long)preops);
    fflush(out);
    free(R);free(WA);free(WB);free(den);free(pre);free(iv);free(stp);free(jj);free(spec);free(post);free(hist);free(tab);
  }
  return 0;
}
