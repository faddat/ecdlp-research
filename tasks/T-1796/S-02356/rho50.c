// rho30.c: blind r-adding DP rho (plain walk) on y^2=x^3+ax+b over F_p (p<2^62), prime-order curves.
// Jump-table arms: 0 random [a]P+[b]Q (uniform coefficients); 1 structured [k]P, k uniform in [1,4096]; 2 structured [k]P, k=1+floor(Exp(mean 64)) capped at 4096.
// Index of the jump = (x >> DB) & (J-1) on the true x (low bits above the DP bits); DP = x mod 2^DB == 0.
// usage: rho30 instances.txt first last NJL arm W outfile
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
static inline u64 invr(u64 a){ return powr(a,R_-2); }
static u64 rs[4];
static inline u64 rotl(u64 x,int k){ return (x<<k)|(x>>(64-k)); }
static u64 rnd(void){ u64 r=rotl(rs[1]*5,7)*9, t=rs[1]<<17; rs[2]^=rs[0]; rs[3]^=rs[1]; rs[1]^=rs[2]; rs[0]^=rs[3]; rs[2]^=t; rs[3]=rotl(rs[3],45); return r; }
static void seedr(u64 s){ for(int i=0;i<4;i++){ s+=0x9E3779B97F4A7C15ULL; u64 z=s; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; rs[i]=z^(z>>31);} }
static u64 rndr(void){ return rnd()%R_; }
static double rndu(void){ return ((rnd()>>11)+0.5)/9007199254740992.0; }
typedef struct { u64 x,y; int inf; } Pt;
static u64 nadd;   // counts every padd call (group additions and doublings) outside the main loop
static Pt padd(Pt A,Pt B){
  nadd++;
  if(A.inf) return B; if(B.inf) return A;
  u64 l;
  if(A.x==B.x){
    if(ad(A.y,B.y)==0){ Pt O={0,0,1}; return O; }
    u64 x2=mm(A.x,A.x); u64 num=ad(ad(ad(x2,x2),x2),A_M); l=mm(num,minv(ad(A.y,A.y)));
  } else l=mm(sb(B.y,A.y),minv(sb(B.x,A.x)));
  Pt C; C.inf=0; C.x=sb(sb(mm(l,l),A.x),B.x); C.y=sb(mm(l,sb(A.x,C.x)),A.y); return C;
}
static Pt pmul(u64 k,Pt P){ Pt R={0,0,1}; while(k){ if(k&1) R=padd(R,P); P=padd(P,P); k>>=1;} return R; }

static int DB; static int NJ=256; static Pt *S; static u64 *SA;
static u64 W=64;
typedef struct { u64 x,y; int id; u64 c; int used; } Ent;
static Ent *tab; static u64 tmask;
typedef struct { Pt R; u64 c; int id; u64 steps; } Wk;
static Pt PP; static u64 adds;
#define MAXM 32
static int par[MAXM+1]; static u64 pot[MAXM+1];
static int findr(int v, u64 *pv){ // returns root, *pv = n_v - n_root
  u64 acc=0; int u=v; while(par[u]!=u){ acc=addr(acc,pot[u]); u=par[u]; }
  // path compression
  int w=v; u64 a2=acc; while(par[w]!=w){ int nx=par[w]; u64 pw=pot[w]; par[w]=u; pot[w]=a2; a2=(a2+R_-pw)%R_; w=nx; }
  *pv=acc; return u;
}
static int uni(int u,int v,u64 d){ // n_u - n_v = d
  u64 pu,pv; int ru=findr(u,&pu), rv=findr(v,&pv);
  if(ru==rv) return 0;
  par[ru]=rv; pot[ru]=(d+R_-pu+pv)%R_; return 1;
}
static void reseed(Wk*w,int m,u64*nplant,Pt*Q,int isTame,int j){
  for(;;){
    u64 a=rndr(); Pt R=pmul(a,PP); if(!isTame){ R=padd(R,Q[j]); }
    if(R.inf) continue; w->R=R; w->c=a; w->id=isTame?-1:j; w->steps=0; return;
  }
}
int main(int argc,char**argv){
  // usage: rho50 curves.txt curve_idx nsess DB tamemode(0=1/(1+sqrt m),1=half) outfile seedbase
  FILE*f=fopen(argv[1],"r"); int cidx=atoi(argv[2]); int nsess=atoi(argv[3]); DB=atoi(argv[4]); int tmode=atoi(argv[5]); FILE*out=fopen(argv[6],"a"); u64 seedbase=strtoull(argv[7],0,10);
  char line[512]; long idx; int bits; u64 p,r,px,py,bb; int found=0;
  while(fgets(line,sizeof line,f)){ if(sscanf(line,"%ld %d %llu %llu %llu %llu %llu",&idx,&bits,&p,&r,&px,&py,&bb)==7 && idx==cidx){ found=1; break; } }
  if(!found) return 1;
  P_=p; R_=r; u64 inv=1; for(int i=0;i<7;i++) inv*=2-P_*inv; PINV=-inv; R1=(u64)(((u128)1<<64)%P_); R2=(u64)(((u128)R1*R1)%P_);
  A_M=0; PP=(Pt){tom(px),tom(py),0};
  S=malloc(sizeof(Pt)*NJ); SA=malloc(8*NJ);
  size_t tsz=1<<23; tab=malloc(sizeof(Ent)*tsz); tmask=tsz-1;
  int ms[6]={1,2,4,8,16,32};
  for(int s=0;s<nsess;s++){
    seedr(seedbase*1000003ULL+cidx*7919ULL+s*104729ULL+1);
    u64 npl[MAXM]; Pt Q[MAXM];
    for(int j=0;j<MAXM;j++){ npl[j]=1+rndr()%(R_-1); Q[j]=pmul(npl[j],PP); }
    for(int j=0;j<NJ;j++){ SA[j]=1+rndr()%(R_-1); S[j]=pmul(SA[j],PP); }
    fprintf(out,"# planted %d %d",cidx,s); for(int j=0;j<MAXM;j++) fprintf(out," %lu",(unsigned long)npl[j]); fprintf(out,"\n");
    u64 sess_state[4]; memcpy(sess_state,rs,sizeof rs);
    for(int mi=0;mi<6;mi++){
      int m=ms[mi];
      memcpy(rs,sess_state,sizeof rs); for(int i=0;i<(m*13+5);i++) rnd();  // walker randomness differs per m but is derived from the session
      memset(tab,0,sizeof(Ent)*tsz);
      for(int i=0;i<=m;i++){ par[i]=i; pot[i]=0; }   // node m = tame (n=0)
      int nt = tmode==0 ? (int)floor(W/(1.0+sqrt((double)m))+0.5) : (int)(W/2); if(nt<1) nt=1; if(nt>W-1) nt=W-1;
      Wk*ws=malloc(sizeof(Wk)*W); u64*den=malloc(8*W),*pre=malloc(8*W),*iv=malloc(8*W); int*jj=malloc(sizeof(int)*W); int*spec=malloc(sizeof(int)*W);
      for(u64 i=0;i<W;i++){ int tame=(int)i<nt; reseed(&ws[i],m,npl,Q,tame,(int)(i-nt)%m); }
      adds=0; u64 dps=0,usel=0; int done=0; u64 cap=20ULL<<DB; u64 mask=((u64)1<<DB)-1; u64 capadds=(u64)(60.0*sqrt((double)r)*sqrt((double)m)+1000);
      int censored=0;
      while(!done){
        for(u64 i=0;i<W;i++){ Wk*w=&ws[i]; u64 xt=redc((u128)w->R.x); int j=(int)((xt*0x9E3779B97F4A7C15ULL)>>56)&(NJ-1); jj[i]=j; u64 d=sb(w->R.x,S[j].x); spec[i]=(d==0); if(d==0) d=R1; den[i]=d; }
        u64 acc=R1; for(u64 i=0;i<W;i++){ pre[i]=acc; acc=mm(acc,den[i]); }
        u64 ia=minv(acc); for(i64 ii=W-1;ii>=0;ii--){ iv[ii]=mm(ia,pre[ii]); ia=mm(ia,den[ii]); }
        for(u64 i=0;i<W&&!done;i++){
          Wk*w=&ws[i]; int j=jj[i]; adds++; if(adds>capadds){ censored=1; done=1; break; }
          if(spec[i]){ Pt X=padd(w->R,S[j]); if(X.inf){ reseed(w,m,npl,Q,w->id<0,w->id<0?0:w->id); continue; } w->R=X; }
          else { u64 l=mm(sb(w->R.y,S[j].y),iv[i]); u64 x3=sb(sb(mm(l,l),w->R.x),S[j].x); u64 y3=sb(mm(l,sb(w->R.x,x3)),w->R.y); w->R.x=x3; w->R.y=y3; }
          w->c=addr(w->c,SA[j]); w->steps++;
          u64 xt=redc((u128)w->R.x);
          if((xt&mask)==0){
            dps++; w->steps=0;
            u64 hsh=(w->R.x*0xD6E8FEB86659FD93ULL)>>40; size_t t=hsh&tmask;
            while(tab[t].used && !(tab[t].x==w->R.x&&tab[t].y==w->R.y)) t=(t+1)&tmask;
            if(tab[t].used){
              Ent*e=&tab[t];
              if(!(e->id==w->id && e->c==w->c)){
                if(e->id==w->id){ usel++; }
                else { int u=e->id<0?m:e->id, v=w->id<0?m:w->id; // n_u + e.c = n_v + w.c  => n_u - n_v = w.c - e.c
                       uni(u,v,(w->c+R_-e->c)%R_);
                       u64 pt_; int rt=findr(m,&pt_); int all=1; for(int q=0;q<m;q++){ u64 pq; if(findr(q,&pq)!=rt){ all=0; break; } } if(all) done=1; }
              }
            } else { tab[t]=(Ent){w->R.x,w->R.y,w->id,w->c,1}; }
          } else if(w->steps>cap){ reseed(w,m,npl,Q,w->id<0,w->id<0?0:w->id); }
        }
      }
      if(censored && getenv("DBG")){ u64 pt_; int rt=findr(m,&pt_); fprintf(stderr,"censored m=%d: unconnected targets:",m); for(int q=0;q<m;q++){ u64 pq; if(findr(q,&pq)!=rt) fprintf(stderr," %d",q); } fprintf(stderr,"\n"); for(u64 i=0;i<W;i++) fprintf(stderr,"  walker %lu id %d steps %lu\n",(unsigned long)i,ws[i].id,(unsigned long)ws[i].steps); }
      int ok=!censored; u64 rec[MAXM];
      if(ok){ u64 pt_; int rt=findr(m,&pt_); for(int q=0;q<m;q++){ u64 pq; findr(q,&pq); rec[q]=(pq+R_-pt_)%R_; if(rec[q]!=npl[q]) ok=0; } (void)rt; }
      fprintf(out,"%d %d %d %d %d %d %lu %lu %lu %d",cidx,bits,s,m,DB,nt,(unsigned long)adds,(unsigned long)dps,(unsigned long)usel,censored);
      if(!censored) for(int q=0;q<m;q++) fprintf(out," %lu",(unsigned long)rec[q]);
      fprintf(out,"\n"); fflush(out);
      free(ws); free(den); free(pre); free(iv); free(jj); free(spec);
    }
  }
  return 0;
}
