// Low-Hamming-weight secret split-and-match. Secret n in [0,2^m) of Hamming weight h, Q=[n]P, prime group order r > 2^m.
// Halves: low = bits 0..N-1, high = bits N..m-1 with N=m/2. For every weight split a (low weight a, high weight h-a), a=0..h in order,
// the smaller side (fewer patterns) is enumerated into a hash table, the other side is enumerated from Q and looked up. Every DFS node is charged one addition.
// usage: ham p r Px Py b m h nsolves seed
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 p, r; static u64 rs[2];
static u64 rng(){ u64 s0=rs[0], s1=rs[1]; u64 res=s0+s1; s1^=s0; rs[0]=((s0<<55)|(s0>>9))^s1^(s1<<14); rs[1]=(s1<<36)|(s1>>28); return res; }
static inline u64 mm(u64 a,u64 b){return (u64)((u128)a*b%p);}
static u64 invm(u64 a,u64 m){ __int128 t=0,nt=1; __int128 rr=m,nr=a; while(nr){ __int128 q=rr/nr; __int128 x=t-q*nt; t=nt; nt=x; x=rr-q*nr; rr=nr; nr=x;} if(t<0)t+=m; return (u64)t; }
typedef struct { u64 x,y; int inf; } Pt;
static Pt padd(Pt P, Pt Q){ Pt R; R.inf=0; if(P.inf) return Q; if(Q.inf) return P; u64 l;
  if(P.x==Q.x){ if((P.y+Q.y)%p==0){ R.inf=1;R.x=R.y=0; return R;} l=mm(3*mm(P.x,P.x)%p, invm(2*P.y%p,p)); }
  else l=mm((Q.y+p-P.y)%p, invm((Q.x+p-P.x)%p,p));
  u64 x3=(mm(l,l)+2*p-P.x-Q.x)%p; u64 y3=(mm(l,(P.x+p-x3)%p)+p-P.y)%p; R.x=x3;R.y=y3; return R; }
static Pt pmul(u64 k, Pt B){ Pt R; R.inf=1;R.x=R.y=0; while(k){ if(k&1) R=padd(R,B); B=padd(B,B); k>>=1;} return R; }
static int M_, N_, H_; static Pt Mp[64], Mn[64], PP, QQ;
static u64 C[80][80];
typedef struct { u64 x,y,val; int used; } Ent;
static Ent *T; static u64 TS=1<<21, tcount; static u64 adds, adds_hit, lookups, inserts; static int hit; static u64 hitval, tblval_hit;
static const u64 K1=0x9E3779B97F4A7C15ULL;
static int tbl_high; // 0: table over low half, 1: table over high half
static void tinsert(Pt P,u64 val){ u64 h=((P.inf?0:P.x)*K1>>20)&(TS-1); if(P.inf){ h=0; } while(T[h].used) h=(h+1)&(TS-1); T[h].used=1; T[h].x=P.inf?~0ULL:P.x; T[h].y=P.inf?0:P.y; T[h].val=val; tcount++; inserts++; }
static void tlookup(Pt P,u64 lv){ lookups++; u64 key=P.inf?~0ULL:P.x; u64 h=(P.inf?0:P.x*K1>>20)&(TS-1); while(T[h].used){ if(T[h].x==key && T[h].y==(P.inf?0:P.y)){ if(!hit){ hit=1; adds_hit=adds; hitval=T[h].val|lv; } return; } h=(h+1)&(TS-1); } }
// DFS over k bits chosen from positions [start,N), multiples index = pos+shift; mode 0 build (from infinity, positive multiples), mode 1 lookup (from Q, negated multiples)
static void dfs(int start,int left,Pt cur,u64 val,int shift,int mode){
  if(left==0){ if(mode==0) tinsert(cur,val); else tlookup(cur,val); return; }
  for(int pos=start; pos<=N_-left; pos++){ Pt nx=padd(cur, mode==0? Mp[pos+shift]:Mn[pos+shift]); adds++; dfs(pos+1,left-1,nx,val|(1ULL<<(pos+shift)),shift,mode); }
}
int main(int argc,char**argv){
  p=strtoull(argv[1],0,10); r=strtoull(argv[2],0,10); PP.x=strtoull(argv[3],0,10); PP.y=strtoull(argv[4],0,10); PP.inf=0;
  M_=atoi(argv[6]); H_=atoi(argv[7]); int ns=atoi(argv[8]); u64 seed=strtoull(argv[9],0,10); N_=M_/2;
  rs[0]=seed*0x9E3779B97F4A7C15ULL+1; rs[1]=seed^0xD1B54A32D192ED03ULL; for(int i=0;i<20;i++)rng();
  for(int i=0;i<80;i++){ C[i][0]=1; for(int j=1;j<=i;j++) C[i][j]=C[i-1][j-1]+(j<=i-1?C[i-1][j]:0); }
  Pt cur=PP; for(int i=0;i<M_;i++){ Mp[i]=cur; Mn[i]=cur; Mn[i].y=(p-cur.y)%p; cur=padd(cur,cur); }
  T=malloc(sizeof(Ent)*TS);
  // exact operation-count formula
  u64 f_adds=0, f_look=0, f_ins=0, f_peak=0;
  for(int a=0;a<=H_;a++){ int b=H_-a; if(a>N_||b>N_) continue; u64 A=C[N_][a], B=C[N_][b]; int kt,kl; if(A<=B){ kt=a; kl=b; } else { kt=b; kl=a; }
    f_adds += (kt>0? C[N_+1][kt]-1:0) + (kl>0? C[N_+1][kl]-1:0); f_ins += (A<B?A:B); f_look += (A<B?B:A); if((A<B?A:B)>f_peak) f_peak=(A<B?A:B); }
  for(int sv=0;sv<ns;sv++){
    // secret: random h-subset of m bits
    int idx[64]; for(int i=0;i<M_;i++) idx[i]=i; u64 n=0; for(int i=0;i<H_;i++){ int j=i+rng()%(M_-i); int t=idx[i]; idx[i]=idx[j]; idx[j]=t; n|=1ULL<<idx[i]; }
    QQ=pmul(n,PP); adds=adds_hit=lookups=inserts=0; hit=0; u64 peak=0; int splits_at_hit=0, nsplit=0;
    for(int a=0;a<=H_;a++){ int b=H_-a; if(a>N_||b>N_) continue; nsplit++; u64 A=C[N_][a], B=C[N_][b];
      memset(T,0,sizeof(Ent)*TS); tcount=0;
      if(A<=B){ dfs(0,a,(Pt){0,0,1},0,0,0); if(tcount>peak) peak=tcount; dfs(0,b,QQ,0,N_,1); }
      else { dfs(0,b,(Pt){0,0,1},0,N_,0); if(tcount>peak) peak=tcount; dfs(0,a,QQ,0,0,1); }
      if(hit && !splits_at_hit) splits_at_hit=nsplit; }
    int ver=0; if(hit){ Pt C2=pmul(hitval,PP); ver=(!C2.inf&&C2.x==QQ.x&&C2.y==QQ.y&&hitval==n); }
    printf("{\"n\":%llu,\"rec\":%llu,\"ver\":%d,\"adds_hit\":%llu,\"adds_full\":%llu,\"lookups\":%llu,\"inserts\":%llu,\"peak\":%llu,\"formula_ok\":%d,\"splits_at_hit\":%d,\"nsplit\":%d}\n",
      (unsigned long long)n,(unsigned long long)(hit?hitval:0),ver,(unsigned long long)adds_hit,(unsigned long long)adds,(unsigned long long)lookups,(unsigned long long)inserts,(unsigned long long)peak,
      (adds==f_adds&&lookups==f_look&&inserts==f_ins&&peak==f_peak)?1:0,splits_at_hit,nsplit);
    fflush(stdout); }
  return 0; }
