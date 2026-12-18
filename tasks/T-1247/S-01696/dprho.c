// T-1247: distinguished-point rho, naive chained table vs cache-line-bucketized table, with an audited LRU cache simulator.
// usage: dprho bits d solves seed variant(0 naive,1 blocked) sim(0/1)      prints one JSON line per solve and a summary
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef uint32_t u32;
static u64 P_, A_ = 0, B_, R_, GX, GY;
static inline u64 mm(u64 a, u64 b){ return (u64)(((u128)a*b) % P_); }
static inline u64 ad(u64 a, u64 b){ u64 s=a+b; return s>=P_?s-P_:s; }
static inline u64 sb(u64 a, u64 b){ return a>=b?a-b:a+P_-b; }
static u64 inv(u64 a){ u64 r=1,e=P_-2; while(e){ if(e&1) r=mm(r,a); a=mm(a,a); e>>=1;} return r; }
static u64 mulr(u64 a,u64 b){ return (u64)(((u128)a*b)%R_); }
static u64 addr_(u64 a,u64 b){ u64 s=a+b; return s>=R_?s-R_:s; }
static u64 powr(u64 a,u64 e){ u64 r=1; while(e){ if(e&1) r=mulr(r,a); a=mulr(a,a); e>>=1;} return r; }
static u64 invr(u64 a){ return powr(a%R_,R_-2); }
typedef struct { u64 x,y; int inf; } pt;
static u64 n_add_setup=0, n_add_verify=0; static u64 *addcnt;
static pt padd(pt p, pt q){ if(p.inf) return q; if(q.inf) return p; u64 l;
  if(p.x==q.x){ if(ad(p.y,q.y)==0){ pt o={0,0,1}; return o; } l=mm(mm(mm(p.x,p.x),3),inv(ad(p.y,p.y))); }
  else l=mm(sb(q.y,p.y),inv(sb(q.x,p.x)));
  (*addcnt)++; u64 x3=sb(sb(mm(l,l),p.x),q.x); u64 y3=sb(mm(l,sb(p.x,x3)),p.y); pt r={x3,y3,0}; return r; }
static pt pmul(u64 k, pt p){ pt r={0,0,1}; while(k){ if(k&1) r=padd(r,p); k>>=1; if(k) p=padd(p,p); } return r; }
static u64 rs;
static inline u64 rng(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs*0x2545F4914F6CDD1DULL; }
// ---------------- deterministic LRU set-associative cache simulator ----------------
typedef struct { int sets, ways; u64 *tag; u64 *stamp; u64 clk, acc, miss; } Cache;
static void cache_init(Cache*c,int bytes,int ways){ c->sets=bytes/64/ways; c->ways=ways; c->tag=malloc(sizeof(u64)*c->sets*ways); c->stamp=calloc(c->sets*ways,sizeof(u64)); for(int i=0;i<c->sets*ways;i++) c->tag[i]=~0ULL; c->clk=c->acc=c->miss=0; }
static void cache_line(Cache*c,u64 line){ int s=(int)(line%c->sets); u64*t=c->tag+s*c->ways,*st=c->stamp+s*c->ways; c->acc++; c->clk++;
  for(int w=0;w<c->ways;w++) if(t[w]==line){ st[w]=c->clk; return; }
  c->miss++; int v=0; for(int w=1;w<c->ways;w++) if(st[w]<st[v]) v=w; t[v]=line; st[v]=c->clk; }
static Cache L1,L2; static int SIM=0; static u64 touches=0, lines_touched=0;
static inline void touch(u64 addr,int len){ if(!SIM) return; touches++; u64 a=addr/64,b=(addr+len-1)/64; for(u64 l=a;l<=b;l++){ lines_touched++; cache_line(&L1,l); cache_line(&L2,l); } }
// ---------------- DP tables ----------------
typedef struct { u64 x,a,b; u32 next,pad; } Node;           // 32 B
static u32 *head; static Node *pool; static u64 pool_n, pool_cap, nb_heads; static const u64 HEAD_BASE=1ULL<<32, POOL_BASE=2ULL<<32;
static unsigned char *bk; static u64 nbk, bk_entries; static const u64 BK_BASE=3ULL<<32;
static inline u64 hashx(u64 x){ return x*0x9E3779B97F4A7C15ULL; }
static inline void put5(unsigned char*p,u64 v){ for(int i=0;i<5;i++) p[i]=(v>>(8*i))&255; }
static inline u64 get5(const unsigned char*p){ u64 v=0; for(int i=0;i<5;i++) v|=(u64)p[i]<<(8*i); return v; }
static int variant; static int HB; // hash shift
static u64 cand_checks=0, false_coll=0, probes_lines=0;
static int solve_from(u64 x,u64 a1,u64 b1,u64 a2,u64 b2,u64 *k,pt Q,pt G){
  u64 c[2]; int nc=0; u64 db=(b2>=b1)?b2-b1:b2+R_-b1; if(db){ u64 da=(a1>=a2)?a1-a2:a1+R_-a2; c[nc++]=mulr(da,invr(db)); }
  u64 sbb=addr_(b1,b2); if(sbb){ u64 sa=addr_(a1,a2); c[nc++]=(R_-mulr(sa,invr(sbb)))%R_; }
  for(int i=0;i<nc;i++){ cand_checks++; addcnt=&n_add_verify; pt t=pmul(c[i],G); if(!t.inf&&t.x==Q.x&&t.y==Q.y){ *k=c[i]; return 1; } }
  false_coll++; return 0; }
// returns 1 if solved
static int insert_dp(u64 x,u64 a,u64 b,u64*k,pt Q,pt G,u64*ndp_new){
  if(variant==0){
    u64 h=hashx(x)>>(64-HB); touch(HEAD_BASE+4*h,4); u32 idx=head[h];
    while(idx){ touch(POOL_BASE+32ULL*idx,32); Node*n=&pool[idx]; if(n->x==x){ if(n->a==a&&n->b==b) return 0; return solve_from(x,n->a,n->b,a,b,k,Q,G); } idx=n->next; }
    if(pool_n>=pool_cap) return -1;
    u32 ni=(u32)pool_n++; touch(POOL_BASE+32ULL*ni,32); pool[ni].x=x; pool[ni].a=a; pool[ni].b=b; pool[ni].next=head[h]; touch(HEAD_BASE+4*h,4); head[h]=ni; (*ndp_new)++; return 0;
  } else {
    u64 h=hashx(x)>>(64-HB); // bucket index
    for(u64 step=0;step<nbk;step++){ u64 bi=(h+step)&(nbk-1); unsigned char*B=bk+64*bi; touch(BK_BASE+64*bi,64); int freeslot=-1;
      for(int e=0;e<4;e++){ unsigned char*E=B+16*e; if(!(E[15]&1)){ if(freeslot<0) freeslot=e; continue; }
        if(get5(E)==x){ u64 xa=get5(E+5), xb=get5(E+10); if(xa==a&&xb==b) return 0; return solve_from(x,xa,xb,a,b,k,Q,G); } }
      if(freeslot>=0){ unsigned char*E=B+16*freeslot; put5(E,x); put5(E+5,a); put5(E+10,b); E[15]=1; (*ndp_new)++; bk_entries++; return 0; } }
    return -1; }
}
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
static double cpu(void){ struct timespec t; clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t); return t.tv_sec+t.tv_nsec*1e-9; }
int main(int argc,char**argv){
  if(argc>1 && !strcmp(argv[1],"selftest")){ SIM=1; cache_init(&L1,32*1024,8); cache_init(&L2,512*1024,16); rs=12345;
    for(int i=0;i<300000;i++){ u64 a; u64 r=rng(); if(i%3==0) a=(r>>20)%(1ULL<<22); else if(i%3==1) a=(u64)(i*72)%(1ULL<<20); else a=(r>>33)%(1ULL<<16); touch(a,8); }
    printf("{\"selftest\":true,\"accesses\":%llu,\"l1_miss\":%llu,\"l2_miss\":%llu}\n",(unsigned long long)L1.acc,(unsigned long long)L1.miss,(unsigned long long)L2.miss); return 0; }
  int bits=atoi(argv[1]); int D=atoi(argv[2]); int solves=atoi(argv[3]); u64 seed=strtoull(argv[4],0,10); variant=atoi(argv[5]); SIM=atoi(argv[6]);
  // curve data
  struct { int bits; u64 p,b,r,gx,gy; } C[4]={{24,16125631ULL,3,16118539ULL,1,2},{28,176737903ULL,5,176732761ULL,2,28618968ULL},{32,3696109357ULL,5,3696131293ULL,7,3612578985ULL},{36,45684994471ULL,69,45685421491ULL,4,21769934778ULL}};
  int ci=-1; for(int i=0;i<4;i++) if(C[i].bits==bits) ci=i; if(ci<0) return 1;
  P_=C[ci].p; B_=C[ci].b; R_=C[ci].r; GX=C[ci].gx; GY=C[ci].gy; pt G={GX,GY,0};
  if(SIM){ cache_init(&L1,32*1024,8); cache_init(&L2,512*1024,16); }
  double sr=sqrt((double)R_); u64 expDP=(u64)(2.0*sr/(double)(1ULL<<D))+64;   // capacity planning: 2 sqrt(r) steps
  u64 mask=(1ULL<<D)-1; const int W=64, NJ=32;
  // table sizing
  if(variant==0){ nb_heads=1; HB=0; while(nb_heads<4*expDP){ nb_heads<<=1; HB++; } head=calloc(nb_heads,4); pool_cap=8*expDP+16; pool=calloc(pool_cap,sizeof(Node)); }
  else { nbk=1; HB=0; while(nbk*4<4*expDP){ nbk<<=1; HB++; } /* capacity 4*nbk >= 4 expDP entries -> load <= 1/4 of capacity at expDP, 1/2 at 2 expDP */ bk=aligned_alloc(64,64*nbk); memset(bk,0,64*nbk); }
  u64 mem_bytes = variant==0 ? nb_heads*4 + pool_cap*sizeof(Node) : 64*nbk;
  rs=seed*0x9E3779B97F4A7C15ULL+1; for(int i=0;i<10;i++) rng();
  u64 tot_steps=0,tot_dp=0,tot_ok=0; double tot_time=0, tot_wall=0;
  for(int sv=0;sv<solves;sv++){
    // fresh secret and table
    u64 ktrue=1+rng()%(R_-1); addcnt=&n_add_setup; pt Q=pmul(ktrue,G);
    if(variant==0){ memset(head,0,nb_heads*4); pool_n=1; } else { memset(bk,0,64*nbk); bk_entries=0; }
    if(SIM){ for(int i=0;i<L1.sets*L1.ways;i++){ L1.tag[i]=~0ULL; L1.stamp[i]=0; } for(int i=0;i<L2.sets*L2.ways;i++){ L2.tag[i]=~0ULL; L2.stamp[i]=0; } L1.acc=L1.miss=L2.acc=L2.miss=0; touches=lines_touched=0; }
    pt J[32]; u64 Ja[32],Jb[32]; for(int j=0;j<NJ;j++){ Ja[j]=rng()%R_; Jb[j]=rng()%R_; addcnt=&n_add_setup; J[j]=padd(pmul(Ja[j],G),pmul(Jb[j],Q)); }
    u64 wx[W],wy[W],wa[W],wb[W],wl[W],den[W],pre[W],iv[W]; int jj[W];
    u64 ndp=0,steps=0,nsetup0=n_add_setup,nfalse0=false_coll,ncand0=cand_checks; u64 found=0; int ok=0; u64 ndpnew=0;
    for(int i=0;i<W;i++){ for(;;){ wa[i]=rng()%R_; wb[i]=rng()%R_; addcnt=&n_add_setup; pt S=padd(pmul(wa[i],G),pmul(wb[i],Q)); if(!S.inf){ wx[i]=S.x; wy[i]=S.y; break; } } wl[i]=0; }
    double t0=now(), c0=cpu(); u64 maxlen=20ULL<<D; int fail=0;
    while(!ok && !fail){
      for(int i=0;i<W;i++){ int j=(int)(hashx(wx[i])>>59); jj[i]=j; u64 d=sb(J[j].x,wx[i]); den[i]=d?d:1; }
      u64 acc=1; for(int i=0;i<W;i++){ pre[i]=acc; acc=mm(acc,den[i]); } u64 v=inv(acc);
      for(int i=W-1;i>=0;i--){ iv[i]=mm(v,pre[i]); v=mm(v,den[i]); }
      for(int i=0;i<W&&!ok&&!fail;i++){ int j=jj[i]; pt q=J[j];
        if(q.x==wx[i]){ // degenerate: restart walker
          addcnt=&n_add_setup; wa[i]=rng()%R_; wb[i]=rng()%R_; pt S=padd(pmul(wa[i],G),pmul(wb[i],Q)); if(!S.inf){ wx[i]=S.x; wy[i]=S.y; wl[i]=0; } continue; }
        u64 l=mm(sb(q.y,wy[i]),iv[i]); u64 x3=sb(sb(mm(l,l),wx[i]),q.x); u64 y3=sb(mm(l,sb(wx[i],x3)),wy[i]);
        wx[i]=x3; wy[i]=y3; wa[i]=addr_(wa[i],Ja[j]); wb[i]=addr_(wb[i],Jb[j]); wl[i]++; steps++;
        if((wx[i]&mask)==0){ ndp++; int rc=insert_dp(wx[i],wa[i],wb[i],&found,Q,G,&ndpnew); if(rc==1) ok=1; else if(rc<0) fail=1;
          wl[i]=0; }
        else if(wl[i]>maxlen){ addcnt=&n_add_setup; for(;;){ wa[i]=rng()%R_; wb[i]=rng()%R_; pt S=padd(pmul(wa[i],G),pmul(wb[i],Q)); if(!S.inf){ wx[i]=S.x; wy[i]=S.y; break; } } wl[i]=0; } } }
    double dt=now()-t0; double dc=cpu()-c0; tot_time+=dc; tot_wall+=dt; tot_steps+=steps; tot_dp+=ndp; if(ok&&found==ktrue) tot_ok++;
    printf("{\"bits\":%d,\"p\":%llu,\"r\":%llu,\"variant\":%d,\"d\":%d,\"solve\":%d,\"ktrue\":%llu,\"kfound\":%llu,\"solved\":%d,\"steps\":%llu,\"dps\":%llu,\"stored\":%llu,\"setup_adds\":%llu,\"false_coll\":%llu,\"cand_checks\":%llu,\"touches\":%llu,\"lines\":%llu,\"l1_acc\":%llu,\"l1_miss\":%llu,\"l2_miss\":%llu,\"used_bytes\":%llu,\"cpu_s\":%.6f,\"time_s\":%.6f}\n",
      bits,(unsigned long long)P_,(unsigned long long)R_,variant,D,sv,(unsigned long long)ktrue,(unsigned long long)found,ok,(unsigned long long)steps,(unsigned long long)ndp,(unsigned long long)ndpnew,(unsigned long long)(n_add_setup-nsetup0),(unsigned long long)(false_coll-nfalse0),(unsigned long long)(cand_checks-ncand0),(unsigned long long)touches,(unsigned long long)lines_touched,(unsigned long long)L1.acc,(unsigned long long)L1.miss,(unsigned long long)L2.miss,(unsigned long long)(variant==0? nb_heads*4+pool_n*32ULL : 64*nbk),dc,dt);
  }
  fprintf(stderr,"bits %d variant %d d %d solves %d ok %llu steps/sqrt(r) %.3f ns/step %.1f wall_ns/step %.1f mem_bytes %llu dps/sqrt(r) %.3f\n",bits,variant,D,solves,(unsigned long long)tot_ok,(double)tot_steps/solves/sr,tot_time/tot_steps*1e9,tot_wall/tot_steps*1e9,(unsigned long long)mem_bytes,(double)tot_dp/solves/sr);
  return 0; }
