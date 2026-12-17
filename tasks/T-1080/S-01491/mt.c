// multi-target shared baby-step table solver; generates certified prime-order curves; prints JSON lines
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef int64_t i64; typedef unsigned __int128 u128;
static u64 rs=0x9E3779B97F4A7C15ULL;
static u64 rnd(){ rs^=rs>>12; rs^=rs<<25; rs^=rs>>27; return rs*0x2545F4914F6CDD1DULL; }
static u64 mulmod(u64 a,u64 b,u64 m){ return (u128)a*b%m; }
static u64 powmod(u64 a,u64 e,u64 m){ u64 r=1; a%=m; while(e){ if(e&1) r=mulmod(r,a,m); a=mulmod(a,a,m); e>>=1;} return r; }
static int isprime(u64 n){ if(n<2) return 0; u64 sp[]={2,3,5,7,11,13,17,19,23,29,31,37}; for(int i=0;i<12;i++){ if(n%sp[i]==0) return n==sp[i]; }
  u64 d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  for(int i=0;i<12;i++){ u64 x=powmod(sp[i],d,n); if(x==1||x==n-1) continue; int ok=0; for(int j=1;j<s;j++){ x=mulmod(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; } return 1; }
static u64 P_, A_, B_; static u64 ops=0; static int counting=0;
typedef struct { u64 x,y; int inf; } Pt;
static u64 inv(u64 a){ i64 t=0,nt=1; i64 r=P_,nr=a; while(nr){ i64 q=r/nr; i64 tmp=t-q*nt; t=nt; nt=tmp; tmp=r-q*nr; r=nr; nr=tmp; } if(t<0) t+=P_; return (u64)t; }
static Pt add(Pt p,Pt q){ if(counting) ops++; if(p.inf) return q; if(q.inf) return p; u64 l;
  if(p.x==q.x){ if((p.y+q.y)%P_==0){ Pt o={0,0,1}; return o; } l=(3*mulmod(p.x,p.x,P_)+A_)%P_*inv(2*p.y%P_)%P_; }
  else l=mulmod((q.y+P_-p.y)%P_,inv((q.x+P_-p.x)%P_),P_);
  u64 x=(mulmod(l,l,P_)+2*P_-p.x-q.x)%P_; u64 y=(mulmod(l,(p.x+P_-x)%P_,P_)+P_-p.y)%P_; Pt r={x,y,0}; return r; }
static Pt neg(Pt p){ if(!p.inf) p.y=(P_-p.y)%P_; return p; }
static Pt smul(Pt p,u64 k){ Pt r={0,0,1}; while(k){ if(k&1) r=add(r,p); p=add(p,p); k>>=1;} return r; }
typedef struct { u64 x,y; i64 j; } Ent;
static int cmpe(const void*a,const void*b){ const Ent*x=a,*y=b; if(x->x!=y->x) return x->x<y->x?-1:1; if(x->y!=y->y) return x->y<y->y?-1:1; return 0; }
typedef struct { u64 p,a,b,r; Pt G; } Curve;
static int gen_curve(int bits, Curve*C){
  for(;;){ u64 p=(1ULL<<bits)-(rnd()%(1ULL<<(bits-3))); if(!isprime(p)||p%4!=3) continue;
    for(int tries=0;tries<4000;tries++){
      P_=p; A_=rnd()%p; B_=rnd()%p; u64 a=A_,b=B_;
      u64 d=(4*powmod(a,3,p)+27*mulmod(b,b,p))%p; if(d==0) continue;
      u64 x=rnd()%p; u64 rhs=(powmod(x,3,p)+mulmod(a,x,p)+b)%p; u64 y=powmod(rhs,(p+1)/4,p); if(mulmod(y,y,p)!=rhs||y==0) continue;
      Pt Pp={x,y,0}; u64 W=(u64)(2*sqrt((double)p))+3; u64 m=(u64)sqrt(2.0*W)+2;
      Ent*tab=malloc(sizeof(Ent)*(2*m+2)); int nt=0; Pt cur={0,0,1};
      Ent e0={0,0,0}; // infinity marker: x=0,y=0 can't be a curve pt with y!=0 chosen; use y=p sentinel
      e0.x=p; e0.y=p; e0.j=0; tab[nt++]=e0;
      Pt q=Pp; for(u64 j=1;j<=m;j++){ if(q.inf) break; Ent e={q.x,q.y,(i64)j}; tab[nt++]=e; Ent f={q.x,(p-q.y)%p,-(i64)j}; tab[nt++]=f; q=add(q,Pp); }
      qsort(tab,nt,sizeof(Ent),cmpe);
      Pt A=smul(Pp,p+1); Pt Gg=smul(Pp,2*m+1); i64 K=(i64)(W/(2*m+1))+2; int nmatch=0; i64 Nw=0;
      for(i64 k=-K;k<=K;k++){ Pt Z=add(A,smul(neg(Gg),(u64)(k<0?-k:k))); if(k<0){ // A - k G with k negative => A + |k|G
            Z=add(A,smul(Gg,(u64)(-k))); }
        Ent key; if(Z.inf){ key.x=p; key.y=p; } else { key.x=Z.x; key.y=Z.y; }
        Ent*f=bsearch(&key,tab,nt,sizeof(Ent),cmpe); if(f){ nmatch++; Nw=p+1-(k*(i64)(2*m+1)+f->j); } }
      free(tab); if(nmatch!=1) continue;
      u64 N=(u64)Nw; if(N==p||!isprime(N)) continue; if(!smul(Pp,N).inf) continue; if((double)N<4*sqrt((double)p)+2) continue;
      C->p=p;C->a=a;C->b=b;C->r=N;C->G=Pp; return 1; } } }
// hash
static u64 *hx,*hy; static uint32_t *hi; static u64 hmask;
static void hins(u64 x,u64 y,uint32_t i){ u64 h=(x*0x9E3779B97F4A7C15ULL>>20)&hmask; while(hx[h]!=~0ULL) h=(h+1)&hmask; hx[h]=x;hy[h]=y;hi[h]=i; }
static int hfind(u64 x,u64 y,i64*out){ u64 h=(x*0x9E3779B97F4A7C15ULL>>20)&hmask; while(hx[h]!=~0ULL){ if(hx[h]==x){ *out=(y==hy[h])?(i64)hi[h]:-(i64)hi[h]; return 1;} h=(h+1)&hmask;} return 0; }
// solve Me independent targets Q[0..Me-1] with table size B; result n[j]
static u64 solve(Curve*C,Pt*Q,int Me,u64 *n,u64 *Bout){
  u64 r=C->r; double Bd=sqrt((double)Me*(double)r)/2.0; u64 B=(u64)Bd; if(B<2) B=2; *Bout=B;
  u64 hs=1; while(hs<4*B) hs<<=1; hmask=hs-1; hx=malloc(8*hs);hy=malloc(8*hs);hi=malloc(4*hs); memset(hx,0xff,8*hs);
  counting=1; ops=0; Pt G=C->G; Pt cur=G; for(u64 i=1;i<=B;i++){ hins(cur.x,cur.y,(uint32_t)i); if(i<B) cur=add(cur,G); }
  Pt Gs=smul(G,2*B+1); Pt ng=neg(Gs);
  for(int j=0;j<Me;j++){ Pt R=Q[j]; for(u64 k=0;;k++){ i64 s; int found=0;
      if(R.inf){ s=0; found=1; } else { found=hfind(R.x,R.y,&s); }
      if(found){ i64 nn=((i64)k*(i64)(2*B+1)+s)%(i64)r; if(nn<0) nn+=r; n[j]=(u64)nn; break; }
      R=add(R,ng); if(k>r/(2*B)+3){ n[j]=0; break; } } }
  u64 total=ops; counting=0; free(hx);free(hy);free(hi); return total; }
static void jpt(Pt q){ printf("[%llu,%llu]",(unsigned long long)q.x,(unsigned long long)(q.y&1)); }
int main(int argc,char**argv){
  int NI=argc>1?atoi(argv[1]):30; int bitsl[3]={24,28,32}; int Ms[5]={1,2,4,8,16};
  printf("{\"curves\":[");
  Curve cv[3][2]; int first=1;
  for(int b=0;b<3;b++) for(int c=0;c<2;c++){ gen_curve(bitsl[b],&cv[b][c]); Curve*C=&cv[b][c];
    printf("%s{\"bits\":%d,\"id\":%d,\"p\":%llu,\"a\":%llu,\"b\":%llu,\"r\":%llu,\"Px\":%llu,\"Py\":%llu}",first?"":",",bitsl[b],c,(unsigned long long)C->p,(unsigned long long)C->a,(unsigned long long)C->b,(unsigned long long)C->r,(unsigned long long)C->G.x,(unsigned long long)C->G.y); first=0; }
  printf("],\n\"instances\":[\n"); int firsti=1;
  // part list: (part,M,k)
  for(int part=0;part<2;part++) for(int b=0;b<3;b++){
    if(part==1&&b==0) continue; int ncell= part==0?5:3; for(int ci=0;ci<ncell;ci++){ int M,k;
      if(part==0){ M=Ms[ci]; k=0; } else { M=8; int kk[3]={0,M/2,M-1}; k=kk[ci%3]; }
      for(int inst=0;inst<NI;inst++){ int c=inst%2; Curve*C=&cv[b][c]; P_=C->p;A_=C->a;B_=C->b; int Me=M-k;
        Pt Q[16]; u64 sec[16]; int src[16]; u64 cc[16]; u64 n[16];
        for(int j=0;j<Me;j++){ sec[j]=1+rnd()%(C->r-1); Q[j]=smul(C->G,sec[j]); src[j]=-1; cc[j]=0; }
        for(int j=Me;j<M;j++){ int s=j%Me; u64 cj=1+rnd()%(C->r-1); src[j]=s; cc[j]=cj; sec[j]=(sec[s]+cj)%C->r; Q[j]=add(Q[s],smul(C->G,cj)); }
        u64 B; u64 tot=solve(C,Q,Me,n,&B);
        for(int j=Me;j<M;j++) n[j]=(n[src[j]]+cc[j])%C->r;
        printf("%s{\"part\":\"%c\",\"bits\":%d,\"curve\":%d,\"M\":%d,\"k\":%d,\"B\":%llu,\"ops\":%llu,\"t\":[",firsti?"":",\n",part?'B':'A',bitsl[b],c,M,k,(unsigned long long)B,(unsigned long long)tot); firsti=0;
        for(int j=0;j<M;j++){ if(src[j]<0) printf("%s[%llu,%llu,%llu]",j?",":"",(unsigned long long)Q[j].x,(unsigned long long)(Q[j].y&1),(unsigned long long)n[j]); else printf("%s[%llu,%llu,%llu,%d,%llu]",j?",":"",(unsigned long long)Q[j].x,(unsigned long long)(Q[j].y&1),(unsigned long long)n[j],src[j],(unsigned long long)cc[j]); }
        printf("]}"); } } }
  printf("\n]}\n"); return 0; }
