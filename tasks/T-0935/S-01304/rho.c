// Parallel-trail distinguished-point r-adding Pollard rho on a prime-order curve (plain group walk, no automorphisms).
// usage: rho p a_unused b r Px Py s T d solves seed [cap_mult]
// ops = walk steps + spawn additions (table build and the first start of each trail are set-up and not counted).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef __uint128_t u128; typedef int64_t i64;
static u64 p, bb, r; static u64 rs;
static u64 rnd(void){ rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static u64 mm(u64 a, u64 c, u64 m){ return (u128)a * c % m; }
static u64 inv(u64 a, u64 m){ i64 t=0,nt=1; i64 rr=m,nr=a%m; while(nr){ i64 q=rr/nr; i64 x=t-q*nt; t=nt; nt=x; x=rr-q*nr; rr=nr; nr=x;} if(t<0) t+=m; return t; }
typedef struct { u64 x,y; int inf; } Pt;
static Pt add(Pt A, Pt B){
  if(A.inf) return B; if(B.inf) return A;
  u64 l;
  if(A.x==B.x){ if((A.y+B.y)%p==0){ Pt O={0,0,1}; return O; } l = mm(mm(3,mm(A.x,A.x,p),p), inv(2*A.y%p,p), p); }
  else l = mm((B.y+p-A.y)%p, inv((B.x+p-A.x)%p,p), p);
  u64 x3=(mm(l,l,p)+2*p-A.x-B.x)%p; u64 y3=(mm(l,(A.x+p-x3)%p,p)+p-A.y)%p; Pt R={x3,y3,0}; return R;
}
static Pt mul(u64 k, Pt P){ Pt R={0,0,1}; while(k){ if(k&1) R=add(R,P); P=add(P,P); k>>=1;} return R; }
typedef struct { u64 x,y; u64 a,b; int used; } Ent;
int main(int argc,char**argv){
  p=strtoull(argv[1],0,10); bb=strtoull(argv[3],0,10); r=strtoull(argv[4],0,10);
  Pt P={strtoull(argv[5],0,10),strtoull(argv[6],0,10),0};
  int s=atoi(argv[7]), T=atoi(argv[8]), d=atoi(argv[9]); int ns=atoi(argv[10]);
  rs=strtoull(argv[11],0,10)*0x9E3779B97F4A7C15ULL+88172645463325252ULL; for(int i=0;i<10;i++) rnd();
  double capm = argc>12 ? atof(argv[12]) : 200.0;
  int lg=0; while((1<<lg)<s) lg++;
  u64 mask=(1ULL<<d)-1; double sr=sqrt((double)r); u64 trailcap=20ULL*(mask+1);
  u64 hsize=1<<20; Ent *H=malloc(hsize*sizeof(Ent));
  for(int sol=0;sol<ns;sol++){
    u64 n=1+rnd()%(r-1); Pt Q=mul(n,P);
    Pt W[64]; u64 tu[64],tv[64];
    for(int i=0;i<s;i++){ tu[i]=rnd()%r; tv[i]=rnd()%r; W[i]=add(mul(tu[i],P),mul(tv[i],Q)); }
    memset(H,0,hsize*sizeof(Ent));
    // trails: first start random (set-up), later starts by arithmetic progression  start += D
    u64 da=rnd()%r, dv=rnd()%r; Pt D=add(mul(da,P),mul(dv,Q));
    Pt R[64]; u64 ca[64],cb[64],sa[64],sb[64],len[64]; Pt S0[64];
    for(int t=0;t<T;t++){ u64 a=rnd()%r,b=rnd()%r; S0[t]=add(mul(a,P),mul(b,Q)); R[t]=S0[t]; ca[t]=sa[t]=a; cb[t]=sb[t]=b; len[t]=0; }
    u64 ops=0, cap=(u64)(capm*sr)+1000; int found=0; u64 nfound=0;
    while(!found && ops<cap){
      for(int t=0;t<T && !found;t++){
        if(R[t].inf){ goto respawn; }
        int idx = (int)(((R[t].x*0x9E3779B97F4A7C15ULL)>>(64-(lg?lg:1))) & (s-1)); if(lg==0) idx=0;
        R[t]=add(R[t],W[idx]); ca[t]=(ca[t]+tu[idx])%r; cb[t]=(cb[t]+tv[idx])%r; len[t]++; ops++;
        if(!R[t].inf && (R[t].x & mask)==0){
          u64 h=(R[t].x*0xC2B2AE3D27D4EB4FULL + R[t].y)&(hsize-1);
          while(H[h].used && !(H[h].x==R[t].x && H[h].y==R[t].y)) h=(h+1)&(hsize-1);
          if(H[h].used){
            if(H[h].b!=cb[t]){ u64 num=(H[h].a+r-ca[t])%r, den=(cb[t]+r-H[h].b)%r; u64 nn=mm(num,inv(den,r),r); Pt chk=mul(nn,P); if(!chk.inf&&chk.x==Q.x&&chk.y==Q.y){ found=1; nfound=nn; break; } }
          } else { H[h].used=1; H[h].x=R[t].x; H[h].y=R[t].y; H[h].a=ca[t]; H[h].b=cb[t]; }
          goto respawn;
        }
        if(len[t]>=trailcap) goto respawn;
        continue;
        respawn:
        S0[t]=add(S0[t],D); sa[t]=(sa[t]+da)%r; sb[t]=(sb[t]+dv)%r; ops++;
        R[t]=S0[t]; ca[t]=sa[t]; cb[t]=sb[t]; len[t]=0;
      }
    }
    if(found){ Pt chk=mul(nfound,P); if(chk.x!=Q.x||chk.y!=Q.y) found=0; }
    printf("%llu %llu %llu %d %llu\n",(unsigned long long)n,(unsigned long long)Q.x,(unsigned long long)Q.y,found,(unsigned long long)ops);
  }
  return 0;
}
