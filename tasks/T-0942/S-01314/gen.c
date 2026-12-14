// random prime-field curves y^2=x^3+ax+b with PRIME group order (exact Legendre-sum count). usage: gen bits target seed
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64;
static u64 s0,s1; static u64 rng(){u64 a=s0,b=s1,r=a+b;b^=a;s0=((a<<55)|(a>>9))^b^(b<<14);s1=(b<<36)|(b>>28);return r;}
static int isp(u64 n){ if(n<2) return 0; for(u64 d=2; d*d<=n; d++) if(n%d==0) return 0; return 1; }
int main(int c,char**v){ int bits=atoi(v[1]); int target=atoi(v[2]); u64 seed=strtoull(v[3],0,10); s0=seed*0x9E3779B97F4A7C15ULL+1; s1=seed^0xD1B54A32D192ED03ULL; for(int i=0;i<20;i++)rng();
  int found=0; unsigned char *leg=NULL; 
  while(found<target){ u64 p; do{ p=(1ULL<<(bits-1))+rng()%(1ULL<<(bits-1)); p|=1; }while(!isp(p));
    // several curves per prime sharing the QR table
    leg=realloc(leg,p); for(u64 i=0;i<p;i++) leg[i]=0; for(u64 y=1;y<p;y++) leg[y*y%p]=1;
    for(int t=0;t<6 && found<target;t++){ u64 a=rng()%p,b=rng()%p; if((4*(a*a%p*a%p)+27*(b*b%p))%p==0) continue;
      u64 N=1; for(u64 x=0;x<p;x++){ u64 val=((x*x%p)*x+a*x+b)%p; if(val==0) N+=1; else if(leg[val]) N+=2; }
      if(isp(N) && N!=p){ printf("%llu %llu %llu %llu\n",(unsigned long long)p,(unsigned long long)a,(unsigned long long)b,(unsigned long long)N); fflush(stdout); found++; } } }
  return 0; }
