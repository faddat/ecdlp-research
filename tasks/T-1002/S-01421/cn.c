// class number h(-D) (primitive reduced forms) for D=7..DMAX, D=0,3 mod 4; prints "D h" for h<=HMAX
#include <stdio.h>
#include <stdlib.h>
typedef long long ll;
static ll g(ll a,ll b){while(b){ll t=a%b;a=b;b=t;}return a<0?-a:a;}
int main(int argc,char**argv){ ll DMAX=atoll(argv[1]); int HMAX=atoi(argv[2]);
  for(ll D=7;D<=DMAX;D++){ if(D%4!=0&&D%4!=3)continue; ll h=0;
    for(ll a=1;3*a*a<=D;a++){ ll b0=D&1; ll b=-a+1; if((b&1)!=b0)b++;
      for(;b<=a;b+=2){ ll n=b*b+D; if(n%(4*a))continue; ll c=n/(4*a); if(c<a)continue; if(c==a&&b<0)continue;
        if(g(g(a,b),c)==1)h++; } }
    if(h<=HMAX) printf("%lld %lld\n",D,h); }
  return 0; }
