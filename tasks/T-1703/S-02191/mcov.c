// M(r) = max_n min_{(a,b) in (n,0)+Lambda} max(|a|,|b|), Lambda={(a,b): a+b*lam = 0 mod r}
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef long long ll;
static ll pw(ll b,ll e,ll m){ll r=1;b%=m;while(e){if(e&1)r=r*b%m;b=b*b%m;e>>=1;}return r;}
static int isprime(ll n){if(n<2)return 0;for(ll d=2;d*d<=n;d++)if(n%d==0)return 0;return 1;}
static ll fl(double x){return (ll)floor(x);}
int main(int argc,char**argv){
  ll lo=atoll(argv[1]),hi=atoll(argv[2]),step=atoll(argv[3]),off=atoll(argv[4]);
  int K=argc>5?atoi(argv[5]):2;
  ll cnt=0;
  for(ll p=lo;p<=hi;p++){
    if(p%3!=1||!isprime(p))continue;
    if((cnt++)%step!=off)continue;
    ll g=2,l=0;
    for(;;g++){l=pw(g,(p-1)/3,p);if(l!=1)break;}
    for(int root=0;root<2;root++){
      ll lam=root?(p-1-l):l; // l^2 = -1-l
      if(root) lam=((p-1-l)%p+p)%p;
      // basis (p,0),(-lam,1); Gauss reduce
      ll ax=p,ay=0,bx=(p-lam)%p,by=1;
      for(;;){
        double na=(double)ax*ax+(double)ay*ay, nb=(double)bx*bx+(double)by*by;
        if(nb<na){ll t;t=ax;ax=bx;bx=t;t=ay;ay=by;by=t;double tt=na;na=nb;nb=tt;}
        double mu=((double)ax*bx+(double)ay*by)/na;
        ll q=(ll)llround(mu);
        if(q==0)break;
        bx-=q*ax;by-=q*ay;
      }
      double det=(double)ax*by-(double)ay*bx;
      ll best=0,bn=0,bx1=0,by1=0;
      ll half=(p-1)/2;
      for(ll n=0;n<=half;n++){
        // solve (n,0)=s*a+t*b
        double s=( (double)n*by)/det, t=(-(double)n*ay)/det;
        ll s0=(ll)llround(s),t0=(ll)llround(t);
        ll mn=1LL<<60,wx=0,wy=0;
        for(ll i=-K;i<=K;i++)for(ll j=-K;j<=K;j++){
          ll x=n-((s0+i)*ax+(t0+j)*bx), y=-((s0+i)*ay+(t0+j)*by);
          ll m=llabs(x)>llabs(y)?llabs(x):llabs(y);
          if(m<mn){mn=m;wx=x;wy=y;}
        }
        if(mn>best){best=mn;bn=n;bx1=wx;by1=wy;}
      }
      printf("%lld %lld %lld %lld %lld %lld %lld\n",p,lam,best,bn,bx1,by1,(ll)0);
    }
    fflush(stdout);
  }
  return 0;
}
