// Hurwitz class number H(4r - t^2) in sixths for t=0..floor(2 sqrt r); one prime r from argv[1].
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef long long ll;
static ll H6(ll D){ ll tot=0;
  for(ll a=1;3*a*a<=D;a++){
    ll lo=-a+1; // b in (-a,a], b = D mod 2
    ll b0=((D%2)+2)%2; ll b=lo; if(((b%2)+2)%2!=b0) b++;
    for(;b<=a;b+=2){ ll n=b*b+D; if(n%(4*a))continue; ll c=n/(4*a); if(c<a)continue; if(c==a&&b<0)continue;
      if(a==b&&b==c) tot+=2; else if(a==c&&b==0) tot+=3; else tot+=6; } }
  return tot; }
int main(int argc,char**argv){ ll r=atoll(argv[1]); ll m=(ll)floorl(sqrtl(4.0L*r)); while(m*m>4*r)m--; while((m+1)*(m+1)<=4*r)m++;
  ll s=0; printf("%lld",r);
  for(ll t=0;t<=m;t++){ ll h=H6(4*r-t*t); printf(" %lld",h); s+= (t==0?1:2)*h; }
  printf("\n"); fprintf(stderr,"%lld total6=%lld expect=%lld\n",r,s,12*r); return 0; }
