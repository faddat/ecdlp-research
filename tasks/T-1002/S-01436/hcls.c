// class numbers h(D) of primitive reduced forms for all discriminants D=-n, n<=NMAX (n=0,3 mod 4)
#include <stdio.h>
#include <stdlib.h>
static int gcd(int a,int b){ if(a<0)a=-a; if(b<0)b=-b; while(b){int t=a%b;a=b;b=t;} return a; }
int main(int argc,char**argv){
  long NMAX=atol(argv[1]);
  int *h=calloc(NMAX+1,sizeof(int));
  for(long a=1; 3*a*a<=NMAX; a++){
    for(long b=-a+1; b<=a; b++){
      // c >= a, and if c==a need b>=0 ; n=4ac-b^2 <= NMAX
      for(long c=a; 4*a*c-b*b<=NMAX; c++){
        if(c==a && b<0) continue;
        long n=4*a*c-b*b;
        if(n<=0) continue;
        if(gcd(gcd(a,b),c)!=1) continue;
        h[n]++;
      }
    }
  }
  for(long n=3;n<=NMAX;n++) if(h[n]) printf("%ld %d\n",n,h[n]);
  return 0;
}
