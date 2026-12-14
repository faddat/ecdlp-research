#include <stdio.h>
#include <stdlib.h>
#include <string.h>
// reads "p g" lines; prints p followed by the six traces of y^2=x^3+b, b=g^k mod p (k=0..5), by Legendre sums
int main(){ long p,g; while(scanf("%ld %ld",&p,&g)==2){ signed char *leg=calloc(p,1); for(long y=1;y<p;y++) leg[y*y%p]=1; // QR marker
    long b=1; printf("%ld",p);
    for(int k=0;k<6;k++){ long N=1; // point at infinity
      for(long x=0;x<p;x++){ long v=((x*x%p)*x+b)%p; if(v==0) N+=1; else if(leg[v]) N+=2; }
      printf(" %ld",p+1-N); b=b*g%p; }
    printf("\n"); free(leg);} return 0; }
