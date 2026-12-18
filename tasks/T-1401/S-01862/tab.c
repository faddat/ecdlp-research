// tab.c: tabulate [n]P for n=1..r-1 on y^2=x^3+ax+b over F_p (affine), write x,y as uint32 arrays.
// usage: tab p a b x0 y0 r outprefix
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64; typedef int64_t i64;
static u64 p;
static u64 inv(u64 a){ i64 t=0,nt=1; i64 r=p,nr=a%p; while(nr){ i64 q=r/nr; i64 tmp=t-q*nt;t=nt;nt=tmp; tmp=r-q*nr;r=nr;nr=tmp;} if(t<0)t+=p; return (u64)t; }
int main(int argc,char**argv){
  p=strtoull(argv[1],0,10); u64 a=strtoull(argv[2],0,10), b=strtoull(argv[3],0,10);
  u64 x0=strtoull(argv[4],0,10), y0=strtoull(argv[5],0,10), r=strtoull(argv[6],0,10);
  (void)b;
  uint32_t *X=malloc(4*(r)), *Y=malloc(4*(r));
  u64 x=x0,y=y0; X[0]=x;Y[0]=y; // n=1
  for(u64 n=2;n<r;n++){
    u64 l,xn,yn;
    if(x==x0){ // doubling (x==x0 only at n=1 here, or n=-1; r prime so n<r: x==x0 means n==1)
      l=(3*x%p*x+a)%p*inv(2*y%p)%p;
    } else {
      l=((y+p-y0)%p)*inv((x+p-x0)%p)%p;
    }
    xn=((l*l%p+2*p)-x-x0)%p;
    yn=(l*((x0+p-xn)%p)%p+p-y0)%p;
    x=xn;y=yn; X[n-1]=x;Y[n-1]=y;
  }
  // arrays hold n=1..r-1 at index n-1; last index r-1 unused
  char fn[256]; sprintf(fn,"%s.x.u32",argv[7]); FILE*f=fopen(fn,"wb"); fwrite(X,4,r-1,f); fclose(f);
  sprintf(fn,"%s.y.u32",argv[7]); f=fopen(fn,"wb"); fwrite(Y,4,r-1,f); fclose(f);
  return 0;
}
