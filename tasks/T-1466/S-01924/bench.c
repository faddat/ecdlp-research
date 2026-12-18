#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
typedef unsigned __int128 u128;
static uint64_t P; static int K; static uint64_t Cval, MASK, PINV;
static inline uint64_t mul_sparse(uint64_t a,uint64_t b){
  u128 prod=(u128)a*b;
  uint64_t hi=(uint64_t)(prod>>K), lo=(uint64_t)prod&MASK;
  u128 res=(u128)lo+(u128)hi*Cval;
  uint64_t hi2=(uint64_t)(res>>K), lo2=(uint64_t)res&MASK;
  uint64_t r=lo2+hi2*Cval;
  while(r>=P) r-=P;
  return r;
}
static inline uint64_t mul_generic(uint64_t a,uint64_t b){ return (uint64_t)(((u128)a*b)%P); }
static inline uint64_t mul_mont(uint64_t a,uint64_t b){
  u128 T=(u128)a*b;
  uint64_t m=(uint64_t)T*PINV;
  u128 t=(T+(u128)m*P)>>64;
  uint64_t r=(uint64_t)t;
  if(r>=P) r-=P;
  return r;
}
static inline uint64_t madd(uint64_t a,uint64_t b){ uint64_t s=a+b; if(s>=P)s-=P; return s; }
static inline uint64_t msub(uint64_t a,uint64_t b){ return a>=b?a-b:a+P-b; }
typedef uint64_t (*MulFn)(uint64_t,uint64_t);
static uint64_t minv_pow(MulFn mul,uint64_t a,uint64_t one){
  uint64_t r=one,e=P-2,x=a;
  while(e){ if(e&1)r=mul(r,x); x=mul(x,x); e>>=1; } return r;
}
// Jacobian doubling, a=0
static void dbl(MulFn mul,uint64_t*X,uint64_t*Y,uint64_t*Z){
  uint64_t x=*X,y=*Y,z=*Z;
  uint64_t A=mul(x,x), B=mul(y,y), Cc=mul(B,B);
  uint64_t D=msub(msub(mul(madd(x,B),madd(x,B)),A),Cc); D=madd(D,D);
  uint64_t E=madd(madd(A,A),A);
  uint64_t F=mul(E,E);
  uint64_t x3=msub(F,madd(D,D));
  uint64_t y3=msub(mul(E,msub(D,x3)),madd(madd(Cc,Cc),madd(Cc,Cc)));
  // 8*C: above is 4C? fix: y3 = E*(D-x3) - 8*C
  y3=msub(mul(E,msub(D,x3)), madd(madd(madd(Cc,Cc),madd(Cc,Cc)),madd(madd(Cc,Cc),madd(Cc,Cc))));
  uint64_t z3=mul(madd(y,y),z);
  *X=x3;*Y=y3;*Z=z3;
}
// Jacobian + affine (x2,y2), both in the mulmod representation in use
static void madd_pt(MulFn mul,uint64_t*X,uint64_t*Y,uint64_t*Z,uint64_t x2,uint64_t y2){
  uint64_t x=*X,y=*Y,z=*Z;
  uint64_t Z2=mul(z,z), U2=mul(x2,Z2), S2=mul(y2,mul(z,Z2));
  uint64_t H=msub(U2,x), r=madd(msub(S2,y),msub(S2,y));
  uint64_t H2=madd(H,H), I=mul(H2,H2), J=mul(H,I), V=mul(x,I);
  uint64_t x3=msub(msub(mul(r,r),J),madd(V,V));
  uint64_t y3=msub(mul(r,msub(V,x3)),madd(mul(y,J),mul(y,J)));
  uint64_t z3=msub(msub(mul(madd(z,H),madd(z,H)),Z2),mul(H,H));
  *X=x3;*Y=y3;*Z=z3;
}
static double now_ns(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec*1e9+ts.tv_nsec; }
int main(int argc,char**argv){
  const char* mode=argv[1];
  P=strtoull(argv[2],0,10); K=atoi(argv[3]); Cval=strtoull(argv[4],0,10);
  MASK=(K==64)?~0ULL:((1ULL<<K)-1);
  PINV=1; for(int i=0;i<6;i++) PINV=PINV*(2-P*PINV); PINV=-PINV;
  int is_mont=strstr(mode,"mont")!=NULL;
  MulFn mul = strstr(mode,"sparse")?mul_sparse:(is_mont?mul_mont:mul_generic);
  uint64_t Rmod=(uint64_t)(((u128)1<<64)%P); // Montgomery R mod p
  uint64_t one=is_mont?Rmod:1;
  if(!strncmp(mode,"vectors",7)){
    uint64_t s=88172645463325252ULL;
    for(int i=0;i<200;i++){
      s^=s<<13;s^=s>>7;s^=s<<17; uint64_t a=s%P;
      s^=s<<13;s^=s>>7;s^=s<<17; uint64_t b=s%P;
      uint64_t aa=is_mont?mul_mont(a,mul_generic(Rmod,Rmod)):a;
      uint64_t bb=is_mont?mul_mont(b,mul_generic(Rmod,Rmod)):b;
      uint64_t rr=mul(aa,bb);
      uint64_t out=is_mont?mul_mont(rr,1):rr;
      printf("%llu %llu %llu\n",(unsigned long long)a,(unsigned long long)b,(unsigned long long)out);
    }
    return 0;
  }
  uint64_t Px=strtoull(argv[5],0,10), Py=strtoull(argv[6],0,10);
  uint64_t n=strtoull(argv[7],0,10), iters=strtoull(argv[8],0,10);
  if(!strncmp(mode,"scalarmul",9)){
    uint64_t px=is_mont?mul_mont(Px,mul_generic(Rmod,Rmod)):Px;
    uint64_t py=is_mont?mul_mont(Py,mul_generic(Rmod,Rmod)):Py;
    uint64_t X=px,Y=py,Z=one; int started=0;
    for(int i=63;i>=0;i--){
      if(started) dbl(mul,&X,&Y,&Z);
      if((n>>i)&1){ if(!started){X=px;Y=py;Z=one;started=1;} else madd_pt(mul,&X,&Y,&Z,px,py); }
    }
    uint64_t zi=minv_pow(mul,Z,one), zi2=mul(zi,zi), zi3=mul(zi2,zi);
    uint64_t qx=mul(X,zi2), qy=mul(Y,zi3);
    if(is_mont){ qx=mul_mont(qx,1); qy=mul_mont(qy,1); }
    printf("%llu %llu\n",(unsigned long long)qx,(unsigned long long)qy);
    return 0;
  }
  double t0; uint64_t chk=0;
  if(!strncmp(mode,"mul",3)){
    uint64_t x=is_mont?mul_mont(123456789%P,mul_generic(Rmod,Rmod)):(123456789%P);
    uint64_t A=is_mont?mul_mont(987654321%P,mul_generic(Rmod,Rmod)):(987654321%P);
    t0=now_ns();
    for(uint64_t i=0;i<iters;i++) x=mul(x,A);
    double dt=now_ns()-t0;
    chk=is_mont?mul_mont(x,1):x;
    printf("%.1f %llu\n",dt,(unsigned long long)chk);
  } else if(!strncmp(mode,"dbl",3)){
    uint64_t X=is_mont?mul_mont(Px,mul_generic(Rmod,Rmod)):Px;
    uint64_t Y=is_mont?mul_mont(Py,mul_generic(Rmod,Rmod)):Py;
    uint64_t Z=one;
    t0=now_ns();
    for(uint64_t i=0;i<iters;i++) dbl(mul,&X,&Y,&Z);
    double dt=now_ns()-t0;
    chk=(is_mont?mul_mont(X,1):X)^(is_mont?mul_mont(Y,1):Y);
    printf("%.1f %llu\n",dt,(unsigned long long)chk);
  } else if(!strncmp(mode,"add",3)){
    uint64_t px=is_mont?mul_mont(Px,mul_generic(Rmod,Rmod)):Px;
    uint64_t py=is_mont?mul_mont(Py,mul_generic(Rmod,Rmod)):Py;
    uint64_t X=px,Y=py,Z=one;
    t0=now_ns();
    for(uint64_t i=0;i<iters;i++) madd_pt(mul,&X,&Y,&Z,px,py);
    double dt=now_ns()-t0;
    chk=(is_mont?mul_mont(X,1):X)^(is_mont?mul_mont(Y,1):Y);
    printf("%.1f %llu\n",dt,(unsigned long long)chk);
  }
  return 0;
}
