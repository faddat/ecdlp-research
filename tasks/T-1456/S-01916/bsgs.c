// Blind baby-step/giant-step spot check: given curve, P, Q, M, recover n with Q=[n]P.
// Baby table {[j]P: j<M} in open-addressing hash on x (y checked). Giant steps
// cur = Q - [k]G, G=[M]P, Jacobian arithmetic, batch inversion per block for affine x,y lookup.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u128;
static uint64_t Pmod, Acoef;
static inline uint64_t mm(uint64_t a, uint64_t b){ return (uint64_t)(((u128)a*b)%Pmod); }
static inline uint64_t madd(uint64_t a, uint64_t b){ uint64_t s=a+b; if(s>=Pmod)s-=Pmod; return s; }
static inline uint64_t msub(uint64_t a, uint64_t b){ return a>=b?a-b:a+Pmod-b; }
static uint64_t minv(uint64_t a){ // Fermat, p prime
  uint64_t r=1, e=Pmod-2, x=a;
  while(e){ if(e&1)r=mm(r,x); x=mm(x,x); e>>=1; } return r;
}
typedef struct{ uint64_t x,y; int inf; } Pt;
static Pt padd(Pt P, Pt Q){
  if(P.inf) return Q; if(Q.inf) return P;
  uint64_t lam;
  if(P.x==Q.x && madd(P.y,Q.y)==0){ Pt R={0,0,1}; return R; }
  if(P.x==Q.x && P.y==Q.y) lam=mm(madd(mm(3,mm(P.x,P.x)),Acoef), minv(mm(2,P.y)));
  else lam=mm(msub(Q.y,P.y), minv(msub(Q.x,P.x)));
  uint64_t x3=msub(msub(mm(lam,lam),P.x),Q.x);
  uint64_t y3=msub(mm(lam,msub(P.x,x3)),P.y);
  Pt R={x3,y3,0}; return R;
}
int main(int argc,char**argv){
  // args: p a Px Py Qx Qy M
  Pmod=strtoull(argv[1],0,10); Acoef=strtoull(argv[2],0,10);
  Pt P={strtoull(argv[3],0,10),strtoull(argv[4],0,10),0};
  Pt Q={strtoull(argv[5],0,10),strtoull(argv[6],0,10),0};
  uint64_t M=strtoull(argv[7],0,10);
  uint64_t HS=1; while(HS<M*4) HS<<=1;
  uint64_t *hx=calloc(HS,8),*hy=calloc(HS,8); int64_t *hj=malloc(HS*8);
  for(uint64_t i=0;i<HS;i++) hj[i]=-1;
  Pt cur={0,0,1};
  for(uint64_t j=0;j<M;j++){
    if(!cur.inf){
      uint64_t h=(cur.x*2654435761ULL)&(HS-1);
      while(hj[h]>=0) h=(h+1)&(HS-1);
      hx[h]=cur.x; hy[h]=cur.y; hj[h]=(int64_t)j;
    }
    cur=padd(cur,P);
  }
  Pt G=cur; // [M]P
  Pt negG={G.x, (Pmod-G.y)%Pmod, 0};
  // Jacobian curJ = Q; step: curJ += negG (affine)
  uint64_t X=Q.x, Y=Q.y, Z=1;
  const int B=1024;
  uint64_t *bX=malloc(B*8),*bY=malloc(B*8),*bZ=malloc(B*8),*pre=malloc(B*8);
  for(uint64_t base=0;;base+=B){
    for(int i=0;i<B;i++){
      bX[i]=X;bY[i]=Y;bZ[i]=Z;
      // Jacobian (X,Y,Z) + affine (x2,y2)=negG
      uint64_t Z2=mm(Z,Z), U2=mm(negG.x,Z2), S2=mm(negG.y,mm(Z,Z2));
      uint64_t H=msub(U2,X), r=mm(2,msub(S2,Y));
      if(H==0){ fprintf(stderr,"degenerate step\n"); return 2; }
      uint64_t H2=mm(2,H), I=mm(H2,H2), J=mm(H,I), V=mm(X,I);
      uint64_t X3=msub(msub(mm(r,r),J),mm(2,V));
      uint64_t Y3=msub(mm(r,msub(V,X3)),mm(2,mm(Y,J)));
      uint64_t Z3=mm(madd(Z,H),madd(Z,H)); Z3=msub(msub(Z3,Z2),mm(H,H));
      X=X3;Y=Y3;Z=Z3;
    }
    // batch invert bZ
    uint64_t acc=1;
    for(int i=0;i<B;i++){ pre[i]=acc; acc=mm(acc,bZ[i]); }
    uint64_t inv=minv(acc);
    for(int i=B-1;i>=0;i--){
      uint64_t zi=mm(inv,pre[i]); inv=mm(inv,bZ[i]);
      uint64_t zi2=mm(zi,zi), zi3=mm(zi2,zi);
      uint64_t x=mm(bX[i],zi2), y=mm(bY[i],zi3);
      uint64_t h=(x*2654435761ULL)&(HS-1);
      while(hj[h]>=0){
        if(hx[h]==x && hy[h]==y){
          uint64_t k=base+i, j=(uint64_t)hj[h];
          printf("found k=%llu j=%llu n=%llu lookups=%llu\n",
            (unsigned long long)k,(unsigned long long)j,
            (unsigned long long)(j+M*k),(unsigned long long)(k+1));
          return 0;
        }
        h=(h+1)&(HS-1);
      }
    }
  }
}
