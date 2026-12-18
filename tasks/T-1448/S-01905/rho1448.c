/* T-1448 R38.1: lossy DP storage. Own implementation.
   W=64 lockstep walkers, r-adding walk, batch-affine x per round,
   DP rule splitmix64(x^C1) low d bits zero. Records per solve the
   DP arrival stream as top-32 bits of splitmix64(x^C2) (nested
   w-bit fingerprints are prefixes), n, found, additions, restarts.
   Full-x table in collector terminates solve; lossy policies are
   replayed offline (hit resolution exact, trails unchanged). */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef __int128 i128;
static u64 P_, C_; static int K_; static u64 MASK_;
static inline u64 mulmod(u64 a, u64 b){
    u128 prod=(u128)a*b; u64 hi=(u64)(prod>>K_); u64 lo=(u64)prod&MASK_;
    u128 res=(u128)lo+(u128)hi*C_; hi=(u64)(res>>K_); lo=(u64)res&MASK_;
    res=(u128)lo+(u128)hi*C_; u64 r=(u64)res; while(r>=P_)r-=P_; return r;
}
static inline u64 addmod(u64 a,u64 b){u64 r=a+b; if(r>=P_)r-=P_; return r;}
static inline u64 submod(u64 a,u64 b){return a>=b?a-b:a+P_-b;}
static u64 invmod(u64 a,u64 mod){ i128 t=0,nt=1; u64 r=mod,nr=a%mod;
    while(nr){u64 q=r/nr; i128 tmp=t-(i128)q*nt; t=nt; nt=tmp; u64 tr=r-q*nr; r=nr; nr=tr;}
    if(t<0)t+=mod; return (u64)t; }
static u64 rng_state;
static inline u64 rng_next(void){u64 z=(rng_state+=0x9e3779b97f4a7c15ULL);
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL; z=(z^(z>>27))*0x94d049bb133111ebULL; return z^(z>>31);}
static inline u64 splitmix64(u64 x){x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; return x^(x>>31);}
static u64 A_; /* curve a */
typedef struct { u64 X,Y,Z; } Jac;
static Jac jac_double(Jac p){
    if(p.Z==0||p.Y==0){ Jac o={0,1,0}; return o; }
    u64 A=mulmod(p.X,p.X), B=mulmod(p.Y,p.Y), Cc=mulmod(B,B);
    u64 D=mulmod(2, submod(submod(mulmod(addmod(p.X,B),addmod(p.X,B)),A),Cc));
    u64 Z2=mulmod(p.Z,p.Z), Z4=mulmod(Z2,Z2);
    u64 E=addmod(mulmod(3,A), mulmod(A_,Z4));
    u64 F=submod(mulmod(E,E), mulmod(2,D));
    Jac r; r.X=F;
    r.Y=submod(mulmod(E,submod(D,F)), mulmod(8,Cc));
    r.Z=mulmod(mulmod(2,p.Y),p.Z);
    return r;
}
/* Jacobian + affine (x2,y2); assumes not equal/opposite (checked by caller flags) */
static Jac jac_add_affine(Jac p, u64 x2, u64 y2, int *special){
    *special=0;
    if(p.Z==0){ Jac r={x2,y2,1}; return r; }
    u64 Z1Z1=mulmod(p.Z,p.Z);
    u64 U2=mulmod(x2,Z1Z1);
    u64 S2=mulmod(y2,mulmod(p.Z,Z1Z1));
    u64 H=submod(U2,p.X);
    if(H==0){ *special = (S2==p.Y)?1:2; return p; }
    u64 HH=mulmod(H,H), I=mulmod(4,HH), J=mulmod(H,I);
    u64 rr=mulmod(2,submod(S2,p.Y));
    u64 V=mulmod(p.X,I);
    Jac r;
    r.X=submod(submod(mulmod(rr,rr),J),mulmod(2,V));
    r.Y=submod(mulmod(rr,submod(V,r.X)), mulmod(mulmod(2,p.Y),J));
    r.Z=submod(submod(mulmod(addmod(p.Z,H),addmod(p.Z,H)),Z1Z1),HH); /* = 2*Z1*H */
    return r;
}
static Jac scalar_mul(u64 k, u64 x, u64 y){
    Jac r={0,1,0}; Jac base={x,y,1};
    u64 kk=k;
    /* need Jacobian+Jacobian: convert via affine of base each time is wrong after doubling;
       use binary method with Jacobian addition through affine conversion of base (1 inv/bit) */
    while(kk){
        if(kk&1){
            if(r.Z==0) r=base;
            else {
                u64 zi=invmod(base.Z,P_), zi2=mulmod(zi,zi), zi3=mulmod(zi2,zi);
                int sp; Jac t=jac_add_affine(r, mulmod(base.X,zi2), mulmod(base.Y,zi3), &sp);
                if(sp==1) r=jac_double(r); else if(sp==2){r.X=0;r.Y=1;r.Z=0;} else r=t;
            }
        }
        base=jac_double(base); kk>>=1;
    }
    return r;
}
static void to_affine(Jac p, u64 *x, u64 *y){
    u64 zi=invmod(p.Z,P_), zi2=mulmod(zi,zi), zi3=mulmod(zi2,zi);
    *x=mulmod(p.X,zi2); *y=mulmod(p.Y,zi3);
}
typedef struct {int bits; u64 p,c,a,b,r,px,py;} Curve;
static Curve curves[] = {
 {36,68719476731ULL,5,48345,11,34359613333ULL,37475629960ULL,50232999098ULL},
 {40,1099511627689ULL,87,52345,4,1099511576851ULL,40252942708ULL,5547252624ULL},
 {44,17592186044399ULL,17,56345,3,8796095216423ULL,9247345599003ULL,6838506785409ULL},
};
#define W 64
#define NJUMP 64
int main(void){
    rng_state=0x1448ULL;
    printf("{\"solves\":[");
    int first=1;
    for(int ci=0;ci<3;ci++){
        Curve cv=curves[ci]; P_=cv.p; C_=cv.c; K_=cv.bits; MASK_=(K_==64?~0ULL:((1ULL<<K_)-1)); A_=cv.a;
        int d=cv.bits/2-8;
        u64 dpmask=(1ULL<<d)-1;
        for(int solve=0;solve<100;solve++){
            u64 n=1+rng_next()%(cv.r-1);
            Jac Qj=scalar_mul(n,cv.px,cv.py); u64 qx,qy; to_affine(Qj,&qx,&qy);
            /* jumps */
            u64 ju[NJUMP],jv[NJUMP],jx[NJUMP],jy[NJUMP];
            for(int i=0;i<NJUMP;i++){
                ju[i]=rng_next()%cv.r; jv[i]=rng_next()%cv.r;
                Jac t1=scalar_mul(ju[i],cv.px,cv.py);
                Jac t2=scalar_mul(jv[i],qx,qy);
                /* add t1+t2 via affine t2 */
                Jac s;
                if(t1.Z==0) s=t2; else if(t2.Z==0) s=t1;
                else { u64 ax,ay; to_affine(t2,&ax,&ay); int sp; s=jac_add_affine(t1,ax,ay,&sp);
                       if(sp==1)s=jac_double(t1); else if(sp==2){s.X=0;s.Y=1;s.Z=0;} }
                if(s.Z==0){ i--; continue; }
                to_affine(s,&jx[i],&jy[i]);
            }
            /* walkers */
            Jac wk[W]; u64 wa[W],wb[W]; long since[W];
            for(int i=0;i<W;i++){
                wa[i]=rng_next()%cv.r; wb[i]=rng_next()%cv.r;
                Jac t1=scalar_mul(wa[i],cv.px,cv.py);
                Jac t2=scalar_mul(wb[i],qx,qy);
                if(t1.Z==0) wk[i]=t2; else if(t2.Z==0) wk[i]=t1;
                else { u64 ax,ay; to_affine(t2,&ax,&ay); int sp; wk[i]=jac_add_affine(t1,ax,ay,&sp);
                       if(sp==1)wk[i]=jac_double(t1); else if(sp==2){wk[i].X=0;wk[i].Y=1;wk[i].Z=0;} }
                since[i]=0;
            }
            /* DP table open addressing */
            int TS=8192; u64 *tx=calloc(TS,8),*ta=calloc(TS,8),*tb=calloc(TS,8); char *tused=calloc(TS,1);
            uint32_t *stream=malloc(sizeof(uint32_t)*100000); long nstream=0;
            u64 additions=0; long restarts=0; u64 found=0; int done=0; long rounds=0;
            long cap=40L*(1L<<d);
            while(!done){
                rounds++;
                /* step each walker: jump index from current affine x needs x; use splitmix of X/Z^2 approx?
                   Instead compute affine x first (batch), choose jump, step, then next round's batch gives new x for DP.
                   Simpler loop: batch affine -> DP check -> jump step. Initial points checked too (negligible). */
                u64 xs[W]; int dead[W];
                /* batch inversion of Z */
                u64 pref[W]; u64 acc=1;
                for(int i=0;i<W;i++){ dead[i]=(wk[i].Z==0); u64 z=dead[i]?1:wk[i].Z; pref[i]=acc; acc=mulmod(acc,z); }
                u64 invacc=invmod(acc,P_);
                for(int i=W-1;i>=0;i--){
                    u64 z=dead[i]?1:wk[i].Z;
                    u64 zi=mulmod(invacc,pref[i]);
                    invacc=mulmod(invacc,z);
                    xs[i]=mulmod(wk[i].X,mulmod(zi,zi));
                }
                for(int i=0;i<W && !done;i++){
                    if(dead[i]) continue;
                    u64 h=splitmix64(xs[i]^0xD15EA5E123456789ULL);
                    if((h&dpmask)==0){
                        uint32_t fp=(uint32_t)(splitmix64(xs[i]^0xF17E57A11CE5ULL)>>32);
                        if(nstream<100000) stream[nstream++]=fp;
                        u64 slot=splitmix64(xs[i])&(TS-1);
                        while(tused[slot] && tx[slot]!=xs[i]) slot=(slot+1)&(TS-1);
                        if(tused[slot]){
                            u64 a1=ta[slot],b1=tb[slot];
                            if(b1!=wb[i]){
                                u64 num=(a1+cv.r-wa[i])%cv.r;
                                u64 den=(wb[i]+cv.r-b1)%cv.r;
                                found=(u128)num*invmod(den,cv.r)%cv.r;
                                done=1; break;
                            } else {
                                /* degenerate: restart walker */
                                wa[i]=rng_next()%cv.r; wb[i]=rng_next()%cv.r;
                                Jac t1=scalar_mul(wa[i],cv.px,cv.py); Jac t2=scalar_mul(wb[i],qx,qy);
                                if(t1.Z==0)wk[i]=t2; else if(t2.Z==0)wk[i]=t1;
                                else{u64 ax,ay;to_affine(t2,&ax,&ay);int sp;wk[i]=jac_add_affine(t1,ax,ay,&sp); if(sp)wk[i]=t1;}
                                since[i]=0; restarts++; continue;
                            }
                        } else {
                            tused[slot]=1; tx[slot]=xs[i]; ta[slot]=wa[i]; tb[slot]=wb[i];
                        }
                        since[i]=0;
                    }
                }
                if(done) break;
                for(int i=0;i<W;i++){
                    if(dead[i] || since[i]>cap){
                        wa[i]=rng_next()%cv.r; wb[i]=rng_next()%cv.r;
                        Jac t1=scalar_mul(wa[i],cv.px,cv.py); Jac t2=scalar_mul(wb[i],qx,qy);
                        if(t1.Z==0)wk[i]=t2; else if(t2.Z==0)wk[i]=t1;
                        else{u64 ax,ay;to_affine(t2,&ax,&ay);int sp;wk[i]=jac_add_affine(t1,ax,ay,&sp); if(sp)wk[i]=t1;}
                        since[i]=0; restarts++; continue;
                    }
                    int ji=splitmix64(xs[i])&(NJUMP-1);
                    int sp; Jac t=jac_add_affine(wk[i],jx[ji],jy[ji],&sp);
                    if(sp==1) t=jac_double(wk[i]);
                    else if(sp==2){ t.X=0;t.Y=1;t.Z=0; }
                    wk[i]=t;
                    wa[i]=(wa[i]+ju[ji])%cv.r; wb[i]=(wb[i]+jv[ji])%cv.r;
                    since[i]++; additions++;
                }
                if(rounds>2000000){ fprintf(stderr,"runaway bits=%d solve=%d\n",cv.bits,solve); return 1; }
            }
            if(!first) printf(","); first=0;
            printf("{\"bits\":%d,\"d\":%d,\"n\":%llu,\"found\":%llu,\"additions\":%llu,\"restarts\":%ld,\"stream\":[",
                   cv.bits,d,(unsigned long long)n,(unsigned long long)found,(unsigned long long)additions,restarts);
            for(long i=0;i<nstream;i++) printf("%s%u",i?",":"",stream[i]);
            printf("]}");
            free(tx);free(ta);free(tb);free(tused);free(stream);
            fprintf(stderr,"bits %d solve %d additions %llu stream %ld found_ok %d\n",cv.bits,solve,additions,nstream,found==n);
        }
    }
    printf("]}\n");
    return 0;
}
