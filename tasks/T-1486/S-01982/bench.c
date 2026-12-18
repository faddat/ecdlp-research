// Batch-size W vs step cost for plain and G6 class rho walks on j=0 curves.
// Affine r-adding walk, Montgomery batch inversion across W lockstep walkers.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

static uint64_t Pmod, Rmod;
static int Pshift, Rshift;
static uint64_t Pmu, Rmu;

static inline uint64_t mulmod_b(uint64_t a, uint64_t b, uint64_t mod, int shift, uint64_t mu){
    unsigned __int128 n = (unsigned __int128)a * b;
    uint64_t q = (uint64_t)(((n >> shift) * mu) >> shift);
    unsigned __int128 r = n - (unsigned __int128)q * mod;
    while (r >= mod) r -= mod;
    return (uint64_t)r;
}
static inline uint64_t mulp(uint64_t a, uint64_t b){ return mulmod_b(a,b,Pmod,Pshift,Pmu); }
static inline uint64_t mulr(uint64_t a, uint64_t b){ return mulmod_b(a,b,Rmod,Rshift,Rmu); }
static inline uint64_t addp(uint64_t a, uint64_t b){ uint64_t s=a+b; if(s>=Pmod)s-=Pmod; return s; }
static inline uint64_t subp(uint64_t a, uint64_t b){ return a>=b?a-b:a+Pmod-b; }
static inline uint64_t addr(uint64_t a, uint64_t b){ uint64_t s=a+b; if(s>=Rmod)s-=Rmod; return s; }
static inline uint64_t subp_r(uint64_t a, uint64_t b){ return a>=b?a-b:a+Rmod-b; }

// inverse of a modulo odd mod, 1<=a<mod, extended Euclid
static uint64_t modinv(uint64_t a, uint64_t mod){
    int64_t t=0, newt=1; uint64_t r=mod, newr=a;
    while(newr){
        uint64_t q=r/newr;
        int64_t tmp=(int64_t)((__int128)t - (__int128)q*newt); t=newt; newt=tmp;
        uint64_t tmp2=r-q*newr; r=newr; newr=tmp2;
    }
    if(t<0) t+=(int64_t)mod;
    return (uint64_t)t;
}
static uint64_t splitmix64(uint64_t x){
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x>>30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x>>27)) * 0x94d049bb133111ebULL;
    return x ^ (x>>31);
}
static uint64_t rng_next(uint64_t *s){ *s = splitmix64(*s); return *s; }

// Jacobian point, a=0
typedef struct { uint64_t X,Y,Z; } Jac;
static Jac jac_double(Jac A){
    if(A.Z==0 || A.Y==0){ Jac I={0,1,0}; return I; }
    uint64_t YY=mulp(A.Y,A.Y);
    uint64_t S=mulp(4, mulp(A.X,YY));
    uint64_t M=mulp(3, mulp(A.X,A.X));
    uint64_t X3=subp(mulp(M,M), addp(S,S));
    uint64_t Y3=subp(mulp(M,subp(S,X3)), mulp(8,mulp(YY,YY)));
    uint64_t Z3=mulp(2,mulp(A.Y,A.Z));
    Jac R={X3,Y3,Z3}; return R;
}
static Jac jac_add_affine(Jac A, uint64_t x2, uint64_t y2){
    if(A.Z==0){ Jac R={x2,y2,1}; return R; }
    uint64_t Z1Z1=mulp(A.Z,A.Z);
    uint64_t U2=mulp(x2,Z1Z1);
    uint64_t S2=mulp(y2,mulp(A.Z,Z1Z1));
    uint64_t H=subp(U2,A.X);
    uint64_t Rr=subp(S2,A.Y);
    if(H==0){
        if(Rr==0) return jac_double(A);
        Jac I={0,1,0}; return I;
    }
    uint64_t HH=mulp(H,H), HHH=mulp(H,HH);
    uint64_t X1HH=mulp(A.X,HH);
    uint64_t X3=subp(subp(mulp(Rr,Rr),HHH), addp(X1HH,X1HH));
    uint64_t Y3=subp(mulp(Rr,subp(X1HH,X3)), mulp(A.Y,HHH));
    uint64_t Z3=mulp(A.Z,H);
    Jac R={X3,Y3,Z3}; return R;
}
static void jac_to_affine(Jac A, uint64_t *x, uint64_t *y){
    uint64_t iz=modinv(A.Z,Pmod);
    uint64_t iz2=mulp(iz,iz);
    *x=mulp(A.X,iz2); *y=mulp(A.Y,mulp(iz2,iz));
}
// [k](x,y) affine, k>=1
static void scalar_mul(uint64_t k, uint64_t x, uint64_t y, uint64_t *ox, uint64_t *oy){
    Jac R={0,1,0};
    int top=63-__builtin_clzll(k);
    for(int i=top;i>=0;i--){
        R=jac_double(R);
        if((k>>i)&1ULL) R=jac_add_affine(R,x,y);
    }
    jac_to_affine(R,ox,oy);
}

static uint64_t Px,Py,Qx,Qy,Zeta,Lam;
static int Variant; //0 plain 1 class
static uint64_t Lam2;

// canonicalize (x,y) -> (cx,cy,u) with C=[u]A; plain: identity
static inline void canon(uint64_t x, uint64_t y, uint64_t *cx, uint64_t *cy, uint64_t *u){
    if(!Variant){ *cx=x; *cy=y; *u=1; return; }
    uint64_t x1=mulp(Zeta,x);
    uint64_t x2=mulp(Zeta,x1);
    int i=0; uint64_t best=x;
    if(x1<best){best=x1;i=1;}
    if(x2<best){best=x2;i=2;}
    uint64_t mult = (i==0)?1:(i==1)?Lam:Lam2;
    if(y <= Pmod-y){ *cx=best; *cy=y; *u=mult; }
    else { *cx=best; *cy=Pmod-y; *u=Rmod-mult; }
}

#define NJUMP 64
static uint64_t JumpX[NJUMP], JumpY[NJUMP], JumpA[NJUMP], JumpB[NJUMP];

typedef struct {
    uint64_t x,y,a,b;      // current canonical point and coefficients
    uint64_t trail_len;
    uint64_t rng;
    uint64_t prev_x[6],prev_y[6];
} Walker;

static void start_trail(Walker *w){
    while(1){
        uint64_t a=1+rng_next(&w->rng)%(Rmod-2);
        uint64_t b=1+rng_next(&w->rng)%(Rmod-2);
        uint64_t x1,y1,x2,y2;
        scalar_mul(a,Px,Py,&x1,&y1);
        scalar_mul(b,Qx,Qy,&x2,&y2);
        if(x1==x2) continue;
        uint64_t lam=mulp(subp(y2,y1), modinv(subp(x2,x1),Pmod));
        uint64_t x3=subp(subp(mulp(lam,lam),x1),x2);
        uint64_t y3=subp(mulp(lam,subp(x1,x3)),y1);
        uint64_t u; canon(x3,y3,&w->x,&w->y,&u);
        w->a=mulr(u,a); w->b=mulr(u,b);
        w->trail_len=0; for(int i=0;i<6;i++) w->prev_x[i]=UINT64_MAX;
        return;
    }
}

typedef struct { uint64_t x,y,a,b,trail; int occ; } DPEnt;

int main(int argc,char**argv){
    // args: p r Px Py Qx Qy zeta lambda variant W dpbits seed max_additions
    if(argc!=14){ fprintf(stderr,"argc\n"); return 2; }
    Pmod=strtoull(argv[1],0,10); Rmod=strtoull(argv[2],0,10);
    Px=strtoull(argv[3],0,10); Py=strtoull(argv[4],0,10);
    Qx=strtoull(argv[5],0,10); Qy=strtoull(argv[6],0,10);
    Zeta=strtoull(argv[7],0,10); Lam=strtoull(argv[8],0,10);
    Variant=atoi(argv[9]); int W=atoi(argv[10]); int dpbits=atoi(argv[11]);
    uint64_t seed=strtoull(argv[12],0,10);
    uint64_t max_add=strtoull(argv[13],0,10);
    Pshift=64-__builtin_clzll(Pmod); Rshift=64-__builtin_clzll(Rmod);
    Pmu=(uint64_t)(((unsigned __int128)1<<(2*Pshift))/Pmod);
    Rmu=(uint64_t)(((unsigned __int128)1<<(2*Rshift))/Rmod);
    Lam2=mulr(Lam,Lam);
    // jump table: same across W/variant for a given instance seed
    for(int j=0;j<NJUMP;j++){
        uint64_t s=splitmix64(seed ^ (0x4a554d50ULL + (uint64_t)j*0x100000001b3ULL));
        uint64_t a=1+splitmix64(s)%(Rmod-2);
        uint64_t b=1+splitmix64(s^0xabcdefULL)%(Rmod-2);
        JumpA[j]=a; JumpB[j]=b;
        uint64_t x1,y1,x2,y2;
        scalar_mul(a,Px,Py,&x1,&y1);
        scalar_mul(b,Qx,Qy,&x2,&y2);
        uint64_t lam=mulp(subp(y2,y1), modinv(subp(x2,x1),Pmod));
        JumpX[j]=subp(subp(mulp(lam,lam),x1),x2);
        JumpY[j]=subp(mulp(lam,subp(x1,JumpX[j])),y1);
    }
    Walker *ws=calloc(W,sizeof(Walker));
    for(int i=0;i<W;i++){ ws[i].rng=splitmix64(seed ^ (0x57414c4bULL + (uint64_t)i*0x9e3779b97f4a7c15ULL)); start_trail(&ws[i]); }
    int dpsz=1<<15;
    DPEnt *dp=calloc(dpsz,sizeof(DPEnt));
    uint64_t dpmask=(1ULL<<dpbits)-1;
    uint64_t trail_cap=40ULL<<dpbits;
    uint64_t *dx=malloc(W*sizeof(uint64_t)), *dy=malloc(W*sizeof(uint64_t));
    uint64_t *pref=malloc(W*sizeof(uint64_t)), *invdx=malloc(W*sizeof(uint64_t));
    int *jidx=malloc(W*sizeof(int)), *restart=malloc(W*sizeof(int));
    uint64_t *hashv=malloc(W*sizeof(uint64_t));
    uint64_t escapes=0;
    uint64_t additions=0, dp_count=0, dp_stored=0, capped=0, capped_add=0, useless=0, dxzero=0;
    uint64_t dp_time_ns=0;
    uint64_t found_k=0; int found=0;
    uint64_t coll_trail_cur=0, coll_trail_stored=0, wasted_batch=0;
    struct timespec t0,t1;
    clock_gettime(CLOCK_MONOTONIC,&t0);
    while(!found){
        if(max_add && additions>=max_add) break;
        for(int i=0;i<W;i++){
            uint64_t h=ws[i].x ^ (ws[i].x>>33); h*=0xff51afd7ed558ccdULL; h^=h>>33;
            hashv[i]=h;
            int j=(int)(h>>58)&(NJUMP-1);
            jidx[i]=j;
            dx[i]=subp(JumpX[j],ws[i].x);
            dy[i]=subp(JumpY[j],ws[i].y);
            restart[i]=(dx[i]==0);
            if(restart[i]){ dx[i]=1; dy[i]=0; dxzero++; }
        }
        // Montgomery batch inversion of dx[0..W-1]
        pref[0]=dx[0];
        for(int i=1;i<W;i++) pref[i]=mulp(pref[i-1],dx[i]);
        uint64_t inv=modinv(pref[W-1],Pmod);
        for(int i=W-1;i>0;i--){
            invdx[i]=mulp(inv,pref[i-1]);
            inv=mulp(inv,dx[i]);
        }
        invdx[0]=inv;
        // compute all W additions (lockstep), then process DPs in order
        for(int i=0;i<W;i++){
            if(restart[i]) continue;
            int j=jidx[i];
            uint64_t lam=mulp(dy[i],invdx[i]);
            uint64_t x3=subp(subp(mulp(lam,lam),ws[i].x),JumpX[j]);
            uint64_t y3=subp(mulp(lam,subp(ws[i].x,x3)),ws[i].y);
            uint64_t a=addr(ws[i].a,JumpA[j]);
            uint64_t b=addr(ws[i].b,JumpB[j]);
            uint64_t u; uint64_t nx,ny; canon(x3,y3,&nx,&ny,&u);
            a=mulr(u,a); b=mulr(u,b);
            additions++; ws[i].trail_len++;
            // fruitless-cycle escape (class walk): if the new canonical point
            // repeats the previous or pre-previous point, redo from the current
            // point with the next jump index (single inversion, rare).
            int esc=0;
            while(Variant && ((nx==ws[i].prev_x[0] && ny==ws[i].prev_y[0]) ||
                              (nx==ws[i].prev_x[1] && ny==ws[i].prev_y[1]) ||
                              (nx==ws[i].prev_x[2] && ny==ws[i].prev_y[2]) ||
                              (nx==ws[i].prev_x[3] && ny==ws[i].prev_y[3]) ||
                              (nx==ws[i].prev_x[4] && ny==ws[i].prev_y[4]) ||
                              (nx==ws[i].prev_x[5] && ny==ws[i].prev_y[5]))){
                int j2=(j+1+esc)&(NJUMP-1); esc++; escapes++;
                uint64_t dx2=subp(JumpX[j2],ws[i].x);
                if(dx2==0) continue;
                uint64_t lam2=mulp(subp(JumpY[j2],ws[i].y), modinv(dx2,Pmod));
                uint64_t ex3=subp(subp(mulp(lam2,lam2),ws[i].x),JumpX[j2]);
                uint64_t ey3=subp(mulp(lam2,subp(ws[i].x,ex3)),ws[i].y);
                uint64_t ea=addr(ws[i].a,JumpA[j2]);
                uint64_t eb=addr(ws[i].b,JumpB[j2]);
                uint64_t eu; canon(ex3,ey3,&nx,&ny,&eu);
                a=mulr(eu,ea); b=mulr(eu,eb);
                additions++; ws[i].trail_len++;
                if(esc>8) break;
            }
            for(int q=5;q>0;q--){ ws[i].prev_x[q]=ws[i].prev_x[q-1]; ws[i].prev_y[q]=ws[i].prev_y[q-1]; }
            ws[i].prev_x[0]=ws[i].x; ws[i].prev_y[0]=ws[i].y;
            ws[i].x=nx; ws[i].y=ny; ws[i].a=a; ws[i].b=b;
            { uint64_t h=nx ^ (nx>>33); h*=0xff51afd7ed558ccdULL; h^=h>>33; hashv[i]=h; }
        }
        for(int i=0;i<W && !found;i++){
            if(restart[i]){ start_trail(&ws[i]); continue; }
            if((hashv[i] & dpmask)==0){
                struct timespec d0,d1; clock_gettime(CLOCK_MONOTONIC,&d0);
                dp_count++;
                uint64_t slot=splitmix64(ws[i].x ^ (ws[i].y<<1)) & (dpsz-1);
                int done=0;
                while(dp[slot].occ){
                    if(dp[slot].x==ws[i].x && (dp[slot].y==ws[i].y || dp[slot].y==Pmod-ws[i].y)){
                        uint64_t s = (dp[slot].y==ws[i].y)?1:Rmod-1;
                        // a1+b1 k = s(a2+b2 k)
                        uint64_t num=subp_r(dp[slot].a, mulr(s,ws[i].a));
                        uint64_t den=subp_r(mulr(s,ws[i].b), dp[slot].b);
                        if(den==0){ useless++; }
                        else{
                            uint64_t k=mulr(num, modinv(den,Rmod));
                            uint64_t vx,vy; scalar_mul(k,Px,Py,&vx,&vy);
                            if(vx==Qx && vy==Qy){
                                found=1; found_k=k;
                                coll_trail_cur=ws[i].trail_len;
                                coll_trail_stored=dp[slot].trail;
                                wasted_batch=(uint64_t)(W-1-i);
                            } else useless++;
                        }
                        done=1; break;
                    }
                    slot=(slot+1)&(dpsz-1);
                }
                if(!done && !found){
                    dp[slot].occ=1; dp[slot].x=ws[i].x; dp[slot].y=ws[i].y;
                    dp[slot].a=ws[i].a; dp[slot].b=ws[i].b; dp[slot].trail=ws[i].trail_len;
                    dp_stored++;
                }
                clock_gettime(CLOCK_MONOTONIC,&d1);
                dp_time_ns += (uint64_t)(d1.tv_sec-d0.tv_sec)*1000000000ULL + (uint64_t)(d1.tv_nsec-d0.tv_nsec);
                if(!found) start_trail(&ws[i]);
            } else if(ws[i].trail_len>trail_cap){
                capped++; capped_add+=ws[i].trail_len;
                start_trail(&ws[i]);
            }
        }
    }
    clock_gettime(CLOCK_MONOTONIC,&t1);
    uint64_t elapsed=(uint64_t)(t1.tv_sec-t0.tv_sec)*1000000000ULL + (uint64_t)(t1.tv_nsec-t0.tv_nsec);
    uint64_t unfinished=0;
    for(int i=0;i<W;i++) unfinished+=ws[i].trail_len;
    // unfinished excluding colliding current trail (stored trail already ended)
    uint64_t unfinished_excl = unfinished>coll_trail_cur? unfinished-coll_trail_cur:0;
    printf("{\"found\":%d,\"k\":%llu,\"additions\":%llu,\"elapsed_ns\":%llu,\"ns_per_step\":%.3f,"
           "\"dp_count\":%llu,\"dp_stored\":%llu,\"dp_time_ns\":%llu,\"capped_trails\":%llu,\"capped_additions\":%llu,"
           "\"useless_collisions\":%llu,\"dx_zero\":%llu,\"coll_trail_cur\":%llu,\"coll_trail_stored\":%llu,"
           "\"wasted_batch\":%llu,\"escapes\":%llu,\"unfinished_excl\":%llu}\n",
        found,(unsigned long long)found_k,(unsigned long long)additions,(unsigned long long)elapsed,
        additions?(double)elapsed/(double)additions:0.0,
        (unsigned long long)dp_count,(unsigned long long)dp_stored,(unsigned long long)dp_time_ns,
        (unsigned long long)capped,(unsigned long long)capped_add,(unsigned long long)useless,
        (unsigned long long)dxzero,(unsigned long long)coll_trail_cur,(unsigned long long)coll_trail_stored,
        (unsigned long long)wasted_batch,(unsigned long long)escapes,(unsigned long long)unfinished_excl);
    return found?0:3;
}
