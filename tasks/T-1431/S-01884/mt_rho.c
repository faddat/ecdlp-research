// Shared-DP-table multi-target Pollard rho measurement.
// Fresh implementation for ECDLP task T-1431. Synthetic curves only.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef unsigned __int128 u128;
static uint64_t Pmod, Csmall, Am, Bm, Rord, Mask;
static int Bits;

static uint64_t fold(u128 v){
    for(int i=0;i<3;i++){
        uint64_t lo=(uint64_t)(v & Mask);
        uint64_t hi=(uint64_t)(v >> Bits);
        v = (u128)lo + (u128)hi * Csmall;
        if(v < ((u128)1<<Bits)) break;
    }
    uint64_t w=(uint64_t)v;
    while(w>=Pmod) w-=Pmod;
    return w;
}
static uint64_t mmul(uint64_t x,uint64_t y){ return fold((u128)x*y); }
static uint64_t madd(uint64_t x,uint64_t y){ uint64_t s=x+y; if(s>=Pmod)s-=Pmod; return s; }
static uint64_t msub(uint64_t x,uint64_t y){ return x>=y? x-y : x+Pmod-y; }
static uint64_t mpow(uint64_t x,uint64_t e){ uint64_t r=1; while(e){ if(e&1)r=mmul(r,x); x=mmul(x,x); e>>=1;} return r; }
static uint64_t minv(uint64_t x){ return mpow(x,Pmod-2); }

typedef struct{uint64_t x,y; int inf;} Pt;
typedef struct{uint64_t X,Y,Z; int inf;} Jac;

static Jac jac_double(Jac A){
    if(A.inf||A.Y==0){ Jac r={0,0,0,1}; return r; }
    uint64_t XX=mmul(A.X,A.X), YY=mmul(A.Y,A.Y), YYYY=mmul(YY,YY), ZZ=mmul(A.Z,A.Z);
    uint64_t S=mmul(4,mmul(A.X,YY));
    uint64_t M=madd(mmul(3,XX), mmul(Am,mmul(ZZ,ZZ)));
    uint64_t X3=msub(msub(mmul(M,M),S),S);
    uint64_t Y3=msub(mmul(M,msub(S,X3)), mmul(8,YYYY));
    uint64_t Z3=mmul(2,mmul(A.Y,A.Z));
    Jac r={X3,Y3,Z3,0}; return r;
}
static Jac jac_mixed_add(Jac A, Pt B){
    if(B.inf) return A;
    if(A.inf){ Jac r={B.x,B.y,1,0}; return r; }
    uint64_t Z1Z1=mmul(A.Z,A.Z);
    uint64_t U2=mmul(B.x,Z1Z1);
    uint64_t S2=mmul(B.y,mmul(A.Z,Z1Z1));
    uint64_t H=msub(U2,A.X);
    uint64_t HH=mmul(H,H);
    uint64_t I=mmul(4,HH);
    uint64_t J=mmul(H,I);
    uint64_t rr=mmul(2,msub(S2,A.Y));
    if(H==0){
        if(rr==0) return jac_double(A);
        Jac z={0,0,0,1}; return z;
    }
    uint64_t V=mmul(A.X,I);
    uint64_t X3=msub(msub(mmul(rr,rr),J),mmul(2,V));
    uint64_t Y3=msub(mmul(rr,msub(V,X3)),mmul(2,mmul(A.Y,J)));
    uint64_t Z3=mmul(2,mmul(A.Z,H));
    Jac r={X3,Y3,Z3,0}; return r;
}
static Pt jac_to_affine(Jac A){
    if(A.inf){ Pt r={0,0,1}; return r; }
    uint64_t zi=minv(A.Z), zi2=mmul(zi,zi), zi3=mmul(zi2,zi);
    Pt r={mmul(A.X,zi2),mmul(A.Y,zi3),0}; return r;
}
static Pt scalar_mul(uint64_t n, Pt base){
    Jac R={0,0,0,1}; Jac cur={base.x,base.y,1,0};
    // double-and-add with Jacobian current, mixed add needs affine base powers: use binary from MSB with doubling R and mixed add base
    int top=63; while(top>0 && !((n>>top)&1)) top--;
    for(int i=top;i>=0;i--){
        R=jac_double(R);
        if((n>>i)&1) R=jac_mixed_add(R,base);
    }
    (void)cur;
    return jac_to_affine(R);
}


// comb table for fast seeding: comb[i][d] = [d * 256^i] P
static Pt comb[5][256];
static void comb_init(Pt P){
    for(int i=0;i<5;i++){
        uint64_t mult=1; for(int k=0;k<i;k++) mult<<=8;
        Pt base=scalar_mul(mult,P);
        comb[i][0].inf=1; comb[i][0].x=0; comb[i][0].y=0;
        for(int d=1;d<256;d++) comb[i][d]=scalar_mul(d,base);
    }
}
static Pt comb_mul(uint64_t a,int *adds){
    Jac R={0,0,0,1}; *adds=0;
    for(int i=0;i<5;i++){ int d=(a>>(8*i))&255; if(d){ R=jac_mixed_add(R,comb[i][d]); (*adds)++; } }
    return jac_to_affine(R);
}

static uint64_t rng_state;
static uint64_t rnd(void){
    uint64_t z=(rng_state+=0x9E3779B97F4A7C15ULL);
    z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;
    z=(z^(z>>27))*0x94D049BB133111EBULL;
    return z^(z>>31);
}
static uint64_t rnd_mod_r(void){ return rnd()%Rord; }

// weighted DSU with sign: k_i = s_i * K_root + c_i (mod r)
#define MAXT 64
static int dsu_parent[MAXT+1]; static int dsu_sign[MAXT+1]; static uint64_t dsu_c[MAXT+1];
static int dsu_find(int i,int *s,uint64_t *c){
    if(dsu_parent[i]==i){ *s=1; *c=0; return i; }
    int ps; uint64_t pc; int root=dsu_find(dsu_parent[i],&ps,&pc);
    // k_i = dsu_sign[i]*k_parent + dsu_c[i]; k_parent = ps*K+pc
    *s=dsu_sign[i]*ps;
    int64_t cc=(int64_t)dsu_c[i] + (dsu_sign[i]>0?(int64_t)pc:-(int64_t)pc);
    int64_t mod=(int64_t)Rord; cc%=mod; if(cc<0)cc+=mod;
    *c=(uint64_t)cc;
    dsu_parent[i]=root; dsu_sign[i]=*s; dsu_c[i]=*c;
    return root;
}
// enforce k_u - sign*k_v = d (mod r); return 1 if merged new
static int dsu_union(int u,int v,int sign,uint64_t d){
    int su,sv; uint64_t cu,cv;
    int ru=dsu_find(u,&su,&cu), rv=dsu_find(v,&sv,&cv);
    if(ru==rv) return 0;
    // su*Kru+cu - sign*(sv*Krv+cv)=d => Kru = su*sign*sv*Krv + su*(d+sign*cv-cu)
    int s = su*sign*sv;
    __int128 cc = (__int128)su*((__int128)d + sign*(__int128)cv - (__int128)cu);
    int64_t mod=(int64_t)Rord; int64_t cval=(int64_t)(cc%mod); if(cval<0)cval+=mod;
    dsu_parent[ru]=rv; dsu_sign[ru]=s; dsu_c[ru]=(uint64_t)cval;
    return 1;
}

// DP hash table
typedef struct{uint64_t x,y,a; int src; int used;} DPEnt;
static DPEnt *dptab; static size_t dpcap, dpcount;
static void dp_init(void){ dpcap=1<<16; dpcount=0; dptab=calloc(dpcap,sizeof(DPEnt)); }
static void dp_grow(void){
    DPEnt *old=dptab; size_t oc=dpcap; dpcap*=2; dptab=calloc(dpcap,sizeof(DPEnt));
    for(size_t i=0;i<oc;i++) if(old[i].used){
        size_t h=(old[i].x*0x9E3779B97F4A7C15ULL)>>(64-__builtin_ctzll(dpcap));
        while(dptab[h].used) h=(h+1)&(dpcap-1);
        dptab[h]=old[i];
    }
    free(old);
}
// returns 1 if collision found (fills old), else inserts and returns 0
static int dp_insert(uint64_t x,uint64_t y,uint64_t a,int src,DPEnt *old){
    if(dpcount*2>dpcap) dp_grow();
    size_t h=(x*0x9E3779B97F4A7C15ULL)>>(64-__builtin_ctzll(dpcap));
    while(dptab[h].used){
        if(dptab[h].x==x){ *old=dptab[h]; return 1; }
        h=(h+1)&(dpcap-1);
    }
    dptab[h].x=x; dptab[h].y=y; dptab[h].a=a; dptab[h].src=src; dptab[h].used=1; dpcount++;
    return 0;
}

#define W 128
#define NJUMP 32
#define DPMASK 255
#define TRAILCAP 10240

int main(int argc,char**argv){
    // argv: bits p c a b r Px Py T inst_start inst_count seedbase
    Bits=atoi(argv[1]); Pmod=strtoull(argv[2],0,10); Csmall=strtoull(argv[3],0,10);
    Am=strtoull(argv[4],0,10); Bm=strtoull(argv[5],0,10); Rord=strtoull(argv[6],0,10);
    Pt P={strtoull(argv[7],0,10),strtoull(argv[8],0,10),0};
    int T=atoi(argv[9]); int istart=atoi(argv[10]); int icount=atoi(argv[11]);
    uint64_t seedbase=strtoull(argv[12],0,10);
    Mask=(Bits>=64)?~0ULL:(((uint64_t)1<<Bits)-1);
    (void)Bm;
    // sanity: P on curve, [r]P = O
    if(madd(mmul(P.y,P.y),0)!=madd(madd(mmul(mmul(P.x,P.x),P.x),mmul(Am,P.x)),Bm)){fprintf(stderr,"P not on curve\n");return 2;}
    Pt rP=scalar_mul(Rord,P); if(!rP.inf){fprintf(stderr,"[r]P != O\n");return 2;}

    comb_init(P);
    // jump table
    rng_state=seedbase^0xABCDEF1234567ULL;
    uint64_t jump_s[NJUMP]; Pt jump_p[NJUMP];
    for(int j=0;j<NJUMP;j++){ jump_s[j]=1+rnd_mod_r(); jump_p[j]=scalar_mul(jump_s[j],P); }

    for(int inst=istart;inst<istart+icount;inst++){
        rng_state=seedbase + (uint64_t)inst*0x100000001B3ULL + (uint64_t)T*1000003ULL;
        uint64_t ks[MAXT]; Pt Q[MAXT];
        for(int i=0;i<T;i++){ ks[i]=1+rnd_mod_r(); Q[i]=scalar_mul(ks[i],P); }
        for(int i=0;i<=T;i++){ dsu_parent[i]=i; dsu_sign[i]=1; dsu_c[i]=0; }
        dp_init();
        uint64_t additions=0,seeding=0,trails=0,collisions=0,useful=0,aborted=0;
        uint64_t src_counter=0;
        // trail state
        uint64_t tx[W],ty[W],ta[W]; int tsrc[W]; int tlen[W];
        // seed function inline via lambda-like block using goto-free helper arrays
        for(int w=0;w<W;w++){
            int src=(int)(src_counter++%(T+1)); tsrc[w]=src;
            uint64_t a=rnd_mod_r(); ta[w]=a;
            int sadds; Pt base=comb_mul(a,&sadds); seeding+=sadds;
            if(src==0){ tx[w]=base.x; ty[w]=base.y; }
            else{
                Jac J={base.x,base.y,1,0}; if(base.inf){J.inf=1;}
                Pt pt=jac_to_affine(jac_mixed_add(J,Q[src-1])); seeding+=1;
                if(pt.inf){ w--; continue; }
                tx[w]=pt.x; ty[w]=pt.y;
            }
            tlen[w]=0; trails++;
        }
        int solved=0;
        uint64_t dxs[W],dys[W],invs[W],prefix[W];
        int jidx[W];
        while(solved<T){
            for(int w=0;w<W;w++){
                int j=(tx[w]>>8)&(NJUMP-1); jidx[w]=j;
                dxs[w]=msub(jump_p[j].x,tx[w]);
                dys[w]=msub(jump_p[j].y,ty[w]);
                if(dxs[w]==0) dxs[w]=1; // special, handled below by flag via dx recompute
            }
            // batch inversion
            prefix[0]=dxs[0];
            for(int w=1;w<W;w++) prefix[w]=mmul(prefix[w-1],dxs[w]);
            uint64_t inv_all=minv(prefix[W-1]);
            for(int w=W-1;w>=0;w--){
                uint64_t prev=(w==0)?1:prefix[w-1];
                invs[w]=mmul(inv_all,prev);
                inv_all=mmul(inv_all,dxs[w]);
            }
            additions+=W;
            for(int w=0;w<W;w++){
                int j=jidx[w];
                uint64_t real_dx=msub(jump_p[j].x,tx[w]);
                int restart=0;
                if(real_dx==0){
                    // doubling or infinity
                    if(madd(ty[w],jump_p[j].y)==0){ restart=1; aborted++; }
                    else{
                        uint64_t lam=mmul(madd(mmul(3,mmul(tx[w],tx[w])),Am),minv(mmul(2,ty[w])));
                        uint64_t x3=msub(msub(mmul(lam,lam),tx[w]),tx[w]);
                        uint64_t y3=msub(mmul(lam,msub(tx[w],x3)),ty[w]);
                        tx[w]=x3; ty[w]=y3;
                    }
                }else{
                    uint64_t lam=mmul(dys[w],invs[w]);
                    uint64_t x3=msub(msub(mmul(lam,lam),tx[w]),jump_p[j].x);
                    uint64_t y3=msub(mmul(lam,msub(tx[w],x3)),ty[w]);
                    tx[w]=x3; ty[w]=y3;
                }
                ta[w]+=jump_s[j]; if(ta[w]>=Rord)ta[w]-=Rord;
                tlen[w]++;
                if(!restart && (tx[w]&DPMASK)==0){
                    DPEnt old;
                    if(dp_insert(tx[w],ty[w],ta[w],tsrc[w],&old)){
                        collisions++;
                        int sign=(old.y==ty[w])?1:-1;
                        if(sign==1||madd(old.y,ty[w])==0){
                            // k_new - sign*k_old = sign*old.a - ta (mod r)
                            __int128 d=(__int128)sign*old.a - (__int128)ta[w];
                            int64_t mod=(int64_t)Rord; int64_t dv=(int64_t)(d%mod); if(dv<0)dv+=mod;
                            if(!(tsrc[w]==old.src && sign==1 && ta[w]==old.a)){
                                if(dsu_union(tsrc[w],old.src,sign,(uint64_t)dv)) useful++;
                            }
                        }
                    }
                    restart=1;
                }
                if(tlen[w]>TRAILCAP){ restart=1; aborted++; }
                if(restart){
                    int src=(int)(src_counter++%(T+1)); tsrc[w]=src;
                    uint64_t a=rnd_mod_r(); ta[w]=a;
                    int sadds; Pt base=comb_mul(a,&sadds); seeding+=sadds;
                    if(src==0){ tx[w]=base.x; ty[w]=base.y; }
                    else{
                        Jac J={base.x,base.y,1,base.inf};
                        Pt pt=jac_to_affine(jac_mixed_add(J,Q[src-1])); seeding+=1;
                        if(pt.inf){ tx[w]=P.x; ty[w]=P.y; ta[w]=1; tsrc[w]=0; }
                        else{ tx[w]=pt.x; ty[w]=pt.y; }
                    }
                    tlen[w]=0; trails++;
                }
            }
            // count solved
            int s0; uint64_t c0; int root0=dsu_find(0,&s0,&c0);
            solved=0;
            for(int i=1;i<=T;i++){ int s; uint64_t c; if(dsu_find(i,&s,&c)==root0) solved++; }
        }
        // recover and verify
        int s0; uint64_t c0; dsu_find(0,&s0,&c0);
        // k_0 = s0*K + c0 = 0 => K = -s0*c0
        __int128 Kval=-(__int128)s0*c0; int64_t mod=(int64_t)Rord;
        int64_t Kv=(int64_t)(Kval%mod); if(Kv<0)Kv+=mod;
        int verified=0;
        for(int i=1;i<=T;i++){
            int s; uint64_t c; dsu_find(i,&s,&c);
            __int128 kv=(__int128)s*Kv + c; int64_t k=(int64_t)(kv%mod); if(k<0)k+=mod;
            Pt chk=scalar_mul((uint64_t)k,P);
            if((uint64_t)k==ks[i-1] && !chk.inf && chk.x==Q[i-1].x && chk.y==Q[i-1].y) verified++;
            else fprintf(stderr,"verify fail bits=%d T=%d inst=%d i=%d\n",Bits,T,inst,i);
        }
        printf("{\"bits\":%d,\"T\":%d,\"inst\":%d,\"additions\":%llu,\"seeding_additions\":%llu,\"trails\":%llu,\"dps\":%llu,\"collisions\":%llu,\"useful_edges\":%llu,\"aborted\":%llu,\"verified\":%d,\"ks\":[",
            Bits,T,inst,(unsigned long long)additions,(unsigned long long)seeding,(unsigned long long)trails,(unsigned long long)dpcount,(unsigned long long)collisions,(unsigned long long)useful,(unsigned long long)aborted,verified);
        for(int i=0;i<T;i++) printf("%s%llu",i?",":"",(unsigned long long)ks[i]);
        printf("],\"Q\":[");
        for(int i=0;i<T;i++) printf("%s[%llu,%llu]",i?",":"",(unsigned long long)Q[i].x,(unsigned long long)Q[i].y);
        printf("]}\n");
        fflush(stdout);
        free(dptab);
    }
    return 0;
}
