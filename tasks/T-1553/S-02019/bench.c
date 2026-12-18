// Jump-table size J vs step cost/additions: plain r-adding DP rho, affine walk,
// Montgomery batch inversion across W=16 lockstep walkers. Sparse prime
// p = 2^bits - d (d small) allows fold reduction; disclosed in report.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
static uint64_t Pmod,Rmod,PD,PMASK; static int PBITS;
static inline uint64_t mulp(uint64_t a,uint64_t b){
    unsigned __int128 n=(unsigned __int128)a*b;
    uint64_t s=((uint64_t)n&PMASK)+(uint64_t)(n>>PBITS)*PD;
    uint64_t s2=(s&PMASK)+(s>>PBITS)*PD;
    if(s2>=Pmod)s2-=Pmod; return s2;
}
static inline uint64_t mulr(uint64_t a,uint64_t b){ return (uint64_t)(((unsigned __int128)a*b)%Rmod); }
static inline uint64_t addp(uint64_t a,uint64_t b){ uint64_t s=a+b; if(s>=Pmod)s-=Pmod; return s; }
static inline uint64_t subp(uint64_t a,uint64_t b){ return a>=b?a-b:a+Pmod-b; }
static inline uint64_t addr(uint64_t a,uint64_t b){ uint64_t s=a+b; if(s>=Rmod)s-=Rmod; return s; }
static inline uint64_t subr(uint64_t a,uint64_t b){ return a>=b?a-b:a+Rmod-b; }
static uint64_t modinv(uint64_t a,uint64_t mod){
    int64_t t=0,newt=1; uint64_t r=mod,newr=a;
    while(newr){ uint64_t q=r/newr; int64_t tmp=(int64_t)((__int128)t-(__int128)q*newt);
        t=newt;newt=tmp; uint64_t tmp2=r-q*newr;r=newr;newr=tmp2; }
    if(t<0)t+=(int64_t)mod; return (uint64_t)t;
}
static uint64_t splitmix64(uint64_t x){
    x+=0x9e3779b97f4a7c15ULL; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL; return x^(x>>31);
}
typedef struct{uint64_t X,Y,Z;} Jac;
static Jac jac_double(Jac A){
    if(A.Z==0||A.Y==0){Jac I={0,1,0};return I;}
    uint64_t YY=mulp(A.Y,A.Y);
    uint64_t S=mulp(4,mulp(A.X,YY));
    uint64_t M=mulp(3,mulp(A.X,A.X));
    uint64_t X3=subp(mulp(M,M),addp(S,S));
    uint64_t Y3=subp(mulp(M,subp(S,X3)),mulp(8,mulp(YY,YY)));
    uint64_t Z3=mulp(2,mulp(A.Y,A.Z));
    Jac R={X3,Y3,Z3};return R;
}
static Jac jac_add_affine(Jac A,uint64_t x2,uint64_t y2){
    if(A.Z==0){Jac R={x2,y2,1};return R;}
    uint64_t Z1Z1=mulp(A.Z,A.Z);
    uint64_t U2=mulp(x2,Z1Z1);
    uint64_t S2=mulp(y2,mulp(A.Z,Z1Z1));
    uint64_t H=subp(U2,A.X); uint64_t Rr=subp(S2,A.Y);
    if(H==0){ if(Rr==0)return jac_double(A); Jac I={0,1,0};return I; }
    uint64_t HH=mulp(H,H),HHH=mulp(H,HH),X1HH=mulp(A.X,HH);
    uint64_t X3=subp(subp(mulp(Rr,Rr),HHH),addp(X1HH,X1HH));
    uint64_t Y3=subp(mulp(Rr,subp(X1HH,X3)),mulp(A.Y,HHH));
    uint64_t Z3=mulp(A.Z,H);
    Jac R={X3,Y3,Z3};return R;
}
static uint64_t Px,Py,Qx,Qy;
// [a]P+[b]Q affine via Shamir; returns 0 if identity
static int shamir(uint64_t a,uint64_t b,uint64_t*ox,uint64_t*oy){
    Jac R={0,1,0};
    int top=63-__builtin_clzll(a|b);
    for(int i=top;i>=0;i--){
        R=jac_double(R);
        if((a>>i)&1)R=jac_add_affine(R,Px,Py);
        if((b>>i)&1)R=jac_add_affine(R,Qx,Qy);
    }
    if(R.Z==0)return 0;
    uint64_t iz=modinv(R.Z,Pmod),iz2=mulp(iz,iz);
    *ox=mulp(R.X,iz2); *oy=mulp(R.Y,mulp(iz2,iz)); return 1;
}
static int Jglob;
static uint64_t *JumpX,*JumpY,*JumpA,*JumpB;
typedef struct{uint64_t x,y,a,b,trail_len,rng,prev_x,prev_y;} Walker;
static void start_trail(Walker*w){
    while(1){
        uint64_t a=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t b=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t x,y;
        if(!shamir(a,b,&x,&y))continue;
        w->x=x;w->y=y;w->a=a;w->b=b;w->trail_len=0;w->prev_x=UINT64_MAX;w->prev_y=0;
        return;
    }
}
static inline uint64_t hashx(uint64_t x){
    uint64_t h=x^(x>>33); h*=0xff51afd7ed558ccdULL; h^=h>>33; return h;
}
typedef struct{uint64_t x,y,a,b,trail;int occ;} DPEnt;
#define W 16
int main(int argc,char**argv){
    // p r Px Py Qx Qy J dpbits seed
    if(argc!=11){fprintf(stderr,"argc\n");return 2;}
    Pmod=strtoull(argv[1],0,10);Rmod=strtoull(argv[2],0,10);
    Px=strtoull(argv[3],0,10);Py=strtoull(argv[4],0,10);
    Qx=strtoull(argv[5],0,10);Qy=strtoull(argv[6],0,10);
    Jglob=atoi(argv[7]); int dpbits=atoi(argv[8]);
    uint64_t seed=strtoull(argv[9],0,10); double capmult=atof(argv[10]);
    PBITS=64-__builtin_clzll(Pmod); // p in (2^(bits-1),2^bits); sparse p=2^bits-d
    // recover bits: p close to 2^PBITS? Actually PBITS = floor(log2 p)+1 = bits if p>2^(bits-1)
    PD=(1ULL<<PBITS)-Pmod; PMASK=(1ULL<<PBITS)-1;
    if(PD>100000){fprintf(stderr,"p not sparse d=%llu\n",(unsigned long long)PD);return 2;}
    JumpX=malloc(Jglob*8);JumpY=malloc(Jglob*8);JumpA=malloc(Jglob*8);JumpB=malloc(Jglob*8);
    struct timespec p0,p1; clock_gettime(CLOCK_MONOTONIC,&p0);
    for(int j=0;j<Jglob;j++){
        uint64_t s=splitmix64(seed^(0x4a554d50ULL+(uint64_t)j*0x100000001b3ULL));
        uint64_t a=1+splitmix64(s)%(Rmod-2);
        uint64_t b=1+splitmix64(s^0xabcdefULL)%(Rmod-2);
        JumpA[j]=a;JumpB[j]=b;
        if(!shamir(a,b,&JumpX[j],&JumpY[j])){j--; /* astronomically unlikely; would desync table, abort instead */ fprintf(stderr,"jump identity\n"); return 3;}
    }
    clock_gettime(CLOCK_MONOTONIC,&p1);
    uint64_t precomp_ns=(uint64_t)(p1.tv_sec-p0.tv_sec)*1000000000ULL+(uint64_t)(p1.tv_nsec-p0.tv_nsec);
    Walker ws[W];
    for(int i=0;i<W;i++){ws[i].rng=splitmix64(seed^(0x57414c4bULL+(uint64_t)i*0x9e3779b97f4a7c15ULL));start_trail(&ws[i]);}
    int dpsz=1<<19; DPEnt*dp=calloc(dpsz,sizeof(DPEnt));
    uint64_t dpmask=(1ULL<<dpbits)-1, trail_cap=capmult>0?(uint64_t)(capmult*(double)(1ULL<<dpbits)):UINT64_MAX;
    uint64_t dx[W],dy[W],pref[W],invdx[W],hashv[W]; int jidx[W],restart[W];
    uint64_t escapes=0,additions=0,dp_count=0,dp_stored=0,capped=0,useless=0,dxzero=0,capped_add=0,coll_cur=0,coll_stored=0;
    uint64_t found_k=0; int found=0;
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    while(!found){
        for(int i=0;i<W;i++){
            uint64_t h=hashx(ws[i].x); hashv[i]=h;
            int j=(int)(((h>>32)*(uint64_t)Jglob)>>32);
            jidx[i]=j;
            dx[i]=subp(JumpX[j],ws[i].x); dy[i]=subp(JumpY[j],ws[i].y);
            restart[i]=(dx[i]==0);
            if(restart[i]){dx[i]=1;dy[i]=0;dxzero++;}
        }
        pref[0]=dx[0];
        for(int i=1;i<W;i++)pref[i]=mulp(pref[i-1],dx[i]);
        uint64_t inv=modinv(pref[W-1],Pmod);
        for(int i=W-1;i>0;i--){invdx[i]=mulp(inv,pref[i-1]);inv=mulp(inv,dx[i]);}
        invdx[0]=inv;
        for(int i=0;i<W;i++){
            if(restart[i])continue;
            int j=jidx[i];
            uint64_t lam=mulp(dy[i],invdx[i]);
            uint64_t x3=subp(subp(mulp(lam,lam),ws[i].x),JumpX[j]);
            uint64_t y3=subp(mulp(lam,subp(ws[i].x,x3)),ws[i].y);
            uint64_t a=addr(ws[i].a,JumpA[j]), b=addr(ws[i].b,JumpB[j]);
            additions++; ws[i].trail_len++;
            int esc=0;
            while(x3==ws[i].prev_x && y3==ws[i].prev_y && esc<8){
                int j2=(j+1+esc)%Jglob; esc++; escapes++;
                uint64_t dx2=subp(JumpX[j2],ws[i].x);
                if(dx2==0)continue;
                uint64_t lam2=mulp(subp(JumpY[j2],ws[i].y),modinv(dx2,Pmod));
                x3=subp(subp(mulp(lam2,lam2),ws[i].x),JumpX[j2]);
                y3=subp(mulp(lam2,subp(ws[i].x,x3)),ws[i].y);
                a=addr(ws[i].a,JumpA[j2]); b=addr(ws[i].b,JumpB[j2]);
                additions++; ws[i].trail_len++;
            }
            ws[i].prev_x=ws[i].x; ws[i].prev_y=ws[i].y;
            ws[i].x=x3;ws[i].y=y3;ws[i].a=a;ws[i].b=b;
            hashv[i]=hashx(x3);
        }
        for(int i=0;i<W&&!found;i++){
            if(restart[i]){escapes++;start_trail(&ws[i]);continue;}
            if((hashv[i]&dpmask)==0){
                dp_count++;
                uint64_t slot=splitmix64(ws[i].x^(ws[i].y<<1))&(dpsz-1);
                int done=0;
                while(dp[slot].occ){
                    if(dp[slot].x==ws[i].x && dp[slot].y==ws[i].y){
                        uint64_t num=subr(dp[slot].a,ws[i].a);
                        uint64_t den=subr(ws[i].b,dp[slot].b);
                        if(den==0)useless++;
                        else{
                            uint64_t k=mulr(num,modinv(den,Rmod));
                            uint64_t vx,vy;
                            if(shamir(k,0,&vx,&vy)&&vx==Qx&&vy==Qy){found=1;found_k=k;coll_cur=ws[i].trail_len;coll_stored=dp[slot].trail;}
                            else useless++;
                        }
                        done=1;break;
                    }
                    slot=(slot+1)&(dpsz-1);
                }
                if(!done&&!found){
                    dp[slot].occ=1;dp[slot].x=ws[i].x;dp[slot].y=ws[i].y;
                    dp[slot].a=ws[i].a;dp[slot].b=ws[i].b;dp[slot].trail=ws[i].trail_len;dp_stored++;
                }
                if(!found)start_trail(&ws[i]);
            }else if(ws[i].trail_len>trail_cap){
                capped++;capped_add+=ws[i].trail_len;escapes++;start_trail(&ws[i]);
            }
        }
    }
    clock_gettime(CLOCK_MONOTONIC,&t1);
    uint64_t elapsed=(uint64_t)(t1.tv_sec-t0.tv_sec)*1000000000ULL+(uint64_t)(t1.tv_nsec-t0.tv_nsec);
    printf("{\"found\":%d,\"k\":%llu,\"additions\":%llu,\"elapsed_ns\":%llu,\"ns_per_step\":%.3f,"
           "\"precomp_ns\":%llu,\"dp_count\":%llu,\"dp_stored\":%llu,\"capped_trails\":%llu,"
           "\"useless_collisions\":%llu,\"dx_zero\":%llu,\"escapes\":%llu,\"capped_additions\":%llu,\"coll_trail_cur\":%llu,\"coll_trail_stored\":%llu}\n",
        found,(unsigned long long)found_k,(unsigned long long)additions,(unsigned long long)elapsed,
        additions?(double)elapsed/(double)additions:0.0,(unsigned long long)precomp_ns,
        (unsigned long long)dp_count,(unsigned long long)dp_stored,(unsigned long long)capped,
        (unsigned long long)useless,(unsigned long long)dxzero,(unsigned long long)escapes,(unsigned long long)capped_add,(unsigned long long)coll_cur,(unsigned long long)coll_stored);
    return found?0:3;
}
