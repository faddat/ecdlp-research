// T-1580: plain r-adding DP rho (rule 0) vs negation-map walk (rule 1:
// canonical {W,-W} representative with y in lower half, sign tracked in
// coefficients). Curves y^2=x^3+b from curves1566.json; the endomorphism
// phi is NOT used (beta/lam args passed as 1). J=256 hash jump index on x,
// DP on low DB bits of x (plain DP key also includes y-half sign),
// DP-continuing walk, cycle escape lags 2-4 (index+1), W=16 walkers.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
static uint64_t Pmod,Rmod,Beta,Beta2,Lam,Lam2,Csmall;
static inline uint64_t mulp(uint64_t a,uint64_t b){
    /* p = 2^40 - Csmall, Csmall < 2^14, a,b < p (or small constant times <p) */
    unsigned __int128 x=(unsigned __int128)a*b;
    uint64_t hi=(uint64_t)(x>>40);
    uint64_t lo=(uint64_t)x&((1ULL<<40)-1);
    unsigned __int128 t=(unsigned __int128)lo+(unsigned __int128)hi*Csmall;
    uint64_t t2=((uint64_t)t&((1ULL<<40)-1))+((uint64_t)(t>>40))*Csmall;
    if(t2>=Pmod)t2-=Pmod;
    return t2;
}
static inline uint64_t mulr(uint64_t a,uint64_t b){return (uint64_t)(((unsigned __int128)a*b)%Rmod);}
static inline uint64_t addp(uint64_t a,uint64_t b){uint64_t s=a+b;if(s>=Pmod)s-=Pmod;return s;}
static inline uint64_t subp(uint64_t a,uint64_t b){return a>=b?a-b:a+Pmod-b;}
static inline uint64_t addr(uint64_t a,uint64_t b){uint64_t s=a+b;if(s>=Rmod)s-=Rmod;return s;}
static inline uint64_t subr(uint64_t a,uint64_t b){return a>=b?a-b:a+Rmod-b;}
static uint64_t modinv(uint64_t a,uint64_t mod){
    int64_t t=0,newt=1;uint64_t r=mod,newr=a;
    while(newr){uint64_t q=r/newr;int64_t tmp=(int64_t)((__int128)t-(__int128)q*newt);
        t=newt;newt=tmp;uint64_t tmp2=r-q*newr;r=newr;newr=tmp2;}
    if(t<0)t+=(int64_t)mod;return (uint64_t)t;
}
static uint64_t splitmix64(uint64_t x){
    x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);
}
typedef struct{uint64_t X,Y,Z;} Jac;
static Jac jac_double(Jac A){
    if(A.Z==0||A.Y==0){Jac I={0,1,0};return I;}
    uint64_t YY=mulp(A.Y,A.Y),S=mulp(4,mulp(A.X,YY)),M=mulp(3,mulp(A.X,A.X));
    uint64_t X3=subp(mulp(M,M),addp(S,S));
    uint64_t Y3=subp(mulp(M,subp(S,X3)),mulp(8,mulp(YY,YY)));
    uint64_t Z3=mulp(2,mulp(A.Y,A.Z));Jac R={X3,Y3,Z3};return R;
}
static Jac jac_add_affine(Jac A,uint64_t x2,uint64_t y2){
    if(A.Z==0){Jac R={x2,y2,1};return R;}
    uint64_t Z1Z1=mulp(A.Z,A.Z),U2=mulp(x2,Z1Z1),S2=mulp(y2,mulp(A.Z,Z1Z1));
    uint64_t H=subp(U2,A.X),Rr=subp(S2,A.Y);
    if(H==0){if(Rr==0)return jac_double(A);Jac I={0,1,0};return I;}
    uint64_t HH=mulp(H,H),HHH=mulp(H,HH),X1HH=mulp(A.X,HH);
    uint64_t X3=subp(subp(mulp(Rr,Rr),HHH),addp(X1HH,X1HH));
    uint64_t Y3=subp(mulp(Rr,subp(X1HH,X3)),mulp(A.Y,HHH));
    uint64_t Z3=mulp(A.Z,H);Jac R={X3,Y3,Z3};return R;
}
static uint64_t Px,Py,Qx,Qy;
static int shamir(uint64_t a,uint64_t b,uint64_t*ox,uint64_t*oy){
    Jac R={0,1,0};int top=63-__builtin_clzll(a|b);
    for(int i=top;i>=0;i--){R=jac_double(R);
        if((a>>i)&1)R=jac_add_affine(R,Px,Py);
        if((b>>i)&1)R=jac_add_affine(R,Qx,Qy);}
    if(R.Z==0)return 0;
    uint64_t iz=modinv(R.Z,Pmod),iz2=mulp(iz,iz);
    *ox=mulp(R.X,iz2);*oy=mulp(R.Y,mulp(iz2,iz));return 1;
}
static uint64_t TPx[64],TPy[64],TQx[64],TQy[64];static int tables_ready=0;
static void build_tables(void){
    Jac A={Px,Py,1},B={Qx,Qy,1};
    for(int k=0;k<64;k++){
        uint64_t iz=modinv(A.Z,Pmod),iz2=mulp(iz,iz);
        TPx[k]=mulp(A.X,iz2);TPy[k]=mulp(A.Y,mulp(iz2,iz));
        iz=modinv(B.Z,Pmod);iz2=mulp(iz,iz);
        TQx[k]=mulp(B.X,iz2);TQy[k]=mulp(B.Y,mulp(iz2,iz));
        A=jac_double(A);B=jac_double(B);
    }
    tables_ready=1;
}
static int shamir_fast(uint64_t a,uint64_t b,uint64_t*ox,uint64_t*oy){
    if(!tables_ready)build_tables();
    Jac R={0,1,0};
    while(a){int k=__builtin_ctzll(a);R=jac_add_affine(R,TPx[k],TPy[k]);a&=a-1;}
    while(b){int k=__builtin_ctzll(b);R=jac_add_affine(R,TQx[k],TQy[k]);b&=b-1;}
    if(R.Z==0)return 0;
    uint64_t iz=modinv(R.Z,Pmod),iz2=mulp(iz,iz);
    *ox=mulp(R.X,iz2);*oy=mulp(R.Y,mulp(iz2,iz));return 1;
}
#ifndef JVAL
#define JVAL 32
#endif
#define J JVAL
#define W 64
static uint64_t JumpX[J],JumpY[J],JumpA[J],JumpB[J];
typedef struct{uint64_t x,y,a,b,rng,hist[12];uint64_t steps;int depth;} Walker;
static void start_walker(Walker*w){
    while(1){
        uint64_t a=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t b=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t x,y;if(!shamir_fast(a,b,&x,&y))continue;
        w->x=x;w->y=y;w->a=a;w->b=b;w->steps=0;w->depth=0;
        for(int i=0;i<12;i++)w->hist[i]=UINT64_MAX;
        return;
    }
}

#define GMAX 64
typedef struct{uint64_t x,y,hist[12];int depth,age,spawn_lag,active,counted12;} Ghost;
static Ghost ghosts[GMAX];
static uint64_t ghost_cyc[7]={0},ghost_elig[7]={0},ghosts_spawned=0,ghosts_dropped=0;
typedef struct{uint64_t key,a,b;int sign;} DPEnt;
int main(int argc,char**argv){
    // p r Px Py Qx Qy beta lam rule db seed
    if(argc!=13){fprintf(stderr,"argc %d\n",argc);return 2;}
    Pmod=strtoull(argv[1],0,10);Rmod=strtoull(argv[2],0,10);
    Px=strtoull(argv[3],0,10);Py=strtoull(argv[4],0,10);
    Qx=strtoull(argv[5],0,10);Qy=strtoull(argv[6],0,10);
    Beta=strtoull(argv[7],0,10);Lam=strtoull(argv[8],0,10);
    int rule=atoi(argv[9]);int db=atoi(argv[10]);uint64_t seed=strtoull(argv[11],0,10);Csmall=strtoull(argv[12],0,10);
    Beta2=mulp(Beta,Beta);Lam2=mulr(Lam,Lam);
    for(int j=0;j<J;j++){
        uint64_t s=splitmix64(seed^(0x4a554d50ULL+(uint64_t)j*0x100000001b3ULL));
        uint64_t a=1+splitmix64(s)%(Rmod-2),b=1+splitmix64(s^0xabcdefULL)%(Rmod-2);
        JumpA[j]=a;JumpB[j]=b;
        if(!shamir(a,b,&JumpX[j],&JumpY[j])){fprintf(stderr,"jump identity\n");return 3;}
    }
    Walker ws[W];
    for(int i=0;i<W;i++){ws[i].rng=splitmix64(seed^(0x57414c4bULL+(uint64_t)i*0x9e3779b97f4a7c15ULL));start_walker(&ws[i]);}
    int dpsz=1<<18;DPEnt*dp=calloc(dpsz,sizeof(DPEnt));
    uint64_t dpmask=(1ULL<<db)-1;
    double sqrtr=sqrt((double)Rmod);
    uint64_t global_cap=(uint64_t)(8.0*sqrtr),walker_cap=(uint64_t)sqrtr;
    uint64_t additions=0,cycles=0,cyc_lag[13]={0},elig[13]={0},depth_hist[13]={0},esc_short=0,escapes=0,dp_count=0,post_dp=0,forced=0,capped=0,useless=0,restarts=0;
    uint64_t found_k=0;int found=0;
    uint64_t dx[W+GMAX],dy[W+GMAX],pref[W+GMAX],invdx[W+GMAX],xcan[W],ycan[W],acan[W],bcan[W];
    uint64_t gxcan[GMAX],gycan[GMAX];int gjidx[GMAX],glist[GMAX];
    int jidx[W],isdp[W];
    while(!found && additions<global_cap){
        for(int i=0;i<W;i++){
            Walker*w=&ws[i];
            uint64_t x=w->x,y=w->y;
            uint64_t xc=x;
            int neg=(rule>=1 && y>Pmod-y);
            uint64_t yc=neg?Pmod-y:y;
            uint64_t a=w->a,b=w->b;
            if(neg){a=a?Rmod-a:0;b=b?Rmod-b:0;}
            xcan[i]=xc;ycan[i]=yc;acan[i]=a;bcan[i]=b;
            // cycle lags 2-4: hist[0]=prev step x_can, hist[1]=lag2, etc.
            int cyc=0;int short_cyc=0;int min_lag=99;int lag12_match=0;
            depth_hist[w->depth<12?w->depth:12]++;
            for(int lag=0;lag<12;lag++){if(w->hist[lag]==xc){cyc_lag[lag+1]++;
                if(lag+1<min_lag&&lag>=1)min_lag=lag+1;
                if(lag==11)lag12_match=1;
                if(rule==2){if(lag==11)cyc=1;else if(lag>=1)short_cyc=1;}
                else if(lag>=1)cyc=1;}}
            if(cyc&&rule==1&&!lag12_match&&min_lag<12){
                int slot=-1;for(int gi=0;gi<GMAX;gi++)if(!ghosts[gi].active){slot=gi;break;}
                if(slot<0)ghosts_dropped++;
                else{Ghost*g=&ghosts[slot];g->x=xc;g->y=yc;g->depth=w->depth;g->age=0;
                     g->spawn_lag=min_lag;g->active=1;g->counted12=0;
                     for(int lag=0;lag<12;lag++)g->hist[lag]=w->hist[lag];
                     ghosts_spawned++;}
            }
            if(cyc){cycles++;escapes++;start_walker(w);
                x=w->x;y=w->y;xc=x;neg=(rule==1 && y>Pmod-y);yc=neg?Pmod-y:y;
                a=w->a;b=w->b;if(neg){a=a?Rmod-a:0;b=b?Rmod-b:0;}
                xcan[i]=xc;ycan[i]=yc;acan[i]=a;bcan[i]=b;cyc=0;short_cyc=0;}
            // DP test
            isdp[i]=((xc&dpmask)==0);
            if(isdp[i]){
                dp_count++;
                int sgn=(yc*2>Pmod)?1:0;
                uint64_t h=splitmix64(xc^0x4450ULL^(uint64_t)sgn)&(dpsz-1);
                while(dp[h].key!=0 && !(dp[h].key==xc+1&&dp[h].sign==sgn))h=(h+1)&(dpsz-1);
                if(dp[h].key==0){dp[h].key=xc+1;dp[h].sign=sgn;dp[h].a=a;dp[h].b=b;}
                else if(dp[h].a==a && dp[h].b==b){useless++;}
                else{
                    uint64_t db_=subr(b,dp[h].b);
                    if(db_==0){useless++;}
                    else{
                        found_k=mulr(subr(dp[h].a,a),modinv(db_,Rmod));
                        found=1;
                    }
                }
            }
            int idx=(int)((xc*0x9E3779B97F4A7C15ULL)>>(64-__builtin_ctz(J)));
            if(short_cyc){idx=(idx+1)&(J-1);esc_short++;}
            
            if(isdp[i]){post_dp++;if(idx==0)forced++;}
            jidx[i]=idx;
            dx[i]=subp(JumpX[idx],xc);dy[i]=subp(JumpY[idx],yc);
            if(dx[i]==0){ // escape to next jump
                idx=(idx+1)&(J-1);jidx[i]=idx;escapes++;
                dx[i]=subp(JumpX[idx],xc);dy[i]=subp(JumpY[idx],yc);
                if(dx[i]==0){dx[i]=1;dy[i]=0;}
            }
            // shift history
            for(int lag=11;lag>0;lag--)w->hist[lag]=w->hist[lag-1];w->hist[0]=xc;if(w->depth<12)w->depth++;
        }
        if(found)break;
        int ng=0;
        for(int gi=0;gi<GMAX;gi++){Ghost*g=&ghosts[gi];if(!g->active)continue;
            glist[ng]=gi;g->age++;
            uint64_t gxc=g->x;int gneg=(g->y>Pmod-g->y);uint64_t gyc=gneg?Pmod-g->y:g->y;
            gxcan[ng]=gxc;gycan[ng]=gyc;
            int idx=(int)((gxc*0x9E3779B97F4A7C15ULL)>>(64-__builtin_ctz(J)));
            gjidx[ng]=idx;
            dx[W+ng]=subp(JumpX[idx],gxc);dy[W+ng]=subp(JumpY[idx],gyc);
            if(dx[W+ng]==0){idx=(idx+1)&(J-1);gjidx[ng]=idx;
                dx[W+ng]=subp(JumpX[idx],gxc);dy[W+ng]=subp(JumpY[idx],gyc);
                if(dx[W+ng]==0){dx[W+ng]=1;dy[W+ng]=0;}}
            for(int lag=11;lag>0;lag--)g->hist[lag]=g->hist[lag-1];
            g->hist[0]=gxc;
            ng++;
        }
        int nb=W+ng;
        pref[0]=dx[0];
        for(int i=1;i<nb;i++)pref[i]=mulp(pref[i-1],dx[i]);
        uint64_t inv=modinv(pref[nb-1],Pmod);
        for(int i=nb-1;i>0;i--){invdx[i]=mulp(inv,pref[i-1]);inv=mulp(inv,dx[i]);}
        invdx[0]=inv;
        for(int i=0;i<W;i++){
            int j=jidx[i];
            uint64_t lam=mulp(dy[i],invdx[i]);
            uint64_t x3=subp(subp(mulp(lam,lam),xcan[i]),JumpX[j]);
            uint64_t y3=subp(mulp(lam,subp(xcan[i],x3)),ycan[i]);
            ws[i].x=x3;ws[i].y=y3;
            ws[i].a=addr(acan[i],JumpA[j]);ws[i].b=addr(bcan[i],JumpB[j]);
            additions++;ws[i].steps++;
            if(ws[i].steps>walker_cap){capped++;restarts++;start_walker(&ws[i]);}
        }
        for(int q=0;q<ng;q++){Ghost*g=&ghosts[glist[q]];int j=gjidx[q];
            uint64_t lam=mulp(dy[W+q],invdx[W+q]);
            uint64_t x3=subp(subp(mulp(lam,lam),gxcan[q]),JumpX[j]);
            uint64_t y3=subp(mulp(lam,subp(gxcan[q],x3)),gycan[q]);
            g->x=x3;g->y=y3;
            for(int k=1;k<=6;k++){int lag=2*k;
                if(g->spawn_lag<lag&&g->age<=lag&&g->depth+g->age>=lag){
                    ghost_elig[k]++;
                    if(g->hist[lag-1]==x3&&!(lag==12&&g->counted12)){
                        int clean=1;
                        for(int l=1;l<lag&&clean;l++)if(g->hist[l-1]==x3)clean=0;
                        for(int a=0;a<lag&&clean;a++)for(int b=a+1;b<lag;b++)
                            if(g->hist[a]==g->hist[b]){clean=0;break;}
                        if(clean){ghost_cyc[k]++;if(lag==12)g->counted12=1;}
                    }
                }}
            if(g->age>=12)g->active=0;
        }
    }
    for(int lag=1;lag<=12;lag++)for(int d=lag;d<=12;d++)elig[lag]+=depth_hist[d];
    int verified=0;
    if(found){uint64_t vx,vy;if(shamir(found_k,0,&vx,&vy)&&vx==Qx&&vy==Qy)verified=1;}
    printf("{\"found\":%d,\"verified\":%d,\"k\":%llu,\"additions\":%llu,\"cycles\":%llu,\"escapes\":%llu,\"dp_count\":%llu,\"post_dp\":%llu,\"forced\":%llu,\"capped\":%llu,\"useless\":%llu,\"restarts\":%llu,\"cyc1\":%llu,\"cyc2\":%llu,\"cyc3\":%llu,\"cyc4\":%llu,\"cyc5\":%llu,\"cyc6\":%llu,\"cyc7\":%llu,\"cyc8\":%llu,\"cyc9\":%llu,\"cyc10\":%llu,\"cyc11\":%llu,\"cyc12\":%llu,\"esc_short\":%llu,\"elig2\":%llu,\"elig4\":%llu,\"elig6\":%llu,\"elig8\":%llu,\"elig10\":%llu,\"elig12\":%llu,\"ghosts\":%llu,\"ghosts_dropped\":%llu,\"gcyc\":[%llu,%llu,%llu,%llu,%llu,%llu],\"gelig\":[%llu,%llu,%llu,%llu,%llu,%llu]}\n",
        found,verified,(unsigned long long)found_k,(unsigned long long)additions,(unsigned long long)cycles,
        (unsigned long long)escapes,(unsigned long long)dp_count,(unsigned long long)post_dp,(unsigned long long)forced,
        (unsigned long long)capped,(unsigned long long)useless,(unsigned long long)restarts,(unsigned long long)cyc_lag[1],(unsigned long long)cyc_lag[2],(unsigned long long)cyc_lag[3],(unsigned long long)cyc_lag[4],(unsigned long long)cyc_lag[5],(unsigned long long)cyc_lag[6],(unsigned long long)cyc_lag[7],(unsigned long long)cyc_lag[8],(unsigned long long)cyc_lag[9],(unsigned long long)cyc_lag[10],(unsigned long long)cyc_lag[11],(unsigned long long)cyc_lag[12],(unsigned long long)esc_short,(unsigned long long)elig[2],(unsigned long long)elig[4],(unsigned long long)elig[6],(unsigned long long)elig[8],(unsigned long long)elig[10],(unsigned long long)elig[12],(unsigned long long)ghosts_spawned,(unsigned long long)ghosts_dropped,(unsigned long long)ghost_cyc[1],(unsigned long long)ghost_cyc[2],(unsigned long long)ghost_cyc[3],(unsigned long long)ghost_cyc[4],(unsigned long long)ghost_cyc[5],(unsigned long long)ghost_cyc[6],(unsigned long long)ghost_elig[1],(unsigned long long)ghost_elig[2],(unsigned long long)ghost_elig[3],(unsigned long long)ghost_elig[4],(unsigned long long)ghost_elig[5],(unsigned long long)ghost_elig[6]);
    return found&&verified?0:4;
}
