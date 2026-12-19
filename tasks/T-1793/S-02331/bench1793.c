// T-1793: G6 class walk, trail policy flag: 0=continuous (record DP, keep
// walking), 1=restart-at-DP (reseed after DP insert; also reseed on cycle).
// Canonical rep: A=2 -> y in lower half. A=6 -> min-x element of mu6 orbit
// {(beta^i x, +-y)}, then y in lower half; coefficients scaled by the same
// scalar s in {+-1,+-lam,+-lam^2} so rep = a'P + b'Q exactly.
// Jump index hash(x_can) mod J; deterministic index+1 escape on any lag
// 2..12 canonical-x repeat (L=12); period-2 count = lag-2 repeats.
// DP on low DB bits of x_can, shared table, W=16 batch-inverted walkers.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
static uint64_t Pmod,Rmod,Beta,Beta2,Lam,Lam2;
static inline uint64_t mulp(uint64_t a,uint64_t b){return (uint64_t)(((unsigned __int128)a*b)%Pmod);}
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
#define JMAX 256
#define WMAX 64
static int J,W,Aord;
static uint64_t JumpX[JMAX],JumpY[JMAX],JumpA[JMAX],JumpB[JMAX];
typedef struct{uint64_t x,y,a,b,rng,hist[12];uint64_t steps;} Walker;
static void start_walker(Walker*w){
    while(1){
        uint64_t a=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t b=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t x,y;if(!shamir(a,b,&x,&y))continue;
        w->x=x;w->y=y;w->a=a;w->b=b;w->steps=0;
        for(int i=0;i<12;i++)w->hist[i]=UINT64_MAX;
        return;
    }
}
typedef struct{uint64_t key,a,b;} DPEnt;
int main(int argc,char**argv){
    // p r Px Py Qx Qy beta lam A db seed J W capf maxadd
    if(argc!=17){fprintf(stderr,"argc %d\n",argc);return 2;}
    Pmod=strtoull(argv[1],0,10);Rmod=strtoull(argv[2],0,10);
    Px=strtoull(argv[3],0,10);Py=strtoull(argv[4],0,10);
    Qx=strtoull(argv[5],0,10);Qy=strtoull(argv[6],0,10);
    Beta=strtoull(argv[7],0,10);Lam=strtoull(argv[8],0,10);
    Aord=atoi(argv[9]);int db=atoi(argv[10]);uint64_t seed=strtoull(argv[11],0,10);
    J=atoi(argv[12]);W=atoi(argv[13]);double capf=atof(argv[14]);uint64_t maxadd=strtoull(argv[15],0,10);int policy=atoi(argv[16]);
    Beta2=mulp(Beta,Beta);Lam2=mulr(Lam,Lam);
    for(int j=0;j<J;j++){
        uint64_t s=splitmix64(seed^(0x4a554d50ULL+(uint64_t)j*0x100000001b3ULL));
        uint64_t a=1+splitmix64(s)%(Rmod-2),b=1+splitmix64(s^0xabcdefULL)%(Rmod-2);
        JumpA[j]=a;JumpB[j]=b;
        if(!shamir(a,b,&JumpX[j],&JumpY[j])){fprintf(stderr,"jump identity\n");return 3;}
    }
    Walker ws[WMAX];
    for(int i=0;i<W;i++){ws[i].rng=splitmix64(seed^(0x57414c4bULL+(uint64_t)i*0x9e3779b97f4a7c15ULL));start_walker(&ws[i]);}
    int dpsz=1<<21;DPEnt*dp=calloc(dpsz,sizeof(DPEnt));
    uint64_t dpmask=(1ULL<<db)-1;
    double sqrtr=sqrt((double)Rmod);
    uint64_t walker_cap=(uint64_t)(capf*(double)(1ULL<<db)); (void)sqrtr;
    uint64_t additions=0,period2=0,escapes=0,dp_count=0,restarts=0,useless=0,dp_stored=0,merges=0,cap_events=0,dp_restarts=0,cycle_restarts=0,trails_ended_dp=0; int restart_now[WMAX]={0};
    uint64_t found_k=0;int found=0;
    uint64_t dx[WMAX],dy[WMAX],pref[WMAX],invdx[WMAX],xcan[WMAX],ycan[WMAX],acan[WMAX],bcan[WMAX];
    int jidx[WMAX];
    while(!found && additions<maxadd){
        for(int i=0;i<W;i++){
            Walker*w=&ws[i];
            uint64_t x=w->x,y=w->y,a=w->a,b=w->b;
            uint64_t xc=x,yc=y,s=1;
            if(Aord==6){
                uint64_t x1=mulp(Beta,x),x2=mulp(Beta2,x);
                if(x1<xc){xc=x1;s=Lam;}
                if(x2<xc){xc=x2;s=Lam2;}
            }
            if(y>Pmod-y){yc=Pmod-y;s=s?Rmod-s:0;}
            uint64_t ac=mulr(s,a),bc=mulr(s,b);
            xcan[i]=xc;ycan[i]=yc;acan[i]=ac;bcan[i]=bc;
            int cyc=0;
            for(int lag=1;lag<=11;lag++)if(w->hist[lag]==xc){cyc=1;if(lag==1)period2++;break;}
            if((xc&dpmask)==0){
                dp_count++;
                uint64_t h=splitmix64(xc^0x4450ULL)&(dpsz-1);
                while(dp[h].key!=0 && dp[h].key!=xc+1)h=(h+1)&(dpsz-1);
                if(dp[h].key==0){dp[h].key=xc+1;dp[h].a=ac;dp[h].b=bc;dp_stored++;trails_ended_dp++;}
                else if(dp[h].a==ac && dp[h].b==bc){useless++;merges++;}
                else{merges++;
                    uint64_t db_=subr(bc,dp[h].b);
                    if(db_==0){useless++;}
                    else{found_k=mulr(subr(dp[h].a,ac),modinv(db_,Rmod));found=1;}
                }
            }
            restart_now[i]=0;
            if(policy==1 && (xc&dpmask)==0 && !found) restart_now[i]=1;
            int idx=(int)(((xc*0x9E3779B97F4A7C15ULL)>>56)%J);
            if(cyc){escapes++;
                if(policy==1){restart_now[i]=2;}
                else {idx=(int)(splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%J);
                    for(int lag=0;lag<12;lag++)w->hist[lag]=UINT64_MAX;}}
            jidx[i]=idx;
            dx[i]=subp(JumpX[idx],xc);dy[i]=subp(JumpY[idx],yc);
            if(dx[i]==0){
                idx=(idx+1)%J;jidx[i]=idx;escapes++;
                dx[i]=subp(JumpX[idx],xc);dy[i]=subp(JumpY[idx],yc);
                if(dx[i]==0){dx[i]=1;dy[i]=0;}
            }
            for(int lag=11;lag>=1;lag--)w->hist[lag]=w->hist[lag-1];
            w->hist[0]=xc;
        }
        if(found)break;
        pref[0]=dx[0];
        for(int i=1;i<W;i++)pref[i]=mulp(pref[i-1],dx[i]);
        uint64_t inv=modinv(pref[W-1],Pmod);
        for(int i=W-1;i>0;i--){invdx[i]=mulp(inv,pref[i-1]);inv=mulp(inv,dx[i]);}
        invdx[0]=inv;
        for(int i=0;i<W;i++){
            if(restart_now[i]){restarts++; if(restart_now[i]==1)dp_restarts++; else cycle_restarts++; start_walker(&ws[i]); continue;}
            int j=jidx[i];
            uint64_t lam=mulp(dy[i],invdx[i]);
            uint64_t x3=subp(subp(mulp(lam,lam),xcan[i]),JumpX[j]);
            uint64_t y3=subp(mulp(lam,subp(xcan[i],x3)),ycan[i]);
            ws[i].x=x3;ws[i].y=y3;
            ws[i].a=addr(acan[i],JumpA[j]);ws[i].b=addr(bcan[i],JumpB[j]);
            additions++;ws[i].steps++;
            if(ws[i].steps>walker_cap){restarts++;cap_events++;start_walker(&ws[i]);}
        }
    }
    int verified=0;
    if(found){uint64_t vx,vy;if(shamir(found_k,0,&vx,&vy)&&vx==Qx&&vy==Qy)verified=1;}
    printf("{\"found\":%d,\"verified\":%d,\"k\":%llu,\"additions\":%llu,\"period2\":%llu,\"escapes\":%llu,\"dp_count\":%llu,\"dp_stored\":%llu,\"merges\":%llu,\"trails_ended_dp\":%llu,\"cap_events\":%llu,\"dp_restarts\":%llu,\"cycle_restarts\":%llu,\"restarts\":%llu,\"useless\":%llu}\n",
        found,verified,(unsigned long long)found_k,(unsigned long long)additions,
        (unsigned long long)period2,(unsigned long long)escapes,(unsigned long long)dp_count,
        (unsigned long long)dp_stored,(unsigned long long)merges,(unsigned long long)trails_ended_dp,
        (unsigned long long)cap_events,(unsigned long long)dp_restarts,(unsigned long long)cycle_restarts,
        (unsigned long long)restarts,(unsigned long long)useless);
    return found&&verified?0:4;
}
