// T-1610 trail-outcome accounting, based on T-1580 bench: plain r-adding DP rho (rule 0) vs negation-map walk (rule 1:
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
#define J 256
#define W 16
static uint64_t JumpX[J],JumpY[J],JumpA[J],JumpB[J];
typedef struct{uint64_t x,y,a,b,rng,hist[4];uint64_t steps,seg_steps,seg_esc;} Walker;
static void start_walker(Walker*w){
    while(1){
        uint64_t a=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t b=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t x,y;if(!shamir(a,b,&x,&y))continue;
        w->x=x;w->y=y;w->a=a;w->b=b;w->steps=0;w->seg_steps=0;w->seg_esc=0;
        for(int i=0;i<4;i++)w->hist[i]=UINT64_MAX;
        return;
    }
}
typedef struct{uint64_t key,a,b;int sign;} DPEnt;
int main(int argc,char**argv){
    // p r Px Py Qx Qy beta lam rule db seed
    if(argc!=12){fprintf(stderr,"argc %d\n",argc);return 2;}
    Pmod=strtoull(argv[1],0,10);Rmod=strtoull(argv[2],0,10);
    Px=strtoull(argv[3],0,10);Py=strtoull(argv[4],0,10);
    Qx=strtoull(argv[5],0,10);Qy=strtoull(argv[6],0,10);
    Beta=strtoull(argv[7],0,10);Lam=strtoull(argv[8],0,10);
    int rule=atoi(argv[9]);int db=atoi(argv[10]);uint64_t seed=strtoull(argv[11],0,10);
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
    uint64_t additions=0,cycles=0,cyc_lag[5]={0,0,0,0,0},escapes=0,dp_count=0,post_dp=0,forced=0,capped=0,useless=0,restarts=0;
    uint64_t found_k=0;int found=0;
    uint64_t cls_steps[4]={0,0,0,0},cls_dp[2]={0,0},capped_trails=0,open_trails=0,post_coll_steps=0;int first_coll=0;
    uint64_t dx[W],dy[W],pref[W],invdx[W],xcan[W],ycan[W],acan[W],bcan[W];
    int jidx[W],isdp[W];
    while(!found && additions<global_cap){
        for(int i=0;i<W;i++){
            Walker*w=&ws[i];
            uint64_t x=w->x,y=w->y;
            uint64_t xc=x;
            int neg=(rule==1 && y>Pmod-y);
            uint64_t yc=neg?Pmod-y:y;
            uint64_t a=w->a,b=w->b;
            if(neg){a=a?Rmod-a:0;b=b?Rmod-b:0;}
            xcan[i]=xc;ycan[i]=yc;acan[i]=a;bcan[i]=b;
            // cycle lags 2-4: hist[0]=prev step x_can, hist[1]=lag2, etc.
            int cyc=0;
            for(int lag=1;lag<=3;lag++)if(w->hist[lag]==xc){cyc=1;cyc_lag[lag+1]++;break;}
            if(cyc)cycles++;
            // DP test
            isdp[i]=((xc&dpmask)==0);
            if(isdp[i]){
                dp_count++;
                int cls=w->seg_esc?1:0;cls_steps[cls]+=w->seg_steps;cls_dp[cls]++;
                w->seg_steps=0;w->seg_esc=0;
                int sgn=(yc*2>Pmod)?1:0;
                uint64_t h=splitmix64(xc^0x4450ULL^(uint64_t)sgn)&(dpsz-1);
                while(dp[h].key!=0 && !(dp[h].key==xc+1&&dp[h].sign==sgn))h=(h+1)&(dpsz-1);
                if(dp[h].key==0){dp[h].key=xc+1;dp[h].sign=sgn;dp[h].a=a;dp[h].b=b;}
                else if(dp[h].a==a && dp[h].b==b){useless++;first_coll=1;}
                else{
                    uint64_t db_=subr(b,dp[h].b);
                    if(db_==0){useless++;first_coll=1;}
                    else{
                        found_k=mulr(subr(dp[h].a,a),modinv(db_,Rmod));
                        found=1;
                    }
                }
            }
            int idx=(int)((xc*0x9E3779B97F4A7C15ULL)>>56);
            if(cyc){idx=(idx+1)&255;escapes++;w->seg_esc++;}
            if(isdp[i]){post_dp++;if(idx==0)forced++;}
            jidx[i]=idx;
            dx[i]=subp(JumpX[idx],xc);dy[i]=subp(JumpY[idx],yc);
            if(dx[i]==0){ // escape to next jump
                idx=(idx+1)&255;jidx[i]=idx;escapes++;w->seg_esc++;
                dx[i]=subp(JumpX[idx],xc);dy[i]=subp(JumpY[idx],yc);
                if(dx[i]==0){dx[i]=1;dy[i]=0;}
            }
            // shift history
            w->hist[3]=w->hist[2];w->hist[2]=w->hist[1];w->hist[1]=w->hist[0];w->hist[0]=xc;
        }
        if(found)break;
        pref[0]=dx[0];
        for(int i=1;i<W;i++)pref[i]=mulp(pref[i-1],dx[i]);
        uint64_t inv=modinv(pref[W-1],Pmod);
        for(int i=W-1;i>0;i--){invdx[i]=mulp(inv,pref[i-1]);inv=mulp(inv,dx[i]);}
        invdx[0]=inv;
        for(int i=0;i<W;i++){
            int j=jidx[i];
            uint64_t lam=mulp(dy[i],invdx[i]);
            uint64_t x3=subp(subp(mulp(lam,lam),xcan[i]),JumpX[j]);
            uint64_t y3=subp(mulp(lam,subp(xcan[i],x3)),ycan[i]);
            ws[i].x=x3;ws[i].y=y3;
            ws[i].a=addr(acan[i],JumpA[j]);ws[i].b=addr(bcan[i],JumpB[j]);
            additions++;ws[i].steps++;ws[i].seg_steps++;if(first_coll)post_coll_steps++;
            if(ws[i].steps>walker_cap){capped++;restarts++;cls_steps[2]+=ws[i].seg_steps;capped_trails++;start_walker(&ws[i]);}
        }
    }
    for(int i=0;i<W;i++){cls_steps[3]+=ws[i].seg_steps;open_trails++;}
    int verified=0;
    if(found){uint64_t vx,vy;if(shamir(found_k,0,&vx,&vy)&&vx==Qx&&vy==Qy)verified=1;}
    printf("{\"found\":%d,\"verified\":%d,\"k\":%llu,\"additions\":%llu,\"cycles\":%llu,\"escapes\":%llu,\"dp_count\":%llu,\"post_dp\":%llu,\"forced\":%llu,\"capped\":%llu,\"useless\":%llu,\"restarts\":%llu,\"cyc2\":%llu,\"cyc3\":%llu,\"cyc4\":%llu,\"cls0\":%llu,\"cls1\":%llu,\"cls2\":%llu,\"cls3\":%llu,\"dp0\":%llu,\"dp1\":%llu,\"capped_trails\":%llu,\"open_trails\":%llu,\"post_coll\":%llu}\n",
        found,verified,(unsigned long long)found_k,(unsigned long long)additions,(unsigned long long)cycles,
        (unsigned long long)escapes,(unsigned long long)dp_count,(unsigned long long)post_dp,(unsigned long long)forced,
        (unsigned long long)capped,(unsigned long long)useless,(unsigned long long)restarts,(unsigned long long)cyc_lag[2],(unsigned long long)cyc_lag[3],(unsigned long long)cyc_lag[4],(unsigned long long)cls_steps[0],(unsigned long long)cls_steps[1],(unsigned long long)cls_steps[2],(unsigned long long)cls_steps[3],(unsigned long long)cls_dp[0],(unsigned long long)cls_dp[1],(unsigned long long)capped_trails,(unsigned long long)open_trails,(unsigned long long)post_coll_steps);
    return found&&verified?0:4;
}
