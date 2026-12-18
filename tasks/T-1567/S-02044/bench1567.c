// G6 class walk jump-index rules. y^2=x^3+b, phi(x,y)=(beta x,y)=[lam]P.
// Canonical R: x_can=min(x,beta x,beta^2 x), y_can=min(y,p-y); R=[v]W, v in G6.
// DP on low DB bits of x_can; DP-continuing walk; W=16 batch-inversion walkers.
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
static uint64_t JumpAver[6][J],JumpBver[6][J];
static uint64_t UnitVal[6];
typedef struct{uint64_t x,y,a,b,rng,hist[4];uint64_t steps;int uidx;} Walker;
static void start_walker(Walker*w){
    while(1){
        uint64_t a=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t b=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t x,y;if(!shamir(a,b,&x,&y))continue;
        w->x=x;w->y=y;w->a=a;w->b=b;w->steps=0;w->uidx=0;
        for(int i=0;i<4;i++)w->hist[i]=UINT64_MAX;
        return;
    }
}
typedef struct{uint64_t key,a,b;} DPEnt;
int main(int argc,char**argv){
    // p r Px Py Qx Qy beta lam rule db seed
    if(argc!=13){fprintf(stderr,"argc %d\n",argc);return 2;}
    Pmod=strtoull(argv[1],0,10);Rmod=strtoull(argv[2],0,10);
    Px=strtoull(argv[3],0,10);Py=strtoull(argv[4],0,10);
    Qx=strtoull(argv[5],0,10);Qy=strtoull(argv[6],0,10);
    Beta=strtoull(argv[7],0,10);Lam=strtoull(argv[8],0,10);
    int rule=atoi(argv[9]);int db=atoi(argv[10]);uint64_t seed=strtoull(argv[11],0,10);int sbits=atoi(argv[12]);
    Beta2=mulp(Beta,Beta);Lam2=mulr(Lam,Lam);
    UnitVal[0]=1;UnitVal[1]=Lam;UnitVal[2]=Lam2;
    UnitVal[3]=Rmod-1;UnitVal[4]=Rmod-Lam;UnitVal[5]=Rmod-Lam2;
    uint64_t pre_ops=0;
    for(int j=0;j<J;j++){
        uint64_t s=splitmix64(seed^(0x4a554d50ULL+(uint64_t)j*0x100000001b3ULL));
        uint64_t ra=splitmix64(s),rb=splitmix64(s^0xabcdefULL);
        uint64_t a,b;
        if(sbits==0){a=1+ra%(Rmod-2);b=1+rb%(Rmod-2);}
        else{uint64_t lim=(1ULL<<sbits)-1;a=1+ra%lim;b=1+rb%lim;}
        JumpA[j]=a;JumpB[j]=b;
        for(int q=0;q<6;q++){JumpAver[q][j]=mulr(UnitVal[q],a);JumpBver[q][j]=mulr(UnitVal[q],b);}
        int top=63-__builtin_clzll(a|b);
        pre_ops+=(uint64_t)top+__builtin_popcountll(a)+__builtin_popcountll(b);
        if(!shamir(a,b,&JumpX[j],&JumpY[j])){fprintf(stderr,"jump identity\n");return 3;}
    }
    Walker ws[W];
    for(int i=0;i<W;i++){ws[i].rng=splitmix64(seed^(0x57414c4bULL+(uint64_t)i*0x9e3779b97f4a7c15ULL));start_walker(&ws[i]);}
    int dpsz=1<<18;DPEnt*dp=calloc(dpsz,sizeof(DPEnt));
    uint64_t dpmask=(1ULL<<db)-1;
    double sqrtr=sqrt((double)Rmod);
    uint64_t global_cap=(uint64_t)(8.0*sqrtr),walker_cap=(uint64_t)sqrtr;
    uint64_t additions=0,cycles=0,escapes=0,dp_count=0,post_dp=0,forced=0,capped=0,useless=0,restarts=0;
    uint64_t found_k=0;int found=0;
    uint64_t dx[W],dy[W],pref[W],invdx[W],xcan[W],ycan[W],acan[W],bcan[W];
    int jidx[W],isdp[W];
    while(!found && additions<global_cap){
        for(int i=0;i<W;i++){
            Walker*w=&ws[i];
            uint64_t x=w->x,y=w->y;
            uint64_t bx=mulp(Beta,x),b2x=mulp(Beta,bx);
            int e=0;uint64_t xc=x;
            if(bx<xc){xc=bx;e=1;}
            if(b2x<xc){xc=b2x;e=2;}
            int neg=(y>Pmod-y);
            uint64_t yc=neg?Pmod-y:y;
            // lazy unit tracking: R=[u'](aP+bQ), u'=t*u, t=(-1)^neg lam^e
            int ue=w->uidx%3,uneg=w->uidx/3;
            int e2=(e+ue)%3,neg2=neg^uneg;
            int upidx=neg2*3+e2;
            w->uidx=upidx;
            uint64_t a=0,b=0; if((xc&dpmask)==0){a=mulr(UnitVal[upidx],w->a);b=mulr(UnitVal[upidx],w->b);}
            xcan[i]=xc;ycan[i]=yc;acan[i]=a;bcan[i]=b;
            // cycle lags 2-4: hist[0]=prev step x_can, hist[1]=lag2, etc.
            int cyc=0;
            for(int lag=1;lag<=3;lag++)if(w->hist[lag]==xc)cyc=1;
            if(cyc)cycles++;
            // DP test
            isdp[i]=((xc&dpmask)==0);
            if(isdp[i]){
                dp_count++;
                uint64_t h=splitmix64(xc^0x4450ULL)&(dpsz-1);
                while(dp[h].key!=0 && dp[h].key!=xc+1)h=(h+1)&(dpsz-1);
                if(dp[h].key==0){dp[h].key=xc+1;dp[h].a=a;dp[h].b=b;}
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
            int idx;
            if(rule==0)idx=(int)(xc&255);
            else if(rule==1)idx=(int)(((unsigned __int128)xc*256)/Pmod);
            else idx=(int)((xc*0x9E3779B97F4A7C15ULL)>>56);
            if(cyc){idx=(idx+1)&255;escapes++;}
            if(isdp[i]){post_dp++;if(idx==0)forced++;}
            jidx[i]=idx;
            dx[i]=subp(JumpX[idx],xc);dy[i]=subp(JumpY[idx],yc);
            if(dx[i]==0){ // escape to next jump
                idx=(idx+1)&255;jidx[i]=idx;escapes++;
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
            {int ue=ws[i].uidx%3,uneg=ws[i].uidx/3;int q=uneg*3+((3-ue)%3);
             ws[i].a=addr(ws[i].a,JumpAver[q][j]);ws[i].b=addr(ws[i].b,JumpBver[q][j]);}
            additions++;ws[i].steps++;
            if(ws[i].steps>walker_cap){capped++;restarts++;start_walker(&ws[i]);}
        }
    }
    int verified=0;
    if(found){uint64_t vx,vy;if(shamir(found_k,0,&vx,&vy)&&vx==Qx&&vy==Qy)verified=1;}
    printf("{\"found\":%d,\"verified\":%d,\"k\":%llu,\"additions\":%llu,\"cycles\":%llu,\"escapes\":%llu,\"dp_count\":%llu,\"post_dp\":%llu,\"forced\":%llu,\"capped\":%llu,\"useless\":%llu,\"restarts\":%llu,\"pre_ops\":%llu}\n",
        found,verified,(unsigned long long)found_k,(unsigned long long)additions,(unsigned long long)cycles,
        (unsigned long long)escapes,(unsigned long long)dp_count,(unsigned long long)post_dp,(unsigned long long)forced,
        (unsigned long long)capped,(unsigned long long)useless,(unsigned long long)restarts,(unsigned long long)pre_ops);
    return found&&verified?0:4;
}
