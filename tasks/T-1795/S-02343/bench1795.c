// T-1795 walk: negation-class jump walk, policy 0=f, 1=f' (redirected,
// trapping-free), 2=f + random escape on cycle detection. J=64, DB=8, W=16.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include "bench1795_data.h"
static uint64_t Pmod,Rmod,Px,Py,Qx,Qy;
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
static int shamir(uint64_t a,uint64_t b,uint64_t*ox,uint64_t*oy){
    Jac R={0,1,0};uint64_t m=a|b;if(!m)return 0;int top=63-__builtin_clzll(m);
    for(int i=top;i>=0;i--){R=jac_double(R);
        if((a>>i)&1)R=jac_add_affine(R,Px,Py);
        if((b>>i)&1)R=jac_add_affine(R,Qx,Qy);}
    if(R.Z==0)return 0;
    uint64_t iz=modinv(R.Z,Pmod),iz2=mulp(iz,iz);
    *ox=mulp(R.X,iz2);*oy=mulp(R.Y,mulp(iz2,iz));return 1;
}
#define W 16
typedef struct{uint64_t x,y,a,b,rng,hist[12];} Walker;
static void start_walker(Walker*w){
    while(1){
        uint64_t a=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t b=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t x,y;if(!shamir(a,b,&x,&y))continue;
        w->x=x;w->y=y;w->a=a;w->b=b;
        for(int i=0;i<12;i++)w->hist[i]=UINT64_MAX;
        return;
    }
}
typedef struct{uint64_t key,a,b;} DPEnt;
int main(int argc,char**argv){
    // bits p r Px Py Qx Qy policy seed
    if(argc!=10){fprintf(stderr,"argc\n");return 2;}
    int bits=atoi(argv[1]);Pmod=strtoull(argv[2],0,10);Rmod=strtoull(argv[3],0,10);
    Px=strtoull(argv[4],0,10);Py=strtoull(argv[5],0,10);
    Qx=strtoull(argv[6],0,10);Qy=strtoull(argv[7],0,10);
    int policy=atoi(argv[8]);uint64_t seed=strtoull(argv[9],0,10);
    const uint64_t (*jumps)[3]=bits==24?JUMPS24:JUMPS26;
    const uint64_t (*redir)[2]=bits==24?REDIR24:REDIR26;
    int nredir=bits==24?NREDIR24:NREDIR26;
    uint64_t target_x=bits==24?TARGET24[0]:TARGET26[0];
    uint64_t target_coeff=bits==24?TARGET24[1]:TARGET26[1];
    // redirect hash set
    int hsz=1;while(hsz<nredir*4)hsz*=2;
    uint64_t *hset=calloc(hsz,8);uint64_t *hdelta=calloc(hsz,8);
    for(int i=0;i<nredir;i++){uint64_t h=splitmix64(redir[i][0])&(hsz-1);
        while(hset[h])h=(h+1)&(hsz-1);hset[h]=redir[i][0]+1;hdelta[h]=redir[i][1];}
    // target point (canonical)
    uint64_t tx,ty;shamir(target_coeff,0,&tx,&ty);
    if(ty*2>Pmod)ty=Pmod-ty;
    Walker ws[W];
    for(int i=0;i<W;i++){ws[i].rng=splitmix64(seed^(0x57414c4bULL+(uint64_t)i*0x9e3779b97f4a7c15ULL));start_walker(&ws[i]);}
    int dpsz=1<<18;DPEnt*dp=calloc(dpsz,sizeof(DPEnt));
    uint64_t additions=0,escapes=0,redirects=0,dp_count=0,useless=0;
    uint64_t cap=(uint64_t)(20.0*sqrt((double)Rmod));
    uint64_t found_k=0;int found=0;
    uint64_t dx[W],dy[W],pref[W],invdx[W],xcan[W],ycan[W],acan[W],bcan[W];
    int jidx[W],isredir[W];uint64_t reddelta[W];
    while(!found&&additions<cap){
        for(int i=0;i<W;i++){
            Walker*w=&ws[i];
            uint64_t xc=w->x,yc=w->y,a=w->a,b=w->b;
            if(yc*2>Pmod){yc=Pmod-yc;a=a?Rmod-a:0;b=b?Rmod-b:0;}
            xcan[i]=xc;ycan[i]=yc;acan[i]=a;bcan[i]=b;
            int cyc=0;
            for(int lag=1;lag<=11;lag++)if(w->hist[lag]==xc){cyc=1;break;}
            if((xc&255)==0){
                dp_count++;
                uint64_t h=splitmix64(xc^0x4450ULL)&(dpsz-1);
                while(dp[h].key!=0&&dp[h].key!=xc+1)h=(h+1)&(dpsz-1);
                if(dp[h].key==0){dp[h].key=xc+1;dp[h].a=a;dp[h].b=b;}
                else if(dp[h].a==a&&dp[h].b==b)useless++;
                else{uint64_t db_=subr(b,dp[h].b);
                    if(db_==0)useless++;
                    else{found_k=mulr(subr(dp[h].a,a),modinv(db_,Rmod));found=1;}}
            }
            isredir[i]=0;
            if(policy==1){
                uint64_t h=splitmix64(xc)&(hsz-1);
                while(hset[h]&&hset[h]!=xc+1)h=(h+1)&(hsz-1);
                if(hset[h]==xc+1){isredir[i]=1;reddelta[i]=hdelta[h];}
            }
            int idx=(int)(((xc*0x9E3779B97F4A7C15ULL)>>56)%64);
            if(cyc&&policy==2){escapes++;idx=(int)(splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%64);
                for(int lag=0;lag<12;lag++)w->hist[lag]=UINT64_MAX;}
            jidx[i]=idx;
            dx[i]=subp(jumps[idx][0],xc);dy[i]=subp(jumps[idx][1],yc);
            if(dx[i]==0){idx=(idx+1)%64;jidx[i]=idx;dx[i]=subp(jumps[idx][0],xc);dy[i]=subp(jumps[idx][1],yc);
                if(dx[i]==0){dx[i]=1;dy[i]=0;}}
            for(int lag=11;lag>=1;lag--)w->hist[lag]=w->hist[lag-1];
            w->hist[0]=xc;
        }
        if(found)break;
        pref[0]=dx[0];for(int i=1;i<W;i++)pref[i]=mulp(pref[i-1],dx[i]);
        uint64_t inv=modinv(pref[W-1],Pmod);
        for(int i=W-1;i>0;i--){invdx[i]=mulp(inv,pref[i-1]);inv=mulp(inv,dx[i]);}
        invdx[0]=inv;
        for(int i=0;i<W;i++){
            additions++;
            if(isredir[i]){redirects++;ws[i].x=tx;ws[i].y=ty;ws[i].a=addr(acan[i],reddelta[i]);ws[i].b=bcan[i];continue;}
            int j=jidx[i];
            uint64_t lam=mulp(dy[i],invdx[i]);
            uint64_t x3=subp(subp(mulp(lam,lam),xcan[i]),jumps[j][0]);
            uint64_t y3=subp(mulp(lam,subp(xcan[i],x3)),ycan[i]);
            ws[i].x=x3;ws[i].y=y3;ws[i].a=addr(acan[i],jumps[j][2]);ws[i].b=bcan[i];
        }
    }
    int verified=0;
    if(found){uint64_t vx,vy;if(shamir(found_k,0,&vx,&vy)&&vx==Qx&&vy==Qy)verified=1;}
    printf("{\"found\":%d,\"verified\":%d,\"k\":%llu,\"additions\":%llu,\"escapes\":%llu,\"redirects\":%llu,\"dp_count\":%llu,\"useless\":%llu}\n",
      found,verified,(unsigned long long)found_k,(unsigned long long)additions,
      (unsigned long long)escapes,(unsigned long long)redirects,
      (unsigned long long)dp_count,(unsigned long long)useless);
    return found&&verified?0:4;
}
