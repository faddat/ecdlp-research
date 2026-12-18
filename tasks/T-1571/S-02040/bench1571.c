// Multi-target tame/wild G6 class walk. Point = aP + v*Q_i (v=0 tame).
// Args: p r Px Py beta lam db seed m Q1x Q1y ... Qmx Qmy
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
static uint64_t Pmod,Rmod,Beta,Lam,Lam2;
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
static uint64_t Px,Py;
static int shamir2(uint64_t a,uint64_t b,uint64_t qx,uint64_t qy,uint64_t*ox,uint64_t*oy){
    Jac R={0,1,0};uint64_t ab=a|b;if(!ab)return 0;
    int top=63-__builtin_clzll(ab);
    for(int i=top;i>=0;i--){R=jac_double(R);
        if((a>>i)&1)R=jac_add_affine(R,Px,Py);
        if((b>>i)&1)R=jac_add_affine(R,qx,qy);}
    if(R.Z==0)return 0;
    uint64_t iz=modinv(R.Z,Pmod),iz2=mulp(iz,iz);
    *ox=mulp(R.X,iz2);*oy=mulp(R.Y,mulp(iz2,iz));return 1;
}
#define J 256
#define W 64
#define MAXM 32
static uint64_t JumpX[J],JumpY[J],JumpA[J];
static uint64_t Qx_[MAXM],Qy_[MAXM],sol[MAXM];static int solved_[MAXM],Mglob;
typedef struct{uint64_t x,y,a,v,rng,hist[4];int target;uint64_t steps;} Walker;
static void start_walker(Walker*w){
    while(1){
        uint64_t a=1+splitmix64(w->rng+=0x9e3779b97f4a7c15ULL)%(Rmod-2);
        uint64_t x,y;
        if(w->target<0){ if(!shamir2(a,0,0,0,&x,&y))continue; w->v=0; }
        else { if(!shamir2(a,1,Qx_[w->target],Qy_[w->target],&x,&y))continue; w->v=1; }
        w->x=x;w->y=y;w->a=a;w->steps=0;
        for(int i=0;i<4;i++)w->hist[i]=UINT64_MAX;
        return;
    }
}
typedef struct{uint64_t key,a,v;int target;} DPEnt;
typedef struct{int i,j;uint64_t a1,v1,a2,v2;} Rel;
static Rel rels[200000];static int nrel=0;
static int nsolved=0;
static void set_solved(int i,uint64_t n){
    if(solved_[i])return; solved_[i]=1;sol[i]=n;nsolved++;
    int changed=1;
    while(changed){changed=0;
        for(int t=0;t<nrel;t++){
            Rel*R=&rels[t];
            // a1+v1 n_i = a2+v2 n_j
            if(solved_[R->i]&&!solved_[R->j]){
                uint64_t rhs=addr(subr(R->a1,R->a2),mulr(R->v1,sol[R->i]));
                solved_[R->j]=1;sol[R->j]=mulr(rhs,modinv(R->v2,Rmod));nsolved++;changed=1;
            }else if(solved_[R->j]&&!solved_[R->i]){
                uint64_t rhs=addr(subr(R->a2,R->a1),mulr(R->v2,sol[R->j]));
                solved_[R->i]=1;sol[R->i]=mulr(rhs,modinv(R->v1,Rmod));nsolved++;changed=1;
            }
        }
    }
}
int main(int argc,char**argv){
    if(argc<10){fprintf(stderr,"argc\n");return 2;}
    Pmod=strtoull(argv[1],0,10);Rmod=strtoull(argv[2],0,10);
    Px=strtoull(argv[3],0,10);Py=strtoull(argv[4],0,10);
    Beta=strtoull(argv[5],0,10);Lam=strtoull(argv[6],0,10);
    int db=atoi(argv[7]);uint64_t seed=strtoull(argv[8],0,10);Mglob=atoi(argv[9]);
    if(argc!=10+2*Mglob){fprintf(stderr,"argc m\n");return 2;}
    for(int i=0;i<Mglob;i++){Qx_[i]=strtoull(argv[10+2*i],0,10);Qy_[i]=strtoull(argv[11+2*i],0,10);}
    Lam2=mulr(Lam,Lam);
    for(int j=0;j<J;j++){
        uint64_t s=splitmix64(seed^(0x4a554d50ULL+(uint64_t)j*0x100000001b3ULL));
        uint64_t a=1+splitmix64(s)%(Rmod-2);JumpA[j]=a;
        if(!shamir2(a,0,0,0,&JumpX[j],&JumpY[j])){fprintf(stderr,"jump id\n");return 3;}
    }
    Walker ws[W];
    for(int i=0;i<W;i++){
        ws[i].rng=splitmix64(seed^(0x57414c4bULL+(uint64_t)i*0x9e3779b97f4a7c15ULL));
        ws[i].target=(i<W/2)?-1:(i-W/2)%Mglob;
        start_walker(&ws[i]);
    }
    int dpsz=1<<19;DPEnt*dp=calloc(dpsz,sizeof(DPEnt));
    uint64_t dpmask=(1ULL<<db)-1;
    double sqrtr=sqrt((double)Rmod);
    uint64_t global_cap=(uint64_t)(40.0*sqrtr),walker_cap=(uint64_t)(2.0*sqrtr);
    uint64_t additions=0,cycles=0,escapes=0,dp_count=0,dp_stored=0,cross=0,useless=0,capped=0,reassign=0;
    uint64_t dx[W],dy[W],pref[W],invdx[W],xcan[W],ycan[W],acan[W],vcan[W];
    int jidx[W];
    while(nsolved<Mglob && additions<global_cap){
        for(int i=0;i<W;i++){
            Walker*w=&ws[i];
            if(w->target>=0 && solved_[w->target]){
                // reassign to unsolved target with fewest wild walkers
                int best=-1,bestcnt=1<<30;
                for(int t=0;t<Mglob;t++)if(!solved_[t]){
                    int c=0;for(int u=0;u<W;u++)if(ws[u].target==t)c++;
                    if(c<bestcnt){bestcnt=c;best=t;}
                }
                if(best>=0){w->target=best;reassign++;start_walker(w);}
            }
            uint64_t x=w->x,y=w->y;
            uint64_t bx=mulp(Beta,x),b2x=mulp(Beta,bx);
            int e=0;uint64_t xc=x;
            if(bx<xc){xc=bx;e=1;}
            if(b2x<xc){xc=b2x;e=2;}
            int neg=(y>Pmod-y);
            uint64_t yc=neg?Pmod-y:y;
            uint64_t u=(e==0)?1:(e==1?Lam:Lam2);
            uint64_t a=(e==0)?w->a:mulr(u,w->a);
            uint64_t v=(e==0)?w->v:mulr(u,w->v);
            if(neg){a=a?Rmod-a:0;v=v?Rmod-v:0;}
            xcan[i]=xc;ycan[i]=yc;acan[i]=a;vcan[i]=v;
            int cyc=0;
            for(int lag=1;lag<=3;lag++)if(w->hist[lag]==xc)cyc=1;
            if(cyc)cycles++;
            if((xc&dpmask)==0){
                dp_count++;
                uint64_t h=splitmix64(xc^0x4450ULL)&(dpsz-1);
                while(dp[h].key!=0 && dp[h].key!=xc+1)h=(h+1)&(dpsz-1);
                if(dp[h].key==0){dp[h].key=xc+1;dp[h].a=a;dp[h].v=v;dp[h].target=w->target;dp_stored++;}
                else{
                    int t1=dp[h].target,t2=w->target;
                    uint64_t a1=dp[h].a,v1=dp[h].v,a2=a,v2=v;
                    if(t1<0&&t2>=0){ if(v2) set_solved(t2,mulr(subr(a1,a2),modinv(v2,Rmod))); }
                    else if(t2<0&&t1>=0){ if(v1) set_solved(t1,mulr(subr(a2,a1),modinv(v1,Rmod))); }
                    else if(t1>=0&&t1==t2){
                        if(v1!=v2) set_solved(t1,mulr(subr(a1,a2),modinv(subr(v2,v1),Rmod)));
                        else useless++;
                    }else if(t1>=0&&t2>=0){
                        cross++;
                        if(nrel<200000){rels[nrel].i=t1;rels[nrel].j=t2;rels[nrel].a1=a1;rels[nrel].v1=v1;rels[nrel].a2=a2;rels[nrel].v2=v2;nrel++;}
                        if(solved_[t1]&&!solved_[t2]) set_solved(t2,mulr(addr(subr(a1,a2),mulr(v1,sol[t1])),modinv(v2,Rmod)));
                        else if(solved_[t2]&&!solved_[t1]) set_solved(t1,mulr(addr(subr(a2,a1),mulr(v2,sol[t2])),modinv(v1,Rmod)));
                    }else useless++;
                }
            }
            int idx=(int)((xc*0x9E3779B97F4A7C15ULL)>>56);
            if(cyc){idx=(idx+1)&255;escapes++;}
            jidx[i]=idx;
            dx[i]=subp(JumpX[idx],xc);dy[i]=subp(JumpY[idx],yc);
            if(dx[i]==0){idx=(idx+1)&255;jidx[i]=idx;escapes++;
                dx[i]=subp(JumpX[idx],xc);dy[i]=subp(JumpY[idx],yc);
                if(dx[i]==0){dx[i]=1;dy[i]=0;}}
            w->hist[3]=w->hist[2];w->hist[2]=w->hist[1];w->hist[1]=w->hist[0];w->hist[0]=xc;
        }
        if(nsolved>=Mglob)break;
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
            ws[i].a=addr(acan[i],JumpA[j]);ws[i].v=vcan[i];
            additions++;ws[i].steps++;
            if(ws[i].steps>walker_cap){capped++;start_walker(&ws[i]);}
        }
    }
    int verified=0;
    if(nsolved==Mglob){
        verified=1;
        for(int i=0;i<Mglob;i++){uint64_t vx,vy;
            if(!shamir2(sol[i],0,0,0,&vx,&vy)||vx!=Qx_[i]||vy!=Qy_[i])verified=0;}
    }
    printf("{\"m\":%d,\"nsolved\":%d,\"verified\":%d,\"additions\":%llu,\"cycles\":%llu,\"escapes\":%llu,\"dp_count\":%llu,\"dp_stored\":%llu,\"cross\":%llu,\"useless\":%llu,\"capped\":%llu,\"reassign\":%llu,\"ks\":[",
        Mglob,nsolved,verified,(unsigned long long)additions,(unsigned long long)cycles,(unsigned long long)escapes,
        (unsigned long long)dp_count,(unsigned long long)dp_stored,(unsigned long long)cross,(unsigned long long)useless,
        (unsigned long long)capped,(unsigned long long)reassign);
    for(int i=0;i<Mglob;i++)printf("%s%llu",i?",":"",(unsigned long long)sol[i]);
    printf("]}\n");
    return verified?0:4;
}
