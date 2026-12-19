/* walkdiag: trajectory-only negation-canonical walk; counts x-returns at lags 2..16
   per step, with class tags (bucket pattern bits + fold pattern), escape on lag-2 return.
   Usage: ./walkdiag instfile J seed i0 i1 [maxadds]
   Output: per instance: id adds lag2 lag4 lag6 lag8 lag10 lag12 lag14 lag16 class2a class2b
           class4(jkj j patterns) foldhist */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef unsigned __int128 u128;
static uint64_t P, Aa, Bb, R;
static inline uint64_t mulmod(uint64_t a,uint64_t b){ return (uint64_t)(((u128)a*b)%P); }
static inline uint64_t addmod(uint64_t a,uint64_t b){ uint64_t s=a+b; return s>=P? s-P:s; }
static inline uint64_t submod(uint64_t a,uint64_t b){ return a>=b? a-b : a+P-b; }
static inline uint64_t mulmod_R(uint64_t a,uint64_t b){ return (uint64_t)(((u128)a*b)%R); }
static inline uint64_t addmod_R(uint64_t a,uint64_t b){ uint64_t s=a+b; return s>=R? s-R:s; }
static inline uint64_t submod_R(uint64_t a,uint64_t b){ return a>=b? a-b : a+R-b; }
static uint64_t inv(uint64_t a){
    int64_t t=0,nt=1; uint64_t r=P,nr=a%P;
    while(nr){ uint64_t q=r/nr; int64_t tmp=t-q*nt; t=nt; nt=tmp; uint64_t tr=r-q*nr; r=nr; nr=tr; }
    if(t<0) t+=P; return (uint64_t)t;
}
static uint64_t invR(uint64_t a){
    int64_t t=0,nt=1; uint64_t r=R,nr=a%R;
    while(nr){ uint64_t q=r/nr; int64_t tmp=t-q*nt; t=nt; nt=tmp; uint64_t tr=r-q*nr; r=nr; nr=tr; }
    if(t<0) t+=R; return (uint64_t)t;
}
static uint64_t hashx(uint64_t x){ x^=x>>33; x*=0xff51afd7ed55867dULL; x^=x>>33; x*=0xc4ceb9fe1a85ec53ULL; x^=x>>33; return x; }
#define MAXJ 4096
static uint64_t Jx[MAXJ], Jy[MAXJ], Jt[MAXJ];
static uint64_t st_;
static inline uint64_t rnd(void){ uint64_t x=st_; x^=x<<13; x^=x>>7; x^=x<<17; st_=x; return x; }
static void ptadd(uint64_t x1,uint64_t y1,uint64_t x2,uint64_t y2,uint64_t *rx,uint64_t *ry,int *isO){
    if(x1==x2 && addmod(y1,y2)==0){ *isO=1; return; }
    uint64_t m;
    if(x1==x2 && y1==y2) m=mulmod(addmod(mulmod(3,mulmod(x1,x1)),Aa),inv(addmod(y1,y1)));
    else m=mulmod(submod(y2,y1),inv(submod(x2,x1)));
    uint64_t xn=submod(submod(mulmod(m,m),x1),x2);
    *isO=0; *rx=xn; *ry=submod(mulmod(m,submod(x1,xn)),y1);
}
static void scmul(uint64_t k,uint64_t ax,uint64_t ay,uint64_t *rx,uint64_t *ry){
    int hb=63; while(hb>=0 && !((k>>hb)&1)) hb--;
    uint64_t Rx=ax,Ry=ay; int isO=0;
    for(int i=hb-1;i>=0;i--){
        ptadd(Rx,Ry,Rx,Ry,&Rx,&Ry,&isO);
        if((k>>i)&1) ptadd(Rx,Ry,ax,ay,&Rx,&Ry,&isO);
    }
    *rx=isO?0:Rx; *ry=isO?0:Ry;
}
#define HIST 16
static uint64_t hx_[HIST]; static int hidx_[HIST], hfold_[HIST];
int main(int argc,char**argv){
    if(argc<6){ fprintf(stderr,"usage: walkdiag instfile J seed i0 i1 [maxadds]\n"); return 1; }
    const char*fn=argv[1]; int NJ=(int)strtoull(argv[2],0,10);
    unsigned long long gseed=strtoull(argv[3],0,10);
    int i0=atoi(argv[4]), i1=atoi(argv[5]);
    unsigned long long MAXA = argc>6? strtoull(argv[6],0,10) : 200000000ULL;
    FILE*f=fopen(fn,"r"); if(!f){ perror("open"); return 2; }
    { unsigned long long d[10];
      for(int sk=0;sk<i0;sk++) if(fscanf(f,"%llu %llu %llu %llu %llu %llu %llu %llu %llu %llu",
         &d[0],&d[1],&d[2],&d[3],&d[4],&d[5],&d[6],&d[7],&d[8],&d[9])!=10) return 4; }
    for(int id=i0;id<i1;id++){
        unsigned long long p_,a_,b_,r_,cof_,Px,Py,Qx,Qy,k_;
        if(fscanf(f,"%llu %llu %llu %llu %llu %llu %llu %llu %llu %llu",
           &p_,&a_,&b_,&r_,&cof_,&Px,&Py,&Qx,&Qy,&k_)!=10) return 3;
        P=p_; Aa=a_; Bb=b_; R=r_;
        st_=hashx(hashx(gseed*1000003+id)|1)|1;
        for(int i=0;i<MAXJ;i++){
            uint64_t t=rnd()%R; if(!t) t=1;
            uint64_t rx,ry; scmul(t,Px,Py,&rx,&ry);
            if(rx==0){ t=R-1; scmul(t,Px,Py,&rx,&ry); }
            Jx[i]=rx; Jy[i]=ry; Jt[i]=t;
        }
        uint64_t X=0,Y=0,AaE=0,BbE=0;
        for(;;){
            uint64_t a=rnd()%R,b=rnd()%R; if(!a||!b) continue;
            uint64_t ax,ay,qx,qy; scmul(a,Px,Py,&ax,&ay); if(ax==0) continue;
            scmul(b,Qx,Qy,&qx,&qy); if(qx==0) continue;
            int isO=0; uint64_t fx,fy;
            ptadd(ax,ay,qx,qy,&fx,&fy,&isO); if(isO||fx==0) continue;
            if(fy>P-fy){ fy=P-fy; a=submod_R(0,a); b=submod_R(0,b); }
            X=fx;Y=fy;AaE=a;BbE=b; break;
        }
        memset(hx_,0xff,sizeof hx_); memset(hidx_,0xff,sizeof hidx_);
        uint64_t adds=0;
        uint64_t rets[HIST+1]; memset(rets,0,sizeof rets);
        uint64_t cls2[2]={0,0}; /* fold pattern (1,1) vs (1,0) */
        uint64_t cls4[16]={0};  /* fold pattern index for lag4 matches */
        uint64_t esc2=0;
        while(adds<MAXA){
            int idx=(int)((X*2654435761u)%(uint64_t)NJ);
            if(Jx[idx]==X) idx=(idx+1)%NJ;
            uint64_t m=mulmod(submod(Jy[idx],Y),inv(submod(Jx[idx],X)));
            uint64_t xn=submod(submod(mulmod(m,m),X),Jx[idx]);
            uint64_t yn=submod(mulmod(m,submod(X,xn)),Y);
            AaE=addmod_R(AaE,Jt[idx]);
            adds++;
            int fold=0;
            if(yn>P-yn){ yn=P-yn; AaE=submod_R(0,AaE); BbE=submod_R(0,BbE); fold=1; }
            X=xn; Y=yn;
            if(X==0) continue;
            /* shift history: hx_[0] most recent */
            memmove(hx_+1,hx_,(HIST-1)*sizeof(uint64_t));
            memmove(hidx_+1,hidx_,(HIST-1)*sizeof(int));
            memmove(hfold_+1,hfold_,(HIST-1)*sizeof(int));
            hx_[0]=X; hidx_[0]=idx; hfold_[0]=fold;
            /* count returns at even lags */
            int firstret=0;
            for(int d=2;d<=HIST;d++){
                if(hx_[d]==X){ rets[d]++; if(!firstret) firstret=d; }
            }
            if(firstret){
                if(firstret==2){ cls2[ hfold_[1]==0 ? 1 : 0 ]++; }
                if(firstret==4){ int fi=0; for(int q=0;q<4;q++) fi=(fi<<1)|hfold_[3-q]; cls4[fi]++; }
                esc2++;
                /* escape: one random jump */
                for(;;){
                    uint64_t esc=rnd()%R; if(!esc) esc=1;
                    uint64_t ex,ey; scmul(esc,Px,Py,&ex,&ey); if(ex==0) continue;
                    int isO=0; uint64_t fx,fy;
                    ptadd(X,Y,ex,ey,&fx,&fy,&isO); if(isO||fx==0) continue;
                    uint64_t na=addmod_R(AaE,esc);
                    if(ey>P-ey){ fy=P-fy; na=submod_R(0,na); BbE=submod_R(0,BbE); }
                    X=fx; Y=fy;
                    if(Y>P-Y){ Y=P-Y; na=submod_R(0,na); BbE=submod_R(0,BbE); }
                    AaE=na;
                    break;
                }
                memset(hx_,0xff,sizeof hx_);
                continue;
            }
        }
        printf("%d %llu",id,(unsigned long long)adds);
        for(int d=2;d<=HIST;d+=2) printf(" %llu",(unsigned long long)rets[d]);
        printf(" %llu %llu", (unsigned long long)cls2[0],(unsigned long long)cls2[1]);
        for(int q=0;q<16;q++) printf(" %llu",(unsigned long long)cls4[q]);
        printf("\n");
        fflush(stdout);
    }
    fclose(f);
    return 0;
}
