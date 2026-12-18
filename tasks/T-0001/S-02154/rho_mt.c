/* r-adding Pollard rho, DP property x%1024==0, negation-canonical states,
   64 walkers, Montgomery batch inversion. Input on stdin:
   line1: p b r Px Py Qx Qy J seed
   then NJ lines: Tx Ty tj   (jump point (Tx,Ty) = tj*Pgen in the order-r subgroup)
   Output: k additions escapes seconds */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

typedef unsigned __int128 u128;
static uint64_t P, R, Bc;

static inline uint64_t mulmod(uint64_t a, uint64_t b){ return (uint64_t)(((u128)a*b)%P); }
static inline uint64_t addmod(uint64_t a,uint64_t b){ uint64_t s=a+b; return s>=P? s-P:s; }
static inline uint64_t submod(uint64_t a,uint64_t b){ return a>=b? a-b : a+P-b; }
static inline uint64_t mulmod_R(uint64_t a,uint64_t b){ return (uint64_t)(((u128)a*b)%R); }
static inline uint64_t addmod_R(uint64_t a,uint64_t b){ uint64_t s=a+b; return s>=R? s-R:s; }
static inline uint64_t submod_R(uint64_t a,uint64_t b){ return a>=b? a-b : a+R-b; }

static uint64_t invR(uint64_t a){
    int64_t t=0,nt=1; uint64_t r=R,nr=a%R;
    while(nr){ uint64_t q=r/nr; int64_t tmp=t-q*nt; t=nt; nt=tmp; uint64_t tr=r-q*nr; r=nr; nr=tr; }
    if(t<0) t+=R; return (uint64_t)t;
}
static uint64_t inv(uint64_t a){
    int64_t t=0,nt=1; uint64_t r=P,nr=a%P;
    while(nr){ uint64_t q=r/nr; int64_t tmp=t-q*nt; t=nt; nt=tmp; uint64_t tr=r-q*nr; r=nr; nr=tr; }
    if(t<0) t+=P; return (uint64_t)t;
}

#define W 64
#define MAXTRAIL (1<<21)
#define TABSZ (1u<<17)
#define TABMASK (TABSZ-1)

typedef struct { uint64_t x,y,a,b; uint32_t used,tg; } ent;
static ent tab[TABSZ];
static uint32_t tabtg[TABSZ];

static uint64_t hashx(uint64_t x){ x^=x>>33; x*=0xff51afd7ed55867dULL; x^=x>>33; x*=0xc4ceb9fe1a85ec53ULL; x^=x>>33; return x; }

static uint64_t st[W];
static inline uint64_t rnd(int i){ uint64_t x=st[i]; x^=x<<13; x^=x>>7; x^=x<<17; st[i]=x; return x; }

static uint64_t Jx[8192], Jy[8192], Jt[8192]; static int NJ;

static void ptadd(uint64_t x1,uint64_t y1,uint64_t x2,uint64_t y2,uint64_t *rx,uint64_t *ry,int *isO){
    if(x1==x2 && addmod(y1,y2)==0){ *isO=1; return; }
    uint64_t m;
    if(x1==x2 && y1==y2) m=mulmod(mulmod(3,mulmod(x1,x1)),inv(addmod(y1,y1)));
    else m=mulmod(submod(y2,y1),inv(submod(x2,x1)));
    uint64_t xn=submod(submod(mulmod(m,m),x1),x2);
    *isO=0; *rx=xn; *ry=submod(mulmod(m,submod(x1,xn)),y1);
}
static void scmul(uint64_t k, uint64_t ax, uint64_t ay, uint64_t *rx, uint64_t *ry){
    /* MSB-first double-and-add; k>0 assumed (callers ensure k!=0) */
    int hb=63; while(hb>=0 && !((k>>hb)&1)) hb--;
    uint64_t Rx=ax, Ry=ay; int isO=0;
    for(int i=hb-1;i>=0;i--){
        ptadd(Rx,Ry,Rx,Ry,&Rx,&Ry,&isO);
        if((k>>i)&1) ptadd(Rx,Ry,ax,ay,&Rx,&Ry,&isO);
    }
    *rx=isO?0:Rx; *ry=isO?0:Ry;
}

int main(void){
    unsigned long long p_,b_,r_,Px,Py,Qx,Qy,J,seed;
    if(scanf("%llu %llu %llu %llu %llu %llu %llu %llu %llu",
       &p_,&b_,&r_,&Px,&Py,&Qx,&Qy,&J,&seed)!=9) return 1;
    P=p_; R=r_; Bc=b_; NJ=(int)J;
    if(NJ>8192) return 2;
    for(int j=0;j<NJ;j++){
        unsigned long long tx,ty,tj; if(scanf("%llu %llu %llu",&tx,&ty,&tj)!=3) return 1;
        Jx[j]=tx; Jy[j]=ty; Jt[j]=tj%R;
    }
    unsigned long long m_; if(scanf("%llu",&m_)!=1) return 1;
    int M=(int)m_;
    static uint64_t Qxs[64],Qys[64];
    for(int q=0;q<M;q++){
        unsigned long long qx,qy; if(scanf("%llu %llu",&qx,&qy)!=2) return 1;
        Qxs[q]=qx; Qys[q]=qy;
    }
    int solved[64]; for(int q=0;q<M;q++) solved[q]=0;
    int nsolved=0;
    static uint64_t K[64]; for(int q=0;q<M;q++) K[q]=0;
    uint64_t xcross=0;
    /* pending cross-target relations: a1 G + b1 Q_i = a2 G + b2 Q_j */
    static uint64_t pa1[1<<16],pb1[1<<16],pa2[1<<16],pb2[1<<16];
    static int pi1[1<<16],pi2[1<<16]; int nrel=0;
    for(int i=0;i<W;i++) st[i]=hashx(hashx(seed)+(uint64_t)i*0x9E3779B97F4A7C15ULL)|1;

    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);

    uint64_t X[W],Y[W],A[W],Bb[W]; int trail[W]; int tgt[W];
    for(int i=0;i<W;i++){
        for(;;){
            uint64_t a=rnd(i)%R; if(!a)a=1;
            uint64_t b=rnd(i)%R; if(!b)b=1;
            uint64_t rx,ry,qx,qy; scmul(a,Px,Py,&rx,&ry);
            if(rx==0) continue;
            tgt[i]=i%M;
            scmul(b,Qxs[tgt[i]],Qys[tgt[i]],&qx,&qy);
            if(qx==0) continue;
            int isO=0; uint64_t fx,fy;
            if(rx==qx && addmod(ry,qy)==0) continue;
            { uint64_t m=(rx==qx)? mulmod(mulmod(3,mulmod(rx,rx)),inv(addmod(ry,ry)))
                        : mulmod(submod(qy,ry),inv(submod(qx,rx)));
              fx=submod(submod(mulmod(m,m),rx),qx); fy=submod(mulmod(m,submod(rx,fx)),ry); }
            if(fx==0) continue;
            X[i]=fx; Y[i]=fy; A[i]=a; Bb[i]=b; trail[i]=0;
            if(getenv("RHO_INIT")) fprintf(stderr,"INIT i=%d x=%llu y=%llu a=%llu b=%llu\n",i,(unsigned long long)fx,(unsigned long long)fy,(unsigned long long)a,(unsigned long long)b);
            break;
        }
    }
    memset(tab,0,sizeof(tab));
    uint64_t adds=0, escapes=0, dphits=0, zero=0;
    unsigned long long cap=(unsigned long long)W*(unsigned long long)R;
    if(cap> 40000000000ULL) cap=40000000000ULL;
    int done=0; uint64_t ka=0,kb=0;
    uint64_t dz[W], pre[W], zin[W];
    while(!done && adds<cap){
        for(int i=0;i<W;i++){
            int idx=(int)((X[i]*2654435761u)%(uint64_t)NJ);
            if(Jx[idx]==X[i]) idx=(idx+1)%NJ;
            dz[i]=submod(Jx[idx],X[i]);
            if(dz[i]==0) dz[i]=1;
        }
        uint64_t c=1;
        for(int i=0;i<W;i++){ pre[i]=c; c=mulmod(c,dz[i]); }
        uint64_t g=inv(c), cur=g;
        for(int i=W-1;i>=0;i--){ zin[i]=mulmod(pre[i],cur); cur=mulmod(cur,dz[i]); }
        for(int i=0;i<W;i++){
            int idx=(int)((X[i]*2654435761u)%(uint64_t)NJ);
            if(Jx[idx]==X[i]) idx=(idx+1)%NJ;
            uint64_t m=mulmod(submod(Jy[idx],Y[i]),zin[i]);
            uint64_t xn=submod(submod(mulmod(m,m),X[i]),Jx[idx]);
            uint64_t yn=submod(mulmod(m,submod(X[i],xn)),Y[i]);
            X[i]=xn; Y[i]=yn;
            { uint64_t t2=A[i]+Jt[idx]; A[i]= t2>=R? t2-R : t2; }
            if(getenv("RHO_TRACE") && trail[i]<40 && i==0) fprintf(stderr,"x=%llu y=%llu a=%llu b=%llu idx=%d\n",(unsigned long long)X[i],(unsigned long long)Y[i],(unsigned long long)A[i],(unsigned long long)Bb[i],idx);
            if(((X[i]%1024u)==0)) zero++;
            adds++;
            trail[i]++;
            if((X[i]%1024u)==0 || trail[i]>MAXTRAIL){ dphits++;
                if(trail[i]>MAXTRAIL){
                    escapes++;
                    for(;;){ uint64_t a=rnd(i)%R; if(!a) continue;
                        uint64_t rx,ry; scmul(a,Px,Py,&rx,&ry);
                        if(rx==0) continue;
                        if(ry>P-ry) ry=P-ry;
                        int q=-1; for(int t3=0;t3<M;t3++) if(!solved[t3]){q=t3;break;}
                        if(q<0) q=rnd(i)%M;
                        X[i]=rx;Y[i]=ry;A[i]=a;Bb[i]=0;trail[i]=0;tgt[i]=q; break; }
                    continue;
                }
                uint64_t h=hashx(X[i])&TABMASK;
                int hit=-1;
                while(tab[h].used){
                    if(tab[h].x==X[i]){ hit=(int)h; break; }
                    h=(h+1)&TABMASK;
                }
                if(hit>=0 && tab[hit].y!=Y[i]) hit=-2; /* negation collision: ignore */
                if(hit==-2){
                    /* negation collision at DP: do not store, do not solve; drop the point */
                    continue;
                }
                if(hit>=0){
                    int t1=(int)tabtg[hit], t2=tgt[i];
                    uint64_t a1=tab[hit].a,b1=tab[hit].b,a2=A[i],b2=Bb[i];
                    if(t1==t2){
                        uint64_t da=(a2>=a1)? a2-a1 : a2+R-a1;
                        uint64_t db=(b1>=b2)? b1-b2 : b1+R-b2;
                        if(db!=0){
                            K[t1]=mulmod_R(da,invR(db));
                            if(!solved[t1]){ solved[t1]=1; nsolved++; }
                            /* cascade pending relations */
                            int progress=1;
                            while(progress){ progress=0;
                                for(int q=0;q<nrel;q++){
                                    int u1=pi1[q],u2=pi2[q];
                                    if(u1<0||u1>=M||u2<0||u2>=M){ fprintf(stderr,"BADREL q=%d nrel=%d u1=%d u2=%d M=%d\n",q,nrel,u1,u2,M); return 8; }
                                    if(solved[u1]&&!solved[u2]){
                                        uint64_t num=addmod_R(pa1[q],mulmod_R(pb1[q],K[u1]));
                                        uint64_t den=pb2[q];
                                        if(den){ K[u2]=mulmod_R(submod_R(num,pa2[q]),invR(den)); solved[u2]=1; nsolved++; progress=1; }
                                    } else if(solved[u2]&&!solved[u1]){
                                        uint64_t num=addmod_R(pa2[q],mulmod_R(pb2[q],K[u2]));
                                        uint64_t den=pb1[q];
                                        if(den){ K[u1]=mulmod_R(submod_R(num,pa1[q]),invR(den)); solved[u1]=1; nsolved++; progress=1; }
                                    }
                                }
                            }
                            if(nsolved>=M){ done=1; break; }
                        }
                    } else {
                        if(nrel<(1<<16)){
                            if(getenv("RHO_INIT")) fprintf(stderr,"RELSTORE nrel=%d t1=%d t2=%d a1=%llu b1=%llu\n",nrel,t1,t2,(unsigned long long)a1,(unsigned long long)b1);
                            pa1[nrel]=a1; pb1[nrel]=b1; pi1[nrel]=t1;
                            pa2[nrel]=a2; pb2[nrel]=b2; pi2[nrel]=t2;
                            nrel++;
                        }
                        xcross++;
                    }
                    if(hit>=0){
                        /* reseed current walker on an unsolved target */
                        for(;;){ uint64_t a=rnd(i)%R; if(!a) continue;
                            uint64_t b=rnd(i)%R; if(!b) continue;
                            int q=-1; for(int t2=0;t2<M;t2++) if(!solved[t2]){q=t2;break;}
                            if(q<0) q=rnd(i)%M;
                            uint64_t rx,ry,qx,qy; scmul(a,Px,Py,&rx,&ry);
                            if(rx==0) continue;
                            scmul(b,Qxs[q],Qys[q],&qx,&qy);
                            if(qx==0) continue;
                            if(rx==qx && addmod(ry,qy)==0) continue;
                            uint64_t m=(rx==qx)? mulmod(mulmod(3,mulmod(rx,rx)),inv(addmod(ry,ry)))
                                        : mulmod(submod(qy,ry),inv(submod(qx,rx)));
                            uint64_t fx=submod(submod(mulmod(m,m),rx),qx);
                            uint64_t fy=submod(mulmod(m,submod(rx,fx)),ry);
                            if(fx==0) continue;
                            X[i]=fx; Y[i]=fy; A[i]=a; Bb[i]=b; trail[i]=0; tgt[i]=q; break; }
                        continue;
                    }
                    /* identical exponents: rare; reseed this walker */
                    for(;;){ uint64_t a=rnd(i)%R; if(!a) continue;
                        uint64_t b=rnd(i)%R; if(!b) continue;
                        uint64_t rx,ry,qx,qy; scmul(a,Px,Py,&rx,&ry);
                        if(rx==0) continue;
                        scmul(b,Qx,Qy,&qx,&qy);
                        if(qx==0) continue;
                        if(rx==qx && addmod(ry,qy)==0) continue;
                        uint64_t m=(rx==qx)? mulmod(mulmod(3,mulmod(rx,rx)),inv(addmod(ry,ry)))
                                    : mulmod(submod(qy,ry),inv(submod(qx,rx)));
                        uint64_t fx=submod(submod(mulmod(m,m),rx),qx);
                        uint64_t fy=submod(mulmod(m,submod(rx,fx)),ry);
                        if(fx==0) continue;
                        int q=-1; for(int t2=0;t2<M;t2++) if(!solved[t2]){q=t2;break;}
                        if(q<0) q=0;
                        X[i]=fx;Y[i]=fy;A[i]=a;Bb[i]=b;trail[i]=0;tgt[i]=q; break; }
                    continue;
                }
                tab[h].used=1; tab[h].x=X[i]; tab[h].y=Y[i]; tab[h].a=A[i]; tab[h].b=Bb[i]; tabtg[h]=tgt[i];
            }
        }
    }
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double secs=(t1.tv_sec-t0.tv_sec)+(t1.tv_nsec-t0.tv_nsec)/1e9;
    printf("M %d",M);
    for(int q=0;q<M;q++) printf(" %llu",(unsigned long long)K[q]);
    printf(" ADDS %llu ESC %llu XCOL %llu SEC %.4f\n",(unsigned long long)adds,
           (unsigned long long)escapes,(unsigned long long)xcross,secs);
    return 0;
}
