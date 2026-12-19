/* R51.2 negation-map cycle-lag spectrum engine (v2).
   One negation-canonical walker per instance. Jump index = hash(x) mod J.
   Random jump table: T_i = t_i*P with i.i.d. scalars from instance seed;
   arm of size J uses the FIRST J of 4096 master jump points (prefix-consistent
   across arms). Canonical y (fold y -> p-y, negate exponents).
   DP = x mod 1024 == 0 (theta = 2^-10, identical on all arms).
   Detection window L=16: event when canonical x repeats at distance d (2..16).
   Escape rule (identical across arms): add ONE fixed escape jump E = esc*P
   (trajectory-preserving), clear window; DP table kept.
   Solve: DP self-collision -> k=(a2-a1)/(b1-b2), verified by [k]P==Q in-engine.
   Usage: ./negmap instfile J seed i0 i1
   instfile line: p a b r cof Px Py Qx Qy k
   Output per instance line: id solved adds escapes k lag2 lag3 ... lag16 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef unsigned __int128 u128;
static uint64_t P, Aa, Bb, R;

static inline uint64_t mulmod(uint64_t a, uint64_t b){ return (uint64_t)(((u128)a*b)%P); }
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
#define LWIN 16
#define TABSZ (1u<<18)
#define TABMASK (TABSZ-1)
static uint64_t tx_[TABSZ], ty_[TABSZ], ta_[TABSZ], tb_[TABSZ];
static uint8_t tused[TABSZ];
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
static void scmul(uint64_t k, uint64_t ax, uint64_t ay, uint64_t *rx, uint64_t *ry){
    int hb=63; while(hb>=0 && !((k>>hb)&1)) hb--;
    uint64_t Rx=ax, Ry=ay; int isO=0;
    for(int i=hb-1;i>=0;i--){
        ptadd(Rx,Ry,Rx,Ry,&Rx,&Ry,&isO);
        if((k>>i)&1) ptadd(Rx,Ry,ax,ay,&Rx,&Ry,&isO);
    }
    *rx=isO?0:Rx; *ry=isO?0:Ry;
}
/* escape: add ONE fresh random jump esc*P (rule identical across arms),
   fold-correct exponent bookkeeping */
static void negescape(uint64_t *X,uint64_t *Y,uint64_t *AaE,uint64_t *BbE,
                      uint64_t Px,uint64_t Py,uint64_t Qx,uint64_t Qy){
    for(;;){
        uint64_t esc=rnd()%R; if(!esc) esc=1;
        uint64_t ex,ey; scmul(esc,Px,Py,&ex,&ey);
        if(ex==0) continue;
        int isO=0; uint64_t fx,fy;
        ptadd(*X,*Y,ex,ey,&fx,&fy,&isO);
        if(isO||fx==0) continue;
        uint64_t na=addmod_R(*AaE,esc);
        if(ey>P-ey){ fy=P-fy; na=submod_R(0,na); *BbE=submod_R(0,*BbE); }
        else if(*Y>P-*Y){ /* fold was already applied to state point? no: fold of RESULT only */ }
        *X=fx; *Y=fy;
        if(*Y>P-*Y){ *Y=P-*Y; na=submod_R(0,na); *BbE=submod_R(0,*BbE); }
        *AaE=na;
        return;
    }
}
#define ADDCAP 60000000ULL

int main(int argc, char **argv){
    if(argc<6){ fprintf(stderr,"usage: negmap instfile J seed i0 i1\n"); return 1; }
    const char *fn=argv[1];
    int NJ=(int)strtoull(argv[2],0,10);
    unsigned long long gseed=strtoull(argv[3],0,10);
    int i0=atoi(argv[4]), i1=atoi(argv[5]);
    FILE *f=fopen(fn,"r"); if(!f){ perror("open"); return 2; }
    { /* skip to line i0 */
        unsigned long long d1,d2,d3,d4,d5,d6,d7,d8,d9,d10;
        for(int sk=0; sk<i0; sk++)
            if(fscanf(f,"%llu %llu %llu %llu %llu %llu %llu %llu %llu %llu",
               &d1,&d2,&d3,&d4,&d5,&d6,&d7,&d8,&d9,&d10)!=10){ fprintf(stderr,"skip fail\n"); return 4; }
    }
    for(int id=i0; id<i1; id++){
        unsigned long long p_,a_,b_,r_,cof_,Px,Py,Qx,Qy,k_;
        if(fscanf(f,"%llu %llu %llu %llu %llu %llu %llu %llu %llu %llu",
           &p_,&a_,&b_,&r_,&cof_,&Px,&Py,&Qx,&Qy,&k_)!=10){ fprintf(stderr,"parse %d\n",id); return 3; }
        P=p_; Aa=a_; Bb=b_; R=r_;
        st_=hashx(hashx(gseed*1000003+id)|1)|1;
        /* random jump table: t_i i.i.d. from seed; arm uses first NJ of MAXJ */
        for(int i=0;i<MAXJ;i++){
            uint64_t t=rnd()%R; if(!t) t=1;
            uint64_t rx,ry; scmul(t,Px,Py,&rx,&ry);
            if(rx==0){ t=R-1; scmul(t,Px,Py,&rx,&ry); }
            Jx[i]=rx; Jy[i]=ry; Jt[i]=t;
        }
        memset(tused,0,sizeof(tused));
        uint64_t adds=0, escapes=0, solved_add=0, degen=0;
        uint64_t lagcnt[LWIN+1]; memset(lagcnt,0,sizeof(lagcnt));
        int solved=0; static uint64_t kx_=0;
        uint64_t winx[LWIN]; memset(winx,0,sizeof(winx));
        int winlen=0;
        uint64_t X=0,Y=0,AaE=0,BbE=0;
        for(;;){
            uint64_t a=rnd()%R, b=rnd()%R;
            if(!a||!b) continue;
            uint64_t ax,ay,qx,qy; scmul(a,Px,Py,&ax,&ay);
            if(ax==0) continue;
            scmul(b,Qx,Qy,&qx,&qy);
            if(qx==0) continue;
            int isO=0; uint64_t fx,fy;
            ptadd(ax,ay,qx,qy,&fx,&fy,&isO);
            if(isO||fx==0) continue;
            if(fy>P-fy){ fy=P-fy; a=submod_R(0,a); b=submod_R(0,b); }
            X=fx;Y=fy;AaE=a;BbE=b; break;
        }
        winx[0]=X; winlen=1;
        while(!solved && adds<ADDCAP){
            int idx=(int)((X*2654435761u)%(uint64_t)NJ);
            if(Jx[idx]==X) idx=(idx+1)%NJ;
            uint64_t m=mulmod(submod(Jy[idx],Y),inv(submod(Jx[idx],X)));
            uint64_t xn=submod(submod(mulmod(m,m),X),Jx[idx]);
            uint64_t yn=submod(mulmod(m,submod(X,xn)),Y);
            AaE=addmod_R(AaE,Jt[idx]);
            adds++;
            if(yn>P-yn){ yn=P-yn; AaE=submod_R(0,AaE); BbE=submod_R(0,BbE); }
            X=xn; Y=yn;
            if(X==0) continue;
            int evlag=0;
            for(int i=winlen-1;i>=0;i--){
                int d=winlen-i;
                if(winx[i]==X && d>=2 && d<=LWIN){ evlag=d; break; }
            }
            if(evlag){
                lagcnt[evlag]++; escapes++;
                negescape(&X,&Y,&AaE,&BbE,Px,Py,Qx,Qy);
                memset(winx,0,sizeof(winx)); winlen=1; winx[0]=X;
                continue;
            }
            if(winlen<LWIN){ winx[winlen++]=X; }
            else { memmove(winx,winx+1,(LWIN-1)*sizeof(uint64_t)); winx[LWIN-1]=X; }
            if((X&1023)==0){
                uint64_t h=hashx(X)&TABMASK;
                int hit=-1;
                while(tused[h]){
                    if(tx_[h]==X){ hit=(int)h; break; }
                    h=(h+1)&TABMASK;
                }
                if(hit>=0 && ty_[h]!=Y){ continue; } /* impossible after canonicalization */
                if(hit>=0){
                    uint64_t a1=ta_[h],b1=tb_[h];
                    uint64_t da=submod_R(AaE,a1);
                    uint64_t db=submod_R(b1,BbE);
                    if(db!=0 && da!=0){
                        uint64_t k=mulmod_R(da,invR(db));
                        uint64_t vx,vy; scmul(k,Px,Py,&vx,&vy);
                        if(vx==Qx && vy==Qy){ solved=1; solved_add=adds; kx_=k; break; }
                        continue;
                    }
                    /* exact-state repeat: break deterministic replay lock */
                    degen++;
                    negescape(&X,&Y,&AaE,&BbE,Px,Py,Qx,Qy);
                    memset(winx,0,sizeof(winx)); winlen=1; winx[0]=X;
                    continue;
                }
                tx_[h]=X; ty_[h]=Y; ta_[h]=AaE; tb_[h]=BbE; tused[h]=1;
            }
        }
        printf("%d %d %llu %llu %llu %llu", id, solved, (unsigned long long)(solved?solved_add:adds),
               (unsigned long long)escapes, (unsigned long long)degen, (unsigned long long)(solved?kx_:0));
        for(int d=2; d<=LWIN; d++) printf(" %llu",(unsigned long long)lagcnt[d]);
        printf("\n"); fflush(stdout);
        if(!solved) fprintf(stderr,"UNSOLVED inst %d adds=%llu\n",id,(unsigned long long)adds);
    }
    fclose(f);
    return 0;
}
