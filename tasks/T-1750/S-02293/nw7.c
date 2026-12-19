/* nw7.c — g07 fresh engine for T-1750 (own implementation, protocol per T-1718/T-1750 reports).
   Class walk on y^2 = x^3 + b over F_p, prime order r, j=0 curve.
   A = 2: class {+-P}; A = 6: orbit of mu6, phi(x,y) = (beta*x, y) = [lam]P.
   16 lockstep walkers, batch inversion, canonical class representative,
   DP when low DB bits of canonical x vanish, cycle detection on lags 2..16,
   point-functional escape (emode 0) or random escape (emode 1),
   trail cap capmult * 2^DB additions without a DP.
   Output TSV: solved k adds dps escapes capped restarts degen lag2..lag16
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

typedef struct { u64 n, ninv, r2, one; } Mont;

static u64 inv64(u64 a){ u64 x=a; for(int i=0;i<6;i++) x*=2-a*x; return x; }
static void mont_init(Mont*m,u64 n){
    m->n=n; m->ninv=(u64)0-inv64(n);
    m->one=(u64)(((u128)1<<64)%n);
    u64 t=m->one; for(int i=0;i<64;i++) t=(u64)(((u128)t<<1)%n);
    m->r2=t;
}
static inline u64 mmul(const Mont*m,u64 a,u64 b){
    u128 T=(u128)a*b; u64 lo=(u64)T*m->ninv;
    u64 res=(u64)((T+(u128)lo*m->n)>>64);
    return res>=m->n?res-m->n:res;
}
static inline u64 min_(const Mont*m,u64 a){ return mmul(m,a%m->n,m->r2); }
static inline u64 mout(const Mont*m,u64 a){ return mmul(m,a,1); }
static inline u64 madd(const Mont*m,u64 a,u64 b){ u64 s=a+b; if(s>=m->n||s<a)s-=m->n; return s; }
static inline u64 msub(const Mont*m,u64 a,u64 b){ return a>=b?a-b:a+m->n-b; }
static u64 mpow(const Mont*m,u64 a,u64 e){
    u64 r=m->one,b=a;
    while(e){ if(e&1)r=mmul(m,r,b); b=mmul(m,b,b); e>>=1; }
    return r;
}
static inline u64 minv(const Mont*m,u64 a){ return mpow(m,a,m->n-2); }

static inline u64 splitmix(u64 x){
    x+=0x9E3779B97F4A7C15ULL;
    x=(x^(x>>30))*0xBF58476D1CE4E5B9ULL;
    x=(x^(x>>27))*0x94D049BB133111EBULL;
    return x^(x>>31);
}
static u64 rngs;
static inline u64 rnd(void){ rngs=rngs*6364136223846793005ULL+1442695040888963407ULL; return splitmix(rngs); }

static Mont MP, MR;
static int Amode, emode;
static u64 Ac, BetaM, Beta2M, Half;
static u64 lamM, lam2M;
static u64 Rr;

#define MAXJ 4096
#define W 16
#define HIST 16
#define TBL (1u<<20)
static u64 jx[MAXJ], jy[MAXJ], jc[MAXJ], jd[MAXJ];
static u64 tkey[TBL], ta[TBL], tb[TBL];
static unsigned char tused[TBL];
static u64 wx[W], wy[W], wa[W], wb[W];
static u64 hist[W][HIST]; static int hn[W];
static u64 since[W]; static int escf[W];
static u64 den[W], pfx[W], ivd[W];
static u64 lagc[HIST+1];

typedef struct { u64 x,y; int inf; } Pt;

static Pt padd(Pt A,Pt B){
    Pt R; R.inf=0; R.x=R.y=0;
    if(A.inf)return B;
    if(B.inf)return A;
    u64 l;
    if(A.x==B.x){
        if(madd(&MP,A.y,B.y)==0){ R.inf=1; return R; }
        u64 num=madd(&MP,mmul(&MP,min_(&MP,3),mmul(&MP,A.x,A.x)),Ac);
        l=mmul(&MP,num,minv(&MP,madd(&MP,A.y,A.y)));
    }else{
        l=mmul(&MP,msub(&MP,B.y,A.y),minv(&MP,msub(&MP,B.x,A.x)));
    }
    u64 x3=msub(&MP,msub(&MP,mmul(&MP,l,l),A.x),B.x);
    R.x=x3; R.y=msub(&MP,mmul(&MP,l,msub(&MP,A.x,x3)),A.y);
    return R;
}
static Pt pmul(u64 k,Pt A){
    Pt R; R.inf=1; R.x=R.y=0;
    while(k){ if(k&1)R=padd(R,A); A=padd(A,A); k>>=1; }
    return R;
}

/* canonicalise (x,y) with exponents (ea,eb) mod r in place */
static void canon(u64*x,u64*y,u64*ea,u64*eb){
    u64 xc=*x; int a3=0;
    if(Amode==6){
        u64 x1=mmul(&MP,BetaM,*x), x2=mmul(&MP,Beta2M,*x);
        if(x1<xc){ xc=x1; a3=1; }
        if(x2<xc){ xc=x2; a3=2; }
    }
    int s=1;
    u64 yc=*y;
    if(mout(&MP,*y)>Half){ yc=msub(&MP,0,*y); s=-1; }
    if(a3){
        u64 L=(a3==1)?lamM:lam2M;
        *ea=mout(&MR,mmul(&MR,min_(&MR,*ea),L));
        *eb=mout(&MR,mmul(&MR,min_(&MR,*eb),L));
    }
    if(s<0){ *ea=(Rr-*ea%Rr)%Rr; *eb=(Rr-*eb%Rr)%Rr; }
    *x=xc; *y=yc;
}

static Pt Pb, Qb;
static u64 restarts_g;
static void reseed(int j){
    u64 a=rnd()%Rr, b=rnd()%Rr;
    Pt S=padd(pmul(a,Pb),pmul(b,Qb));
    u64 x=S.x,y=S.y,ea=a,eb=b;
    canon(&x,&y,&ea,&eb);
    wx[j]=x; wy[j]=y; wa[j]=ea; wb[j]=eb;
    hn[j]=0; since[j]=0; escf[j]=0;
    restarts_g++;
}

int main(int argc,char**argv){
    if(argc<18){ fprintf(stderr,"usage: nw7 A emode p a b beta r lam Px Py Qx Qy J DB capmult seed maxadds\n"); return 2; }
    int ai=1;
    Amode=atoi(argv[ai++]); emode=atoi(argv[ai++]);
    u64 p=strtoull(argv[ai++],0,10), ca=strtoull(argv[ai++],0,10), cb=strtoull(argv[ai++],0,10);
    u64 beta=strtoull(argv[ai++],0,10), r=strtoull(argv[ai++],0,10), lam=strtoull(argv[ai++],0,10);
    u64 px=strtoull(argv[ai++],0,10), py=strtoull(argv[ai++],0,10);
    u64 qx=strtoull(argv[ai++],0,10), qy=strtoull(argv[ai++],0,10);
    int J=atoi(argv[ai++]); int DB=atoi(argv[ai++]);
    u64 capmult=strtoull(argv[ai++],0,10), seed=strtoull(argv[ai++],0,10), maxadds=strtoull(argv[ai++],0,10);
    (void)cb;

    mont_init(&MP,p); mont_init(&MR,r);
    Rr=r; Ac=min_(&MP,ca); Half=(p-1)/2;
    BetaM=beta?min_(&MP,beta):MP.one;
    Beta2M=mmul(&MP,BetaM,BetaM);
    lamM=lam?min_(&MR,lam):MR.one;
    lam2M=mmul(&MR,lamM,lamM);
    rngs=seed;

    Pb.x=min_(&MP,px); Pb.y=min_(&MP,py); Pb.inf=0;
    Qb.x=min_(&MP,qx); Qb.y=min_(&MP,qy); Qb.inf=0;

    for(int i=0;i<J;i++){
        u64 c=rnd()%r, d=rnd()%r;
        jc[i]=c; jd[i]=d;
        Pt T=padd(pmul(c,Pb),pmul(d,Qb));
        jx[i]=T.x; jy[i]=T.y;
    }
    memset(tused,0,sizeof tused);
    memset(lagc,0,sizeof lagc);

    u64 cap=capmult<<(u64)DB, dpmask=((u64)1<<DB)-1;
    u64 adds=0,dps=0,escapes=0,capped=0,degen=0,solved=0,kout=0;
    restarts_g=0;
    for(int j=0;j<W;j++) reseed(j);

    while(adds<maxadds && !solved){
        int idx[W];
        for(int j=0;j<W;j++){
            u64 xo=mout(&MP,wx[j]);
            int i0=(int)(splitmix(xo)%(u64)J);
            int i=i0;
            if(escf[j]){
                u64 h=(emode==0)?splitmix(xo^0xA5A5A5A5A5A5A5A5ULL):rnd();
                int d2=(int)(h%(u64)(J-1));
                i=(d2>=i0)?d2+1:d2;
                escf[j]=0; escapes++;
            }
            idx[j]=i;
            den[j]=msub(&MP,jx[i],wx[j]);
            if(den[j]==0)den[j]=MP.one;
        }
        pfx[0]=den[0];
        for(int j=1;j<W;j++) pfx[j]=mmul(&MP,pfx[j-1],den[j]);
        u64 acc=minv(&MP,pfx[W-1]);
        for(int j=W-1;j>0;j--){ ivd[j]=mmul(&MP,acc,pfx[j-1]); acc=mmul(&MP,acc,den[j]); }
        ivd[0]=acc;

        for(int j=0;j<W;j++){
            int i=idx[j];
            if(wx[j]==jx[i]){ degen++; reseed(j); continue; }
            u64 x1=wx[j],y1=wy[j],x2=jx[i],y2=jy[i];
            u64 lv=mmul(&MP,msub(&MP,y2,y1),ivd[j]);
            u64 nx=msub(&MP,msub(&MP,mmul(&MP,lv,lv),x1),x2);
            u64 ny=msub(&MP,mmul(&MP,lv,msub(&MP,x1,nx)),y1);
            adds++;
            u64 ea=wa[j]+jc[i]; if(ea>=r)ea-=r;
            u64 eb=wb[j]+jd[i]; if(eb>=r)eb-=r;
            canon(&nx,&ny,&ea,&eb);
            wx[j]=nx; wy[j]=ny; wa[j]=ea; wb[j]=eb; since[j]++;

            int hit=0;
            for(int L=2;L<=HIST;L++){
                if(hn[j]>=L && hist[j][(hn[j]-L)%HIST]==nx){ hit=L; break; }
            }
            hist[j][hn[j]%HIST]=nx; hn[j]++;
            if(hit){ lagc[hit]++; escf[j]=1; }

            u64 xo2=mout(&MP,nx);
            if((xo2&dpmask)==0){
                dps++;
                u64 slot=splitmix(xo2^0x1234567ULL)&(TBL-1), probes=0;
                while(tused[slot]&&tkey[slot]!=xo2){
                    slot=(slot+1)&(TBL-1);
                    if(++probes>(TBL>>1)){ fprintf(stderr,"dp table full\n"); return 3; }
                }
                if(tused[slot]){
                    if(tb[slot]!=eb){
                        u64 dbb=(tb[slot]+r-eb)%r;
                        u64 daa=(ea+r-ta[slot])%r;
                        kout=mout(&MR,mmul(&MR,min_(&MR,daa),minv(&MR,min_(&MR,dbb))));
                        solved=1; break;
                    }
                }else{ tused[slot]=1; tkey[slot]=xo2; ta[slot]=ea; tb[slot]=eb; }
                since[j]=0;
            }
            if(since[j]>cap){ capped++; reseed(j); }
        }
    }
    printf("%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu",
        (unsigned long long)solved,(unsigned long long)kout,(unsigned long long)adds,
        (unsigned long long)dps,(unsigned long long)escapes,(unsigned long long)capped,
        (unsigned long long)restarts_g,(unsigned long long)degen);
    for(int L=2;L<=HIST;L++) printf("\t%llu",(unsigned long long)lagc[L]);
    printf("\n");
    return 0;
}
