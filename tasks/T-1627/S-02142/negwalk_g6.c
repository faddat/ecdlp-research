/* T-1608 negation-map DP walk engine. Fresh implementation (agent g02).
 * W=64 lockstep walkers per solve, batch inversion, canonical +- representative,
 * tracked pair (a,b) with sign folded in, jump index = x mod J, DP: x mod 2^DB == 0,
 * window of last L DP exact states (lags 2..L), escape = random different jump,
 * generation-marked global DP table (cross-trail class collisions),
 * candidates k=(a1-a2)/(b2-b1) and k=-(a1+a2)/(b1+b2), each verified [k]P==Q.
 * Per-solve cap 30*isqrt(r).
 * Usage: negwalk curves.txt inst.txt FIRST LAST J L NTHREADS out.txt
 * Row: idx L J k additions capped n2 n3 ... n16
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <pthread.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef uint32_t u32;
typedef struct { u64 x,y,a,b; } Pt;
#define W 64
#define WMAX 32
typedef struct { u64 x,a,b; } Dp;
typedef struct { Dp d[WMAX]; int n; } Win;

typedef struct Ws_ Ws;
typedef struct { u64 x,a,b; u64 tag; } Ent;
struct Ws_ {
    u64 gP, RR, QX, QY, PxG, PyG, BETA, XI[3], LA[3];
    u64 JX[16384], JY[16384], JA[16384], JB[16384];
    int NJ, GL_, GJ_; u64 GENTAG;
    u64 DPMASK, CAPLIM, HALF;
    int DBITS;
    Ent* TAB; u64 TMASK;
};


static inline u64 mm(Ws*w,u64 a,u64 b){ return (u64)(((u128)a*b)%w->gP); }
static u64 pw(Ws*w,u64 a,u64 e){ u64 r=1; a%=w->gP; while(e){ if(e&1) r=mm(w,r,a); a=mm(w,a,a); e>>=1; } return r; }
/* mod-r helpers for coefficient arithmetic (r prime) */
static inline u64 mnr(Ws*w,u64 a,u64 b){ return (u64)(((u128)a*b)%w->RR); }
static u64 pwr(Ws*w,u64 a,u64 e){ u64 r=1; a%=w->RR; while(e){ if(e&1) r=mnr(w,r,a); a=mnr(w,a,a); e>>=1; } return r; }
static u64 minv(Ws*w,u64 a){ return pw(w,a,w->gP-2); }
static void padd(Ws*w,u64 x1,u64 y1,u64 x2,u64 y2,u64*ox,u64*oy){
    if(x1==x2 && ((y1+y2)%w->gP)==0){ *ox=0; *oy=0; return; }
    u64 m;
    if(x1==x2) m = mm(w,mm(w,3,mm(w,x1,x1)), minv(w,(2*y1)%w->gP));
    else m = mm(w,(y2+w->gP-y1)%w->gP, minv(w,(x2+w->gP-x1)%w->gP));
    u64 x=(mm(w,m,m)+2*w->gP-x1-x2)%w->gP;
    *ox=x; *oy=(mm(w,m,(x1+w->gP-x)%w->gP)+w->gP-y1)%w->gP;
}
static void smul(Ws*w,u64 k,u64 X,u64 Y,u64*ox,u64*oy){
    u64 rx=0,ry=0;
    while(k){
        if(k&1){ if(rx==0&&ry==0){rx=X;ry=Y;} else padd(w,rx,ry,X,Y,&rx,&ry); }
        if(X||Y) padd(w,X,Y,X,Y,&X,&Y);
        k>>=1;
    }
    *ox=rx; *oy=ry;
}
/* windowed scalar mult (4-bit windows) */
static void smulw(Ws*w,u64 k,u64 X,u64 Y,u64*ox,u64*oy){
    u64 T[16][2];
    T[1][0]=X;T[1][1]=Y;
    for(int i=2;i<16;i++) padd(w,T[i-1][0],T[i-1][1],X,Y,&T[i][0],&T[i][1]);
    u64 rx=0,ry=0;
    int nb=0; { u64 t=k; while(t){nb++;t>>=1;} }
    int pos=((nb+3)/4)*4-4;
    int started=0;
    for(; pos>=0; pos-=4){
        int nib=(int)((k>>pos)&15ULL);
        if(started){ for(int q=0;q<4;q++){ if(rx||ry) padd(w,rx,ry,rx,ry,&rx,&ry); } }
        if(nib){ if(!started){ rx=T[nib][0]; ry=T[nib][1]; started=1; }
                 else if(T[nib][0]||T[nib][1]) padd(w,rx,ry,T[nib][0],T[nib][1],&rx,&ry); }
    }
    *ox=rx; *oy=ry;
}
/* canonical representative of {(beta^k x, +-y)}: minimal beta^k x, then y in [0,p/2] */
static inline void canon(Ws*w,Pt*t){
    u64 x0=t->x, x1=mm(w,w->BETA,x0);
    int k=0; u64 xm=x0;
    if(x1<xm){ xm=x1; k=1; }
    u64 x2=mm(w,w->BETA,x1);
    if(x2<xm){ xm=x2; k=2; }
    if(k){ t->x=mm(w,w->XI[k],t->x); t->a=mnr(w,w->LA[k],t->a); t->b=mnr(w,w->LA[k],t->b); }
    if(t->y>w->HALF){ t->y=w->gP-t->y; t->a=(w->RR-t->a)%w->RR; t->b=(w->RR-t->b)%w->RR; }
}

static volatile u64 GTAG;
static pthread_mutex_t GLOCK = PTHREAD_MUTEX_INITIALIZER;
static volatile long NEXTI; static long FIRST, LAST; static int gj, gwin;
static FILE* GOUT; static pthread_mutex_t OLOCK = PTHREAD_MUTEX_INITIALIZER;
static u64 (*CURVES)[8];
static u64 (*INSTS)[2]; static long NINST;

static void build_jumps(Ws*w,u64 r,u64 seed){
    u64 s=seed;
    for(int j=0;j<w->NJ;j++){
        s^=s<<13; s^=s>>7; s^=s<<17; u64 da=s%r; if(da==0)da=1;
        s^=s<<13; s^=s>>7; s^=s<<17; u64 db=s%r;
        w->JA[j]=da; w->JB[j]=db;
        u64 ax,ay,bx,by;
        smulw(w,da,w->PxG,w->PyG,&ax,&ay);
        if(db==0){ bx=0;by=0; } else smulw(w,db,w->QX,w->QY,&bx,&by);
        if(ax==0&&ay==0){ w->JX[j]=bx;w->JY[j]=by; }
        else if(bx==0&&by==0){ w->JX[j]=ax;w->JY[j]=ay; }
        else padd(w,ax,ay,bx,by,&w->JX[j],&w->JY[j]);
    }
}
static void apply_jump(Ws*w,Pt*t,u64 e,u64*ws,u64*adds,u64*flag){
    if(w->JX[e]==0&&w->JY[e]==0) return;
    padd(w,t->x,t->y,w->JX[e],w->JY[e],&t->x,&t->y);
    t->a=(t->a+w->JA[e])%w->RR; t->b=(t->b+w->JB[e])%w->RR;
    if(!(t->x==0&&t->y==0)) canon(w,t);
    (*adds)++;
    if(flag) (*flag)++;
}
static u64 rejump(Ws*w,u64 ix,u64*ws){
    u64 e=ix;
    for(int tr=0;tr<8;tr++){ *ws^=*ws<<13; *ws^=*ws>>7; *ws^=*ws<<17; e=*ws&(u64)(w->NJ-1); if(e!=ix) break; }
    return e;
}

static void do_solve(Ws* w, long gi, char* line){
    u64 cid=INSTS[gi][0], kplant=INSTS[gi][1]; (void)kplant;
    u64 p=CURVES[cid][1], r=CURVES[cid][3];
    w->PxG=CURVES[cid][4]; w->PyG=CURVES[cid][5];
    w->gP=p; w->RR=r;
    w->BETA=CURVES[cid][6];
    u64 lam=CURVES[cid][7];
    w->XI[0]=1; w->XI[1]=w->BETA; w->XI[2]=mm(w,w->BETA,w->BETA);
    w->LA[0]=1; w->LA[1]=lam; w->LA[2]=mnr(w,lam,lam);
    smul(w,kplant,w->PxG,w->PyG,&w->QX,&w->QY);
    u64 s0=(u64)sqrt((double)r);
    while(s0*s0>r) s0--; while((s0+1)*(s0+1)<=r) s0++;
    w->CAPLIM=30*s0;
    { double L2=log2((double)s0/3200.0); long v=lround(L2)-1; if(v<0)v=0; w->DBITS=(int)v; }
    w->DPMASK = w->DBITS? (((u64)1<<w->DBITS)-1) : 0;
    w->HALF=p/2;
    build_jumps(w,r, 0x9E3779B97F4A7C15ULL ^ (u64)w->GJ_*0x2545F4914F6CDD1DULL ^ (u64)gi*0xD1B54A32D192ED03ULL);
    u64 ws=0xA24BAED4963EE407ULL ^ ((u64)gi*0x9E3779B97F4A7C15ULL);
    Pt t[W]; Win win[W];
    for(int i=0;i<W;i++){
        ws^=ws<<13; ws^=ws>>7; ws^=ws<<17; u64 aa=ws%r;
        ws^=ws<<13; ws^=ws>>7; ws^=ws<<17; u64 bb=ws%r;
        t[i].a=aa; t[i].b=bb;
        u64 ax,ay,bx,by;
        smul(w,aa,w->PxG,w->PyG,&ax,&ay);
        if(bb==0){bx=0;by=0;} else smul(w,bb,w->QX,w->QY,&bx,&by);
        if(ax==0&&ay==0){t[i].x=bx;t[i].y=by;}
        else if(bx==0&&by==0){t[i].x=ax;t[i].y=ay;}
        else padd(w,ax,ay,bx,by,&t[i].x,&t[i].y);
        canon(w,&t[i]);
        win[i].n=0;
    }
    u64 adds=0, nesc[17]; memset(nesc,0,sizeof(nesc)); u64 nrs=0;
    u64 sdp[W]; memset(sdp,0,sizeof(sdp));
    int capped=0; u64 found=0; int done=0;
    w->GENTAG=__atomic_fetch_add(&GTAG,1,__ATOMIC_RELAXED)+1;
    while(adds<w->CAPLIM && !done){
        u64 dx[W], pref[W], invd[W];
        for(int i=0;i<W;i++){
            u64 ix=t[i].x & (u64)(w->NJ-1);
            u64 d=(t[i].x + w->gP - w->JX[ix])%w->gP;
            dx[i]= d? d:1;
        }
        pref[0]=dx[0];
        for(int i=1;i<W;i++) pref[i]=mm(w,pref[i-1],dx[i]);
        u64 cur=minv(w,pref[W-1]);
        for(int i=W-1;i>0;i--){ invd[i]=mm(w,cur,pref[i-1]); cur=mm(w,cur,dx[i]); }
        invd[0]=cur;
        for(int i=0;i<W;i++){
            u64 ix=t[i].x & (u64)(w->NJ-1);
            if(w->JX[ix]==0&&w->JY[ix]==0) continue;
            u64 d=(t[i].x + w->gP - w->JX[ix])%w->gP;
            if(d==0){
                if(t[i].y==w->JY[ix]){
                    u64 m=mm(w,mm(w,3,mm(w,t[i].x,t[i].x)), minv(w,(2*t[i].y)%w->gP));
                    u64 xx=(mm(w,m,m)+2*w->gP-2*t[i].x)%w->gP;
                    u64 yy=(mm(w,m,(t[i].x+w->gP-xx)%w->gP)+w->gP-t[i].y)%w->gP;
                    t[i].x=xx;t[i].y=yy;
                    t[i].a=(t[i].a+w->JA[ix])%w->RR; t[i].b=(t[i].b+w->JB[ix])%w->RR;
                    canon(w,&t[i]); adds++;
                } else {
                    u64 e=rejump(w,ix,&ws);
                    apply_jump(w,&t[i],e,&ws,&adds,&nesc[2]);
                }
                continue;
            }
            u64 lam=mm(w,(t[i].y+w->gP-w->JY[ix])%w->gP, invd[i]);
            u64 xx=(mm(w,lam,lam)+2*w->gP-t[i].x-w->JX[ix])%w->gP;
            u64 yy=(mm(w,lam,(t[i].x+w->gP-xx)%w->gP)+w->gP-t[i].y)%w->gP;
            t[i].x=xx;t[i].y=yy;
            t[i].a=(t[i].a+w->JA[ix])%w->RR; t[i].b=(t[i].b+w->JB[ix])%w->RR;
            canon(w,&t[i]);
        }
        adds+=W;
        if(adds>=w->CAPLIM) break;
        for(int i=0;i<W;i++){
            if(t[i].x==0&&t[i].y==0) continue;
            if(((t[i].x*0x9E3779B97F4A7C15ULL)>>(64-w->DBITS))!=0) continue;
            int hitlag=-1;
            if(w->GL_>0){
                for(int k2=0;k2<win[i].n;k2++){
                    if(win[i].d[k2].x==t[i].x && win[i].d[k2].a==t[i].a && win[i].d[k2].b==t[i].b){
                        int lag=win[i].n-k2; if(lag<2)lag=2; if(lag>16)lag=16;
                        hitlag=lag; break;
                    }
                }
            }
            if(hitlag>0){
                nesc[hitlag]++;
                u64 ix=t[i].x & (u64)(w->NJ-1);
                u64 e=rejump(w,ix,&ws);
                apply_jump(w,&t[i],e,&ws,&adds,NULL);
                continue;
            }
            sdp[i]=0;
            int act=0;
            {
                u64 h=t[i].x*0x9E3779B97F4A7C15ULL;
                u64 slot=(h>>24)&w->TMASK;
                for(int pr2=0; pr2<256; pr2++){
                    Ent* en=&w->TAB[(slot+pr2)&w->TMASK];
                    if(en->tag!=w->GENTAG){ en->tag=w->GENTAG; en->x=t[i].x; en->a=t[i].a; en->b=t[i].b; break; }
                if(en->x==t[i].x){
                    if(en->a==t[i].a && en->b==t[i].b){
                        u64 ix=t[i].x & (u64)(w->NJ-1);
                        u64 e=rejump(w,ix,&ws);
                        apply_jump(w,&t[i],e,&ws,&adds,NULL);
                        act=1;
                    } else {
                        u64 a1=en->a,b1=en->b,a2=t[i].a,b2=t[i].b;
                        u64 d1=(b2+w->RR-b1)%w->RR, d2=(b1+b2)%w->RR;
                        u64 kk1=0,kk2=0;
                        int ok1=0, ok2=0;
                        if(d1){ u64 iv=pwr(w,d1,w->RR-2); kk1=mnr(w,(a1+w->RR-a2)%w->RR, iv);
                                u64 vx,vy; smul(w,kk1,w->PxG,w->PyG,&vx,&vy); ok1=(vx==w->QX&&vy==w->QY); }
                        if(!ok1 && d2){ u64 iv=pwr(w,d2,w->RR-2); kk2=mnr(w,(w->RR-1)%w->RR, mnr(w,(a1+a2)%w->RR, iv));
                                u64 vx,vy; smul(w,kk2,w->PxG,w->PyG,&vx,&vy); ok2=(vx==w->QX&&vy==w->QY); }
                        if(ok1){ found=kk1%w->RR; done=1; }
                        else if(ok2){ found=kk2%w->RR; done=1; }
                        act=1;
                    }
                    break;
                }
            }
            }
            if(act && !done) continue;
            if(!done && w->GL_>0){
                if(win[i].n<WMAX){ win[i].d[win[i].n].x=t[i].x; win[i].d[win[i].n].a=t[i].a; win[i].d[win[i].n].b=t[i].b; win[i].n++; }
                else { memmove(win[i].d,win[i].d+1,sizeof(Dp)*(WMAX-1));
                       win[i].d[WMAX-1].x=t[i].x; win[i].d[WMAX-1].a=t[i].a; win[i].d[WMAX-1].b=t[i].b; }
            }
            if(done) break;
        }
        /* DP-drought reseed (rho6 convention: 40*2^DB steps without a DP) */
        {
            u64 lim = 40ULL << (w->DBITS>16?16:w->DBITS);
            for(int i=0;i<W;i++){
                sdp[i]+=1;
                if(sdp[i]>lim){
                    ws^=ws<<13; ws^=ws>>7; ws^=ws<<17; u64 aa=ws%w->RR;
                    ws^=ws<<13; ws^=ws>>7; ws^=ws<<17; u64 bb=ws%w->RR;
                    t[i].a=aa; t[i].b=bb;
                    u64 ax,ay,bx,by;
                    smul(w,aa,w->PxG,w->PyG,&ax,&ay);
                    if(bb==0){bx=0;by=0;} else smul(w,bb,w->QX,w->QY,&bx,&by);
                    if(ax==0&&ay==0){t[i].x=bx;t[i].y=by;}
                    else if(bx==0&&by==0){t[i].x=ax;t[i].y=ay;}
                    else padd(w,ax,ay,bx,by,&t[i].x,&t[i].y);
                    canon(w,&t[i]);
                    win[i].n=0; sdp[i]=0; nrs++;
                }
            }
        }
    }
    if(!done && adds>=w->CAPLIM) capped=1;
    if(found>=w->RR) found=0;
    sprintf(line,"%ld %d %llu %llu %d %llu %llu %llu %llu",
        gi, w->GJ_, (unsigned long long)found, (unsigned long long)adds, capped,
        (unsigned long long)nesc[2],(unsigned long long)nesc[3],(unsigned long long)nesc[4],
        (unsigned long long)nrs);
}

static void* worker(void* arg){
    Ws* wp=malloc(sizeof(Ws)); memset(wp,0,sizeof(Ws)); (void)arg; char line[512];
    { wp->TMASK=((u64)1<<21)-1; wp->TAB=calloc((size_t)1<<21,sizeof(Ent)); if(!wp->TAB){perror("tab"); exit(1);} }
    wp->NJ=gj; wp->GJ_=gj; wp->GL_=gwin;
    for(;;){
        pthread_mutex_lock(&GLOCK);
        long i=NEXTI++;
        pthread_mutex_unlock(&GLOCK);
        if(FIRST+i>=LAST) break;
        do_solve(wp, FIRST+i, line);
        pthread_mutex_lock(&OLOCK);
        fprintf(GOUT,"%s\n",line);
        fflush(GOUT);
        pthread_mutex_unlock(&OLOCK);
    }
    return NULL;
}

int main(int argc,char**argv){
    if(argc<9){ fprintf(stderr,"usage: negwalk curves inst FIRST LAST J L NTHREADS out\n"); return 1; }
    FIRST=atol(argv[3]); LAST=atol(argv[4]);
    gj=atoi(argv[5]); gwin=atoi(argv[6]);
    int nth=atoi(argv[7]);
    if(gj>16384){ fprintf(stderr,"J too big\n"); return 1; }
    GOUT=fopen(argv[8],"w");
    if(!GOUT){ perror("out"); return 1; }
    CURVES=malloc(400*8*sizeof(u64));
    { FILE*f=fopen(argv[1],"r"); if(!f){perror("curves");return 1;}
      long long id,p2,b2,r2,x2,y2,be,lm;
      while(fscanf(f,"%lld %lld %lld %lld %lld %lld %lld %lld",&id,&p2,&b2,&r2,&x2,&y2,&be,&lm)==8){
          CURVES[id][0]=id;CURVES[id][1]=p2;CURVES[id][2]=b2;CURVES[id][3]=r2;
          CURVES[id][4]=x2;CURVES[id][5]=y2;CURVES[id][6]=be;CURVES[id][7]=lm;
      } fclose(f); }
    { FILE*f=fopen(argv[2],"r"); if(!f){perror("inst");return 1;}
      long cap=1024,n=0;
      INSTS=malloc(cap*2*sizeof(u64));
      long long a,b;
      while(fscanf(f,"%lld %lld",&a,&b)==2){
          if(n>=cap){cap*=2;INSTS=realloc(INSTS,cap*2*sizeof(u64));}
          INSTS[n][0]=a;INSTS[n][1]=b;n++;
      } fclose(f); NINST=n; }
    NEXTI=0;
    pthread_t th[128]; int tid[128];
    if(nth>128) nth=128;
    pthread_attr_t at; pthread_attr_init(&at); pthread_attr_setstacksize(&at, 4*1024*1024);
    for(int i=0;i<nth;i++){ tid[i]=i; pthread_create(&th[i],&at,worker,&tid[i]); }
    for(int i=0;i<nth;i++) pthread_join(th[i],NULL);
    fclose(GOUT);
    return 0;
}
