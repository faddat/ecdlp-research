/* T-1618 G6 class-walk engine (fresh, for this task; agent glm-5-3-flash-g05-guest).
 * Design per task description:
 *  - j=0 curves y^2 = x^3 + b, prime-order subgroup r, order-6 automorphism class
 *    canonical representative: min over {x, beta*x, beta^2*x} (beta = cube root of
 *    unity mod p), then y in lower half (sign fold); scalar updates via lam^k
 *    (lam = eigenvalue of x->beta*x on r-torsion, lam^2+lam+1=0 mod r).
 *  - r-adding walk, jump table with J in {256,1024} entries (power of two),
 *    hash jump index idx = splitmix(x_can ^ esc*GOLDEN) & (J-1); esc = per-walker
 *    escape count (hash-reseed escape).
 *  - cycle detection: window of last 12 exact DP states (x,a,b) per walker; on
 *    lag-2/3/4 repeat: cycle event counted by lag, esc++ (hash reseed).
 *  - DP condition: DB low bits of canonical x are zero.
 *  - trail cap: 8*2^DB steps per walker since (re)start, then deterministic
 *    restart with fresh coefficients (restart counted).
 *  - global censor cap 30*isqrt(r/6) additions.
 *  - collision on DP table (same canonical x, different (a,b)): k=(a1-a2)/(b2-b1),
 *    verified [k]P == Q in-engine; failures counted as useless collisions.
 *  - W=64 lockstep walkers, Montgomery batch inversion.
 * Usage: rho18 curves.txt inst.txt FIRST LAST J DB NTHREADS out.txt
 * Row: gi J k additions capped restarts useless cyc2 cyc3 cyc4 big dpcount
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <pthread.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef struct { u64 x,y,a,b; } Pt;
#define W 64
#define WMAX 12
#define STREAM 4096   /* nested jump stream: J cell uses first J entries */
typedef struct { u64 x,a,b; } Dp;
typedef struct { Dp d[WMAX]; int n; } Win;
typedef struct { u64 x,a,b,tag; } Ent;

static u64 (*CURVES)[8];
static u64 (*INSTS)[2]; static long NINST;

typedef struct Ws_ Ws;
struct Ws_ {
    u64 gP, RR, QX, QY, PxG, PyG, BETA, XI[3], LA[3];
    u64 JA[STREAM], JB[STREAM], JX[STREAM], JY[STREAM];
    u64 NJ, GENTAG, DPMASK, CAPLIM, HALF, TRAILCAP;
    int DBITS;
    Ent* TAB; u64 TMASK;
};

static inline u64 mm(Ws*w,u64 a,u64 b){ return (u64)(((u128)a*b)%w->gP); }
static u64 pw(Ws*w,u64 a,u64 e){ u64 r=1; a%=w->gP; while(e){ if(e&1) r=mm(w,r,a); a=mm(w,a,a); e>>=1; } return r; }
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
static inline u64 splitmix(u64 x){
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x>>30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x>>27)) * 0x94D049BB133111EBULL;
    return x ^ (x>>31);
}
/* canonical representative of {(beta^k x, +-y)}: minimal beta^k x, then y in lower half */
static inline void canon(Ws*w,Pt*t){
    u64 x0=t->x, x1=mm(w,w->BETA,x0);
    int k=0; u64 xm=x0;
    if(x1<xm){ xm=x1; k=1; }
    u64 x2=mm(w,w->BETA,x1);
    if(x2<xm){ xm=x2; k=2; }
    if(k){ t->x=mm(w,w->XI[k],t->x); t->a=mnr(w,w->LA[k],t->a); t->b=mnr(w,w->LA[k],t->b); }
    if(t->y>w->HALF){ t->y=w->gP-t->y; t->a=(w->RR-t->a)%w->RR; t->b=(w->RR-t->b)%w->RR; }
}
static inline int jidx(Ws*w,u64 x){ return (int)(splitmix(x) & (w->NJ-1)); }
/* one-off reseeded index used only for escape jumps (keeps all walkers on one
 * functional graph; persistent per-walker reseeds fragment the birthday search) */
static inline int jidx_esc(Ws*w,u64 x,u64 esc){ return (int)(splitmix(x ^ (esc*0xD1B54A32D192ED03ULL)) & (w->NJ-1)); }

static void build_jumps(Ws*w,u64 r,u64 seed){
    u64 s=seed;
    for(int j=0;j<STREAM;j++){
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
static inline void dojump(Ws*w,Pt*t,int e,u64*adds){
    if(w->JX[e]==0&&w->JY[e]==0) return;
    padd(w,t->x,t->y,w->JX[e],w->JY[e],&t->x,&t->y);
    t->a=(t->a+w->JA[e])%w->RR; t->b=(t->b+w->JB[e])%w->RR;
    if(!(t->x==0&&t->y==0)) canon(w,t);
    (*adds)++;
}
static void walker_init(Ws*w,Pt*t,u64*ws){
    u64 aa,bb; u64 ax,ay,bx,by;
    for(;;){
        *ws^=*ws<<13; *ws^=*ws>>7; *ws^=*ws<<17; aa=(*ws)%w->RR;
        *ws^=*ws<<13; *ws^=*ws>>7; *ws^=*ws<<17; bb=(*ws)%w->RR;
        smulw(w,aa,w->PxG,w->PyG,&ax,&ay);
        if(bb==0){bx=0;by=0;} else smulw(w,bb,w->QX,w->QY,&bx,&by);
        if(ax==0&&ay==0){t->x=bx;t->y=by;}
        else if(bx==0&&by==0){t->x=ax;t->y=ay;}
        else padd(w,ax,ay,bx,by,&t->x,&t->y);
        if(!(t->x==0&&t->y==0)) break;
    }
    t->a=aa; t->b=bb;
    canon(w,t);
}

/* per-walker step ring: last RLEN canonical x values, one entry per addition;
 * lag-2/3/4 repeat (in steps) = cycle event, hash-reseed escape */
#define RLEN 8
typedef struct { u64 x[RLEN]; int n; } Ring;
static inline void ring_push(Ring* rg, u64 x){ if(rg->n<RLEN) rg->n++; for(int k=rg->n-1;k>0;k--) rg->x[k]=rg->x[k-1]; rg->x[0]=x; }
static inline int ring_lag(Ring* rg, u64 x){
    if(rg->n>=3 && rg->x[2]==x) return 2;
    if(rg->n>=4 && rg->x[3]==x) return 3;
    if(rg->n>=5 && rg->x[4]==x) return 4;
    return 0;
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
    { u64 s0=1; while((s0+1)*(s0+1)*6<=r) s0++; w->CAPLIM=30*s0; }
    w->TRAILCAP = (u64)8 << w->DBITS;
    w->DPMASK = w->DBITS? (((u64)1<<w->DBITS)-1) : 0;
    w->HALF=p/2;
    build_jumps(w,r, 0x9E3779B97F4A7C15ULL ^ (u64)cid*0x2545F4914F6CDD1DULL ^ (u64)gi*0xA24BAED4963EE407ULL);
    u64 ws=splitmix(0x51D2A3B7C4E9F807ULL ^ (u64)gi*0x9E3779B97F4A7C15ULL);
    Pt t[W]; Win win[W]; u64 esc[W], steps[W]; Ring ring[W];
    w->GENTAG++;
    { Ent* T=w->TAB; memset(T,0,sizeof(Ent)<<18); } /* per-instance clean table */
    u64 dpcount=0;
    for(int i=0;i<W;i++){ walker_init(w,&t[i],&ws); win[i].n=0; esc[i]=0; steps[i]=0; ring[i].n=0; }
    u64 adds=0, nesc[6]; memset(nesc,0,sizeof(nesc));
    u64 useless=0, restarts=0; u64 found=0; int done=0;
    /* post-addition handler: ring update, lag-2/3/4 cycle detection + hash-reseed escape */
    #define POST_STEP(ii) do { \
        ring_push(&ring[ii], t[ii].x); \
        int lg = ring_lag(&ring[ii], t[ii].x); \
        if(lg){ nesc[lg]++; esc[ii]++; \
            dojump(w,&t[ii],jidx_esc(w,t[ii].x,esc[ii]),&adds); steps[ii]++; \
            ring[ii].n=0; ring_push(&ring[ii], t[ii].x); \
            if(t[ii].x==0&&t[ii].y==0){ walker_init(w,&t[ii],&ws); steps[ii]=0; ring[ii].n=0; win[ii].n=0; } \
        } \
    } while(0)
    while(adds<w->CAPLIM && !done){
        u64 dx[W], pref[W], invd[W];
        for(int i=0;i<W;i++){
            int ix=jidx(w,t[i].x);
            u64 d=(t[i].x + w->gP - w->JX[ix])%w->gP;
            dx[i]= d? d:1;
        }
        pref[0]=dx[0];
        for(int i=1;i<W;i++) pref[i]=mm(w,pref[i-1],dx[i]);
        u64 cur=minv(w,pref[W-1]);
        for(int i=W-1;i>0;i--){ invd[i]=mm(w,cur,pref[i-1]); cur=mm(w,cur,dx[i]); }
        invd[0]=cur;
        for(int i=0;i<W;i++){
            int ix=jidx(w,t[i].x);
            if(w->JX[ix]==0&&w->JY[ix]==0) continue;
            u64 d=(t[i].x + w->gP - w->JX[ix])%w->gP;
            if(d==0){
                if(t[i].y==w->JY[ix]){
                    u64 m=mm(w,mm(w,3,mm(w,t[i].x,t[i].x)), minv(w,(2*t[i].y)%w->gP));
                    u64 xx=(mm(w,m,m)+2*w->gP-2*t[i].x)%w->gP;
                    u64 yy=(mm(w,m,(t[i].x+w->gP-xx)%w->gP)+w->gP-t[i].y)%w->gP;
                    t[i].x=xx;t[i].y=yy;
                    t[i].a=(t[i].a+w->JA[ix])%w->RR; t[i].b=(t[i].b+w->JB[ix])%w->RR;
                    if(!(t[i].x==0&&t[i].y==0)) canon(w,&t[i]);
                    adds++; steps[i]++;
                    POST_STEP(i);
                } else { dojump(w,&t[i],ix,&adds); steps[i]++; POST_STEP(i); }
                continue;
            }
            u64 lm=mm(w,(t[i].y+w->gP-w->JY[ix])%w->gP, invd[i]);
            u64 xx=(mm(w,lm,lm)+2*w->gP-t[i].x-w->JX[ix])%w->gP;
            u64 yy=(mm(w,lm,(t[i].x+w->gP-xx)%w->gP)+w->gP-t[i].y)%w->gP;
            t[i].x=xx;t[i].y=yy;
            t[i].a=(t[i].a+w->JA[ix])%w->RR; t[i].b=(t[i].b+w->JB[ix])%w->RR;
            if(!(t[i].x==0&&t[i].y==0)) canon(w,&t[i]);
            adds++; steps[i]++;
            POST_STEP(i);
        }
        if(adds>=w->CAPLIM) break;
        for(int i=0;i<W;i++){
            if(done) break;
            if(t[i].x==0&&t[i].y==0) continue;
            if((t[i].x & w->DPMASK)!=0) continue;
            int hitlag=-1;
            for(int k2=0;k2<win[i].n;k2++){
                if(win[i].d[k2].x==t[i].x && win[i].d[k2].a==t[i].a && win[i].d[k2].b==t[i].b){
                    int lag=win[i].n-k2; if(lag<2)lag=2;
                    hitlag=lag; break;
                }
            }
            if(hitlag>0){
                nesc[5]++;
                esc[i]++;
                dojump(w,&t[i],jidx_esc(w,t[i].x,esc[i]),&adds); steps[i]++;
                POST_STEP(i);
                continue;
            }
            int acted=0;
            {
                u64 h=t[i].x*0x9E3779B97F4A7C15ULL;
                u64 slot=(h>>24)&w->TMASK;
                Ent* T=w->TAB;
                for(int pr2=0; pr2<256; pr2++){
                    Ent* en=&T[(slot+pr2)&w->TMASK];
                    if(en->tag!=w->GENTAG){ en->tag=w->GENTAG; en->x=t[i].x; en->a=t[i].a; en->b=t[i].b; dpcount++; break; }
                    if(en->x==t[i].x){
                        if(en->a==t[i].a && en->b==t[i].b){
                            esc[i]++; useless++; acted=1;
                            dojump(w,&t[i],jidx_esc(w,t[i].x,esc[i]),&adds); steps[i]++;
                            POST_STEP(i);
                        } else {
                            u64 a1=en->a,b1=en->b,a2=t[i].a,b2=t[i].b;
                            u64 d1=(b2+w->RR-b1)%w->RR;
                            if(d1){
                                u64 kk=mnr(w,(a1+w->RR-a2)%w->RR, pwr(w,d1,w->RR-2));
                                u64 vx,vy; smul(w,kk,w->PxG,w->PyG,&vx,&vy);
                                if(vx==w->QX&&vy==w->QY){ found=kk; done=1; }
                                else useless++;
                            } else useless++;
                            acted=1;
                        }
                        break;
                    }
                }
            }
            if(acted) continue;
            if(win[i].n<WMAX){ win[i].d[win[i].n].x=t[i].x; win[i].d[win[i].n].a=t[i].a; win[i].d[win[i].n].b=t[i].b; win[i].n++; }
            else { memmove(win[i].d,win[i].d+1,sizeof(Dp)*(WMAX-1));
                   win[i].d[WMAX-1].x=t[i].x; win[i].d[WMAX-1].a=t[i].a; win[i].d[WMAX-1].b=t[i].b; }
        }
        /* per-walker trail cap: restart with fresh coefficients */
        for(int i=0;i<W;i++){
            if(steps[i]>=w->TRAILCAP){
                steps[i]=0; win[i].n=0; ring[i].n=0; restarts++;
                walker_init(w,&t[i],&ws);
            }
        }
    }
    #undef POST_STEP
    int capped = (!done && adds>=w->CAPLIM);
    if(found>=w->RR) found=0;
    sprintf(line,"%ld %llu %llu %llu %d %llu %llu %llu %llu %llu %llu %llu",
        gi,(unsigned long long)w->NJ,(unsigned long long)found,(unsigned long long)adds,capped,
        (unsigned long long)restarts,(unsigned long long)useless,
        (unsigned long long)nesc[1],(unsigned long long)nesc[2],(unsigned long long)nesc[3],
        (unsigned long long)nesc[5],(unsigned long long)dpcount);
}

static volatile long NEXTI; static long FIRST, LAST; static u64 gj; static int gdb;
static FILE* GOUT; static pthread_mutex_t OLOCK = PTHREAD_MUTEX_INITIALIZER;
static pthread_mutex_t GLOCK = PTHREAD_MUTEX_INITIALIZER;

static int skipset_find(long gi);
static void* worker(void* arg){
    (void)arg;
    Ws* wp=malloc(sizeof(Ws)); memset(wp,0,sizeof(Ws)); char line[512];
    wp->TMASK=((u64)1<<18)-1;
    wp->TAB=malloc(((size_t)1<<18)*sizeof(Ent));
    if(!wp->TAB){perror("tab"); exit(1);}
    wp->NJ=gj; wp->DBITS=gdb;
    for(;;){
        pthread_mutex_lock(&GLOCK);
        long i=NEXTI++;
        pthread_mutex_unlock(&GLOCK);
        if(FIRST+i>=LAST) break;
        if(skipset_find(FIRST+i)) continue;
        do_solve(wp, FIRST+i, line);
        pthread_mutex_lock(&OLOCK);
        fprintf(GOUT,"%s\n",line);
        fflush(GOUT);
        pthread_mutex_unlock(&OLOCK);
    }
    return NULL;
}
static char* SKIPNAME; static u64* SKIP; static long NSKIP;
static int skipset_find(long gi){
    for(long i=0;i<NSKIP;i++) if(SKIP[i]==(u64)gi) return 1;
    return 0;
}

int main(int argc,char**argv){
    if(argc<9){ fprintf(stderr,"usage: rho18 curves inst FIRST LAST J DB NTHREADS out\n"); return 1; }
    FIRST=atol(argv[3]); LAST=atol(argv[4]);
    gj=(u64)strtoull(argv[5],0,10); gdb=atoi(argv[6]);
    int nth=atoi(argv[7]);
    if(gj>STREAM || (gj&(gj-1))){ fprintf(stderr,"bad J\n"); return 1; }
    GOUT=fopen(argv[8],"a");
    { /* resume: load already-recorded instance ids */
      FILE* f=fopen(argv[8],"r"); NSKIP=0; long cap2=1024; SKIP=malloc(cap2*sizeof(u64));
      if(f){ char buf[512]; while(fgets(buf,sizeof buf,f)){ long g=atol(buf); if(g>=FIRST&&g<LAST){ if(NSKIP>=cap2){cap2*=2;SKIP=realloc(SKIP,cap2*sizeof(u64));} SKIP[NSKIP++]=g; } } fclose(f);} }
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
