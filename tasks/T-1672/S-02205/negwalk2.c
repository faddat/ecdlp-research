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

static u64 gP, RR, QX, QY, PxG, PyG;
static int GDB=0;
static u64 JX[16384], JY[16384], JA[16384], JB[16384];
static int NJ, GL_, GJ_;
static u64 DPMASK, CAPLIM, HALF;
static int DBITS;

static inline u64 mm(u64 a,u64 b){ return (u64)(((u128)a*b)%gP); }
static u64 pw(u64 a,u64 e){ u64 r=1; a%=gP; while(e){ if(e&1) r=mm(r,a); a=mm(a,a); e>>=1; } return r; }
/* mod-r helpers for coefficient arithmetic (r prime) */
static inline u64 mnr(u64 a,u64 b){ return (u64)(((u128)a*b)%RR); }
static u64 pwr(u64 a,u64 e){ u64 r=1; a%=RR; while(e){ if(e&1) r=mnr(r,a); a=mnr(a,a); e>>=1; } return r; }
static u64 minv(u64 a){ return pw(a,gP-2); }
static void padd(u64 x1,u64 y1,u64 x2,u64 y2,u64*ox,u64*oy){
    if(x1==x2 && ((y1+y2)%gP)==0){ *ox=0; *oy=0; return; }
    u64 m;
    if(x1==x2) m = mm(mm(3,mm(x1,x1)), minv((2*y1)%gP));
    else m = mm((y2+gP-y1)%gP, minv((x2+gP-x1)%gP));
    u64 x=(mm(m,m)+2*gP-x1-x2)%gP;
    *ox=x; *oy=(mm(m,(x1+gP-x)%gP)+gP-y1)%gP;
}
static void smul(u64 k,u64 X,u64 Y,u64*ox,u64*oy){
    u64 rx=0,ry=0;
    while(k){
        if(k&1){ if(rx==0&&ry==0){rx=X;ry=Y;} else padd(rx,ry,X,Y,&rx,&ry); }
        if(X||Y) padd(X,Y,X,Y,&X,&Y);
        k>>=1;
    }
    *ox=rx; *oy=ry;
}
static inline u64 cx(u64 x){ return x>HALF? gP-x : x; } /* canonical +- representative x */

typedef struct { u64 x,a,b; u32 gen; u32 w; } Ent;
static Ent* TAB; static u64 TMASK; static u32 GEN;
static pthread_mutex_t GLOCK = PTHREAD_MUTEX_INITIALIZER;
static volatile long NEXTI; static long FIRST, LAST;
static FILE* GOUT; static pthread_mutex_t OLOCK = PTHREAD_MUTEX_INITIALIZER;
static u64 (*CURVES)[6];
static u64 (*INSTS)[2]; static long NINST;

static void build_jumps(u64 r,u64 seed){
    u64 s=seed;
    for(int j=0;j<NJ;j++){
        s^=s<<13; s^=s>>7; s^=s<<17; u64 da=s%r; if(da==0)da=1;
        s^=s<<13; s^=s>>7; s^=s<<17; u64 db=s%r;
        JA[j]=da; JB[j]=db;
        u64 ax,ay,bx,by;
        smul(da,PxG,PyG,&ax,&ay);
        if(db==0){ bx=0;by=0; } else smul(db,QX,QY,&bx,&by);
        if(ax==0&&ay==0){ JX[j]=bx;JY[j]=by; }
        else if(bx==0&&by==0){ JX[j]=ax;JY[j]=ay; }
        else padd(ax,ay,bx,by,&JX[j],&JY[j]);
    }
}
static void apply_jump(Pt*t,u64 e,u64*ws,u64*adds,u64*flag){
    if(JX[e]==0&&JY[e]==0) return;
    padd(t->x,t->y,JX[e],JY[e],&t->x,&t->y);
    t->a=(t->a+JA[e])%RR; t->b=(t->b+JB[e])%RR;
    (*adds)++;
    if(flag) (*flag)++;
}
static u64 rejump(u64 ix,u64*ws){
    u64 e=ix;
    for(int tr=0;tr<8;tr++){ *ws^=*ws<<13; *ws^=*ws>>7; *ws^=*ws<<17; e=*ws&(u64)(NJ-1); if(e!=ix) break; }
    return e;
}

static void do_solve(long gi, char* line){
    u64 cid=INSTS[gi][0], kplant=INSTS[gi][1]; (void)kplant;
    u64 p=CURVES[cid][1], r=CURVES[cid][3];
    PxG=CURVES[cid][4]; PyG=CURVES[cid][5];
    gP=p; RR=r;
    smul(kplant,PxG,PyG,&QX,&QY);
    u64 s0=(u64)sqrt((double)r);
    while(s0*s0>r) s0--; while((s0+1)*(s0+1)<=r) s0++;
    CAPLIM=30*s0;
    { long v; if(GDB>0){ v=GDB; } else { double L2=log2((double)s0/3200.0); v=lround(L2)-1; if(v<0)v=0; } DBITS=(int)v; }
    DPMASK = DBITS? (((u64)1<<DBITS)-1) : 0;
    HALF=p/2;
    build_jumps(r, 0x9E3779B97F4A7C15ULL ^ (u64)GJ_*0x2545F4914F6CDD1DULL ^ (u64)gi*0xD1B54A32D192ED03ULL);
    u64 ws=0xA24BAED4963EE407ULL ^ ((u64)gi*0x9E3779B97F4A7C15ULL);
    Pt t[W]; Win win[W];
    for(int i=0;i<W;i++){
        ws^=ws<<13; ws^=ws>>7; ws^=ws<<17; u64 aa=ws%r;
        ws^=ws<<13; ws^=ws>>7; ws^=ws<<17; u64 bb=ws%r;
        t[i].a=aa; t[i].b=bb;
        u64 ax,ay,bx,by;
        smul(aa,PxG,PyG,&ax,&ay);
        if(bb==0){bx=0;by=0;} else smul(bb,QX,QY,&bx,&by);
        if(ax==0&&ay==0){t[i].x=bx;t[i].y=by;}
        else if(bx==0&&by==0){t[i].x=ax;t[i].y=ay;}
        else padd(ax,ay,bx,by,&t[i].x,&t[i].y);
        win[i].n=0;
    }
    u64 adds=0, nesc[17]; memset(nesc,0,sizeof(nesc));
    int capped=0; u64 found=0; int done=0;
    u64 MYGEN;
    { pthread_mutex_lock(&GLOCK); GEN++; MYGEN=GEN; pthread_mutex_unlock(&GLOCK); }
    while(adds<CAPLIM && !done){
        u64 dx[W], pref[W], invd[W];
        for(int i=0;i<W;i++){
            u64 ix=cx(t[i].x) & (u64)(NJ-1);
            u64 d=(t[i].x + gP - JX[ix])%gP;
            dx[i]= d? d:1;
        }
        pref[0]=dx[0];
        for(int i=1;i<W;i++) pref[i]=mm(pref[i-1],dx[i]);
        u64 cur=minv(pref[W-1]);
        for(int i=W-1;i>0;i--){ invd[i]=mm(cur,pref[i-1]); cur=mm(cur,dx[i]); }
        invd[0]=cur;
        for(int i=0;i<W;i++){
            u64 ix=cx(t[i].x) & (u64)(NJ-1);
            if(JX[ix]==0&&JY[ix]==0) continue;
            u64 d=(t[i].x + gP - JX[ix])%gP;
            if(d==0){
                if(t[i].y==JY[ix]){
                    u64 m=mm(mm(3,mm(t[i].x,t[i].x)), minv((2*t[i].y)%gP));
                    u64 xx=(mm(m,m)+2*gP-2*t[i].x)%gP;
                    u64 yy=(mm(m,(t[i].x+gP-xx)%gP)+gP-t[i].y)%gP;
                    t[i].x=xx;t[i].y=yy;
                    t[i].a=(t[i].a+JA[ix])%RR; t[i].b=(t[i].b+JB[ix])%RR;
                    adds++;
                } else {
                    u64 e=rejump(ix,&ws);
                    apply_jump(&t[i],e,&ws,&adds,&nesc[2]);
                }
                continue;
            }
            u64 lam=mm((t[i].y+gP-JY[ix])%gP, invd[i]);
            u64 xx=(mm(lam,lam)+2*gP-t[i].x-JX[ix])%gP;
            u64 yy=(mm(lam,(t[i].x+gP-xx)%gP)+gP-t[i].y)%gP;
            t[i].x=xx;t[i].y=yy;
            t[i].a=(t[i].a+JA[ix])%RR; t[i].b=(t[i].b+JB[ix])%RR;
        }
        adds+=W;
        if(adds>=CAPLIM) break;
        for(int i=0;i<W;i++){
            if(t[i].x==0&&t[i].y==0) continue;
            if((t[i].x & DPMASK)!=0) continue;
            int hitlag=-1;
            if(GL_>0){
                for(int k2=0;k2<win[i].n;k2++){
                    if(win[i].d[k2].x==cx(t[i].x) && win[i].d[k2].a==t[i].a && win[i].d[k2].b==t[i].b){
                        int lag=win[i].n-k2; if(lag<2)lag=2; if(lag>16)lag=16;
                        hitlag=lag; break;
                    }
                }
            }
            if(hitlag>0){
                nesc[hitlag]++;
                u64 ix=t[i].x & (u64)(NJ-1);
                u64 e=rejump(ix,&ws);
                apply_jump(&t[i],e,&ws,&adds,NULL);
                continue;
            }
            int act=0;
            pthread_mutex_lock(&GLOCK);
            u64 hc=cx(t[i].x);
            u64 h=hc*0x9E3779B97F4A7C15ULL;
            u64 slot=(h>>24)&TMASK;
            for(int pr2=0; pr2<256; pr2++){
                Ent* en=&TAB[(slot+pr2)&TMASK];
                if(en->gen!=MYGEN){ en->gen=MYGEN; en->x=hc; en->a=t[i].a; en->b=t[i].b; en->w=(u32)i; break; }
                if(en->x==hc){
                    if(en->a==t[i].a && en->b==t[i].b){
                        { u64 ix=cx(t[i].x) & (u64)(NJ-1); u64 e=rejump(ix,&ws); apply_jump(&t[i],e,&ws,&adds,NULL); }
                        act=1;
                    } else {
                        u64 a1=en->a,b1=en->b,a2=t[i].a,b2=t[i].b;
                        u64 d1=(b2+RR-b1)%RR, d2=(b1+b2)%RR;
                        u64 kk1=0,kk2=0;
                        int ok1=0, ok2=0;
                        if(d1){ u64 iv=pwr(d1,RR-2); kk1=mnr((a1+RR-a2)%RR, iv);
                                u64 vx,vy; smul(kk1,PxG,PyG,&vx,&vy); ok1=(vx==QX&&vy==QY); }
                        if(!ok1 && d2){ u64 iv=pwr(d2,RR-2); kk2=mnr((RR-1)%RR, mnr((a1+a2)%RR, iv));
                                u64 vx,vy; smul(kk2,PxG,PyG,&vx,&vy); ok2=(vx==QX&&vy==QY); }
                        if(ok1){ found=kk1%RR; done=1; }
                        else if(ok2){ found=kk2%RR; done=1; }
                        act=1;
                        if(!done){ u64 ixr=cx(t[i].x) & (u64)(NJ-1); u64 er=rejump(ixr,&ws); apply_jump(&t[i],er,&ws,&adds,NULL); }
                    }
                    break;
                }
            }
            pthread_mutex_unlock(&GLOCK);
            if(act && !done) continue;
            if(!done && GL_>0){
                if(win[i].n<WMAX){ win[i].d[win[i].n].x=hc; win[i].d[win[i].n].a=t[i].a; win[i].d[win[i].n].b=t[i].b; win[i].n++; }
                else { memmove(win[i].d,win[i].d+1,sizeof(Dp)*(WMAX-1));
                       win[i].d[WMAX-1].x=t[i].x; win[i].d[WMAX-1].a=t[i].a; win[i].d[WMAX-1].b=t[i].b; }
            }
            if(done) break;
        }
    }
    if(!done && adds>=CAPLIM) capped=1;
    if(found>=RR) found=0;
    sprintf(line,"%ld %d %d %llu %llu %d %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu",
        gi, GL_, GJ_, (unsigned long long)found, (unsigned long long)adds, capped,
        (unsigned long long)nesc[2],(unsigned long long)nesc[3],(unsigned long long)nesc[4],
        (unsigned long long)nesc[5],(unsigned long long)nesc[6],(unsigned long long)nesc[7],
        (unsigned long long)nesc[8],(unsigned long long)nesc[9],(unsigned long long)nesc[10],
        (unsigned long long)nesc[11],(unsigned long long)nesc[12],(unsigned long long)nesc[13],
        (unsigned long long)nesc[14],(unsigned long long)nesc[15],(unsigned long long)nesc[16]);
}

static void* worker(void* arg){
    (void)arg; char line[512];
    for(;;){
        pthread_mutex_lock(&GLOCK);
        long i=NEXTI++;
        pthread_mutex_unlock(&GLOCK);
        if(FIRST+i>=LAST) break;
        do_solve(FIRST+i, line);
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
    GJ_=atoi(argv[5]); GL_=atoi(argv[6]);
    int nth=atoi(argv[7]);
    if(GJ_>16384){ fprintf(stderr,"J too big\n"); return 1; }
    NJ=GJ_;
    GDB=argc>9? atoi(argv[9]):0;
    GOUT=fopen(argv[8],"w");
    if(!GOUT){ perror("out"); return 1; }
    CURVES=malloc(400*6*sizeof(u64));
    { FILE*f=fopen(argv[1],"r"); if(!f){perror("curves");return 1;}
      long long id,p2,b2,r2,x2,y2;
      while(fscanf(f,"%lld %lld %lld %lld %lld %lld",&id,&p2,&b2,&r2,&x2,&y2)==6){
          CURVES[id][0]=id;CURVES[id][1]=p2;CURVES[id][2]=b2;CURVES[id][3]=r2;
          CURVES[id][4]=x2;CURVES[id][5]=y2;
      } fclose(f); }
    { FILE*f=fopen(argv[2],"r"); if(!f){perror("inst");return 1;}
      long cap=1024,n=0;
      INSTS=malloc(cap*2*sizeof(u64));
      long long a,b;
      while(fscanf(f,"%lld %lld",&a,&b)==2){
          if(n>=cap){cap*=2;INSTS=realloc(INSTS,cap*2*sizeof(u64));}
          INSTS[n][0]=a;INSTS[n][1]=b;n++;
      } fclose(f); NINST=n; }
    { u64 tb=20; TMASK=((u64)1<<tb)-1;
      TAB=calloc((size_t)1<<tb,sizeof(Ent)); if(!TAB){perror("tab");return 1;} }
    GEN=0; NEXTI=0;
    pthread_t th[128]; int tid[128];
    if(nth>128) nth=128;
    for(int i=0;i<nth;i++){ tid[i]=i; pthread_create(&th[i],NULL,worker,&tid[i]); }
    for(int i=0;i<nth;i++) pthread_join(th[i],NULL);
    fclose(GOUT);
    return 0;
}
