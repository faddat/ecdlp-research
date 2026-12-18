/* T-1694: free-jump control vs negation-map curve walk, same detector.
   Detector: ring of last L=16 canonical class keys. On a match at the
   smallest lag<=16, record the event, restart the trail at a fresh random
   start and clear history. Escape/restart is NOT counted as an addition,
   so lag = number of additions between the two matching states.
   Trail cap: a cycle longer than the window is absorbing (the detector
   never fires), so trails are capped and restarted; cap hits counted. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define LWIN 16
#define TRAIL_CAP 100000L
#define NWALK 64

static uint64_t splitmix64(uint64_t x){
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}
static uint64_t rng_state;
static uint64_t rng_next(void){ rng_state += 0x9e3779b97f4a7c15ULL; return splitmix64(rng_state); }

/* ---- shared detector ---- */
/* history ring: head = slot of most recent key; len<=LWIN entries.
   verify(lag,ctx) optional exact check on key match (free arm). */
typedef int (*verify_fn)(int lag, void *ctx);
static int detector_find(const uint64_t *keys, int head, int len, uint64_t key,
                         verify_fn verify, void *ctx){
  for(int lag=1; lag<=len; lag++){
    int slot = (head - lag + 1) % LWIN; if(slot<0) slot+=LWIN;
    /* head points at most recent; lag 1 = most recent state */
    if(keys[slot]==key && (!verify || verify(lag,ctx))) return lag;
  }
  return 0;
}
/* ring layout: we push by head=(head+1)%LWIN, keys[head]=key.
   Most recent = keys[head], lag l = keys[(head-l+1) mod LWIN]?? No:
   state before current step is most recent pushed; if current matches it,
   lag=1. After push of current, it becomes most recent for next step.
   detector_find above: lag=1 -> slot=head. Correct as written:
   (head-1+1)=head. lag=2 -> head-1, etc. */

static FILE *evf;
static const char *cur_mode;
static void record_event(const char *arm,int J,int lag,long add_idx,
                         int esc_in_window,int lag2_prev4){
  fprintf(evf,"%s,%s,%d,%d,%ld,%d,%d\n",arm,cur_mode,J,lag,add_idx,esc_in_window,lag2_prev4);
}

/* ---- free-jump arm ---- */
static int32_t fv[65];          /* stored vector, actual = fg * fv */
static int fg;
static uint64_t fL;             /* linear hash sum_k actual_k * fr[k] mod 2^64 */
static uint64_t fr[65];
static int32_t fsnap[LWIN][65]; /* canonical snapshots by ring slot */
static int fJ;
static int free_verify(int lag, void *ctx){
  int *headp=(int*)ctx; int head=*headp;
  int slot=(head-lag+1)%LWIN; if(slot<0)slot+=LWIN;
  for(int k=0;k<=fJ;k++) if(fsnap[slot][k] != fg*fv[k]) return 0;
  return 1;
}
static void free_restart(uint64_t *keys,int *head,int *len){
  memset(fv,0,sizeof(fv));
  long a = (long)(rng_next() % (1<<20)) + 1;
  fv[0]=(int32_t)a; fg=1;
  uint64_t L = (uint64_t)a * fr[0];
  int s = (splitmix64(L ^ 0xC1C1C1C1C1C1C1C1ULL) <= splitmix64((0-L) ^ 0xC1C1C1C1C1C1C1C1ULL)) ? 1 : -1;
  fg=s; fL = s>0?L:(0-L);
  *head=0; *len=1;
  keys[0]=splitmix64(fL ^ 0xC3C3C3C3C3C3C3C3ULL);
  for(int k=0;k<=fJ;k++) fsnap[0][k]=fg*fv[k];
}
static void run_free(int J,long additions,uint64_t seed,int mode_escape,long *lagcounts,
                     long *trails,long *cap_hits,long *escapes){
  fJ=J; rng_state=seed;
  for(int k=0;k<=J;k++) fr[k]=rng_next()|1ULL;
  uint64_t keys[LWIN]; int head=0,len=0;
  free_restart(keys,&head,&len);
  long trail_len=0,last_lag2=-1000000,last_escape_add=-1000000; int escape_next=0;
  *trails=1; *cap_hits=0; *escapes=0;
  for(long step=1; step<=additions; step++){
    int i=escape_next?(int)(rng_next()%(uint64_t)J)
                      :(int)(splitmix64(fL ^ 0xC2C2C2C2C2C2C2C2ULL)%(uint64_t)J);
    if(escape_next){ last_escape_add=step; escape_next=0; }
    fv[i+1]+=fg;
    uint64_t Lp=fL+fr[i+1];
    int s=(splitmix64(Lp ^ 0xC1C1C1C1C1C1C1C1ULL) <= splitmix64((0-Lp) ^ 0xC1C1C1C1C1C1C1C1ULL))?1:-1;
    fg*=s; fL=s>0?Lp:(0-Lp);
    uint64_t key=splitmix64(fL ^ 0xC3C3C3C3C3C3C3C3ULL);
    int lag=detector_find(keys,head,len,key,free_verify,&head);
    trail_len++;
    if(lag){
      lagcounts[lag]++;
      record_event("free",J,lag,step,(step-last_escape_add<4)?1:0,
                   (step-last_lag2<=4)?1:0);
      if(lag==2) last_lag2=step;
      (*escapes)++;
      if(mode_escape){
        escape_next=1;
        head=(head+1)%LWIN; keys[head]=key; if(len<LWIN)len++;
        for(int k=0;k<=J;k++) fsnap[head][k]=fg*fv[k];
      }else{
        free_restart(keys,&head,&len); (*trails)++;
      }
      trail_len=0;
    }else if(trail_len>=TRAIL_CAP){
      (*cap_hits)++;
      free_restart(keys,&head,&len); trail_len=0; (*trails)++;
    }else{
      head=(head+1)%LWIN; keys[head]=key; if(len<LWIN)len++;
      for(int k=0;k<=J;k++) fsnap[head][k]=fg*fv[k];
    }
  }
}

/* ---- curve arm ---- */
static uint64_t P_MOD,P_B,P_R,PX,PY;
static uint64_t addmod(uint64_t a,uint64_t b){ uint64_t s=a+b; if(s>=P_MOD)s-=P_MOD; return s; }
static uint64_t submod(uint64_t a,uint64_t b){ return a>=b?a-b:a+P_MOD-b; }
static uint64_t mulmod(uint64_t a,uint64_t b){ return (uint64_t)(((unsigned __int128)a*b)%P_MOD); }
static uint64_t powmod(uint64_t a,uint64_t e){
  uint64_t r=1; while(e){ if(e&1)r=mulmod(r,a); a=mulmod(a,a); e>>=1; } return r;
}
typedef struct{uint64_t X,Y,Z;} Jac;
static Jac jac_double(Jac P){
  if(P.Z==0||P.Y==0){ Jac O={0,1,0}; return O; }
  uint64_t A=mulmod(P.X,P.X), B=mulmod(P.Y,P.Y), C=mulmod(B,B);
  uint64_t D=mulmod(2,submod(mulmod(addmod(P.X,B),addmod(P.X,B)),addmod(A,C)));
  uint64_t E=mulmod(3,A), F=mulmod(E,E);
  Jac R; R.X=submod(F,mulmod(2,D));
  R.Y=submod(mulmod(E,submod(D,R.X)),mulmod(8,C));
  R.Z=mulmod(mulmod(2,P.Y),P.Z);
  return R;
}
static Jac jac_add_affine(Jac P,uint64_t qx,uint64_t qy){
  if(P.Z==0){ Jac R={qx,qy,1}; return R; }
  uint64_t Z2=mulmod(P.Z,P.Z), Z3=mulmod(Z2,P.Z);
  uint64_t U2=mulmod(qx,Z2), S2=mulmod(qy,Z3);
  uint64_t H=submod(U2,P.X), r=mulmod(2,submod(S2,P.Y));
  if(H==0){ if(r==0) return jac_double(P); Jac O={0,1,0}; return O; }
  uint64_t HH=mulmod(H,H), I=mulmod(4,HH), J=mulmod(H,I);
  uint64_t V=mulmod(P.X,I);
  Jac R; R.X=submod(submod(mulmod(r,r),J),mulmod(2,V));
  R.Y=submod(mulmod(r,submod(V,R.X)),mulmod(2,mulmod(P.Y,J)));
  R.Z=mulmod(mulmod(2,P.Z),H);
  return R;
}
static void scalar_mul_affine(uint64_t k,uint64_t *ox,uint64_t *oy){
  Jac R={0,1,0};
  for(int bit=63;bit>=0;bit--){
    R=jac_double(R);
    if((k>>bit)&1ULL) R=jac_add_affine(R,PX,PY);
  }
  uint64_t zi=powmod(R.Z,P_MOD-2), zi2=mulmod(zi,zi), zi3=mulmod(zi2,zi);
  *ox=mulmod(R.X,zi2); *oy=mulmod(R.Y,zi3);
}
static void canon_y(uint64_t *y){ if(*y>P_MOD/2) *y=P_MOD-*y; }

typedef struct{
  uint64_t x,y,keys[LWIN]; int head,len;
  long trail_len,last_lag2,last_escape_add,step; int escape_next;
} Walker;
static void walker_restart(Walker *w){
  uint64_t a=rng_next()%(P_R-1)+1;
  scalar_mul_affine(a,&w->x,&w->y); canon_y(&w->y);
  w->head=0; w->len=1; w->keys[0]=w->x; w->trail_len=0;
}
static void run_curve(int J,long additions,uint64_t seed,int mode_escape,long *lagcounts,
                      long *trails,long *cap_hits,long *escapes,long *degen){
  rng_state=seed;
  uint64_t jx[64],jy[64];
  for(int j=0;j<J;j++){
    uint64_t s=rng_next()%(P_R-1)+1;
    scalar_mul_affine(s,&jx[j],&jy[j]); canon_y(&jy[j]);
  }
  Walker ws[NWALK];
  for(int w=0;w<NWALK;w++){ ws[w].last_lag2=-1000000; ws[w].last_escape_add=-1000000; ws[w].step=0; ws[w].escape_next=0; walker_restart(&ws[w]); }
  *trails=NWALK; *cap_hits=0; *escapes=0; *degen=0;
  long rounds=additions/NWALK;
  for(long round=0;round<rounds;round++){
    int idx[NWALK]; uint64_t dx[NWALK],inv[NWALK];
    for(int w=0;w<NWALK;w++){
      idx[w]=ws[w].escape_next?(int)(rng_next()%(uint64_t)J)
        :(int)(splitmix64(ws[w].x ^ 0xC2C2C2C2C2C2C2C2ULL)%(uint64_t)J);
      dx[w]=submod(jx[idx[w]],ws[w].x);
      if(dx[w]==0) dx[w]=1; /* flagged below via recompute */
    }
    /* batch inversion */
    uint64_t pref[NWALK]; pref[0]=dx[0];
    for(int w=1;w<NWALK;w++) pref[w]=mulmod(pref[w-1],dx[w]);
    uint64_t invall=powmod(pref[NWALK-1],P_MOD-2);
    for(int w=NWALK-1;w>=0;w--){
      inv[w]=mulmod(invall, w?pref[w-1]:1);
      invall=mulmod(invall,dx[w]);
    }
    for(int w=0;w<NWALK;w++){
      Walker *wk=&ws[w]; wk->step++;
      if(wk->escape_next){ wk->last_escape_add=wk->step; wk->escape_next=0; }
      long add_idx=round*NWALK+w+1;
      if(jx[idx[w]]==wk->x){ /* W = +/- jump: degenerate, restart */
        (*degen)++;
        walker_restart(wk); (*trails)++; continue;
      }
      uint64_t lam=mulmod(submod(jy[idx[w]],wk->y),inv[w]);
      uint64_t x3=submod(submod(mulmod(lam,lam),wk->x),jx[idx[w]]);
      uint64_t y3=submod(mulmod(lam,submod(wk->x,x3)),wk->y);
      canon_y(&y3);
      wk->x=x3; wk->y=y3; wk->trail_len++;
      int lag=detector_find(wk->keys,wk->head,wk->len,x3,NULL,NULL);
      if(lag){
        lagcounts[lag]++;
        record_event("curve",J,lag,add_idx,(wk->step-wk->last_escape_add<4)?1:0,
                     (wk->step-wk->last_lag2<=4)?1:0);
        if(lag==2) wk->last_lag2=wk->step;
        (*escapes)++;
        if(mode_escape){
          wk->escape_next=1;
          wk->head=(wk->head+1)%LWIN; wk->keys[wk->head]=x3;
          if(wk->len<LWIN)wk->len++;
        }else{
          walker_restart(wk); (*trails)++;
        }
        wk->trail_len=0;
      }else if(wk->trail_len>=TRAIL_CAP){
        (*cap_hits)++;
        walker_restart(wk); (*trails)++;
      }else{
        wk->head=(wk->head+1)%LWIN; wk->keys[wk->head]=x3;
        if(wk->len<LWIN)wk->len++;
      }
    }
  }
}

int main(int argc,char**argv){
  int scale=argc>1?atoi(argv[1]):100;
  const char *evpath=argc>2?argv[2]:"events1694.csv";
  const char *metapath=argc>3?argv[3]:"meta1694.json";
  P_MOD=1456109685619ULL; P_B=2; P_R=1456109200969ULL;
  PX=3; PY=571219491173ULL;
  evf=fopen(evpath,"w");
  fprintf(evf,"arm,mode,J,lag,add_index,esc_in_window,lag2_prev4\n");
  FILE *mf=fopen(metapath,"w");
  fprintf(mf,"{\"runs\":[");
  int Js[3]={16,32,64};
  long base[3]={2000000L,2000000L,2000000L};
  int first=1;
  for(int arm=0;arm<2;arm++){
   for(int mode=0;mode<2;mode++){
    cur_mode=mode?"escape":"restart";
    for(int t=0;t<3;t++){
      int J=Js[t]; if(mode==0 && J!=16) continue; /* restart localisation at J=16 */
      long additions=(mode?base[t]:1000000L)*scale/100;
      additions=(additions/NWALK)*NWALK;
      long lagcounts[17]={0},trails=0,cap=0,esc=0,degen=0;
      if(arm==0) run_free(J,additions,0x16940001ULL+J,mode,lagcounts,&trails,&cap,&esc);
      else run_curve(J,additions,0x16940002ULL+J,mode,lagcounts,&trails,&cap,&esc,&degen);
      if(!first)fprintf(mf,","); first=0;
      fprintf(mf,"\n{\"arm\":\"%s\",\"mode\":\"%s\",\"J\":%d,\"additions\":%ld,\"trails\":%ld,\"cap_hits\":%ld,\"escapes\":%ld,\"degenerate\":%ld,\"lagcounts\":[",
              arm?"curve":"free",cur_mode,J,additions,trails,cap,esc,degen);
      for(int l=0;l<17;l++) fprintf(mf,"%s%ld",l?",":"",lagcounts[l]);
      fprintf(mf,"]}");
      fprintf(stderr,"%s %s J=%d adds=%ld lag2=%ld lag4=%ld odd=%ld cap=%ld trails=%ld\n",
              arm?"curve":"free",cur_mode,J,additions,lagcounts[2],lagcounts[4],
              lagcounts[1]+lagcounts[3]+lagcounts[5]+lagcounts[7]+lagcounts[9]+lagcounts[11]+lagcounts[13]+lagcounts[15],
              cap,trails);
    }
   }
  }
  fprintf(mf,"\n]}\n");
  fclose(evf); fclose(mf);
  return 0;
}
