// negation-map r-adding DP rho, T trails in lockstep, several cycle-escape rules
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64; typedef long long i64; typedef unsigned __int128 u128;
static u64 p,A,B,R_;           // field, curve a,b, group order r
static u64 Px,Py;
static u64 adds;               // total additions counter
static u64 rs;                 // rng state
static inline u64 rnd(void){u64 z=(rs+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline u64 mm(u64 a,u64 b){return (u64)((u128)a*b%p);}
static u64 inv(u64 a,u64 m){i64 t=0,nt=1,r=m,nr=a;while(nr){i64 q=r/nr,tmp=t-q*nt;t=nt;nt=tmp;tmp=r-q*nr;r=nr;nr=tmp;}if(t<0)t+=m;return (u64)t;}
static inline u64 addm(u64 a,u64 b,u64 m){u64 c=a+b;return c>=m?c-m:c;}
static inline u64 subm(u64 a,u64 b,u64 m){return a>=b?a-b:a+m-b;}
// affine add, counts one addition; returns 0 for infinity
static int eadd(u64 x1,u64 y1,u64 x2,u64 y2,u64*x3,u64*y3){
  u64 l; adds++;
  if(x1==x2){ if(y1!=y2||y1==0) return 0; l=mm(addm(mm(3,mm(x1,x1)),A,p),inv(addm(y1,y1,p),p)); }
  else l=mm(subm(y2,y1,p),inv(subm(x2,x1,p),p));
  u64 x=subm(subm(mm(l,l),x1,p),x2,p); *x3=x; *y3=subm(mm(l,subm(x1,x,p)),y1,p); return 1;
}
static int smul(u64 k,u64 x,u64 y,u64*rx,u64*ry){ // returns 0 if infinity
  int have=0; u64 qx=0,qy=0;
  for(int i=63;i>=0;i--){
    if(have){ if(!eadd(qx,qy,qx,qy,&qx,&qy)) have=0; }
    if((k>>i)&1){ if(!have){qx=x;qy=y;have=1;} else if(!eadd(qx,qy,x,y,&qx,&qy)) have=0; }
  }
  if(have){*rx=qx;*ry=qy;} return have;
}
typedef struct{u64 x,y,a,b;} St;
static int S; static u64 *tx,*ty,*ta,*tb; static u64 smask;
static inline int hidx(u64 x){return (int)(((x*0x9E3779B97F4A7C15ULL)>>40)&smask);}
static inline void canon(St*s){ if(2*s->y>p){ s->y=p-s->y; s->a=s->a?R_-s->a:0; s->b=s->b?R_-s->b:0; } }
// move state by jump j; 0 if infinity
static int jump(St*s,int j){
  St n; if(!eadd(s->x,s->y,tx[j],ty[j],&n.x,&n.y)) return 0;
  n.a=addm(s->a,ta[j],R_); n.b=addm(s->b,tb[j],R_); canon(&n); *s=n; return 1;
}
// DP table
static u64 *dk,*da,*db; static unsigned char*du; static u64 dcap,dn;
static int newstart(St*s,u64 Qx,u64 Qy){
  for(;;){
    u64 a=rnd()%R_,b=rnd()%R_,x1,y1,x2,y2; if(!a||!b) continue;
    if(!smul(a,Px,Py,&x1,&y1)||!smul(b,Qx,Qy,&x2,&y2)) continue;
    St n; if(!eadd(x1,y1,x2,y2,&n.x,&n.y)) continue; n.a=a;n.b=b;canon(&n); *s=n; return 1;
  }
}
int main(int argc,char**argv){
  int rule=atoi(argv[1]); u64 seed=strtoull(argv[2],0,10); int ntarget; 
  u64 Qs[64][2];
  if(scanf("%llu %llu %llu %llu %llu %llu %d",&p,&A,&B,&R_,&Px,&Py,&ntarget)!=7) return 1;
  for(int i=0;i<ntarget;i++) scanf("%llu %llu",&Qs[i][0],&Qs[i][1]);
  // rules: 0 none,1 two,2 hist4,3 hist8,4 look4,5 s128 two,6 s256 two
  S=(rule==5)?128:(rule==6)?256:32; smask=S-1;
  int Lmax=(rule==0)?0:(rule==1||rule==5||rule==6)?2:(rule==2)?4:(rule==3)?8:0;
  tx=malloc(S*8);ty=malloc(S*8);ta=malloc(S*8);tb=malloc(S*8);
  double sr=sqrt((double)R_); int d=(int)floor(log2(sr))-5; if(d<0)d=0;
  u64 dpmask=(1ULL<<d)-1, maxlen=20ULL<<d, cap=(u64)(60.0*sr);
  dcap=1<<20; dk=malloc(dcap*8);da=malloc(dcap*8);db=malloc(dcap*8);du=malloc(dcap);
  for(int ti=0;ti<ntarget;ti++){
    rs=seed*1000003ULL+ti*7919ULL+rule*104729ULL;
    u64 Qx=Qs[ti][0],Qy=Qs[ti][1];
    for(int j=0;j<S;j++){ // jump = u P + v Q
      for(;;){ u64 u=rnd()%R_,v=rnd()%R_,x1,y1,x2,y2; if(!u||!v) continue;
        if(!smul(u,Px,Py,&x1,&y1)||!smul(v,Qx,Qy,&x2,&y2)) continue;
        if(!eadd(x1,y1,x2,y2,&tx[j],&ty[j])) continue; ta[j]=u;tb[j]=v; break; } }
    memset(du,0,dcap); dn=0; adds=0;
    enum{T=16}; St tr[T]; u64 len[T]; St ring[T][16]; int rc[T];
    for(int k=0;k<T;k++){newstart(&tr[k],Qx,Qy);len[k]=0;rc[k]=0;}
    int found=0; u64 nres=0;
    while(!found && adds<cap){
      for(int k=0;k<T&&!found;k++){
        St *s=&tr[k]; int ok=1;
        if(rule==4){ // memoryless 4-step lookahead
          St w[5]; w[0]=*s; int good=1;
          for(int i=1;i<=4&&good;i++){ w[i]=w[i-1]; if(!jump(&w[i],hidx(w[i].x))) good=0; }
          if(!good) ok=0;
          else{
            int cyc=0; for(int L=2;L<=4;L++) if(w[L].x==w[0].x){cyc=L;break;}
            if(cyc){ int mi=0; for(int i=1;i<cyc;i++) if(w[i].x<w[mi].x) mi=i;
              St m=w[mi]; if(!jump(&m,(hidx(m.x)+1)&smask)) ok=0; else *s=m; }
            else *s=w[1];
          }
        } else {
          if(!jump(s,hidx(s->x))) ok=0;
          else if(Lmax){
            int c=rc[k]; ring[k][c&15]=*s; rc[k]=++c; int cyc=0;
            for(int L=2;L<=Lmax&&L<c;L++) if(ring[k][(c-1-L)&15].x==s->x){cyc=L;break;}
            if(cyc){ St m=*s; for(int i=1;i<cyc;i++){ St *e=&ring[k][(c-1-i)&15]; if(e->x<m.x) m=*e; }
              if(!jump(&m,(hidx(m.x)+1)&smask)) ok=0; else { *s=m; rc[k]=1; ring[k][0]=m; } }
          }
        }
        len[k]++;
        if(!ok){ newstart(&tr[k],Qx,Qy); len[k]=0; rc[k]=0; continue; }
        if((s->x&dpmask)==0){
          u64 h=(s->x*0x9E3779B97F4A7C15ULL>>20)&(dcap-1);
          while(du[h]&&dk[h]!=s->x) h=(h+1)&(dcap-1);
          if(du[h]){ if(!(da[h]==s->a&&db[h]==s->b)&&db[h]!=s->b){
              u64 num=subm(s->a,da[h],R_), den=subm(db[h],s->b,R_);
              // n = num/den mod R_
              nres=(u64)((u128)num*inv(den,R_)%R_); found=1; }
            }
          else{ du[h]=1;dk[h]=s->x;da[h]=s->a;db[h]=s->b; if(++dn>dcap/2){fprintf(stderr,"dp overflow\n");return 2;} }
          if(!found){ newstart(&tr[k],Qx,Qy); len[k]=0; rc[k]=0; }
        } else if(len[k]>=maxlen){ newstart(&tr[k],Qx,Qy); len[k]=0; rc[k]=0; }
      }
    }
    printf("%d %d %llu %llu\n",ti,found,nres,(unsigned long long)adds);
    fflush(stdout);
  }
  return 0;
}
