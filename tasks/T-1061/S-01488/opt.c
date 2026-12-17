// Exact non-adaptive optimum of E[#solved targets] in the multi-target random-label game.
// secrets n in Z_r^M uniform; held elements are forms (a; b_1..b_M): value a + b.n.  Initial: P=(1;0), Q_j=(0;e_j).
// t extra elements chosen among all other forms (mode 0) or only "pure" forms with at most one nonzero b_j (mode 1).
// value numerator = sum over label patterns tau, sum_j max_v |{n in class tau: n_j=v}|  (denominator r^M).
// usage: opt r M t mode part nparts
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef long long ll;
static int r,M,t,mode,NF; static int *form; // form[i*(M+1)+k]
static int nn; // number of secrets r^M
static int *nvec; // nvec[s*M+j]
static int held[16]; static int m;
static int pure(int f){int c=0;for(int k=1;k<=M;k++)if(form[f*(M+1)+k])c++;return c<=1;}
static ll evalset(){ // returns numerator
  // pattern of each secret: canonical class labeling of held values
  static uint64_t key[20000]; static int idx[20000];
  for(int s=0;s<nn;s++){ int val[16]; uint64_t h=1469598103934665603ULL;
    for(int i=0;i<m;i++){int f=held[i];int v=form[f*(M+1)]; for(int j=0;j<M;j++) v+=form[f*(M+1)+1+j]*nvec[s*M+j]; val[i]=v%r;}
    // canonical labels
    int lab[16]; int nl=0; for(int i=0;i<m;i++){int k;for(k=0;k<i;k++)if(val[k]==val[i])break; lab[i]=(k<i)?lab[k]:nl++;h=(h^(uint64_t)(lab[i]+1))*1099511628211ULL;}
    key[s]=h; idx[s]=s; }
  // group by key: sort indices by key (insertion over small nn via qsort)
  // simple approach: radix via sorting pairs
  static uint64_t pk[20000]; static int pi_[20000];
  for(int s=0;s<nn;s++){pk[s]=key[s];pi_[s]=s;}
  // shell sort
  for(int gap=nn/2;gap>0;gap/=2)for(int i=gap;i<nn;i++){uint64_t kk=pk[i];int ii=pi_[i];int j=i;while(j>=gap&&pk[j-gap]>kk){pk[j]=pk[j-gap];pi_[j]=pi_[j-gap];j-=gap;}pk[j]=kk;pi_[j]=ii;}
  ll tot=0; int i=0;
  while(i<nn){int j=i;while(j<nn&&pk[j]==pk[i])j++;
    for(int c=0;c<M;c++){int cnt[16]={0};for(int u=i;u<j;u++)cnt[nvec[pi_[u]*M+c]]++;int mx=0;for(int v=0;v<r;v++)if(cnt[v]>mx)mx=cnt[v];tot+=mx;}
    i=j;}
  return tot; }
int main(int argc,char**argv){ r=atoi(argv[1]);M=atoi(argv[2]);t=atoi(argv[3]);mode=atoi(argv[4]);int part=atoi(argv[5]),np=atoi(argv[6]);
  NF=1;for(int i=0;i<=M;i++)NF*=r; form=malloc(sizeof(int)*NF*(M+1));
  for(int f=0;f<NF;f++){int x=f;for(int k=M;k>=0;k--){form[f*(M+1)+k]=x%r;x/=r;}}
  nn=1;for(int j=0;j<M;j++)nn*=r; nvec=malloc(sizeof(int)*nn*M);
  for(int s=0;s<nn;s++){int x=s;for(int j=M-1;j>=0;j--){nvec[s*M+j]=x%r;x/=r;}}
  // initial forms
  int init[8];int ni=0; {int P=0;/* (1;0..0) */ int idxf=1; for(int k=0;k<M;k++)idxf*=r; init[ni++]=idxf; for(int j=0;j<M;j++){int v=0;int pw=1;for(int k=0;k<M-j-1;k++)pw*=r; v=pw; init[ni++]=v;} (void)P;}
  int *cand=malloc(sizeof(int)*NF);int nc=0;
  for(int f=0;f<NF;f++){int skip=0;for(int i=0;i<ni;i++)if(init[i]==f)skip=1; if(skip)continue; if(mode==1&&!pure(f))continue; cand[nc++]=f;}
  for(int i=0;i<ni;i++)held[i]=init[i];
  ll best=-1; int bset[8]; 
  int sel[8]; // combination indices
  if(t==0){ m=ni; best=evalset(); printf("r=%d M=%d t=0 mode=%d best=%lld/%d\n",r,M,mode,best,nn); return 0;}
  // enumerate combinations of t from nc, partition by first index mod np
  int c[8];for(int i=0;i<t;i++)c[i]=i;
  while(1){
    if(c[0]%np==part){ m=ni+t; for(int i=0;i<t;i++)held[ni+i]=cand[c[i]]; ll v=evalset(); if(v>best){best=v;for(int i=0;i<t;i++)bset[i]=cand[c[i]];} }
    int i=t-1;while(i>=0&&c[i]==nc-t+i)i--; if(i<0)break; c[i]++;for(int j=i+1;j<t;j++)c[j]=c[j-1]+1; }
  printf("r=%d M=%d t=%d mode=%d part=%d best=%lld/%d set=",r,M,t,mode,part,best,nn);
  for(int i=0;i<t;i++){int f=bset[i];printf("(%d;",form[f*(M+1)]);for(int k=1;k<=M;k++)printf("%d%s",form[f*(M+1)+k],k<M?",":"");printf(")");}
  printf("\n"); return 0; }
