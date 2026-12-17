// Frame-normalised census: every 7-subset of P^1(F_p) is PGL2-equivalent to one containing {0,1,inf}.
// usage: frame p [part nparts]  -> prints M(c) for c=0..7 (counts of normalised sets by number of realizable deletions)
#include <stdio.h>
#include <stdlib.h>
typedef long long ll;
static int p;
static int mt[105][7]; // omitted, a,b,c,d,e,f
int main(int argc,char**argv){
  p=atoi(argv[1]); int part=argc>2?atoi(argv[2]):0, np=argc>3?atoi(argv[3]):1;
  int nm=0;
  for(int o=0;o<7;o++){int r[6],k=0;for(int i=0;i<7;i++)if(i!=o)r[k++]=i;
    // matchings of r[0..5]: r[0] with r[j], then r[...]
    for(int j=1;j<6;j++){int rest[4],m=0;for(int i=1;i<6;i++)if(i!=j)rest[m++]=r[i];
      for(int q=1;q<4;q++){int s[2],t=0;for(int i=1;i<4;i++)if(i!=q)s[t++]=rest[i];
        mt[nm][0]=o;mt[nm][1]=r[0];mt[nm][2]=r[j];mt[nm][3]=rest[0];mt[nm][4]=rest[q];mt[nm][5]=s[0];mt[nm][6]=s[1];nm++;}}}
  if(nm!=105){fprintf(stderr,"bad nm %d\n",nm);return 1;}
  ll hist[8]={0};
  int x[7]; x[0]=0;x[1]=1;x[2]=-1; // -1 = infinity
  ll idx=0;
  for(int a=2;a<p;a++)for(int b=a+1;b<p;b++){
    if((idx++)%np!=part)continue;
    for(int c=b+1;c<p;c++)for(int d=c+1;d<p;d++){
      x[3]=a;x[4]=b;x[5]=c;x[6]=d;
      ll V[7][7][3];
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        ll *v=V[i][j];
        if(x[i]<0){v[0]=0;v[1]=1;v[2]=(p-x[j])%p;}
        else if(x[j]<0){v[0]=0;v[1]=1;v[2]=(p-x[i])%p;}
        else {v[0]=1;v[1]=(2*p-x[i]-x[j])%p;v[2]=(ll)x[i]*x[j]%p;}
      }
      int real[7]={0};
      for(int m=0;m<105;m++){int o=mt[m][0]; if(real[o])continue;
        ll*A=V[mt[m][1]][mt[m][2]],*B=V[mt[m][3]][mt[m][4]],*C=V[mt[m][5]][mt[m][6]];
        // indices must be ordered i<j: ensure by construction? sort
        ll det=A[0]*((B[1]*C[2]-B[2]*C[1])%p)-A[1]*((B[0]*C[2]-B[2]*C[0])%p)+A[2]*((B[0]*C[1]-B[1]*C[0])%p);
        if(det%p==0)real[o]=1;
      }
      int cnt=0;for(int i=0;i<7;i++)cnt+=real[i];
      hist[cnt]++;
    }}
  for(int i=0;i<8;i++)printf("%lld%c",hist[i],i<7?' ':'\n');
}
