// Census of 7-subsets of the conic over F_q (q odd prime power): all seven deletions realizable and exactly seven centers.
// Sets containing {inf,0,1} are enumerated; totals follow by 3-transitivity of PGL(2,q).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
static int q,p,k; static int ADD[300][300],MUL[300][300],NEG[300],INV[300];
static int poly[8]; // irreducible modulus coefficients (monic degree k): x^k = -sum poly[i] x^i
static void digits(int a,int*d){for(int i=0;i<k;i++){d[i]=a%p;a/=p;}}
static int undig(int*d){int a=0;for(int i=k-1;i>=0;i--)a=a*p+d[i];return a;}
static int polymul(int a,int b){int da[8],db[8],r[16]={0};digits(a,da);digits(b,db);
  for(int i=0;i<k;i++)for(int j=0;j<k;j++)r[i+j]=(r[i+j]+da[i]*db[j])%p;
  for(int i=2*k-2;i>=k;i--){int c=r[i];if(!c)continue;r[i]=0;for(int j=0;j<k;j++)r[i-k+j]=((r[i-k+j]-c*poly[j])%p+p)%p;}
  return undig(r);}
static int is_field(){ // check no zero divisors and every nonzero has an inverse
  for(int a=1;a<q;a++){int ok=0;for(int b=1;b<q;b++)if(polymul(a,b)==1){ok=1;break;}if(!ok)return 0;}return 1;}
static void build(){ int t=q;p=0;for(int c=2;c<=q;c++)if(q%c==0){p=c;break;} k=0;t=q;while(t>1){t/=p;k++;}
  if(k==1){poly[0]=0;}
  else{ int found=0; int tot=1;for(int i=0;i<k;i++)tot*=p;
    for(int c=0;c<tot&&!found;c++){int x=c;for(int i=0;i<k;i++){poly[i]=x%p;x/=p;} if(is_field())found=1;}
    if(!found){fprintf(stderr,"no modulus\n");exit(1);} }
  for(int a=0;a<q;a++)for(int b=0;b<q;b++){int da[8],db[8],r[8];digits(a,da);digits(b,db);for(int i=0;i<k;i++)r[i]=(da[i]+db[i])%p;ADD[a][b]=undig(r);
    if(k==1)MUL[a][b]=(a*b)%p;else MUL[a][b]=polymul(a,b);}
  for(int a=0;a<q;a++){for(int b=0;b<q;b++)if(ADD[a][b]==0)NEG[a]=b; INV[a]=0;for(int b=1;b<q;b++)if(MUL[a][b]==1)INV[a]=b;}
}
#define A(x,y) ADD[x][y]
#define M(x,y) MUL[x][y]
#define S(x,y) ADD[x][NEG[y]]
typedef struct{int v[3];}V3;
static V3 vec(int t){V3 r; if(t==q){r.v[0]=0;r.v[1]=0;r.v[2]=1;}else{r.v[0]=1;r.v[1]=t;r.v[2]=M(t,t);}return r;}
static V3 cross(V3 a,V3 b){V3 r;r.v[0]=S(M(a.v[1],b.v[2]),M(a.v[2],b.v[1]));r.v[1]=S(M(a.v[2],b.v[0]),M(a.v[0],b.v[2]));r.v[2]=S(M(a.v[0],b.v[1]),M(a.v[1],b.v[0]));return r;}
static int dot(V3 a,V3 b){return A(A(M(a.v[0],b.v[0]),M(a.v[1],b.v[1])),M(a.v[2],b.v[2]));}
static V3 norm(V3 a){int i=0;while(a.v[i]==0)i++;int iv=INV[a.v[i]];for(int j=0;j<3;j++)a.v[j]=M(a.v[j],iv);return a;}
static int enc(V3 a){return (a.v[0]*q+a.v[1])*q+a.v[2];}
static int match[15][3][2]; static int nm=0;
static void gen(int*used,int cnt,int (*cur)[2]){ // perfect matchings of 6 slots
  if(cnt==3){memcpy(match[nm++],cur,sizeof(int)*6);return;}
  int i=0;while(used[i])i++;used[i]=1;
  for(int j=i+1;j<6;j++)if(!used[j]){used[j]=1;cur[cnt][0]=i;cur[cnt][1]=j;gen(used,cnt+1,cur);used[j]=0;}
  used[i]=0;}
// projective maps
typedef struct{int a,b,c,d;}Mat;
static Mat map3(int p1,int p2,int p3){ Mat m; int t;
  if(p1==q){m.a=0;m.b=S(p2,p3);m.c=1;m.d=NEG[p3];}
  else if(p2==q){m.a=1;m.b=NEG[p1];m.c=1;m.d=NEG[p3];}
  else if(p3==q){m.a=1;m.b=NEG[p1];m.c=0;m.d=S(p2,p1);}
  else{int u=S(p2,p3),w=S(p2,p1);m.a=u;m.b=NEG[M(p1,u)];m.c=w;m.d=NEG[M(p3,w)];}
  (void)t;return m;}
static Mat inv(Mat m){Mat r;r.a=m.d;r.b=NEG[m.b];r.c=NEG[m.c];r.d=m.a;return r;}
static Mat mulm(Mat x,Mat y){Mat r;r.a=A(M(x.a,y.a),M(x.b,y.c));r.b=A(M(x.a,y.b),M(x.b,y.d));r.c=A(M(x.c,y.a),M(x.d,y.c));r.d=A(M(x.c,y.b),M(x.d,y.d));return r;}
static int apply(Mat m,int t){int x,y;if(t==q){x=1;y=0;}else{x=t;y=1;}
  int nx=A(M(m.a,x),M(m.b,y)),ny=A(M(m.c,x),M(m.d,y)); if(ny==0)return q; return M(nx,INV[ny]);}
static int stab(int*s){ int cnt=0; Mat ga=map3(s[0],s[1],s[2]);
  for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(j!=i)for(int l=0;l<7;l++)if(l!=i&&l!=j){
    Mat gb=map3(s[i],s[j],s[l]); Mat g=mulm(inv(gb),ga); int ok=1;
    for(int x=0;x<7&&ok;x++){int y=apply(g,s[x]);int f=0;for(int z=0;z<7;z++)if(s[z]==y){f=1;break;}if(!f)ok=0;}
    cnt+=ok;}
  return cnt;}
int main(int argc,char**argv){ q=atoi(argv[1]); int verbose=argc>2; build(); {int used[6]={0};int cur[3][2];gen(used,0,cur);}
  if(q<7){printf("q=%d too small\n",q);return 0;}
  ll Mgood=0,sumstab=0,collin=0,uniq=0,onlyones=0; static ll cls[64][2][100]; static ll multi[64];
  int pts[7]={q,0,1,0,0,0,0};
  // choose 4 more from 2..q-1
  for(int a=2;a<q;a++)for(int b=a+1;b<q;b++)for(int c=b+1;c<q;c++)for(int d=c+1;d<q;d++){
    pts[3]=a;pts[4]=b;pts[5]=c;pts[6]=d;
    V3 vv[7];for(int i=0;i<7;i++)vv[i]=vec(pts[i]);
    V3 L[7][7];for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)L[i][j]=cross(vv[i],vv[j]);
    int cent[64];int nc=0;int bad=0;int allpos=1;int onematch=1;
    for(int del=0;del<7&&!bad;del++){
      int idx[6],n=0;for(int i=0;i<7;i++)if(i!=del)idx[n++]=i;
      int found=0;
      for(int m=0;m<15;m++){
        int r[3][2];for(int e=0;e<3;e++){int x=idx[match[m][e][0]],y=idx[match[m][e][1]];if(x>y){int t=x;x=y;y=t;}r[e][0]=x;r[e][1]=y;}
        V3 l1=L[r[0][0]][r[0][1]],l2=L[r[1][0]][r[1][1]],l3=L[r[2][0]][r[2][1]];
        V3 c=cross(l1,l2);
        if(dot(c,l3)==0){ found++; V3 cc=norm(c); int code=enc(cc); int f=0;for(int i=0;i<nc;i++)if(cent[i]==code){f=1;break;}
          if(!f){ if(nc==63){bad=1;break;} cent[nc++]=code; } }
      }
      if(!bad){ if(found==0)bad=1; else if(found>1)onematch=0; }
    }
    if(bad||nc<7)continue;
    int st=stab(pts); Mgood++;
    int col=1; { V3 cv[64]; for(int i=0;i<nc;i++){int code=cent[i];cv[i].v[2]=code%q;cv[i].v[1]=(code/q)%q;cv[i].v[0]=code/(q*q);}
      for(int i=0;i<nc&&col;i++)for(int j=i+1;j<nc&&col;j++)for(int l=j+1;l<nc;l++)if(dot(cross(cv[i],cv[j]),cv[l])!=0){col=0;break;} }
    int key=nc; if(key>63)key=63; cls[key][col][st<100?st:99]++; if(!onematch) multi[key]++;
  }
  ll tri=(ll)(q+1)*q*(q-1)/6; ll pgl=(ll)q*(q*(ll)q-1);
  printf("q=%d p=%d tri=%lld pgl=%lld\n",q,p,tri,pgl);
  for(int n=7;n<64;n++)for(int c=0;c<2;c++)for(int st=0;st<100;st++)if(cls[n][c][st]) printf("CLASS centres=%d collinear=%d stab=%d M=%lld sets=%lld/35 orbits=%lld/%lld\n",n,c,st,cls[n][c][st],tri*cls[n][c][st],tri*cls[n][c][st]*st,35*pgl);
  for(int n=7;n<64;n++)if(multi[n])printf("MULTI centres=%d M=%lld\n",n,multi[n]);
  return 0;}
