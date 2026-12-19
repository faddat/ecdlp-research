// T-1795: exact functional-graph enumeration of negation-class jump function
// f(v)=class(v+Jump[h(x_v)]), classes = {W,-W} indexed by x coordinate.
// Finds cycles, DP-free cycles (DP = low DB bits of x zero), indegree
// histogram, giant component; emits redirect list (one node per DP-free cycle).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
static uint64_t Pmod,Rmod;
static inline uint64_t mulp(uint64_t a,uint64_t b){return (a*b)%Pmod;}
static inline uint64_t addp(uint64_t a,uint64_t b){uint64_t s=a+b;if(s>=Pmod)s-=Pmod;return s;}
static inline uint64_t subp(uint64_t a,uint64_t b){return a>=b?a-b:a+Pmod-b;}
static uint64_t modinv(uint64_t a,uint64_t mod){
    int64_t t=0,newt=1;uint64_t r=mod,newr=a;
    while(newr){uint64_t q=r/newr;int64_t tmp=(int64_t)((__int128)t-(__int128)q*newt);
        t=newt;newt=tmp;uint64_t tmp2=r-q*newr;r=newr;newr=tmp2;}
    if(t<0)t+=(int64_t)mod;return (uint64_t)t;
}
static uint64_t splitmix64(uint64_t x){
    x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);
}
typedef struct{uint64_t X,Y,Z;} Jac;
static Jac jac_double(Jac A){
    if(A.Z==0||A.Y==0){Jac I={0,1,0};return I;}
    uint64_t YY=mulp(A.Y,A.Y),S=mulp(4,mulp(A.X,YY)),M=mulp(3,mulp(A.X,A.X));
    uint64_t X3=subp(mulp(M,M),addp(S,S));
    uint64_t Y3=subp(mulp(M,subp(S,X3)),mulp(8,mulp(YY,YY)));
    uint64_t Z3=mulp(2,mulp(A.Y,A.Z));Jac R={X3,Y3,Z3};return R;
}
static Jac jac_add_affine(Jac A,uint64_t x2,uint64_t y2){
    if(A.Z==0){Jac R={x2,y2,1};return R;}
    uint64_t Z1Z1=mulp(A.Z,A.Z),U2=mulp(x2,Z1Z1),S2=mulp(y2,mulp(A.Z,Z1Z1));
    uint64_t H=subp(U2,A.X),Rr=subp(S2,A.Y);
    if(H==0){if(Rr==0)return jac_double(A);Jac I={0,1,0};return I;}
    uint64_t HH=mulp(H,H),HHH=mulp(H,HH),X1HH=mulp(A.X,HH);
    uint64_t X3=subp(subp(mulp(Rr,Rr),HHH),addp(X1HH,X1HH));
    uint64_t Y3=subp(mulp(Rr,subp(X1HH,X3)),mulp(A.Y,HHH));
    uint64_t Z3=mulp(A.Z,H);Jac R={X3,Y3,Z3};return R;
}
static uint64_t Px,Py;
static int shamir1(uint64_t a,uint64_t*ox,uint64_t*oy){
    Jac R={0,1,0};int top=63-__builtin_clzll(a);
    for(int i=top;i>=0;i--){R=jac_double(R);if((a>>i)&1)R=jac_add_affine(R,Px,Py);}
    if(R.Z==0)return 0;
    uint64_t iz=modinv(R.Z,Pmod),iz2=mulp(iz,iz);
    *ox=mulp(R.X,iz2);*oy=mulp(R.Y,mulp(iz2,iz));return 1;
}
static int cmp64(const void*a,const void*b){uint64_t x=*(uint64_t*)a,y=*(uint64_t*)b;return x<y?-1:x>y?1:0;}
int main(int argc,char**argv){
    // p r Px Py J DB seed outfile
    if(argc!=9){fprintf(stderr,"argc\n");return 2;}
    Pmod=strtoull(argv[1],0,10);Rmod=strtoull(argv[2],0,10);
    Px=strtoull(argv[3],0,10);Py=strtoull(argv[4],0,10);
    int J=atoi(argv[5]);int DB=atoi(argv[6]);uint64_t seed=strtoull(argv[7],0,10);
    uint64_t N=(Rmod-1)/2;
    uint32_t *xs=malloc(N*4),*ys=malloc(N*4),*coeff=malloc(N*4),*f=malloc(N*4);
    if(!xs||!ys||!coeff||!f){fprintf(stderr,"oom\n");return 3;}
    // enumerate classes k=1..N : point kP, canonical y lower half
    Jac cur={0,1,0};
    const int CH=4096;
    Jac *chunk=malloc(CH*sizeof(Jac));
    for(uint64_t base=0;base<N;base+=CH){
        int m=(N-base<CH)?(int)(N-base):CH;
        for(int i=0;i<m;i++){cur=jac_add_affine(cur,Px,Py);chunk[i]=cur;}
        // batch inversion of Z
        uint64_t *pref=malloc(m*8);
        for(int i=0;i<m;i++)pref[i]=i?mulp(pref[i-1],chunk[i].Z):chunk[i].Z;
        uint64_t inv=modinv(pref[m-1],Pmod);
        for(int i=m-1;i>=0;i--){
            uint64_t iz=mulp(inv,i?pref[i-1]:1);inv=mulp(inv,chunk[i].Z);
            uint64_t iz2=mulp(iz,iz);
            uint64_t x=mulp(chunk[i].X,iz2),y=mulp(chunk[i].Y,mulp(iz2,iz));
            uint64_t k=base+i+1;
            xs[base+i]=(uint32_t)x;
            if(y*2>Pmod){ys[base+i]=(uint32_t)(Pmod-y);coeff[base+i]=(uint32_t)(Rmod-k);}
            else{ys[base+i]=(uint32_t)y;coeff[base+i]=(uint32_t)k;}
        }
        free(pref);
    }
    // jump table: Jump[j]=c_j P
    uint64_t *jx=malloc(J*8),*jy=malloc(J*8),*jc=malloc(J*8);
    for(int j=0;j<J;j++){
        uint64_t c=1+splitmix64(seed^(0x4a554d50ULL+(uint64_t)j*0x100000001b3ULL))%(Rmod-2);
        jc[j]=c; if(!shamir1(c,&jx[j],&jy[j])){fprintf(stderr,"jump id\n");return 4;}
    }
    // sorted index for x -> idx
    uint64_t *pairs=malloc(N*8);
    for(uint64_t i=0;i<N;i++)pairs[i]=((uint64_t)xs[i]<<32)|(uint32_t)i;
    qsort(pairs,N,8,cmp64);
    // check distinct x
    for(uint64_t i=1;i<N;i++)if((pairs[i]>>32)==(pairs[i-1]>>32)){fprintf(stderr,"dup x\n");return 5;}
    // compute f in chunks with batch inversion of dx
    uint64_t *dx=malloc(CH*8),*dy=malloc(CH*8);int *jidx=malloc(CH*4);
    for(uint64_t base=0;base<N;base+=CH){
        int m=(N-base<CH)?(int)(N-base):CH;
        for(int i=0;i<m;i++){
            uint64_t x=xs[base+i];
            int j=(int)(((x*0x9E3779B97F4A7C15ULL)>>56)%J);jidx[i]=j;
            dx[i]=subp(jx[j],x);dy[i]=subp(jy[j],ys[base+i]);
            if(dx[i]==0){dx[i]=1;jidx[i]=(ys[base+i]==jy[j])?-2:-1;}
        }
        uint64_t *pref=malloc(m*8);
        for(int i=0;i<m;i++)pref[i]=i?mulp(pref[i-1],dx[i]):dx[i];
        uint64_t inv=modinv(pref[m-1],Pmod);
        for(int i=m-1;i>=0;i--){
            uint64_t idx_inv=mulp(inv,i?pref[i-1]:1);inv=mulp(inv,dx[i]);
            uint64_t x3;
            if(jidx[i]==-1){f[base+i]=(uint32_t)(base+i);continue;} // v+Jump=O: self-loop
            else if(jidx[i]==-2){ // v=Jump: doubling
                uint64_t lam=mulp(mulp(3,mulp(xs[base+i],xs[base+i])),modinv(mulp(2,ys[base+i]),Pmod));
                x3=subp(mulp(lam,lam),addp(xs[base+i],xs[base+i]));
            } else {
            uint64_t lam=mulp(dy[i],idx_inv);
            x3=subp(subp(mulp(lam,lam),xs[base+i]),jx[jidx[i]]);}
            // binary search x3 in pairs
            uint64_t lo=0,hi=N;
            while(lo<hi){uint64_t mid=(lo+hi)/2;if((pairs[mid]>>32)<x3)lo=mid+1;else hi=mid;}
            if(lo>=N||(pairs[lo]>>32)!=x3){fprintf(stderr,"f target not a class x=%llu\n",(unsigned long long)x3);return 6;}
            f[base+i]=(uint32_t)pairs[lo];
        }
        free(pref);
    }
    free(pairs);free(dx);free(dy);free(jidx);
    // indegree + elimination
    uint32_t *indeg=calloc(N,4);
    for(uint64_t i=0;i<N;i++)indeg[f[i]]++;
    uint64_t indeg_hist[16]={0};uint32_t maxindeg=0;
    for(uint64_t i=0;i<N;i++){if(indeg[i]<16)indeg_hist[indeg[i]]++;if(indeg[i]>maxindeg)maxindeg=indeg[i];}
    uint32_t *queue=malloc(N*4);uint64_t qh=0,qt=0;
    uint8_t *removed=calloc(N,1);
    for(uint64_t i=0;i<N;i++)if(indeg[i]==0)queue[qt++]=(uint32_t)i;
    while(qh<qt){uint32_t v=queue[qh++];removed[v]=1;uint32_t w=f[v];if(--indeg[w]==0)queue[qt++]=w;}
    uint64_t dpmask=(1ULL<<DB)-1;
    uint8_t *seen=calloc(N,1);
    uint64_t cycles=0,cycle_nodes=0,dp_cycles=0,dp_free_cycles=0,dp_free_nodes=0;
    uint64_t longest_cycle=0,longest_dp_free=0;
    // redirect list dynamic
    uint64_t red_cap=1024,red_n=0;uint32_t *red=malloc(red_cap*4);
    int64_t target=-1;
    for(uint64_t i=0;i<N;i++)if(!removed[i]&&!seen[i]){
        // walk cycle
        uint64_t len=0;int has_dp=0;uint32_t min_node=(uint32_t)i;uint32_t v=(uint32_t)i;
        do{seen[v]=1;len++;if((xs[v]&dpmask)==0){has_dp=1;if(target<0)target=v;}
           if(xs[v]<xs[min_node])min_node=v;v=f[v];}while(v!=i);
        cycles++;cycle_nodes+=len;if(len>longest_cycle)longest_cycle=len;
        if(has_dp)dp_cycles++;
        else{dp_free_cycles++;dp_free_nodes+=len;if(len>longest_dp_free)longest_dp_free=len;
             if(red_n==red_cap){red_cap*=2;red=realloc(red,red_cap*4);}
             red[red_n++]=min_node;}
    }
    // component sizes via union-find on f edges (weak components)
    uint32_t *parent=malloc(N*4);
    for(uint64_t i=0;i<N;i++)parent[i]=(uint32_t)i;
    // iterative find with path halving in loop below via function-like macro
    for(uint64_t i=0;i<N;i++){
        uint32_t a=(uint32_t)i,b=f[i];
        uint32_t ra=a;while(parent[ra]!=ra){parent[ra]=parent[parent[ra]];ra=parent[ra];}
        uint32_t rb=b;while(parent[rb]!=rb){parent[rb]=parent[parent[rb]];rb=parent[rb];}
        if(ra!=rb)parent[ra]=rb;
    }
    uint32_t *csize=calloc(N,4);uint64_t giant=0,components=0;
    for(uint64_t i=0;i<N;i++){uint32_t ra=(uint32_t)i;while(parent[ra]!=ra){parent[ra]=parent[parent[ra]];ra=parent[ra];}
        if(csize[ra]==0)components++;csize[ra]++;if(csize[ra]>giant)giant=csize[ra];}
    // nodes per component type: root -> has_dp of its cycle
    int8_t *comp_dp=malloc(N);for(uint64_t i=0;i<N;i++)comp_dp[i]=-1;
    // recompute cycle has_dp per root
    memset(seen,0,N);
    for(uint64_t i=0;i<N;i++)if(!removed[i]&&!seen[i]){
        int has_dp=0;uint32_t v=(uint32_t)i;
        do{seen[v]=1;if((xs[v]&dpmask)==0)has_dp=1;v=f[v];}while(v!=i);
        uint32_t ra=(uint32_t)i;while(parent[ra]!=ra){parent[ra]=parent[parent[ra]];ra=parent[ra];}
        comp_dp[ra]=(int8_t)has_dp;
    }
    uint64_t nodes_dp_free_comp=0,nodes_dp_comp=0,nodes_target_comp=0;
    uint32_t troot=(uint32_t)target;while(parent[troot]!=troot){parent[troot]=parent[parent[troot]];troot=parent[troot];}
    for(uint64_t i=0;i<N;i++)if(csize[i]>0){
        if(comp_dp[i]==0)nodes_dp_free_comp+=csize[i];else nodes_dp_comp+=csize[i];
        if(i==troot)nodes_target_comp=csize[i];
    }
    uint64_t dp_count=0;for(uint64_t i=0;i<N;i++)if((xs[i]&dpmask)==0)dp_count++;
    FILE*out=fopen(argv[8],"w");
    fprintf(out,"{\"N\":%llu,\"J\":%d,\"DB\":%d,\"dp_count\":%llu,\"cycles\":%llu,\"cycle_nodes\":%llu,"
      "\"dp_cycles\":%llu,\"dp_free_cycles\":%llu,\"dp_free_nodes\":%llu,\"longest_cycle\":%llu,"
      "\"longest_dp_free\":%llu,\"components\":%llu,\"giant\":%llu,\"giant_frac\":%.6f,\"max_indeg\":%u,"
      "\"nodes_dp_free_comp\":%llu,\"nodes_dp_comp\":%llu,\"nodes_target_comp\":%llu,\"giant_after_frac\":%.6f,\"indeg_hist\":[",(unsigned long long)N,J,DB,(unsigned long long)dp_count,
      (unsigned long long)cycles,(unsigned long long)cycle_nodes,(unsigned long long)dp_cycles,
      (unsigned long long)dp_free_cycles,(unsigned long long)dp_free_nodes,
      (unsigned long long)longest_cycle,(unsigned long long)longest_dp_free,
      (unsigned long long)components,(unsigned long long)giant,(double)giant/(double)N,maxindeg,
      (unsigned long long)nodes_dp_free_comp,(unsigned long long)nodes_dp_comp,
      (unsigned long long)nodes_target_comp,(double)(nodes_dp_free_comp+nodes_target_comp)/(double)N);
    for(int i=0;i<16;i++)fprintf(out,"%s%llu",i?",":"",(unsigned long long)indeg_hist[i]);
    fprintf(out,"],\"target_x\":%u,\"target_coeff\":%u,\"redirects\":[",xs[target],coeff[target]);
    for(uint64_t i=0;i<red_n;i++)fprintf(out,"%s[%u,%u]",i?",":"",xs[red[i]],coeff[red[i]]);
    fprintf(out,"],\"jumps\":[");
    for(int j=0;j<J;j++)fprintf(out,"%s[%llu,%llu,%llu]",j?",":"",(unsigned long long)jx[j],(unsigned long long)jy[j],(unsigned long long)jc[j]);
    fprintf(out,"]}\n");fclose(out);
    printf("N=%llu cycles=%llu dp_free=%llu giant_frac=%.4f redirects=%llu\n",
      (unsigned long long)N,(unsigned long long)cycles,(unsigned long long)dp_free_cycles,
      (double)giant/(double)N,(unsigned long long)red_n);
    return 0;
}
