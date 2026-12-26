// One-sided quartic at 17.  Compile as for cubic.cu, assertions ON.
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <algorithm>
#include <vector>
using namespace std;
using ll=unsigned long long;
struct Graph{unsigned char y[17];};
#define OK(x) do{cudaError_t er=(x);if(er!=cudaSuccess){fprintf(stderr,"L%d %s\n",__LINE__,cudaGetErrorString(er));exit(1);}}while(0)
__device__ ll counts[5];
__device__ int inv(int x){for(int j=1;j<17;j++)if((j*x)%17==1)return j;return 0;}
__device__ __noinline__ int test(const int*y,const int*r,int L,int M){
 int b[17]={},s[8]={};
 for(int i=1;i<17;i++){
  b[i]=(r[i]+L*i+M*y[i])%17;
  int t=b[i];
  for(int k=2;k<=7;k++){t=t*b[i]%17;s[k]+=t;}
 }
 assert(s[2]%17==0);
 if(s[3]%17)return 0;
 for(int k=4;k<=7;k++)if(s[k]%17)return 1;
 int c[17]={};
 for(int i=1;i<17;i++)for(int j=0;j<i;j++){
   int t=b[i]+b[j];c[t%17]++;c[(t+289-(i-j)*(y[i]-y[j]))%17]--;
 }
 for(int k=1;k<17;k++)if((c[k]-c[0])%17)return 2;
 return 3;
}
__global__ void check(const Graph*g){
 int id=blockIdx.x/17,C=blockIdx.x%17,A=1+threadIdx.x%16,B=threadIdx.x/16;
 __shared__ int y[17];
 if(threadIdx.x<17)y[threadIdx.x]=g[id].y[threadIdx.x];
 __syncthreads();
 int l=0,m=0,h=0,b[17]={};
 for(int i=1;i<17;i++){
   int v=(i*y[i]+i*i*(C+i*(B+i*A)))%17;
   b[i]=v;l+=i*v;m+=y[i]*v;h+=v*v;
 }
 l%=17;m%=17;h=8*h%17; // -1/2
 if(!l&&!m&&h)return;
 int iv=inv(m?m:l),k2=0,k3=0,k4=0;
 int n=(l||m)?17:289;
 for(int t=0;t<n;t++){
   int L=m?t:(l?iv*(289+h-m*t)%17:t%17);
   int M=m?iv*(289+h-l*t)%17:(l?t:t/17);
   int u=test(y,b,L,M);
   k2+=u>=1;k3+=u>=2;k4+=u>=3;
 }
 atomicAdd(&counts[1],(ll)n);
 if(k2)atomicAdd(&counts[2],(ll)k2);
 if(k3)atomicAdd(&counts[3],(ll)k3);
 if(k4)atomicAdd(&counts[4],(ll)k4);
}
int main(int argc,char**argv){
 int lim=argc>1?atoi(argv[1]):9022268;
 FILE*f=fopen("graphs.dat","rb");assert(f);
 vector<Graph> rows;
 for(int i=0;i<lim;i++){
   Graph g,r;size_t count=fread(&g,sizeof(Graph),1,f);assert(count==1);
   int a[4][4]={};bool id=true;
   for(int x=0;x<17;x++){
     int y=g.y[x];r.y[y]=x;if(y!=x)id=false;
     int h=y;
     for(int s=0;s<4;s++){
       int b=h;
       for(int j=0;j<4;j++){b=b*x%17;a[s][j]+=b;}
       h=h*y%17;
     }
   }
   if(id)continue;
   auto det=[&](int k){
     int P[4]={0,1,2,3},s=0;
     do{
       int z=1;
       for(int u=0;u<k;u++){
         z=z*a[u][P[u]]%17;
         for(int v=0;v<u;v++)if(P[u]<P[v])z=-z;
       }
       s+=z;
     }while(next_permutation(P,P+k));
     return s%17;
   };
   assert(!det(1));
   if(det(2)||det(3)||det(4))continue;
   rows.push_back(g);rows.push_back(r);
 }
 if(lim==9022268){assert(rows.size()==436314&&fgetc(f)==EOF);}
 fclose(f);
 Graph*d;int batch=8192;
 OK(cudaMalloc(&d,batch*sizeof(Graph)));
 for(int i=0;i<(int)rows.size();i+=batch){
   int n=min(batch,(int)rows.size()-i);
   OK(cudaMemcpy(d,rows.data()+i,n*sizeof(Graph),cudaMemcpyHostToDevice));
   check<<<17*n,272>>>(d);
   OK(cudaGetLastError());OK(cudaDeviceSynchronize());
   if(i%65536==0)fprintf(stderr,"%d / %d\n",i+n,(int)rows.size());
 }
 ll v[5];OK(cudaMemcpyFromSymbol(v,counts,sizeof(v)));
 v[0]=rows.size()*16ULL*17*17;
 printf("%d",(int)rows.size());for(ll x:v)printf(" %llu",x);puts("");
 return v[4]?1:0;
}
