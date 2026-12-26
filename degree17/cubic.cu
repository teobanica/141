// nvcc -O3 -arch=sm_86 -std=c++17 cubic.cu -o cubic
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdio>
#include <vector>
#include <array>
#include <cassert>
#include <chrono>
#include <cstring>
using namespace std;
using U=unsigned char;using ll=unsigned long long;
struct Graph{U a[17];};
struct Job{int pos,kind,B;};
struct Hit{int pos,kind,A,B,C,D,L,M;};
constexpr int CAP=1000000;
#define OK(x) do{cudaError_t err=(x);if(err!=cudaSuccess){fprintf(stderr,"L%d %s\n",__LINE__,cudaGetErrorString(err));exit(1);}}while(0)
template<class T>T* alloc(size_t n){T*ptr;OK(cudaMalloc(&ptr,sizeof(T)*n));return ptr;}
__constant__ int iv[17];
__device__ ll num[3][4];
__device__ int nhit;
__device__ __noinline__ void finish(const int*y,int id,int kind,int A,int B,int C,int D,int L,int M,Hit*out){
 int b[17]={},s[8]={};
 for(int i=1;i<17;i++){
   int j=y[i],w=(i*j+i*(L+i*(C+i*A))+j*(M+j*(D+j*B)))%17;b[i]=w;
   int r=1;for(int k=1;k<=7;k++){r=r*w%17;s[k]+=r;}
 }
 for(int k=1;k<=4;k++)assert(s[k]%17==0);
 if(s[5]%17||s[6]%17||s[7]%17)return;
 atomicAdd(&num[kind][3],1ULL);
 int z[17]={};
 for(int i=1;i<17;i++)for(int j=0;j<i;j++){
   int t=b[i]+b[j];z[t%17]++;z[(t+289-(i-j)*(y[i]-y[j]))%17]--;
 }
 for(int i=1;i<17;i++)if((z[i]-z[0])%17)return;
 int h=atomicAdd(&nhit,1);
 if(h<CAP)out[h]={id,kind,A,B,C,D,L,M};
}
__global__ void search(const Graph*g,const Job*jobs,Hit*out){
 Job task=jobs[blockIdx.x];
 int id=task.pos,kind=task.kind,B=task.B;
 __shared__ int y[17],mm[16];
 int t=threadIdx.x;
 if(t<17)y[t]=g[id].a[t];
 __syncthreads();
 if(t<16){
   int v=0;
   for(int i=1;i<=16;i++){
    int a=1,b=1;
    for(int s=0;s<=t/4;s++)a=a*y[i]%17;
    for(int s=0;s<=t%4;s++)b=b*i%17;
    v+=a*b;
   }
   mm[t]=v%17;
 }
 __syncthreads();
 int A=t%16+1,D=kind==0?0:t/16+(kind==1);
 if(kind==0&&t>=16)return;
 int a=mm[1],b=mm[4];
 int alpha=(D*b+B*mm[8])%17;
 int u=2*alpha*a%17,v=(2*alpha*A*mm[2]+a*b)%17;
 if(!u&&v)return;
 int n0=0,n1=0,n2=0;
 for(int C=u?(17-v)*iv[u]%17:0;C<17;C+=u?17:1){
   n0++;
   int l=(alpha+a)%17,m=(C*a+A*mm[2]+b)%17;
   int h=(9*mm[5]+C*mm[2]+A*mm[3]+D*mm[8]+B*mm[12]
        +C*D*mm[5]+A*D*mm[6]+C*B*mm[9]+A*B*mm[10])%17;
   if(!l&&!m&&h)continue;
   for(int r=0;r<((!l&&!m)?17:1);r++){
     n1+=17;
     int L0=l?(17-h)*iv[l]%17:0,M0=l?0:(m?(17-h)*iv[m]%17:r);
     int Lt=l?(17-m)*iv[l]%17:1,Mt=l?1:0;
     int c0=0,c1=0,c2=0;
     #pragma unroll
     for(int i=1;i<=16;i++){
       int j=y[i];
       int e=(i*j+i*(L0+i*(C+i*A))+j*(M0+j*(D+j*B)))%17;
       int f=Lt*i+Mt*j;
       c0+=e*e*e;c1+=e*e*f;c2+=e*f*f;
     }
     int c3=(3*Lt*Mt*(Lt*a+Mt*b))%17;
     c0%=17;c1=3*c1%17;c2=3*c2%17;
     #pragma unroll 1
     for(int x=0;x<17;x++){
       if((c0+x*(c1+x*(c2+x*c3)))%17)continue;
       n2++;
       int L=(L0+x*Lt)%17,M=(M0+x*Mt)%17,ss=0;
       #pragma unroll
       for(int i=1;i<=16;i++){int j=y[i],e=(i*j+i*(L+i*(C+i*A))+j*(M+j*(D+j*B)))%17;ss+=e*e*e*e;}
       if(!(ss%17))finish(y,id,kind,A,B,C,D,L,M,out);
     }
   }
 }
 if(n0)atomicAdd(&num[kind][0],(ll)n0);
 if(n1)atomicAdd(&num[kind][1],(ll)n1);
 if(n2)atomicAdd(&num[kind][2],(ll)n2);
}
int pw[17][8],inv[17],Ubin[17][17];
bool ok(const Graph&g,int k){
 int a[7][7]={};
 for(int i=1;i<=16;i++)for(int j=1;j<=k;j++)for(int l=1;l<=k;l++)
  a[j][l]+=pw[g.a[i]][j]*pw[i][l];
 for(int j=1;j<=k;j++)for(int l=1;l<=k;l++)a[j][l]%=17;
 for(int i=1;i<=k;i++){
  int h=i;while(h<=k&&!a[h][i])h++;if(h>k)return false;
  swap(a[i],a[h]);int c=inv[a[i][i]];
  for(int j=i+1;j<=k;j++){
    int f=17-c*a[j][i]%17;
    for(int l=i+1;l<=k;l++)a[j][l]=(a[j][l]+f*a[i][l])%17;
  }
 }
 return true;
}
using I=long long;using P=array<int,17>;
int bin[17][17];int powr[17][17];
bool first(P b){
 for(int k=2;k<8;k++){int s=0;for(int i=0;i<17;i++)s+=powr[b[i]][k];if(s%17)return false;}
 return true;
}
bool second(P r,P b){
 int z[17]={};
 for(int i=0;i<17;i++)for(int j=0;j<i;j++){
   int t=b[i]+b[j];z[t%17]++;z[(t+289-(i-j)*(r[i]-r[j]))%17]--;
 }
 for(int i=1;i<17;i++)if((z[i]-z[0])%17)return false;
 return true;
}
int walks(P r,P b){
 I z[2][17][17][17]={};int w[17][17];
 for(int i=0;i<17;i++)for(int j=0;j<17;j++){
  w[i][j]=(b[j]+289+(i-j)*r[j])%17;
  z[1][i][j][w[i][j]]=1;
 }
 for(int k=2;k<=8;k++){
  auto &f=z[(k-1)%2];auto &g=z[k%2];memset(g,0,sizeof(g));
  for(int i=0;i<17;i++)for(int j=0;j<17;j++)for(int l=0;l<17;l++)
   for(int h=0;h<17;h++)g[i][j][(h+w[l][j])%17]+=f[i][l][h];
  I hist[17]={};for(int i=0;i<17;i++)for(int h=0;h<17;h++)hist[h]+=g[i][i][h];
  for(int a=0;a<16;a++){
    I c=0;for(int h=a;h<16;h++)c+=bin[h][a]*(hist[h]-hist[16]);
    for(int v=a;v<k*8;v+=16){if(c%17){assert(k>2);return k-1;} c/=17;}
  }
 }
 return 8;
}
int main(int argc,char**argv){
 int lim=argc>1?atoi(argv[1]):9022268;
 for(int i=0;i<17;i++){
  powr[i][0]=bin[i][0]=1;
  for(int j=1;j<17;j++){powr[i][j]=powr[i][j-1]*i%17;if(i*j%17==1)inv[i]=j;}
  for(int j=0;j<8;j++)pw[i][j]=powr[i][j];
  for(int j=1;j<=i;j++)bin[i][j]=bin[i-1][j-1]+bin[i-1][j];
 }
 OK(cudaMemcpyToSymbol(iv,inv,sizeof(inv)));
 constexpr int batch=4096;
 auto dg=alloc<Graph>(2*batch);auto dj=alloc<Job>(16*batch);auto hits=alloc<Hit>(CAP);
 FILE*f=fopen("graphs.dat","rb");assert(f);
 auto start=chrono::steady_clock::now();
 ll total[3]={},rem[3][9]={};int z=0;
 while(z<lim){
  int n=min(lim-z,batch);
  vector<Graph> g(2*n);
  assert(fread(g.data(),sizeof(Graph),n,f)==(size_t)n);
  vector<Job> jobs[3];
  for(int i=0;i<n;i++){
   bool id=true;
   for(int j=0;j<17;j++){g[n+i].a[g[i].a[j]]=j;if(g[i].a[j]!=j)id=false;}
   if(id)continue;
   assert(g[i].a[0]==0&&g[i].a[1]==1&&!ok(g[i],1));
   bool d3=ok(g[i],3),d6=ok(g[i],6),low=!d3&&!ok(g[i],2)&&!ok(g[i],4);
   assert(!d6||low);
   if(low)for(int e:{i,i+n})jobs[0].push_back({e,0,0});
   if(!d6)for(int e:{i,i+n})jobs[1].push_back({e,1,0});
   if(!d6&&!d3)for(int B=1;B<=16;B++)jobs[2].push_back({i,2,B});
  }
  OK(cudaMemcpy(dg,g.data(),g.size()*sizeof(Graph),cudaMemcpyHostToDevice));
  int count=0;OK(cudaMemcpyToSymbol(nhit,&count,sizeof(int)));
  for(int k=0;k<3;k++)if(!jobs[k].empty()){
   total[k]+=jobs[k].size();
   OK(cudaMemcpy(dj,jobs[k].data(),jobs[k].size()*sizeof(Job),cudaMemcpyHostToDevice));
   search<<<(unsigned)jobs[k].size(),k==0?32:(k==1?256:272)>>>(dg,dj,hits);
   OK(cudaGetLastError());
  }
  OK(cudaMemcpyFromSymbol(&count,nhit,sizeof(int)));assert(count<=CAP);
  vector<Hit> out(count);
  if(count)OK(cudaMemcpy(out.data(),hits,count*sizeof(Hit),cudaMemcpyDeviceToHost));
  for(auto q:out){
   P r,b;
   for(int i=0;i<=16;i++){
    int j=g[q.pos].a[i];r[i]=j;
    b[i]=(i*j+i*(q.L+i*(q.C+i*q.A))+j*(q.M+j*(q.D+j*q.B)))%17;
   }
   assert(first(b)&&second(r,b));int last=walks(r,b);
   for(int k=2;k<=last;k++)rem[q.kind][k]++;
   if(last==8){printf("EXOTIC ");for(int u:r)printf("%x ",u);printf(" ABCDLM %d %d %d %d %d %d\n",q.A,q.B,q.C,q.D,q.L,q.M);}
  }
  z+=n;
  if(z%262144==0||z<=8192||z==lim){
   fprintf(stderr,"through %d / %d %.1fs\n",z,lim,chrono::duration<double>(chrono::steady_clock::now()-start).count());fflush(stderr);
  }
 }
 if(lim==9022268)assert(fgetc(f)==EOF);
 fclose(f);
 ll a[3][4];OK(cudaMemcpyFromSymbol(a,num,sizeof(a)));
 for(int k=0;k<3;k++){
   printf("%d %llu",k,total[k]);for(ll x:a[k])printf(" %llu",x);
   for(int j=2;j<=8;j++)printf(" %llu",rem[k][j]);puts("");
 }
}
