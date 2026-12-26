// nvcc -O3 -arch=sm_86 -std=c++17 separable.cu -o separable
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <vector>
#include <numeric>
#include <cassert>
#include <chrono>
using namespace std;
#define OK(x) do{auto e=(x); if(e!=cudaSuccess){fprintf(stderr,"%d %s\n",__LINE__,cudaGetErrorString(e));exit(2);}}while(0)
constexpr int BATCH=8,NL=40320,NR=5040,SL=1024,MAXN=4000000;
using U=unsigned char;
using ull=unsigned long long;
using Perm=array<int,17>;
struct Part {int v[15];};
struct Candidate {unsigned i,j;};
__constant__ int pw[17][8];
__constant__ Part part[BATCH];
// Positions 2..9 on the left and 10..16 on the right. Bucket by opposite moment.
__global__ void setup(int *num,U *left,U *right,int *ids,const U* perm,int side){
 int id=blockIdx.x*blockDim.x+threadIdx.x,b=blockIdx.y;
 int n=side?7:8, first=side?10:2;
 if(id>=(side?NR:NL))return;
 int y[8],d=side?0:1;
 for(int j=0;j<n;j++){
   y[j]=part[b].v[perm[n*id+j]+first-2]; d+=(j+first)*y[j];
 }
 int t=d%17, pos=b*NL+id;
 if(side){
   int h=b*17+(17-t)%17;
   int k=atomicAdd(num+h,1);
   if(k>=SL)return;
   pos=h*SL+k; ids[pos]=id;
 }
 for(int a=1;a<=7;a++)for(int c=1;c<=7;c++){
   int s=side?0:1;
   for(int j=0;j<n;j++)s+=pw[y[j]][a]*pw[first+j][c];
   int u=7*(a-1)+c-1;
   if(side)right[u*BATCH*17*SL+pos]=s%17;
   else left[u*BATCH*NL+pos]=s%17;
 }
}
__device__ __forceinline__ int det3(int a,int b,int c,int d,int e,int f,int g,int h,int i){
 return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);
}
__device__ __forceinline__ int det4(int a,int b,int c,int d,int e,int f,int g,int h,
                                   int i,int j,int k,int l,int m,int n,int o,int p){
 return a*det3(f,g,h,j,k,l,n,o,p)-b*det3(e,g,h,i,k,l,m,o,p)
       +c*det3(e,f,h,i,j,l,m,n,p)-d*det3(e,f,g,i,j,k,m,n,o);
}
#define M(i,j) ((int)L[(7*(i)+(j))*BATCH*NL+ix]+(int)R[(7*(i)+(j))*BATCH*17*SL+iy])
__global__ void filter45(const int *num,const U *L,const U *R,Candidate *out,unsigned *cnt,ull *total){
 int ix=blockIdx.x, h=(ix/NL)*17+L[ix], n=num[h];
 if(threadIdx.x==0)atomicAdd(total,(ull)n);
 for(int z=threadIdx.x;z<n;z+=blockDim.x){
   int iy=h*SL+z;
   int a=M(0,1),b=M(0,2),c=M(0,3),d=M(1,0),e=M(1,1),f=M(1,2),g=M(1,3);
   int i=M(2,0),j=M(2,1),k=M(2,2),l=M(2,3),m=M(3,0),n1=M(3,1),o=M(3,2),p=M(3,3);
   int t=det4(0,a,b,c,d,e,f,g,i,j,k,l,m,n1,o,p);
   if(t%17)continue;
   int q=M(0,4),r=M(1,4),s=M(2,4),u=M(3,4);
   int t5=M(4,0)*(det4(a,b,c,q,e,f,g,r,j,k,l,s,n1,o,p,u)%17)
         -M(4,1)*(det4(0,b,c,q,d,f,g,r,i,k,l,s,m,o,p,u)%17)
         +M(4,2)*(det4(0,a,c,q,d,e,g,r,i,j,l,s,m,n1,p,u)%17)
         -M(4,3)*(det4(0,a,b,q,d,e,f,r,i,j,k,s,m,n1,o,u)%17);
   if(t5%17)continue;
   unsigned at=atomicAdd(cnt,1);
   if(at<MAXN)out[at]={unsigned(ix),unsigned(iy)};
 }
}
__global__ void post(const U *L,const U *R,const int *ids,Candidate *in,int count,Candidate *out,unsigned *cnt){
 int t=blockDim.x*blockIdx.x+threadIdx.x;if(t>=count)return;
 int ix=in[t].i,iy=in[t].j;
 int w[7][7];
 for(int a=0;a<7;a++)for(int j=0;j<7;j++)w[a][j]=M(a,j)%17;
 int mask=0,active=0;
 for(int a=0;a<7;a++){
  int j=0;while(j<7&&!w[a][j])j++;
  if(j==7)break;
  mask|=1<<j;
  if(mask==(2<<a)-1)active|=1<<a;
  for(int b=a+1;b<7;b++){
   int f=w[b][j],g=w[a][j];
   for(int c=j;c<7;c++)w[b][c]=(w[b][c]*g+289-w[a][c]*f)%17;
  }
 }
 if((active&25)||((active&6)&&(active&96)))return;
 unsigned at=atomicAdd(cnt,1);
 if(at<MAXN)out[at]={unsigned(ix),unsigned(ids[iy])};
}
template<class T>T* alloc(size_t n){T*r;OK(cudaMalloc(&r,sizeof(T)*n));return r;}
template<int n>vector<U> perms(){
 array<int,n> v; iota(v.begin(),v.end(),0);
 vector<U>a; do{for(auto x:v)a.push_back(x);}while(next_permutation(v.begin(),v.end()));
 return a;
}
int inv[17];
bool canonical(Perm v){
 Perm u=v;
 for(int z=0;z<2;z++){
  for(int h=1;h<=16;h++)for(int i=0;i<17;i++){
   int c=inv[(17+u[(i+h)%17]-u[i])%17];
   for(int a=2;a<17;a++){
    int j=(17+u[(i+a*h)%17]-u[i])*c%17;
    if(j<v[a])return false;
    if(j>v[a])break;
   }
  }
  for(int i=0;i<17;i++)u[v[i]]=i;
 }
 return true;
}
int main(int argc,char**argv){
 int lo=argc>1?atoi(argv[1]):0, hi=argc>2?atoi(argv[2]):6435;
 assert(0<=lo && lo<hi && hi<=6435);
 cudaDeviceProp info;OK(cudaGetDeviceProperties(&info,0));fprintf(stderr,"GPU %s\n",info.name);
 int a[17][8]={};for(int i=1;i<17;i++){a[i][0]=1;for(int j=1;j<8;j++)a[i][j]=a[i][j-1]*i%17;
 for(int j=1;j<17;j++)if(i*j%17==1)inv[i]=j;}
 OK(cudaMemcpyToSymbol(pw,a,sizeof(a)));
 auto l=perms<8>(),r=perms<7>();auto dl=alloc<U>(l.size()),dr=alloc<U>(r.size());
 OK(cudaMemcpy(dl,l.data(),l.size(),cudaMemcpyHostToDevice));OK(cudaMemcpy(dr,r.data(),r.size(),cudaMemcpyHostToDevice));
 auto num=alloc<int>(17*BATCH),ids=alloc<int>(17*BATCH*SL);
 auto L=alloc<U>(49*BATCH*NL),R=alloc<U>(49*BATCH*17*SL);
 auto t=alloc<ull>(1); OK(cudaMemset(t,0,sizeof(ull)));
 auto cnt=alloc<unsigned>(2); auto c=alloc<Candidate>(MAXN),o=alloc<Candidate>(MAXN);
 vector<Part> sets;
 for(int mask=0;mask<(1<<15);mask++){
   int s=0;Part w;
   for(int j=0;j<15;j++)if(mask>>j&1)w.v[s++]=j+2;
   if(s!=8)continue;
   for(int j=0;j<15;j++)if(!(mask>>j&1))w.v[s++]=j+2;
   sets.push_back(w);
 }
 assert(sets.size()==6435);
 long long num45=0,passed=0;vector<Perm> reps;
 auto start=chrono::steady_clock::now();
 for(int s=lo;s<hi;s+=BATCH){
   int bn=min(hi-s,BATCH);OK(cudaMemset(num,0,17*BATCH*sizeof(int)));
   OK(cudaMemset(cnt,0,2*sizeof(unsigned)));
   OK(cudaMemcpyToSymbol(part,sets.data()+s,bn*sizeof(Part)));
   setup<<<dim3((NL+127)/128,bn),128>>>(num,L,R,ids,dl,0);
   setup<<<dim3((NR+127)/128,bn),128>>>(num,L,R,ids,dr,1);
   int sizes[17*BATCH];OK(cudaMemcpy(sizes,num,sizeof(sizes),cudaMemcpyDeviceToHost));
   for(int j=0;j<bn;j++){int sum=0;for(int u=0;u<17;u++){
     int n=sizes[j*17+u];assert(n<=SL);sum+=n;
   }assert(sum==NR);}
   filter45<<<bn*NL,128>>>(num,L,R,c,cnt,t);
   unsigned n,m;OK(cudaMemcpy(&n,cnt,sizeof(n),cudaMemcpyDeviceToHost));assert(n<=MAXN);
   if(n)post<<<(n+127)/128,128>>>(L,R,ids,c,n,o,cnt+1);
   OK(cudaMemcpy(&m,cnt+1,sizeof(m),cudaMemcpyDeviceToHost));assert(m<=n);
   vector<Candidate> candidates(m);if(m)OK(cudaMemcpy(candidates.data(),o,sizeof(Candidate)*m,cudaMemcpyDeviceToHost));
   num45+=n;passed+=m;
   for(auto q:candidates){
      auto &w=sets[s+q.i/NL]; Perm v; v[0]=0;v[1]=1;
      for(int k=0;k<8;k++)v[k+2]=w.v[l[(q.i%NL)*8+k]];
      for(int k=0;k<7;k++)v[k+10]=w.v[8+r[q.j*7+k]];
      if(canonical(v))reps.push_back(v);
   }
   if((s-lo)%256==0||s+bn==hi){
     fprintf(stderr,"through %d, d45 %lld, passed %lld, reps %d, elapsed %.1f s\n",s+bn,num45,passed,(int)reps.size(),chrono::duration<double>(chrono::steady_clock::now()-start).count());
     fflush(stderr);
   }
 }
 ull total;OK(cudaMemcpy(&total,t,sizeof(total),cudaMemcpyDeviceToHost));
 if(lo==0 && hi==6435)assert(total==76922108913ULL);
 sort(reps.begin(),reps.end());assert(adjacent_find(reps.begin(),reps.end())==reps.end());
 printf("%d %d %llu %lld %lld %d\n",lo,hi,total,num45,passed,(int)reps.size());
 for(auto v:reps){for(int i=0;i<17;i++)printf("%c","0123456789abcdefg"[v[i]]);puts("");}
}
