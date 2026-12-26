// nvcc -O3 -arch=sm_86 -std=c++17 fifth.cu -o fifth
#include <cuda_runtime.h>
#include <cstdio>
#include <cassert>
#include <cstdlib>
#include <array>
#include <numeric>
#include <algorithm>
#include <vector>
#include <chrono>
using namespace std;
#define OK(x) do{cudaError_t err=(x);if(err!=cudaSuccess){fprintf(stderr,"L%d %s\n",__LINE__,cudaGetErrorString(err));exit(1);}}while(0)
using U=unsigned char;using ll=unsigned long long;
constexpr int B=8,L=40320,R=5040,S=1024,MAX=1000000;
struct Part{int a[15];};
struct Perm{U a[17];};
__constant__ Part sets[B];
__constant__ int iv[17];
__device__ ll hist[128],weights[128],matches,orbits;
template<class T>T* alloc(size_t n){T*ptr;OK(cudaMalloc(&ptr,sizeof(T)*n));return ptr;}
template<int n>vector<U> perms(){
 array<U,n> v; iota(v.begin(),v.end(),0);
 vector<U>a; do{for(auto x:v)a.push_back(x);}while(next_permutation(v.begin(),v.end()));
 return a;
}
__global__ void rightSide(const U*r,U*right,int *num){
 int b=blockIdx.y,i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=R)return;
 int v[7],t=0;
 for(int j=0;j<7;j++){v[j]=sets[b].a[r[7*i+j]+8];t+=v[j]*(10+j);}
 int h=b*17+(17-t%17)%17;
 int k=atomicAdd(num+h,1);
 if(k<S)for(int j=0;j<7;j++)right[(h*7+j)*S+k]=v[j];
}
__global__ void leftSide(const U*l,const int*num,int*indices,int*cnt){
 int b=blockIdx.y,i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=L)return;
 int y[10]={0,1},t=1;
 for(int j=2;j<10;j++){y[j]=sets[b].a[l[8*i+j-2]];t+=j*y[j];}
 atomicAdd(&matches,(ll)num[b*17+t%17]);
 for(int a=1;a<17;a++)for(int z=0;z<10;z++){
  int u=(z+a)%17,v=(z+2*a)%17;if(u>=10||v>=10)continue;
  int h=iv[(17+y[u]-y[z])%17];
  int w=(17+y[v]-y[z])*h%17;if(w<y[2])return;
  if(w==y[2])for(int j=3;j<10;j++){
   int q=(z+j*a)%17;if(q>=10)break;
   w=(17+y[q]-y[z])*h%17;
   if(w<y[j])return;
   if(w>y[j])break;
  }
 }
 indices[atomicAdd(cnt,1)]=((b*L+i)*17+t%17);
}
__global__ void canon(const U*l,const int*ids,const U*right,const int*num,Perm*out,int*count){
 int k=ids[blockIdx.x],i=k/17%L,b=k/17/L,h=17*b+k%17;
 for(int r=threadIdx.x;r<num[h];r+=blockDim.x){
  int y[17]={0,1},v[17];
  for(int j=2;j<10;j++)y[j]=sets[b].a[l[8*i+j-2]];
  for(int j=0;j<7;j++)y[j+10]=right[(h*7+j)*S+r];
  int st=0;bool good=true;
  for(int flip=0;flip<2&&good;flip++){
   if(!flip)for(int j=0;j<17;j++)v[j]=y[j];
   else for(int j=0;j<17;j++)v[y[j]]=j;
   for(int a=1;a<17&&good;a++)for(int z=0;z<17;z++){
    int c=iv[(17+v[(z+a)%17]-v[z])%17];
    int j=2;
    for(;j<17;j++){
     int w=(17+v[(z+j*a)%17]-v[z])*c%17;
     if(w<y[j]){good=false;break;}
     if(w>y[j])break;
    }
    if(!good)break;
    if(j==17)st++;
   }
  }
  if(!good)continue;
  assert(st>0&&544%st==0);
  int w[7][7]={};
  for(int x=1;x<17;x++){
   int u=y[x];
   for(int a=0;a<7;a++){
    int e=x;
    for(int f=0;f<7;f++){w[a][f]+=u*e;e=e*x%17;}
    u=u*y[x]%17;
   }
  }
  int cols=0,mask=0;
  for(int a=0;a<7;a++)for(int f=0;f<7;f++)w[a][f]%=17;
  for(int a=0;a<7;a++){
   int j=0;while(j<7&&!w[a][j])j++;
   if(j==7)break;
   cols|=1<<j;
   if(cols==(2<<a)-1)mask|=1<<a;
   for(int q=a+1;q<7;q++){
    int t=w[q][j],u=w[a][j];
    for(int f=j;f<7;f++)w[q][f]=(w[q][f]*u+289-t*w[a][f])%17;
   }
  }
  assert(!(mask&1));
  atomicAdd(&orbits,1ULL);atomicAdd(&hist[mask],1ULL);atomicAdd(&weights[mask],(ll)(544/st));
  
  int ix=atomicAdd(count,1);if(ix<MAX)for(int j=0;j<17;j++)out[ix].a[j]=y[j];
 }
}
#include "tower.inc"
int main(int argc,char**argv){
 int hi=argc>1?atoi(argv[1]):6435;assert(hi>0&&hi<=6435);
 int inv[17]={};for(int i=1;i<17;i++)for(int j=1;j<17;j++)if(i*j%17==1)inv[i]=j;
 OK(cudaMemcpyToSymbol(iv,inv,sizeof(inv)));
 vector<Part>w;
 for(int m=0;m<32768;m++){
  int s=0;Part a;
  for(int i=0;i<15;i++)if(m>>i&1)a.a[s++]=i+2;
  if(s!=8)continue;
  for(int i=0;i<15;i++)if(!(m>>i&1))a.a[s++]=i+2;
  w.push_back(a);
 }
 assert(w.size()==6435);
 auto l=perms<8>(),r=perms<7>();auto dl=alloc<U>(l.size()),dr=alloc<U>(r.size());
 OK(cudaMemcpy(dl,l.data(),l.size(),cudaMemcpyHostToDevice));OK(cudaMemcpy(dr,r.data(),r.size(),cudaMemcpyHostToDevice));
 auto num=alloc<int>(B*17),idx=alloc<int>(B*L),cnt=alloc<int>(2);
 auto right=alloc<U>(B*17*7*S);auto out=alloc<Perm>(MAX);
 int powers[17][11];for(int i=0;i<17;i++){powers[i][0]=1;for(int j=1;j<=10;j++)powers[i][j]=i*powers[i][j-1]%17;}
 OK(cudaMemcpyToSymbol(pow5,powers,sizeof(powers)));
 auto start=chrono::steady_clock::now();ll saved=0;
 for(int s=0;s<hi;s+=B){
  int n=min(B,hi-s);
  OK(cudaMemcpyToSymbol(sets,w.data()+s,sizeof(Part)*n));OK(cudaMemset(num,0,B*17*sizeof(int)));OK(cudaMemset(cnt,0,2*sizeof(int)));
  rightSide<<<dim3((R+127)/128,n),128>>>(dr,right,num);
  int sizes[B*17];OK(cudaMemcpy(sizes,num,sizeof(sizes),cudaMemcpyDeviceToHost));
  for(int j=0;j<n;j++){int sum=0;for(int k=0;k<17;k++){int t=sizes[17*j+k];assert(t<=S);sum+=t;}assert(sum==R);}
  leftSide<<<dim3((L+127)/128,n),128>>>(dl,num,idx,cnt);
  int N,M;OK(cudaMemcpy(&N,cnt,sizeof(int),cudaMemcpyDeviceToHost));
  if(N)canon<<<N,128>>>(dl,idx,right,num,out,cnt+1);
  OK(cudaMemcpy(&M,cnt+1,sizeof(int),cudaMemcpyDeviceToHost));assert(M<=MAX);
  if(M){
   test5<<<2*M,32>>>(out);OK(cudaGetLastError());OK(cudaDeviceSynchronize());
  }
  saved+=M;
  if(s%64==0||s+n==hi){
   ll numo;OK(cudaMemcpyFromSymbol(&numo,orbits,sizeof(ll)));
   fprintf(stderr,"through %d, orbits %llu, saved %llu, %.2f s\n",s+n,numo,saved,chrono::duration<double>(chrono::steady_clock::now()-start).count());fflush(stderr);
  }
 }
 ll t1,t2,v[128],z[128],wt=0;
 OK(cudaMemcpyFromSymbol(&t1,matches,sizeof(ll)));OK(cudaMemcpyFromSymbol(&t2,orbits,sizeof(ll)));
 OK(cudaMemcpyFromSymbol(v,hist,sizeof(v)));OK(cudaMemcpyFromSymbol(z,weights,sizeof(z)));
 for(int k=0;k<128;k++)if(v[k]){wt+=z[k];printf("%d %llu %llu\n",k,v[k],z[k]);}
 printf("total %llu reps %llu weight %llu saved %llu\n",t1,t2,wt,saved);
 if(hi==6435)assert(t1==76922108913ULL&&wt==t1&&t2==141425168ULL&&t2==saved);
 ll q[2][5];OK(cudaMemcpyFromSymbol(q,checks,sizeof(q)));
 for(int k=0;k<2;k++){
  printf("%d",k);for(ll v:q[k])printf(" %llu",v);puts("");
 }
 return q[0][4]||q[1][4]?1:0;
}
