// nvcc -O3 -arch=sm_86 -std=c++17 replay.cu -o replay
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
#define OK(x) do{cudaError_t err=(x);if(err!=cudaSuccess){fprintf(stderr,"L%d %s\n",__LINE__,cudaGetErrorString(err));exit(1);}}while(0)
template<class T>T* alloc(size_t n){T*ptr;OK(cudaMalloc(&ptr,sizeof(T)*n));return ptr;}
using Perm=array<U,17>;
struct Data{U y[17],m[9][9],v[3][3],s[9],j[2][2],z[3],r[2][2];};
int iv[17],pw[17][9];
int det(const Data& g,int k,int row,int col){
 int w[8][8];
 for(int i=0;i<k;i++)for(int j=0;j<k;j++)w[i][j]=g.m[i+1==k?row:i+1][j+1==k?col:j+1];
 int d=1;
 for(int i=0;i<k;i++){
  int l=i;while(l<k&&w[l][i]==0)l++;if(l==k)return 0;
  if(l!=i){for(int j=i;j<k;j++)swap(w[i][j],w[l][j]);d=17-d;}
  d=d*w[i][i]%17;
  for(int a=i+1;a<k;a++){
   int f=17-w[a][i]*iv[w[i][i]]%17;
   for(int j=i+1;j<k;j++)w[a][j]=(w[a][j]+f*w[i][j])%17;
  }
 }
 return d;
}
Data make(Perm y){
 Data g{};
 for(int x=0;x<17;x++)g.y[x]=y[x];
 for(int a=1;a<=8;a++)for(int b=1;b<=8;b++){
  int z=0;for(int i=1;i<=16;i++)z+=pw[y[i]][a]*pw[i][b];g.m[a][b]=z%17;
 }
 for(int k=1;k<=8;k++)g.s[k]=det(g,k,k,k);
 assert(!g.s[1] && (!g.s[7])==(!g.s[8]));
 for(int i=0;i<2;i++)for(int j=0;j<2;j++){
  g.j[i][j]=det(g,3,i+3,j+3);
  g.r[i][j]=det(g,7,i+7,j+7);
 }
 for(int i=0;i<3;i++){
  g.z[i]=det(g,4,i+4,4);
  for(int j=0;j<3;j++)g.v[i][j]=det(g,6,i+6,j+6);
 }
 return g;
}
__constant__ int inv[17];
__device__ ll counts[3][7];
__device__ __forceinline__ int rem(int a){return int((unsigned)a%17u);}
__device__ __noinline__ int finish(const int*y,const int*b,int L,int M){
 int s[8]={},v[17]={};
 for(int i=1;i<17;i++){
  int u=rem(b[i]+i*L+y[i]*M);v[i]=u;
  int a=u;
  for(int j=2;j<=7;j++){a=rem(a*u);s[j]+=a;}
 }
 assert(!rem(s[2])&&!rem(s[3]));
 for(int j=4;j<=7;j++)if(rem(s[j]))return 0;
 int bins[17]={};
 for(int i=1;i<=16;i++)for(int j=0;j<i;j++){
  int h=v[i]+v[j];bins[rem(h)]++;bins[rem(h+289-(i-j)*(y[i]-y[j]))]--;
 }
 for(int i=1;i<17;i++)if((bins[i]-bins[0])%17)return 1;
 printf("hit 0001%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d 00%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d%02d\n",
 y[2],y[3],y[4],y[5],y[6],y[7],y[8],y[9],y[10],y[11],y[12],y[13],y[14],y[15],y[16],v[1],v[2],v[3],v[4],v[5],v[6],v[7],v[8],v[9],v[10],v[11],v[12],v[13],v[14],v[15],v[16]);
 return 2;
}
__device__ __noinline__ void linear(const int*y,int A,int B,int C,int D,int E,int F,int forced,int *n){
 int b[17]={},l=0,m=0,h=0;
 for(int i=1;i<17;i++){
  int j=y[i],q=rem(i*j+i*i*(E+i*(C+i*A))+j*j*(F+j*(D+j*B)));
  b[i]=q;l+=q*i;m+=q*j;h+=q*q;
 }
 l=rem(l);m=rem(m);h=rem(h*8);
 if(forced>=0){h=rem(h+289-m*forced);m=0;}
 if(!l&&!m&&h)return;
 int L0=l?rem(h*inv[l]):0,M0=forced>=0?forced:(m&&!l?rem(h*inv[m]):0);
 int X=l?rem((17-m)*inv[l]):1,Y=l&&forced<0;
 int reps=(!l&&!m&&forced<0)?17:1;
 int len=l&&forced>=0?1:17;
 n[3]+=reps*len;
 for(int k=0;k<reps;k++){
  int a0=0,a1=0,a2=0,a3=0;
  for(int i=1;i<=16;i++){
   int v=rem(b[i]+L0*i+(M0+k)*y[i]),w=rem(X*i+Y*y[i]);
   a0+=v*v*v;a1+=v*v*w;a2+=v*w*w;a3+=w*w*w;
  }
  a0=rem(a0);a1=rem(3*a1);a2=rem(3*a2);a3=rem(a3);
  for(int t=0;t<len;t++){
   if(rem(a0+t*(a1+t*(a2+t*a3))))continue;
   n[4]++;
   int z=finish(y,b,rem(L0+X*t),rem(M0+k+Y*t));
   n[5]+=z>0;n[6]+=z==2;
  }
 }
}
template<int kind>
__global__ void search(const Data *in){
 __shared__ Data g;
 __shared__ int y[17];
 int t=threadIdx.x;
 if(t<sizeof(Data))((U*)&g)[t]=((const U*)&in[blockIdx.x])[t];
 if(t<17)y[t]=in[blockIdx.x].y[t];
 __syncthreads();
 int A=1+t%16,B=kind==2?1+t/16:0;
 int a=g.m[1][2],b=g.m[2][1],n[7]={};
 int xx=rem(9*A*A),yy=rem(9*B*B),wrap=rem(9*(xx*xx+yy*yy));
 if(kind==2 && rem(xx*yy*g.s[8]+wrap*g.s[7]))return;
 for(int C=0;C<=16;C++)for(int D=kind==0?0:kind==1?t/16+1:0;D<17;D+=kind==2?1:17){
   if(rem(D*(g.j[0][0]*C+g.j[0][1]*A)+B*(g.j[1][0]*C+g.j[1][1]*A)))continue;
   int X=rem(A*C),Y=rem(B*D);
   if(kind==2 && rem(Y*(g.r[0][0]*X+g.r[0][1]*xx)+yy*(g.r[1][0]*X+g.r[1][1]*xx)+wrap*g.s[6]))continue;
   if(kind==1 && rem(9*D*D*(g.v[0][1]*X+g.v[0][2]*xx)+wrap*g.s[5]))continue;
   n[0]++;
   int f0=kind==0?t/16+1:0;
   for(int F=f0;F<17;F+=kind==0?17:1){
    int forced=-1;
    if(kind==1){
      int h=rem(13*C*D*g.z[0]+16*A*(9*F*F*g.z[0]+D*F*g.z[1]+9*D*D*g.z[2]));
      int l=rem(A*D*g.z[0]);if(!l&&h)continue;
      if(l)forced=rem(h*inv[l]);
    }
    int alpha=rem(F*b+D*g.m[3][1]+B*g.m[4][1]);
    int h=rem(a*b+2*alpha*(C*g.m[1][3]+A*g.m[1][4]));
    int z=rem(2*alpha*a);
    if(!z&&h)continue;
    for(int E=z?rem((17-h)*inv[z]):0;E<17;E+=z?17:1){
     n[1]++;
     if(kind==2){
       int I=rem(A*E+9*C*C),J=rem(B*F+9*D*D);
       int w=wrap*g.s[5]+inv[13]*A*B*g.s[6];
       w+=J*(g.v[0][0]*I+g.v[0][1]*X+g.v[0][2]*xx);
       w+=Y*(g.v[1][0]*I+g.v[1][1]*X+g.v[1][2]*xx);
       w+=yy*(g.v[2][0]*I+g.v[2][1]*X+g.v[2][2]*xx);
       if(rem(w))continue;
     }
     n[2]++;
     linear(y,A,B,C,D,E,F,forced,n);
    }
   }
 }
 for(int i=0;i<7;i++)if(n[i])atomicAdd(&counts[kind][i],(ll)n[i]);
}
int main(int argc,char**argv){
 int first=argc>1?atoi(argv[1]):0;
 int lim=argc>2?atoi(argv[2]):2045910;
 assert(first>=0&&first<lim&&lim<=2045910);
 for(int i=0;i<17;i++){
  pw[i][0]=1;
  for(int j=1;j<17;j++){if(i*j%17==1)iv[i]=j;if(j<=8)pw[i][j]=pw[i][j-1]*i%17;}
 }
 OK(cudaMemcpyToSymbol(inv,iv,sizeof(iv)));
 FILE*f=fopen("q.dat","rb");assert(f);
 int batch=2048;
 Data* ds=alloc<Data>(batch*2);ll jobs[3]={}; auto tm=chrono::steady_clock::now();
 fseek(f,17L*first,SEEK_SET);
 for(int s=first;s<lim;s+=batch){
  vector<Data> v[3];
  int n=min(batch,lim-s);
  for(int i=0;i<n;i++){
   Perm y,r;
   size_t nread=fread(y.data(),1,17,f);assert(nread==17);
   if(is_sorted(y.begin(),y.end()))continue;
   assert(y[0]==0&&y[1]==1);
   Data g=make(y);bool a=!g.s[4]&&!g.s[5],b=!g.s[6]&&!g.s[7];assert(a||b);
   if(a)v[2].push_back(g);
   if(b){
    for(int j=0;j<17;j++)r[y[j]]=j;
    Data z=make(r);
    for(int k=a?0:1;k<=1;k++){v[k].push_back(g);v[k].push_back(z);}
   }
  }
  for(int k=0;k<3;k++)if(!v[k].empty()){
   int N=(int)v[k].size();jobs[k]+=N;
   OK(cudaMemcpy(ds,v[k].data(),N*sizeof(Data),cudaMemcpyHostToDevice));
   if(k==0)search<0><<<N,256>>>(ds);
   if(k==1)search<1><<<N,256>>>(ds);
   if(k==2)search<2><<<N,256>>>(ds);
   OK(cudaGetLastError());OK(cudaDeviceSynchronize());
  }
  if((s+n)%65536==2048||s+n==lim||s==batch){
   ll h[3][7];OK(cudaMemcpyFromSymbol(h,counts,sizeof(h)));
   fprintf(stderr,"%d/%d %.2fs T1 %llu %llu %llu T2 %llu %llu %llu\n",s+n,lim,chrono::duration<double>(chrono::steady_clock::now()-tm).count(),h[0][5],h[1][5],h[2][5],h[0][6],h[1][6],h[2][6]);fflush(stderr);
  }
 }
 if(lim==2045910)assert(fgetc(f)==EOF);fclose(f);
 ll h[3][7];OK(cudaMemcpyFromSymbol(h,counts,sizeof(h)));
 for(int k=0;k<3;k++){
  printf("%d %llu",k+2,jobs[k]);for(ll x:h[k])printf(" %llu",x);puts("");
 }
 return 0;
}
