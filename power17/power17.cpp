// Complete test for power permutations with arbitrary phases at p=17.
// C++17. Optional OpenMP and AVX512BW. Keep assertions enabled.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <cstdio>
#include <cstring>
#include <numeric>
#include <random>
#if defined(__AVX512BW__) && !defined(PORTABLE)
#include <immintrin.h>
#define VECTORS 1
#endif
using namespace std;
using halfrow=array<unsigned char,8>;
using fullrow=array<unsigned char,17>;
using ll=long long;
constexpr int p=17;
int xp[17][32],chi[17],fac[17],inv[17],x[2][8],basis[17][17][17];
inline int mod(int a){return (a%17+17)%17;}
// Lexicographic successor on eight entries, including multisets.
// Leave the last ordering unchanged on exit.
static bool advance8(halfrow &v){
 int i=6; while(i>=0 && v[i]>=v[i+1])--i;
 if(i<0)return false;
 int j=7;while(v[j]<=v[i])--j;swap(v[i],v[j]);
 for(int l=i+1,r=7;l<r;l++,r--)swap(v[l],v[r]);
 return true;
}
struct Split{
 int type,c;
 halfrow left,right;
 int stabilizer=0;
};
struct Counter{
 ll pairs=0,filters=0,five=0,bins=0,total=0;
 Counter& operator+=(const Counter& a){
  pairs+=a.pairs;filters+=a.filters;five+=a.five;bins+=a.bins;total+=a.total;return *this;
 }
};
struct Moments{
 // sums of j^i times tau, tau^2/2 and tau^3/6
 unsigned char u,w,v,l,h,x,a3;
 unsigned char b2,bd,bv,bl,c0,c1,j,k,m,n;
 halfrow values;
};
struct alignas(64) Block{
 uint16_t u[32],w[32],v[32],l[32],h[32],x[32],a3[32];
 void set(int r,const Moments& b){u[r]=b.u;w[r]=b.w;v[r]=b.v;l[r]=b.l;h[r]=b.h;x[r]=b.x;a3[r]=b.a3;}
};
using splitkey=array<unsigned char,17>;
template<int d> struct Engine{
 static constexpr int D=d+1;
 static constexpr int t=(d==7);
 int delta[17][17],s[17];
 vector<Split> tasks;
 static splitkey transform(const Split& z,int a){
  splitkey key;
  int f=xp[a][D];key[0]=z.c*f%17;
  for(int i=0;i<8;i++) {
   key[1+i]=(chi[a]==1?z.left[i]:z.right[i])*f%17;
   key[9+i]=(chi[a]==1?z.right[i]:z.left[i])*f%17;
  }
  sort(key.begin()+1,key.begin()+9);sort(key.begin()+9,key.end());
  return key;
 }
 void subsets(Split z,int* freq,int y,int used){
  if(y==17){
   if(used!=8)return;
   auto key=transform(z,1);
   for(int a=2;a<17;a++){
    auto k=transform(z,a);if(k<key)return;
    if(k==key&&chi[a]==1)z.stabilizer|=1<<a;
   }
   tasks.push_back(z);
   return;
  }
  int consumed=0;for(int j=0;j<y;j++)consumed+=freq[j];
  for(int n=0;n<=freq[y];n++){
   int r=consumed-used;
   if(used+n>8||r+freq[y]-n>8)continue;
   assert(used>=0&&r>=0);
   for(int k=used;k<used+n;k++)z.left.at(k)=y;
   for(int k=r;k<r+freq[y]-n;k++)z.right.at(k)=y;
   subsets(z,freq,y+1,used+n);
  }
 }
 void setup(){
  for(int i=0;i<17;i++)s[i]=xp[i][d];
  for(int i=0;i<17;i++)for(int j=0;j<i;j++)delta[i][j]=mod((i-j)*(s[i]-s[j]));
  for(int typ=0;typ<4;typ++)for(int eps:{1,16}){
   if(typ<2&&eps!=1)continue;
   int freq[17]={};
   if(typ==0)freq[0]=17;
   if(typ==1)for(int& f:freq)f=1;
   if(typ>=2){
    freq[0]=typ==2?1:9;
    for(int j=1;j<17;j++)if(chi[j]==eps)freq[j]=typ==2?2:1;
   }
   for(int c=0;c<17;c++)if(freq[c]&&(typ!=1||c==0)){
    freq[c]--;subsets(Split{typ,c,{},{}},freq,0,0);freq[c]++;
   }
  }
 }
 // Lexicographic reduction within the stabilizer of the split.
 static bool least(const halfrow& a,int mask){
  while(mask){
   int g=__builtin_ctz((unsigned int)mask);mask&=mask-1;
   for(int i=0;i<8;i++){
    int t=a[basis[g][i][0]]*xp[g][D]%17;
    if(t!=a[i]){if(t<a[i])return false;break;}
   }
  }
  return true;
 }
 int tab[2][8][17][18];
 void prep(){
  for(int side=0;side<2;side++)for(int i=0;i<8;i++)for(int b=0;b<17;b++){
   int j=x[side][i],y=xp[j][d],t=mod(b-j*y),q=t*t*9%17,c=t*t*t*3%17;
   int a[18]={j*t,y*t,j*j*t,y*y*t,j*y*t,j*y*y*t,j*q,xp[j][3]*t,
      j*j*q,y*q,y*y*q,j*y*q,c,j*c,j*j*y*t,xp[y][3]*t,xp[j*y%17][2]*t,xp[j][8]*t};
   for(int k=0;k<18;k++)tab[side][i][b][k]=a[k]%17;
  }
 }
 inline int record(const halfrow& a,int side,Moments& out)const{
  int t[18]={};
  for(int i=0;i<8;i++)for(int k=0;k<18;k++)t[k]+=tab[side][i][a[i]][k];
  out={};out.u=t[1]%17;out.w=t[2]%17;out.v=t[3]%17;
  out.l=t[4]%17;out.h=t[5]%17;out.x=t[6]%17;out.a3=t[7]%17;
  out.b2=t[8]%17;out.bd=t[9]%17;out.bv=t[10]%17;out.bl=t[11]%17;
  out.c0=t[12]%17;out.c1=t[13]%17;out.j=t[14]%17;out.k=t[15]%17;
  out.m=t[16]%17;out.n=t[17]%17;out.values=a;return t[0]%17;
 }
 static int fourth(const Moments&a,const Moments&b){
  int u=a.u+b.u,w=a.w+b.w,v=a.v+b.v,L=a.l+b.l,X=a.x+b.x;
  return 2*u*X+w*v+2*L*L+t*(9-18*L);
 }
 static int sixth(const Moments&a,const Moments&b){
  int u=a.u+b.u,w=a.w+b.w,v=a.v+b.v,L=a.l+b.l,h=a.h+b.h;
  return w*(u*h-L*v)+(d==5?-6*(a.a3+b.a3)*u:0)+t*(8*w*v+4);
 }
 static int fifth(const Moments&a,const Moments&b,int center){
  int u=a.u+b.u,w=a.w+b.w,v=a.v+b.v,L=a.l+b.l,h=a.h+b.h,X=a.x+b.x,A3=a.a3+b.a3;
  int B2=a.b2+b.b2,Bd=a.bd+b.bd,Bv=a.bv+b.bv,Bl=a.bl+b.bl,B0=t*9-L;
  int C0=a.c0+b.c0+3*xp[center][3],C1=a.c1+b.c1,J=a.j+b.j,K=a.k+b.k,M=a.m+b.m;
  return -6*(u*C1+X*Bd)+6*(L*C0+B0*Bl)-3*(w*Bv+v*B2)-A3*K+
           3*(M*(L+B0)-J*h)-3*t*(Bl+C0)+(d==5||d==13?a.n+b.n:0);
 }
 // Exact trace test in the group ring of the additive group.
 static bool height(int k,const ll* count){
  for(int i=0;i<16;i++){
   ll q=0,c=1;for(int j=i;j<16;j++){
    q+=c*(count[j]-count[16]);c=c*(j+1)/(j+1-i);
   }
   for(int a=i;a<8*k;a+=16){if(q%17)return false;q/=17;}
  }
  return true;
 }
 bool high(const fullrow& b)const{
  int H[17][17];ll A[17][17][17]={},B[17][17][17];
  for(int i=0;i<17;i++)for(int j=0;j<17;j++){H[i][j]=mod((i-j)*s[j]+b[j]);A[i][j][H[i][j]]=1;}
  for(int k=2;k<=8;k++){
   memset(B,0,sizeof B);
   for(int i=0;i<17;i++)for(int j=0;j<17;j++)for(int l=0;l<17;l++)for(int r=0;r<17;r++)
       B[i][l][(r+H[j][l])%17]+=A[i][j][r];
   ll cnt[17]={};for(int i=0;i<17;i++)for(int j=0;j<17;j++)cnt[j]+=B[i][i][j];
   if(!height(k,cnt))return false;
   memcpy(A,B,sizeof A);
  }
  return true;
 }
 __attribute__((noinline)) void bins(Counter& c,const Moments&a,const Moments&b,int center)const{
  fullrow row; row[0]=center;
  for(int i=0;i<8;i++){row[x[0][i]]=a.values[i];row[x[1][i]]=b.values[i];}
  int cnt[17]={};for(int i=1;i<17;i++)for(int j=0;j<i;j++){
   int q=row[i]+row[j]; cnt[q%17]++;cnt[(q+17-delta[i][j])%17]--;
  }
  for(int i=1;i<17;i++)if((cnt[i]-cnt[0])%17)return;
  c.bins++;if(!high(row))return;
  c.total++;
  #pragma omp critical
  {cerr<<"Finite order d="<<d<<" b=";for(int i:row)cerr<<i<<" ";cerr<<endl;}
 }
 inline void process(Counter& c,const Moments&a,const Moments&b,int center)const{
  c.filters++;
  if(fifth(a,b,center)%17)return;
  c.five++;
  bins(c,a,b,center);
 }
 Counter run(Split z)const{
  Counter c;
  vector<Moments> right[17];vector<Block> blocks[17];
  do{
   Moments b;int t=record(z.right,1,b);
   right[t].push_back(b);
  }while(advance8(z.right));
  for(int i=0;i<17;i++){
   blocks[i].resize(right[i].size()/32);
   for(size_t j=0;j<blocks[i].size()*32;j++)blocks[i][j/32].set(j%32,right[i][j]);
  }
  do{
   if(!least(z.left,z.stabilizer))continue;
   Moments a;int t=mod(-record(z.left,0,a));
   const Moments* r=right[t].data();size_t n=right[t].size(),k=0;c.pairs+=n;
#ifdef VECTORS
   for(const auto& b:blocks[t]){
    using T=__m512i;
    auto add=[](int a,const uint16_t* b){return _mm512_add_epi16(_mm512_set1_epi16(a),_mm512_load_si512(b));};
    auto plus=[](T a,T b){return _mm512_add_epi16(a,b);};
    auto sub=[](T a,T b){return _mm512_sub_epi16(a,b);};
    auto mul=[](T a,T b){return _mm512_mullo_epi16(a,b);};
    auto fixed=[](int a){return _mm512_set1_epi16(a);};
    auto rem=[](T s){
     // inverse of 17 modulo 2^16 is -3855.
     return _mm512_cmple_epu16_mask(_mm512_mullo_epi16(s,_mm512_set1_epi16(-3855)),_mm512_set1_epi16(3855));
    };
    T u=add(a.u,b.u),w=add(a.w,b.w),v=add(a.v,b.v),L=add(a.l,b.l),X=add(a.x,b.x);
    T wv=mul(w,v),z1=plus(mul(u,X),mul(L,L));
    T e2=plus(wv,plus(z1,z1));
    if constexpr(d==7)e2=plus(e2,sub(fixed(9+17*8),mul(fixed(18),L)));
    unsigned test=rem(e2);
    if(test){
     T h=add(a.h,b.h),den=plus(fixed(1360),sub(mul(u,h),mul(L,v)));
     den=plus(_mm512_and_si512(den,fixed(255)),_mm512_srli_epi16(den,8));
     T e3=mul(w,den);
     if constexpr(d==7)e3=plus(e3,plus(_mm512_slli_epi16(wv,3),fixed(4)));
     if constexpr(d==5)e3=plus(e3,sub(fixed(17*370),mul(fixed(6),mul(add(a.a3,b.a3),u))));
     test&=rem(e3);
     while(test){
       int j=__builtin_ctz(test);test&=test-1;
       assert(fourth(a,r[k+j])%17==0&&sixth(a,r[k+j])%17==0);
       process(c,a,r[k+j],z.c);
     }
    }
    k+=32;
   }
#endif
   for(;k<n;k++)if(fourth(a,r[k])%17==0&&sixth(a,r[k])%17==0)process(c,a,r[k],z.c);
  }while(advance8(z.left));
  return c;
 }
 void execute(int sample){
  setup();prep();
  Counter tot[4];
  int ntasks=tasks.size();
  if(sample>0){mt19937 g(237);shuffle(tasks.begin(),tasks.end(),g);ntasks=min(sample,ntasks);}
  #pragma omp parallel for schedule(dynamic)
  for(int i=0;i<ntasks;i++){
   Counter z=run(tasks[i]);
   #pragma omp critical
   {tot[tasks[i].type]+=z;}
  }
  for(int i=0;i<4;i++)printf("%d %d %lld %lld %lld %lld %lld\n",d,i,tot[i].pairs,tot[i].filters,tot[i].five,tot[i].bins,tot[i].total);
  fflush(stdout);
 }
};
int main(int argc,char**argv){
 for(int i=0;i<p;i++){
  xp[i][0]=1;for(int j=1;j<32;j++)xp[i][j]=xp[i][j-1]*i%17;
  chi[i]=xp[i][8];inv[i]=xp[i][15];
 }
 int n[2]={};for(int i=1;i<=16;i++){int side=chi[i]==1?0:1;x[side][n[side]++]=i;}
 for(int a=1;a<=16;a++)if(chi[a]==1)
  for(int i=0;i<8;i++)for(int k=0;k<8;k++)if(x[0][k]*a%17==x[0][i])basis[a][i][0]=k;
 int sample=argc>1?atoi(argv[1]):0;
 int only=argc>2?atoi(argv[2]):0;
 #define RUN(d) if(!only||only==d)Engine<d>().execute(sample)
 RUN(3);RUN(5);RUN(7);RUN(9);RUN(11);RUN(13);
 return 0;
}
