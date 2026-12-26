#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <vector>

#ifdef __AVX512VBMI__
#include <immintrin.h>
#endif

using namespace std;
constexpr int p=13;
using V=array<int,p>;
int inv[p],xp[p][p];
int mod(int x){return (x%13+13)%13;}
int det(int a[6][6],int d,int i=-1,int j=-1){
 int mat[6][6]={},n=0;
 for(int k=1;k<=d;k++)if(k!=i){int m=0;for(int l=1;l<=d;l++)if(l!=j)mat[n][m++]=a[k][l];n++;}
 int s=1;
 for(int k=0;k<n;k++){
  int r=k;while(r<n&&!mat[r][k])r++;if(r==n)return 0;
  if(r!=k){s=p-s;swap(mat[r],mat[k]);}
  s=s*mat[k][k]%p;
  for(r=k+1;r<n;r++){
   int c=(p-mat[r][k])*inv[mat[k][k]]%p;
   for(int l=k+1;l<n;l++)mat[r][l]=(mat[r][l]+c*mat[k][l])%p;
  }
 }
 return s;
}
// Each vector holds the 13 values of a function and three padding zeros.
// Entries of an unreduced sum are at most 5*12=60.
#ifdef __AVX512VBMI__
using vec=__m128i;
__m512i cubics;
vec load(const unsigned char* b){return _mm_loadu_si128((const vec*)b);}
void store(unsigned char* b,vec v){_mm_storeu_si128((vec*)b,v);}
vec add(vec a,vec b){return _mm_add_epi8(a,b);}
bool cube_zero(vec v){
  vec b=_mm512_castsi512_si128(_mm512_permutexvar_epi8(_mm512_castsi128_si512(v),cubics));
  vec m=_mm_sad_epu8(b,_mm_setzero_si128());
  return (_mm_extract_epi16(m,0)+_mm_extract_epi16(m,4))%13==0;
}
#else
using vec=array<unsigned char,16>;
vec load(const unsigned char* b){vec v;memcpy(v.data(),b,16);return v;}
void store(unsigned char* b,vec v){memcpy(b,v.data(),16);}
vec add(vec a,vec b){for(int i=0;i<16;i++)a[i]+=b[i];return a;}
bool cube_zero(vec v){
  int m=0;
  for(int j=1;j<=12;j++)m+=int(v[j])*v[j]*v[j];
  return m%13==0;
}
#endif
vec tableX[6][2197],tableU[2][2197];
struct Rep{V s;int w;string name;};
struct Census{
 V s;int n;string name;
 int M[6][13]={}, xy[13]={}, A,B,D;
 // equations d=0,...,5: const + sum(c_j u_j)+c_7 u_6² =0
 int C[6][8][6]={},K[6][6][6]={};
 int T[6][8],x[6],u[7],Dij[p][p];
 vec base0,base1,base2;
 long long finalc=0,ct=0,et=0,tri=0;
 int wt=0;
 // Rows 2..5 are bordered determinants. Row 1 is the cubic test,
 // row 0 is half the second power sum of the diagonal exponents.
 // C[d][i][j] multiplies u_i X_j. K[d][i][j] multiplies X_i X_j.
 // u_0 = X_0 = 1 and u_7 = u_6^2.
 void prepare(){
  for(int i=1;i<=5;i++)for(int j=1;j<=11;j++)for(int k=1;k<p;k++)M[i][j]=(M[i][j]+xp[s[k]][i]*xp[k][j])%p;
  int b[6][6]={};
  for(int d=1;d<=5;d++)for(int j=1;j<=5;j++)b[d][j]=M[d][j];
  A=M[1][2],B=M[2][1],D=M[2][2]*7%p;
  for(int j=1;j<=11;j++)for(int i=1;i<p;i++)xy[j]=(xy[j]+i*s[i]*xp[i][j])%p;
  for(int d=2;d<=5;d++){
   int md=det(b,d);
   C[d][7][0]=6*md%p;
   for(int i=1;i<=5;i++)C[d][i][i]=md;
   for(int i=1;i<=d;i++)for(int j=1;j<=d;j++){
    int adj=det(b,d,j,i)*((i+j)%2?12:1)%p;
    for(int k=1;k<=6;k++)C[d][k][i]=mod(C[d][k][i]-adj*M[j][k]);
    for(int k=1;k<=5;k++)K[d][i][k]=mod(K[d][i][k]+adj*M[j][12-k]);
   }
  }
  C[1][0][0]=7*A*B%p;
  C[0][0][0]=D;C[0][7][0]=6;
  for(int i=1;i<=6;i++){
   C[0][i][0]=xy[i];
   C[1][i][1]=M[1][i];
   if(i<=5){C[0][i][i]=1;C[0][0][i]=mod(-xy[12-i]);K[1][1][i]=mod(-M[1][12-i]);}
  }
  for(int i=0;i<p;i++)for(int j=0;j<i;j++)Dij[i][j]=mod((j-i)*(s[i]-s[j]));
 }
 // Rewrite in powers of (w-1), modulo 13^3.
 static bool height(int k,int *cnt){
   int v[13]={};
   for(int i=11;i>=0;i--){
      for(int l=11;l>=1;l--)v[l]=(v[l]+v[l-1])%2197;
      v[0]=(v[0]+cnt[i]-cnt[12])%2197;
   }
   for(int j=0;j<12;j++){
     int r=v[j];for(int i=j;i<6*k;i+=12){if(r%13)return false;r/=13;}
   }
   return true;
 }
 // Count weighted walks by endpoint and exponent.
 bool high(int *b){
  int h[13][13],a[13][13][13]={},q[13][13][13];
  for(int i=0;i<13;i++)for(int j=0;j<13;j++)h[i][j]=mod(b[j]+(i-j)*s[j]),a[i][j][h[i][j]]=1;
  for(int k=2;k<=6;k++){
   memset(q,0,sizeof q);
   for(int i=0;i<13;i++)for(int j=0;j<13;j++)for(int l=0;l<13;l++)for(int t=0;t<13;t++)
     q[i][l][(t+h[j][l])%13]+=a[i][j][t];
   int cnt[13]={};for(int i=0;i<13;i++)for(int j=0;j<13;j++)cnt[j]+=q[i][i][j];
   if(!height(k,cnt))return false;
   memcpy(a,q,sizeof q);
  }
  return true;
 }
 __attribute__((noinline)) void check(vec v){
  unsigned char ci[16];store(ci,v);
  int b[13]={},t=0,r=0;
  for(int j=1;j<13;j++)b[j]=ci[j]%13,t+=xp[b[j]][4],r+=xp[b[j]][5];
  if(t%13||r%13)return;
  ct++;
  int cnt[13]={};
  for(int i=1;i<13;i++)for(int j=0;j<i;j++){
     int b0=b[i]+b[j]; cnt[b0%13]++;cnt[(b0+Dij[i][j])%13]--;
  }
  for(int i=1;i<13;i++)if((cnt[i]-cnt[0])%13)return;
  et++;if(!high(b))return;
  finalc++;
  if(n!=0) {
   #pragma omp critical
   {cout<<"EXOTIC "<<n<<" "<<wt<<": "; for(int i:s)cout<<i<<" ";cout<<" b:";for(int i:b)cout<<" "<<i;cout<<endl;}
  }
 }
 inline void finish(){
   tri++;
   vec v=add(base2,tableU[0][u[1]+13*u[2]+169*u[3]]);
   if(!cube_zero(v))return;
   check(v);
 }
 // Given u_(d+2),...,u_6, solve for u_(d+1). A zero equation
 // has all 13 solutions. A nonzero constant has none.
 template<int d> inline void solve(){
   int* tt=T[d]; int a=tt[d+1],b=tt[0]+tt[7]*u[6]*u[6];
   for(int i=d+2;i<=6;i++)b+=tt[i]*u[i];
   if constexpr(d==0)base2=add(base1,tableU[1][u[4]+13*u[5]+169*u[6]]);
   if(a){
     u[d+1]=b*inv[a]*12%13;
     if constexpr(d==0)finish();else solve<d-1>();
   }else if(b%13==0){
     for(u[d+1]=0;u[d+1]<13;u[d+1]++){
       if constexpr(d==0)finish();else solve<d-1>();
     }
   }
 }
 void run(const Rep&r,int idx){
   n=idx;s=r.s;name=r.name;wt=r.w;
   if(name[0]=='-'&&name[1]=='b')for(int i=0;i<13;i++)s[r.s[i]]=i;
   prepare();
   unsigned char diag[16]={};
   for(int i=1;i<13;i++)diag[i]=i*s[i]%13;
   base0=load(diag);x[0]=1;
   // Iterate over X_1,...,X_5 as a triple followed by a pair.
   for(int l=0;l<2197;l++){
     x[1]=l%13;x[2]=l/13%13;x[3]=l/169;if(!x[1]&&A*B)continue;
     int E[6][8]={};
     for(int d=0;d<=5;d++){
       for(int j=0;j<=7;j++)for(int i=0;i<=3;i++)E[d][j]+=C[d][j][i]*x[i];
       for(int i=1;i<=3;i++)for(int k=1;k<=3;k++)E[d][0]+=K[d][i][k]*x[i]*x[k];
     }
     vec temp=add(base0,tableX[0][l]);
     for(int h=0;h<169;h++){
      x[4]=h%13;x[5]=h/13;
      for(int d=0;d<=5;d++){
        for(int j=d+1;j<=7;j++)T[d][j]=(E[d][j]+C[d][j][4]*x[4]+C[d][j][5]*x[5])%13;
        int b=E[d][0]+C[d][0][4]*x[4]+C[d][0][5]*x[5];
        for(int i=4;i<=5;i++){
          int z=0;
          for(int k=1;k<=3;k++)z+=(K[d][i][k]+K[d][k][i])*x[k];
          for(int k=4;k<=5;k++)z+=K[d][i][k]*x[k];
          b+=z*x[i];
        }
        T[d][0]=b%13;
      }
      base1=add(temp,tableX[1][h]);
      // Top equation is a square or a constant. Enumerate its
      // roots explicitly to avoid relying on that simplification.
      int a=T[5][7],b=T[5][6],c=T[5][0];
      for(u[6]=0;u[6]<13;u[6]++)
        if((a*u[6]*u[6]+b*u[6]+c)%13==0)solve<4>();
     }
   }
 }
};
void initialize(){
 for(int i=0;i<13;i++){xp[i][0]=1;for(int j=1;j<13;j++)xp[i][j]=i*xp[i][j-1]%13;inv[i]=xp[i][11];}
#ifdef __AVX512VBMI__
 unsigned char cs[64]={};for(int i=0;i<64;i++)cs[i]=xp[i%13][3];cubics=_mm512_loadu_si512(cs);
#endif
 for(int j=0;j<=1;j++)for(int l=0;l<2197;l++){
   unsigned char q[16]={},r[16]={};
   for(int i=1;i<13;i++){
    int u=0,v=0;
    for(int k=0;k<3;k++){
      int t=k==0?l%13:k==1?l/13%13:l/169;
      u+=t*xp[i][1+3*j+k];v+=t*xp[i][11-3*j-k];
    }
    q[i]=u%13;r[i]=mod(-v);
   }
   tableU[j][l]=load(q);tableX[j][l]=load(r);
 }
}
#ifndef TESTING
int main(int argc,char**argv){
 initialize();
 vector<Rep> reps;Rep rep;
 while(cin>>rep.s[0]){for(int j=1;j<p;j++)cin>>rep.s[j];cin>>rep.w>>rep.name;reps.push_back(rep);}
 assert(reps.size()==10026);
 // The direct enumeration handles the other 18 orbits.
 const set<int> direct={0,2,3,14,15,1631,4535,4740,9971,
                        438,519,555,667,2345,4799,5122,7896,9218};
 int lo=argc>1?stoi(argv[1]):0,hi=argc>2?stoi(argv[2]):10026;
 assert(lo>=0 && lo<hi && hi<=10026);
 #pragma omp parallel for schedule(dynamic)
 for(int i=lo;i<hi;i++){
   if(direct.count(i))continue;
   Census c;
   c.run(reps[i],i);
   #pragma omp critical
   {cout<<i<<" "<<c.wt<<" "<<c.tri<<" "<<c.ct<<" "<<c.et<<" "<<c.finalc<<endl;}
 }
 return 0;
}
#endif
