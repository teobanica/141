#include <cstdlib>
#include <string>
#include <cstdio>
#include <array>
#include <map>
#include <set>
#include <algorithm>
#include <cassert>
using namespace std;
constexpr int p=13;
using V=array<int,p>;
V s,diag,occ;
int C[p][p], dd[p][p];
// The trace is computed by counting walks modulo 13, with integer counts.
bool high(int k){
 int cur[p][p],nxt[p][p];
 int cnt[p]={};
 for(int h=0;h<p;h++){
  for(int j=0;j<p;j++)for(int l=0;l<p;l++)cur[j][l]=dd[h][j]==l;
  for(int r=2;r<k;r++){
   for(int a=0;a<p;a++)for(int l=0;l<p;l++){
    int z=0;for(int b=0;b<p;b++)z+=cur[b][(l+p-dd[b][a])%p];
    nxt[a][l]=z;
   }
   for(int a=0;a<p;a++)for(int l=0;l<p;l++)cur[a][l]=nxt[a][l];
  }
  for(int j=0;j<p;j++)for(int l=0;l<p;l++)cnt[(l+dd[j][h])%p]+=cur[j][l];
 }
 for(int a=0;a<p-1;a++){
  long long v=0;for(int l=a;l<p-1;l++)v+=1LL*C[l][a]*(cnt[l]-cnt[p-1]);
  for(int i=a;i<k*6;i+=12){if(v%13)return false;v/=13;}
 }return true;
}

#include <iostream>
using std::cout;
using L=long long;
constexpr int R=9;
int id[R];V perms[R];int D[R][13][13],A[R],B[R],T[R],wts[R];
int kind=0;
long long results[R][4][7]={};
void testHigh(int u){
 s=perms[u];auto &r=results[u][kind];
 for(int i=0;i<p;i++)for(int j=0;j<p;j++)dd[i][j]=(diag[j]+(p+i-j)*s[j])%p;
 for(int k=3;k<=6;k++){
  if(!high(k))return;
  r[k]++;
 }
 bool cliff=true;for(int i=0;i<p;i++)if(s[i]!=i||(i>=3&&(diag[i]-3*diag[i-1]+3*diag[i-2]-diag[i-3])%p))cliff=false;
 if(!cliff){printf("EXOTIC sigma:");for(auto z:s)printf(" %d",z);printf(" diagonal:");for(auto z:diag)printf(" %d",z);puts("");fflush(stdout);}
}
// Each exponent count is <= 78. Packing each in one byte allows
// the whole negative histogram to be accumulated with no carries.
using H=unsigned __int128;
H tab[52];
int pos[13];
__attribute__((noinline)) void second(int u){
 H k=0;
 for(int i=1;i<13;i++){
  int *d=D[u][i]; H *a=tab+diag[i];
  for(int j=0;j<i;j++)k+=a[diag[j]+d[j]];
 }
 int diff=pos[0]-int(k&255);k>>=8;
 for(int i=1;i<13;i++){
  if((pos[i]-int(k&255)-diff)%13)return;
  k>>=8;
 }
 results[u][kind][2]++;
 testHigh(u);
}
template<int u> inline void test(int x){
 if constexpr(u<9){
  auto &z=perms[u];
  int y=0;for(int i=1;i<=12;i++)y+=z[i]*diag[i];
  if((2*(x-A[u])*(y-B[u])+A[u]*B[u])%13==0){results[u][kind][1]++;second(u);}
  test<u+1>(x);
 }
}
long long tested=0;
__attribute__((noinline)) void runD(int x){tested++;test<0>(x%13);}
template<int i> void assignD(int mask,int x){
 if constexpr(i==13){runD(x);}
 else{
  int m=mask;
  while(m){
   int v=__builtin_ctz(m);m&=m-1;
   diag[i]=v;occ[v]--;assignD<i+1>(mask^(int(occ[v]==0)<<v),x+i*v);occ[v]++;
  }
 }
}
void prepare(){
 for(int i=0;i<p;i++){
  pos[i]=0;for(int a=0;a<13;a++)pos[i]+=occ[a]*(occ[(i+13-a)%13]-((2*a)%13==i));
  pos[i]/=2;
 }
}
int main(int argc,char**argv){
 assert(argc==2);
 int group=atoi(argv[1]);assert(group==0||group==1);
 int ids[2][R]={{0,2,3,14,15,1631,4535,4740,9971},
                {438,519,555,667,2345,4799,5122,7896,9218}};
 for(int n=0;n<10026;n++){
  V a;int w;string name;
  for(int &x:a)cin>>x;
  cin>>w>>name;assert(cin);
  for(int u=0;u<R;u++)if(ids[group][u]==n){
   id[u]=n;perms[u]=a;wts[u]=w;
   for(int i=1;i<p;i++){
    A[u]=(A[u]+i*i*a[i])%p;
    B[u]=(B[u]+i*a[i]*a[i])%p;
   }
  }
 }
 for(int i=0;i<52;i++)tab[i]=H(1)<<(8*(i%13));
 for(int i=0;i<p;i++){C[i][0]=1;for(int j=1;j<=i;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];}
 for(int u=0;u<R;u++){
  s=perms[u];for(int i=1;i<p;i++)for(int j=0;j<i;j++)D[u][i][j]=(p-(i-j)*(s[i]+p-s[j])%p)%p;
 }
 // Types 0 and 1 already have the first entry fixed at zero.
 // In types 2 and 3 allow all orderings, before centering.
 occ[0]=13;prepare();runD(0);
 kind=1;occ.fill(1);prepare();assignD<1>((1<<13)-2,0);
 for(int t=1;t<=2;t++)for(int sign=1;sign<=2;sign++){
  kind=4-t;occ.fill(0);occ[0]=13-t*6;int mask=1;for(int i=1;i<=6;i++){occ[i*i*sign%p]=t;mask|=1<<(i*i*sign%p);}
  prepare();assignD<0>(mask,0);
 }
 assert(tested==676067041);
 for(int u=0;u<R;u++){
  long long sums[7]={};
  for(int j=0;j<4;j++)for(int k=1;k<=6;k++)sums[k]+=results[u][j][k];
  cout<<id[u]<<" "<<wts[u]<<" "<<tested<<" "<<sums[1]<<" "<<sums[2]<<" "<<sums[6]<<endl;
 }
 return 0;
}
