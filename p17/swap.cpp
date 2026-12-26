#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <cstring>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>

using namespace std;
using ll=long long;
constexpr int p=17;
using V=array<int,p>;
int inv[p]={},choose0[17][17]={};int md(int x){return (x%p+p)%p;}
int dot(const V&a,const V&b){int q=0;for(int i=0;i<17;i++)q+=a[i]*b[i];return md(q);}
V mul(V a,const V&b){for(int i=0;i<17;i++)a[i]=md(a[i]*b[i]);return a;}
V add(V a,const V&b,int c=1){for(int i=0;i<17;i++)a[i]=md(a[i]+c*b[i]);return a;}
using V8=array<int,8>;
V8 ps[5040];
void init(){
 for(int i=1;i<17;i++)for(int j=1;j<17;j++)if(i*j%p==1)inv[i]=j;
 V8 v;for(int i=1;i<=8;i++)v[i-1]=i*i%p;
 sort(v.begin(),v.end());assert(v[0]==1);int h=0;
 do{ps[h]=v;h++;}while(next_permutation(v.begin()+1,v.end()));assert(h==5040);
 for(int i=0;i<17;i++){choose0[i][0]=1;for(int j=1;j<=i;j++)choose0[i][j]=choose0[i-1][j]+choose0[i-1][j-1];}
}
struct Equation{V form;int rhs;};
ll tested=0,passed=0,hit=0,checks=0,et=0,tr[9]={},sol=0;
struct Search{
 V s,x[8],t,b; int A,k,w,n,idx,D[17][17],free0[17],nf;
 int pairs[8][2];
 vector<Equation> eq;
 void cons(V v,int val){eq.push_back({v,md(val)});}
 // Necessary linear equations for an invariant diagonal.
 void constraints(int q){
  eq.clear();
  cons(x[1],A*(1+q));
  if(A)cons(add(t,x[2],2*q),2*q*dot(x[2],t));
  bool prev=false;
  for(int r=2;r<=7;r++){
   int m[8][8]={},piv[8]={};
   for(int i=1;i<=r;i++){
    V u;for(int z=0;z<17;z++)u[z]=x[i][s[z]];
    for(int j=1;j<=r;j++)m[i][j]=dot(u,x[j]);
   }
   int rank=0;
   for(int j=1;j<=r;j++){
    if(prev&&j==r)break;
    int a=rank+1;while(a<=r&&m[a][j]==0)a++;if(a>r)continue;
    rank++;swap(m[rank],m[a]);piv[rank]=j;int f=inv[m[rank][j]];
    for(int l=1;l<=r;l++)m[rank][l]=md(m[rank][l]*f);
    for(int i=1;i<=r;i++)if(i!=rank){
     f=m[i][j];for(int l=1;l<=r;l++)m[i][l]=md(m[i][l]-f*m[rank][l]);
    }
   }
   if(rank==r-1){
    int a=r;for(int j=1;j<r;j++)a+=j-piv[j];
    V v=x[a];for(int j=1;j<r;j++)v=add(v,x[piv[j]],-m[j][a]);
    cons(v,dot(v,t));
   }
   prev=prev?m[r][r]!=0:rank==r;
  }
 }
 bool high(int k2){
  int h[17][17];for(int i=0;i<17;i++)for(int j=0;j<17;j++)h[i][j]=md(b[j]+(i-j)*s[j]);
  ll c[17]={};int f[17][17],g[17][17];
  for(int i=0;i<17;i++){
   memset(f,0,sizeof f);
   for(int j=0;j<17;j++)f[j][h[i][j]]=1;
   for(int r=2;r<k2;r++){
    memset(g,0,sizeof g);
    for(int j=0;j<17;j++)for(int l=0;l<17;l++)for(int u=0;u<17;u++)
     g[j][(u+h[l][j])%17]+=f[l][u];
    memcpy(f,g,sizeof g);
   }
   for(int j=0;j<17;j++)for(int u=0;u<17;u++)c[(u+h[j][i])%17]+=f[j][u];
  }
  for(int j=0;j<16;j++){
   ll z=0;for(int i=j;i<16;i++)z+=ll(choose0[i][j])*(c[i]-c[16]);
   for(int d=j;d<8*k2;d+=16){if(z%17)return false;z/=17;}
  }return true;
 }
 __attribute__((noinline)) void check(){
  checks++;
  int c[17]={};
  for(int i=1;i<17;i++)for(int j=0;j<i;j++){
   int a=b[i]+b[j];c[a%17]++;c[(a+D[i][j])%17]--;
  }
  for(int i=1;i<17;i++)if((c[i]-c[0])%17)return;
  et++;for(int j=3;j<=8;j++){if(!high(j))return;tr[j]++;}
  sol++;
  // At p=17 the only survivors in this list are the affine reflection
  // with a centered diagonal c(x-9)^2. Check this directly.
  for(int x0=0;x0<17;x0++){
    assert(s[x0]==md(1-x0));
    assert(b[x0]==md(b[10]*(x0-9)*(x0-9)));
  }

  cout<<"HIT "<<idx<<" sigma ";for(int z:s)cout<<z<<" ";cout<<" b ";for(int z:b)cout<<z<<" ";cout<<endl;
 }
 // Eliminate the common scale. There are 7! projective orderings.
 void process(int length){
  tested++;
  V8 v[8];int rank=0;int piv[8];
  V8 u[9];for(int j=0;j<(int)eq.size();j++)for(int i=0;i<8;i++){
   u[j][i]=eq[j].form[pairs[i][0]];if(length==2)u[j][i]=md(u[j][i]+eq[j].form[pairs[i][1]]);
  }
  for(int j=eq[0].rhs?1:0;j<(int)eq.size();j++){
   V8 f;int r=eq[j].rhs*inv[eq[0].rhs]%17;
   for(int i=0;i<8;i++)f[i]=md(u[j][i]-u[j][7]-r*(u[0][i]-u[0][7]));
   for(int l=0;l<rank;l++){
    int z=f[piv[l]];
    for(int i=0;i<8;i++)f[i]=md(f[i]-v[l][i]*z);
   }
   int i=0;while(i<8&&!f[i])i++;if(i==8)continue;piv[rank]=i;
   int h=inv[f[i]];for(auto&z:f)z=md(z*h);v[rank++]=f;
  }
  for(int h=0;h<5040;h++){
    bool accept=true;
    for(int j=0;j<rank;j++){
      int dot0=0;
      for(int i=0;i<8;i++)dot0+=v[j][i]*ps[h][i];
      if(dot0%17){accept=false;break;}
    }
    if(!accept)continue;
    hit++;
    int d=0;for(int i=0;i<8;i++)d+=ps[h][i]*u[0][i];
    int a=eq[0].rhs*inv[d%17]%17;if(!a&&eq[0].rhs)continue;
    for(int g=a?a:1;g<=(a?a:16);g++){
     b={};for(int i=0;i<8;i++){int q=ps[h][i]*g%17;b[pairs[i][0]]=q;if(length==2)b[pairs[i][1]]=q;}
     check();
    }
  }
 }
 // Pair up the remaining fixed points in type 2.
 void assign(int m,int j){
  if(!m){assert(j==8);process(2);return;}
  int a=__builtin_ctz(m);m^=1<<a;
  pairs[j][0]=a;
  for(int n=m;n;n&=n-1){int h=__builtin_ctz(n);pairs[j][1]=h;assign(m^(1<<h),j+1);}
 }
 void run(int num){
  idx=num;nf=0;int m=0,nt=0;
  for(int i=0;i<17;i++){
   x[0][i]=1;for(int j=1;j<=7;j++)x[j][i]=i*x[j-1][i]%17;
   if(s[i]==i){free0[nf++]=i;m|=1<<i;}
   for(int j=0;j<i;j++)D[i][j]=md(-(i-j)*(s[i]-s[j]));
  }
  t=mul(s,x[1]);A=dot(x[2],s);
  if(!A){b={};check();}
  for(int q:{5,12}){
   if(q==12&&!A)continue;
   constraints(q);
   // Reorder only after forming all equations in their natural order.
   for(int j=0;j<(int)eq.size();j++)if(eq[j].rhs){swap(eq[0],eq[j]);break;}
   nt=0;for(int i=0;i<17;i++)if(i<s[i]){pairs[nt][0]=i;pairs[nt++][1]=s[i];}
   for(int i=0;i<nf;i++)assign(m^(1<<free0[i]),nt);
   if(nf>=8)for(int z=0;z<(1<<nf);z++)if(__builtin_popcount(z)==8){
    int j=0;for(int u=z;u;u&=u-1)pairs[j++][0]=free0[__builtin_ctz(u)];
    process(1);
   }
  }
 }
};
int main(){
 init();int i=0;Search r;
 while(cin>>r.k>>r.w){for(int &z:r.s)cin>>z;assert(cin);r.run(i++);}
 cerr<<i<<" "<<tested<<" "<<hit<<" "<<checks<<" "<<et<<" "<<sol;
 for(int k=3;k<=8;k++)cerr<<" "<<tr[k];
 cerr<<endl;
 return 0;
}
