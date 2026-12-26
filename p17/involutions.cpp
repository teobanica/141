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
constexpr int p=17;using V=array<int,p>;
int inv[p]={},pairs[9][2];
V s; long long accepted[9]={}, total[9]={},orb[9]={};
// Choose the least s after normalizing a transposition to (0,1).
bool canon(int m,int&n){
 n=0;
 for(int k=0;k<m;k++){
  for(int z=0;z<2;z++){
   int a=pairs[k][z],c=pairs[k][1-z],b=(c-a+17)%p,r=inv[b];
   int i=2;
   for(;i<p;i++){
    int t=(s[(a+b*i)%p]+p-a)*r%p;
    if(t<s[i])return false;
    if(t>s[i])break;
   }
   if(i==p)n++;
  }
 }return true;
}
// Fix points or pair them, accumulating the sum of squared differences.
void solve(int mask,int k,int d){
 if(!mask){
  total[k]++;if(d%17)return;
  accepted[k]++;int n;
  if(!canon(k,n))return;
  orb[k]++;
  cout<<k<<" "<<272/n;for(int a:s)cout<<" "<<a;cout<<"\n";
  return;
 }
 int i=__builtin_ctz(mask);mask^=1<<i;s[i]=i;solve(mask,k,d);
 pairs[k][0]=i;
 for(int u=mask;u;u&=u-1){
  int j=__builtin_ctz(u);s[i]=j;s[j]=i;pairs[k][1]=j;
  solve(mask^(1<<j),k+1,d+(i-j)*(i-j));
 }
}
int main(){
 for(int i=1;i<17;i++)for(int j=1;j<17;j++)if(i*j%17==1)inv[i]=j;
 s[0]=1;s[1]=0;pairs[0][0]=0;pairs[0][1]=1;
 solve((1<<17)-4,1,1);
 for(int k=1;k<=8;k++)cerr<<k<<" "<<total[k]<<" "<<accepted[k]<<" "<<orb[k]<<"\n";
}
