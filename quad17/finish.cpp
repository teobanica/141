// g++ -O3 -std=c++17 finish.cpp -o finish && ./finish < reps.txt
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <cstring>
using namespace std;
using P=array<int,17>;using I=int64_t;
int inv[17],powr[17][17],bin[17][17];
bool nonsing(P r,int k){
 int a[8][8]={};
 for(int i=0;i<17;i++)for(int x=1;x<=k;x++)for(int y=1;y<=k;y++)
 a[x][y]=(a[x][y]+powr[r[i]][x]*powr[i][y])%17;
 for(int j=1;j<=k;j++){
   int t=j;while(t<=k&&!a[t][j])t++;
   if(t>k)return false;
   swap(a[t],a[j]);for(int i=j+1;i<=k;i++){
    int c=(17-a[i][j])*inv[a[j][j]]%17;
    for(int l=j;l<=k;l++)a[i][l]=(a[i][l]+c*a[j][l])%17;
   }
 }
 return true;
}
int orbit(P r){
 P s=r;sort(s.begin(),s.end());for(int i=0;i<17;i++)assert(s[i]==i);
 assert(r[0]==0&&r[1]==1);
 int st=0;s=r;
 for(int flip=0;flip<2;flip++){
 for(int b=0;b<17;b++)for(int a=1;a<17;a++){
   int h=inv[(17+s[(b+a)%17]-s[b])%17];
   P v;for(int i=0;i<17;i++)v[i]=(17+s[(b+a*i)%17]-s[b])*h%17;
   assert(!(v<r));st+=v==r;
 }
 for(int i=0;i<17;i++)s[r[i]]=i;
 }
 assert(st&&544%st==0);return 544/st;
}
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
int main(){
 for(int i=0;i<17;i++){
  powr[i][0]=bin[i][0]=1;
  for(int j=1;j<17;j++){powr[i][j]=powr[i][j-1]*i%17;if(i*j%17==1)inv[i]=j;}
  for(int j=1;j<=i;j++)bin[i][j]=bin[i-1][j-1]+bin[i-1][j];
 }
 I lo,hi,tot,f45,pass,n;
 cin>>lo>>hi>>tot>>f45>>pass>>n;assert(lo==0&&hi==6435&&tot==76922108913LL);
 P prev={};I cover=0,c[3]={},w[3]={},hits[3][9]={};
 for(int z=0;z<n;z++){
  string line;cin>>line;assert(line.size()==17);P r;
  for(int i=0;i<17;i++)r[i]=line[i]<'a'?line[i]-'0':line[i]-'a'+10;
  assert(prev<r);prev=r;
  int wt=orbit(r);cover+=wt;
  int mask=0;for(int k=1;k<=7;k++)if(nonsing(r,k))mask|=1<<(k-1);
  assert(!(mask&25)&&(!(mask&6)||!(mask&96)));
  int type=mask&6?1:(mask&96?2:0);
  c[type]++;w[type]+=wt;
  if(z==0){assert(wt==1&&type==0&&line=="0123456789abcdefg");continue;}
  for(int A=0;A<17;A++)for(int B=0;B<17;B++){
   if(type&&A*B%17!=(type==1?8:10))continue;
   P d;int s=0,l=0,m=0;
   for(int i=0;i<17;i++){int j=r[i];d[i]=(i*j+A*i*i+B*j*j)%17;
     s+=d[i]*d[i];l+=2*i*d[i];m+=2*j*d[i];}
   hits[type][0]+=289;
   s%=17;l%=17;m%=17;
   if(!l&&!m&&s)continue;
   for(int L=0;L<17;L++){
    int t=(s+L*l)%17;if(!m&&t)continue;
    for(int M=m?(17-t)*inv[m]%17:0;M<17;M+=m?17:1){
     P b;for(int i=0;i<17;i++)b[i]=(d[i]+L*i+M*r[i])%17;
     if(!first(b))continue;
     hits[type][1]++;
     if(!second(r,b))continue;
     int u=walks(r,b);for(int k=2;k<=u;k++)hits[type][k]++;
     if(u==8)cout<<"EXOTIC "<<line<<" "<<A<<" "<<B<<" "<<L<<" "<<M<<"\n";
    }
   }
  }
 }
 string extra;assert(!(cin>>extra));assert(cover==pass);
 cout<<"coverage "<<cover<<" / "<<pass<<"\n";
 for(int i=0;i<3;i++){cout<<"class "<<i<<" orbits "<<c[i]<<" weight "<<w[i]<<" tuples";
  for(auto x:hits[i])cout<<" "<<x;
  cout<<"\n";}
}
