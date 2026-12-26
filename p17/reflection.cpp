#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <vector>
#include <numeric>
using namespace std;
using ll=long long;
template<int p> struct Scan{
 static const int m=(p-1)/2;
 using P=array<int,p>;
 using Half=array<int,m>;
 P inv{},sq{};
 vector<Half> diags;
 int d[p][p];
 ll total[10]{}, perm=0,eligible=0,reps=0,next=0;
 static int mod(int a){return (a%p+p)%p;}
 set<P> orbit(P s){
    set<P> O; P t=s,r{};
    for(int k=0;k<2;k++){
      for(int a=1;a<p;a++){
        for(int i=1;i<p;i++)r[i]=t[a*i%p]*inv[t[a]]%p;
        O.insert(r);
      }
      for(int j=0;j<p;j++)t[s[j]]=j;
    }
    return O;
 }
 bool second(const P&b, int sign){
    int c[p]{};
    for(int i=1;i<p;i++)for(int j=0;j<i;j++){
       int z=b[i]+b[j];c[z%p]++;c[(z+p-sign*d[i][j])%p]--;
    }
    for(int i=1;i<p;i++)if((c[i]-c[0])%p)return false;
    return true;
 }
 // Check the trace of RH. Even diagonals are constant or of type 2.
 bool opposite(const Half& b, const P&u,P&z){
   int sign=sq[mod(b[0]-u[1])];int mask=0;
   for(int j=1;j<=m;j++){
     int t=mod(b[j-1]-u[j]);
     if(sq[t]!=sign||(t!=0 && (mask&(1<<t))))return false;
     mask|=1<<t;
     z[j]=z[p-j]=t;
   }
   return true;
 }
 // t_k in the integral group ring by matrix multiplication.
 int check(const P&s,const P&b){
   int h[p][p],choose[p][p]={};
   ll a[p][p][p]={},next[p][p][p];
   for(int i=0;i<p;i++){
      choose[i][0]=1;
      for(int j=1;j<=i;j++)choose[i][j]=choose[i-1][j]+choose[i-1][j-1];
      for(int j=0;j<p;j++){
        h[i][j]=mod(b[j]+(i-j)*s[j]);
        a[i][j][h[i][j]]=1;
      }
   }
   for(int k=1;k<=m;k++){
     ll c[p]={};
     for(int i=0;i<p;i++)for(int j=0;j<p;j++)c[j]+=a[i][i][j];
     for(int j=0;j<p-1;j++){
        ll x=0;
        for(int i=j;i<p-1;i++)x+=(c[i]-c[p-1])*choose[i][j];
        for(int l=j;l<k*m;l+=p-1){
          if(x%p)return k-1;
          x/=p;
        }
     }
     if(k==m)break;
     for(auto &row:next)for(auto &entry:row)fill_n(entry,p,0);
     for(int i=0;i<p;i++)for(int j=0;j<p;j++)for(int k0=0;k0<p;k0++)
       for(int r=0;r<p;r++)next[i][k0][(r+h[j][k0])%p]+=a[i][j][r];
     for(int i=0;i<p;i++)for(int j=0;j<p;j++)for(int r=0;r<p;r++)a[i][j][r]=next[i][j][r];
   }
   return m;
 }
 // Work with a scalar and inversion representative for each odd permutation.
 void visit(const P&s,ll wt){
   P u{},z{},b{};
   for(int i=1;i<p;i++){
      u[i]=2*i*s[i]%p;
      for(int j=0;j<i;j++)d[i][j]=mod((i-j)*(s[i]-s[j]));
   }
   total[0]+=wt*diags.size();
   for(const auto&v:diags){
     if(!opposite(v,u,z))continue;
     total[1]+=wt;
     for(int i=1;i<=m;i++)b[i]=b[p-i]=v[i-1];
     if(!second(b,1)||!second(z,-1))continue;
     total[2]+=wt;
     bool cliff=true;
     for(int i=1;i<p;i++)if(s[i]!=i||b[i]!=b[1]*i*i%p)cliff=false;
     int k=check(s,b);
     assert(k>=2);
     if(cliff)assert(k==m);
     for(int j=3;j<=k;j++)total[j]+=wt;
     if(!cliff){
       if(k==m){cout<<"Exotic p="<<p<<" sigma";for(int a:s)cout<<" "<<a;cout<<" b";for(int a:b)cout<<" "<<a;cout<<" wt "<<wt<<endl;}
     }
   }
 }
 void run(){
   for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
   for(int i=1;i<p;i++)sq[i]=-1;
   for(int i=1;i<p;i++)sq[i*i%p]=1;
   diags.push_back({});
   for(int sign:{1,-1}){
     Half v;int k=0;
     for(int i=1;i<p;i++)if(sq[i]==sign)v[k++]=i;
     assert(k==m);do{diags.push_back(v);}while(next_permutation(v.begin(),v.end()));
   }
   P s{};Half a;iota(a.begin(),a.end(),1);
   do{
     for(int mask=0;mask<(1<<(m-1));mask++){
       int delta=0;
       for(int j=1;j<=m;j++){
         int t=a[j-1]; if((mask<<1)>>(j-1)&1)t=p-t;
         s[j]=t;s[p-j]=p-t;delta+=j*t;
       }
       assert(s[1]==1);
       perm+=p-1;
       if(delta%p)continue;
       eligible+=p-1;
       auto O=orbit(s);
       if(*O.begin()!=s)continue;
       reps++;ll wt=O.size()*(p-1);next+=wt;
       visit(s,wt);
     }
   }while(next_permutation(a.begin()+1,a.end()));
   assert(next==eligible);
   cout<<"p "<<p<<" odd "<<perm<<" eligible "<<eligible<<" representatives "<<reps<<" diagonals "<<diags.size()<<endl;
   for(int j=0;j<=m;j++)cout<<"step "<<j<<" "<<total[j]<<endl;
   cout<<"clifford "<<p*(p-1)<<" exotic "<<total[m]-p*(p-1)<<endl;
   assert(total[m]>=p*(p-1));
 }
};
int main(){
 Scan<5>().run();Scan<7>().run();Scan<11>().run();Scan<13>().run();Scan<17>().run();
}
