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

using namespace std;
constexpr int p=13;
using V=array<int,p>;
int inv[p];
// Rank of the first d rows and columns over F_13.
int rankm(int M[6][6],int d){
 int a[6][6];memcpy(a,M,sizeof(a));int r=0;
 for(int i=1;i<=d;i++){
  int j=r+1;while(j<=d&&!a[j][i])j++;if(j>d)continue;
  swap(a[j],a[++r]);for(int k=r+1;k<=d;k++){
   int c=(p-a[k][i])*inv[a[r][i]]%p;
   for(int l=i;l<=d;l++)a[k][l]=(a[k][l]+c*a[r][l])%p;
  }
 }
 return r;
}
int main(){
 for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
 map<string,int> classes;
 V s; iota(s.begin(),s.end(),0);
 int eligible=0,reps=0;
 do{
   int d=0;for(int i=0;i<p;i++)d+=i*s[i];if(d%p)continue;
   eligible++; V t=s,z;
   set<V> o;
   // N(f(ax+b)) for f = s and f = inverse(s). Stop at a smaller representative.
   for(int k=0;k<2;k++){
    for(int b=0;b<p;b++)for(int a=1;a<p;a++){
      int r=inv[(p+t[(a+b)%p]-t[b])%p]; z[0]=0;z[1]=1;
      for(int i=2;i<p;i++){z[i]=(p+t[(i*a+b)%p]-t[b])*r%p;if(z[i]<s[i])goto skip; if(z[i]>s[i]){for(int j=i+1;j<p;j++)z[j]=(p+t[(j*a+b)%p]-t[b])*r%p;break;}}
      o.insert(z);
    }
    for(int i=0;i<p;i++)t[s[i]]=i;
   }
   { int M[6][6]={};
     for(int i=1;i<p;i++)for(int j=1,y=s[i];j<=5;j++,y=y*s[i]%p)for(int k=1,x=i;k<=5;k++,x=x*i%p)M[j][k]=(M[j][k]+x*y)%p;
     string t=(M[1][2]?"a":"-")+string(M[2][1]?"b":"-");
     for(int i=2;i<=5;i++)t+=char('0'+i-rankm(M,i));
     classes[t]++;for(int i:s)cout<<i<<" ";cout<<o.size()*p*(p-1)<<" "<<t<<'\n'; reps++;
   }
   skip:;
 }while(next_permutation(s.begin()+2,s.end()));
 assert(eligible==3071563 && reps==10026);
 cerr<<"eligible "<<eligible<<" reps "<<reps<<endl;
 for(auto [s,n]:classes)cerr<<s<<" "<<n<<endl;
}
