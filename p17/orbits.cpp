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
typedef long long L;
int main(int argc,char**argv){
 assert(argc==2); int p=atoi(argv[1]);assert(p==5||p==7||p==11||p==13||p==17);int A=p*(p-1);
 using bins=array<L,19>;
 vector<bins> b(1<<p); b[0][0]=1;
 L n0=0,ni=0;
 // k=0 counts permutations, k=1 involutions, by mixed moment.
 for(int k=0;k<2;k++){
 for(int m=1;m<(1<<p);m++){
  b[m].fill(0);
  int i=__builtin_ctz(m);
  int u=m^(1<<i);
  for(int s=m;s;s&=s-1){
    int j=__builtin_ctz(s);
    int c=k?(i==j?i*i:2*i*j):(__builtin_popcount(m)-1)*j;
    int mask=k?(u&~(1<<j)):(m^(1<<j));
    for(int q=0;q<p;q++)b[m][(q+c)%p]+=b[mask][q];
  }
 }
 if(k==0)n0=b.back()[0];else ni=b.back()[0];
 }
 cout<<"n0 "<<n0<<" invol "<<ni<<" double "<<n0/A<<endl;
 L ntrans=p*(p-1)*(p-1), nonswap=n0+ntrans, swap=A*(ni+p-1);
 // Match cycles of two nontranslation affine maps of order d.
 for(int d=2;d<p;d++)if((p-1)%d==0){
   int phi=0,a0=0;
   for(int a=2;a<p;a++){
     int e=1,t=a;
     while(t!=1){t=t*a%p;e++;}
     if(e==d){a0=a;phi++;}
   }
   int n=(p-1)/d;
   L all=1;for(int i=1;i<=n;i++)all*=d*i;
   vector<int> xs;
   int done=0;
   for(int i=1;i<p;i++)if(!(done>>i&1)){
     xs.push_back(i);int x=i;
     do{done|=1<<x;x=x*a0%p;}while(x!=i);
   }
   assert(xs.size()==n);
   b[0].fill(0);b[0][0]=1;
   for(int m=1;m<(1<<n);m++){
     b[m].fill(0);
     int i=xs[__builtin_popcount(m)-1];
     for(int s=m;s;s&=s-1){
      int t=__builtin_ctz(s), j=xs[t];
      for(int z=0;z<d;z++){
       for(int q=0;q<p;q++)b[m][(q+i*j*d)%p]+=b[m^(1<<t)][q];
       j=j*a0%p;
      }
     }
   }
   L zero=b[(1<<n)-1][0];
   L w=p*p*phi*(zero+(phi-1)*all);
   nonswap+=w;
   L roots=1;
   if(d%2==0){
      if(n%2)roots=0;
      else for(int i=n-1;i>0;i-=2)roots*=i*d;
   }
   else {L r0=1,r1=1;for(int z=2;z<=n;z++){L r=r1+(z-1)*d*r0;r0=r1;r1=r;}roots=r1;}
   swap+=A*p*phi*roots;
   cout<<"d "<<d<<" phi "<<phi<<" all "<<all<<" zero "<<zero<<" roots "<<roots<<" non "<<w<<" swap "<<A*p*phi*roots<<endl;
 }
 cout<<"non "<<nonswap<<" swap "<<swap<<" num "<<nonswap+swap<<" den "<<2*A*A<<" orbits "<<(nonswap+swap)/(2*A*A)<<" rem "<<(nonswap+swap)%(2*A*A)<<endl;
}
