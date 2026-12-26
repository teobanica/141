// Exact supersingular census. Compile with g++ -O3 -std=c++17 newton3.cpp.
// Inputs fixed to 5,7,11. Assertions are part of the test.
#include <array>
#include <vector>
#include <set>
#include <map>
#include <cassert>
#include <iostream>
#include <algorithm>
using namespace std;
using ll=long long;
template<int p> struct Count{
 static constexpr int m=(p-1)/2;
 using V=array<int,p>;
 struct Phase{array<unsigned char,p> d; unsigned char x;};
 vector<Phase> list[4];
 int fact(int x){return x<2?1:x*fact(x-1);}
 void phases(){
  V b={};list[0].push_back({});
  for(int i=0;i<p;i++)b[i]=i;
  add(1,b,true);
  for(int c:{1,-1}){
   vector<int> t;
   for(int i=1;i<p;i++){
    int x=1;for(int j=0;j<m;j++)x=x*i%p;
    if((x+p-c)%p==0)t.push_back(i);
   }
   assert(t.size()==m);
   b.fill(0);int n=0;for(auto i:t){b[++n]=i;b[++n]=i;}
   add(2,b,false);
   b.fill(0);n=0;for(auto i:t)b[++n]=i;
   add(3,b,false);
  }
  assert(list[1].size()==fact(p-1));
  assert(list[2].size()==2*fact(p)/(1<<m));
  assert(list[3].size()==2*fact(p)/fact(m+1));
 }
 void add(int k,V b,bool fix){
  sort(b.begin(),b.end());
  do{
   Phase a{};int sum=0;
   for(int i=0;i<p;i++){a.d[i]=(b[i]+p-b[0])%p;sum+=i*a.d[i];}
   a.x=sum%p;list[k].push_back(a);
  }while(next_permutation(b.begin()+int(fix),b.end()));
 }
 int dot(const V &a,const Phase&b){
  int x=0;for(int i=1;i<p;i++)x+=a[i]*b.d[i];return x%p;
 }
 int C[p][p]={};
 bool height(int k,const int *c){
  for(int a=0;a<p-1;a++){
   int v=0;for(int i=a;i<p-1;i++)v+=C[i][a]*(c[i]-c[p-1]);
   for(int i=a;i<k*m;i+=p-1){if(v%p)return false;v/=p;}
  }return true;
 }
 // Trace of H^k as closed walks, in Z[z]/(z^p-1), k=3,4,5
 bool high(int k,const V&s,const Phase&a){
  int h[p][p];
  for(int i=0;i<p;i++)for(int j=0;j<p;j++)
    h[i][j]=(a.d[j]+(p+i-j)*s[j])%p;
  int c[p]={};
  for(int i=0;i<p;i++)for(int j=0;j<p;j++)for(int l=0;l<p;l++){
    int x=h[i][j]+h[j][l];
    if(k==3)c[(x+h[l][i])%p]++;
    else for(int u=0;u<p;u++){
      int y=x+h[l][u];
      if(k==4)c[(y+h[u][i])%p]++;
      else for(int v=0;v<p;v++)c[(y+h[u][v]+h[v][i])%p]++;
    }
  }
  return height(k,c);
 }
 set<V> orbit(const V&s){
   set<V> o;V t=s,z;
   for(int k=0;k<2;k++){
    for(int b=0;b<p;b++)for(int a=1;a<p;a++){
      int r=1;while((p+t[(a+b)%p]-t[b])*r%p!=1)r++;
      for(int i=0;i<p;i++)z[i]=(p+t[(i*a+b)%p]-t[b])*r%p;
      o.insert(z);
    }
    for(int i=0;i<p;i++)t[s[i]]=i;
   }return o;
 }
 ll count[4][7]={};
 void run(){
  for(int i=0;i<p;i++){C[i][0]=1;for(int j=1;j<=i;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];}
  phases();
  V s;for(int i=0;i<p;i++)s[i]=i;
  set<V> seen;
  int reps=0,passing=0;
  do{
    int d=0;for(int i=0;i<p;i++)d+=i*s[i];
    if(d%p||seen.count(s))continue;
    auto o=orbit(s);seen.insert(o.begin(),o.end());
    ll wt=o.size()*p*(p-1);
    int A=0,B=0,D[p][p]={};
    for(int i=0;i<p;i++){
     A+=i*i*s[i];B+=i*s[i]*s[i];
     for(int j=0;j<i;j++)D[i][j]=(p-(i-j)*(s[i]+p-s[j])%p)%p;
    }
    A%=p;B%=p;
    ll here[4]={};reps++;
    for(int kind=0;kind<4;kind++){
     count[kind][0]+=list[kind].size()*wt;
     for(const auto&a:list[kind]){
      if((2*(int(a.x)-A)*(dot(s,a)-B)+A*B)%p)continue;
      count[kind][1]+=wt;
      int c[p]={};
      for(int i=1;i<p;i++)for(int j=0;j<i;j++){
       int t=a.d[i]+a.d[j];c[t%p]++;c[(t+D[i][j])%p]--;
      }
      bool ok=true;for(int i=1;i<p;i++)if((c[i]-c[0])%p){ok=false;break;}
      if(!ok)continue;
      count[kind][2]+=wt;
      for(int k=3;k<=m;k++){
        if(!high(k,s,a)){ok=false;break;}
        count[kind][k]+=wt;
      }
      if(ok)here[kind]++;
     }
    }
    if(here[0]+here[1]+here[2]+here[3]){
      passing++;cout<<"p="<<p<<" s";for(int i:s)cout<<" "<<i;
      cout<<" weight "<<wt<<" phases";for(auto z:here)cout<<" "<<z;cout<<endl;
    }
    if(reps%50==0)cerr<<"p="<<p<<" reps "<<reps<<endl;
  }while(next_permutation(s.begin()+2,s.end()));
  ll total=0;cout<<"p="<<p<<" reps "<<reps<<" eligible "<<seen.size()<<" passing "<<passing<<endl;
  for(int t=0;t<4;t++){
    cout<<"type "<<t;for(int i=0;i<=m;i++)cout<<" "<<count[t][i];
    cout<<endl;total+=count[t][m];
  }
  cout<<"supersingular "<<total<<" exotic "<<total-p*p*p*(p-1)<<endl;
  if(p==5)assert(total==500);
  if(p==7)assert(total==5586);
 }
};
int main(){Count<5>().run();Count<7>().run();Count<11>().run();}
