// Independent scalar audit of cubic.cu on the sample list.
// g++ -O3 -std=c++17 direct.cpp -o direct && ./direct <sample.in
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
using Row=std::array<int,17>;
using Counts=std::array<std::uint64_t,13>;
int powers[17][8];
bool full_minor(const Row& y, int n){
 int a[6][6]={},s=0;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   for(int x=0;x<17;x++)a[i][j]+=powers[y[x]][i+1]*powers[x][j+1];
   a[i][j]%=17;
 }
 int perm[6];std::iota(perm,perm+n,0);
 do{
   int term=1;
   for(int i=0;i<n;i++){
     term=term*a[i][perm[i]]%17;
     for(int j=0;j<i;j++)if(perm[j]>perm[i])term=-term;
   }
   s+=term;
 }while(std::next_permutation(perm,perm+n));
 return s%17!=0;
}
bool bins(const Row& b,const Row& y,const Row& tau,int L,int M){
 int z[17]={};
 for(int i=0;i<17;i++)for(int j=i+1;j<17;j++){
   z[(b[i]+b[j])%17]++;
   // Compute the two cross-edges directly, with both column phases.
   z[(i*y[j]+j*y[i]+tau[i]+tau[j]+L*(i+j)+M*(y[i]+y[j]))%17]--;
 }
 for(int k=1;k<17;k++)if((z[k]-z[0])%17)return false;
 return true;
}
void search(const Row& y,int kind,int B,Counts &num){
 ++num[1];
 int xy2=0,x2y=0;
 for(int i=0;i<17;i++){xy2+=i*y[i]*y[i];x2y+=i*i*y[i];}
 xy2%=17;x2y%=17;
 const int d0=kind==1?1:0,d1=(kind==0||kind==3)?0:16;
 for(int A=1;A<17;A++)for(int C=0;C<17;C++)for(int D=d0;D<=d1;D++){
   Row tau;
   int sx=0,sy=0;
   for(int i=0;i<17;i++){
     int j=y[i];
     tau[i]=(kind==3?A*i*i*i*i+B*i*i*i+C*i*i:A*i*i*i+B*j*j*j+C*i*i+D*j*j)%17;
     sx+=i*tau[i];sy+=j*tau[i];
   }
   // Linear phases contribute zero since sum x^2=sum y^2=sum xy=0.
   if((2*sx*sy+x2y*xy2)%17)continue;
   ++num[2];
   for(int L=0;L<17;L++)for(int M=0;M<17;M++){
     Row b;
     int s=0;
     for(int i=0;i<17;i++){
       int t=(i*y[i]+tau[i]+L*i+M*y[i])%17;
       b[i]=t;s+=t*t;
     }
     if(s%17)continue;
     ++num[3];
     int k;
     for(k=3;k<=7;k++){
       int sum=0;for(int t:b)sum+=powers[t][k];
       if(sum%17)break;
       if(k==3)++num[4];
     }
     if(k<8)continue;
     ++num[5];
     if(bins(b,y,tau,L,M)){
       // No sample tuple should survive e_2. Never print a zero in
       // the later columns for an untested survivor.
       std::cerr<<"Unexpected e2 survivor at "<<A<<" "<<B<<" "<<C<<" "<<D<<" "<<L<<" "<<M<<"\n";
       std::exit(2);
     }
   }
 }
}
int main(){
 for(int i=0;i<17;i++){
   powers[i][0]=1;
   for(int k=1;k<8;k++)powers[i][k]=powers[i][k-1]*i%17;
 }
 Counts num[4]={}; Row y;
 int count=0;
 while(std::cin>>y[0]){
   for(int i=1;i<17;i++)if(!(std::cin>>y[i]))return 1;
   Row v;v.fill(-1);
   for(int i=0;i<17;i++){
     if(y[i]<0||y[i]>16||v[y[i]]!=-1)return 1;
     v[y[i]]=i;
   }
   ++count;
   if(std::is_sorted(y.begin(),y.end()))continue;
   if(y[0]||y[1]!=1||full_minor(y,1))return 1;
   bool low=!full_minor(y,2)&&!full_minor(y,3)&&!full_minor(y,4);
   bool d6=full_minor(y,6);
   if(d6&&!low)return 1;
   if(low){search(y,0,0,num[0]);search(v,0,0,num[0]);}
   if(low)for(int B=0;B<17;B++){search(y,3,B,num[3]);search(v,3,B,num[3]);}
   if(!d6){
     search(y,1,0,num[1]);search(v,1,0,num[1]);
     if(!full_minor(y,3))for(int B=1;B<=16;B++)search(y,2,B,num[2]);
   }
 }
 if(!std::cin.eof()||!count)return 1;
 for(int i=0;i<3;i++){
   std::cout<<i;
   for(int j=1;j<13;j++)std::cout<<' '<<num[i][j];
   std::cout<<'\n';
 }
 std::cout<<num[3][1]/17;
 for(int i=2;i<=6;i++)std::cout<<' '<<num[3][i];
 std::cout<<'\n';
}
