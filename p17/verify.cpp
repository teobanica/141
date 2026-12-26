#include <random>
#define main solve_main
#include "swap.cpp"
#undef main
int det(int m[8][8],int i,int r){
 int a[8][8]={};for(int j=i;j<=r;j++)for(int k=i;k<=r;k++)a[j][k]=m[j][k];
 int d=1;
 for(int k=i;k<=r;k++){
  int j=k;while(j<=r&&!a[j][k])j++;
  if(j>r)return 0;
  if(j>k){d=17-d;swap(a[j],a[k]);}
  d=d*a[k][k]%17;
  for(j=k+1;j<=r;j++){
   int c=a[j][k]*inv[a[k][k]]%17;
   for(int l=k+1;l<=r;l++)a[j][l]=md(a[j][l]-a[k][l]*c);
  }
 }
 return d;
}
int main(){
 init();int idx=0;ll ct=0,ct2=0,ct3=0,outer=0;Search r;mt19937 rng(17023);
 while(cin>>r.k>>r.w){for(int &z:r.s)cin>>z;idx++;
  for(int i=0;i<17;i++){r.x[0][i]=1;for(int j=1;j<=7;j++)r.x[j][i]=i*r.x[j-1][i]%17;assert(r.s[r.s[i]]==i);}
  r.t=mul(r.s,r.x[1]);r.A=dot(r.x[2],r.s);assert(dot(r.s,r.x[1])==0);
  int f=17-2*r.k;int match=1;for(int i=f;i>0;i-=2)match*=i;
  outer+=(r.A?2:1)*(match+choose0[f][8]);
  int m[8][8]={};
  for(int j=1;j<=7;j++)for(int k=1;k<=7;k++){
   for(int i=0;i<17;i++)m[j][k]=(m[j][k]+r.x[j][i]*r.x[k][r.s[i]])%17;
  }
  for(int q:{5,12}){
   r.constraints(q);int pos=r.A?2:1;
   vector<int> d;
   for(int k=2;k<=7;k++){
    bool seq=k>2&&det(m,1,k-1);
    bool corank=false;
    if(!det(m,1,k)){
      for(int l=1;l<=k;l++){
       int z[8][8];memcpy(z,m,sizeof z);z[l][l]=md(z[l][l]+1);if(det(z,1,k)){corank=true;break;}
      }
    }
    if(seq||corank)d.push_back(k);
   }
   assert((int)d.size()+pos==(int)r.eq.size());
   assert(r.eq[0].form==r.x[1]&&r.eq[0].rhs==md((1+q)*r.A));
   for(int it=0;it<2;it++){
    V b;for(int i=0;i<17;i++)if(i<=r.s[i])b[i]=b[r.s[i]]=rng()%17;
    auto tau=add(b,r.t,-1);
    for(int k=1;k<=7;k++)m[0][k]=m[k][0]=dot(tau,r.x[k]);
    m[0][0]=md(9*dot(r.t,r.t)-dot(r.t,b));
    if(r.A){
      m[0][1]=m[1][0]=md(q*r.A);
      assert((det(m,0,2)==0)==(dot(b,r.eq[1].form)==r.eq[1].rhs));ct2++;
      m[0][1]=m[1][0]=dot(tau,r.x[1]);
    }
    for(int l=0;l<(int)d.size();l++){
      int k=d[l];int z=det(m,0,k),c=det(m,1,k-1);
      if(c)z=md(z*c-det(m,0,k-1)*det(m,1,k));
      if((z==0)!=(dot(b,r.eq[l+pos].form)==r.eq[l+pos].rhs)){cerr<<idx<<" k="<<k<<" A="<<r.A<<" c="<<c<<" det="<<z<<endl;abort();}ct++;
    }
   }
  }
 }
 cout<<idx<<" reps, "<<outer<<" groups, "<<ct2<<" J2 tests, "<<ct<<" higher tests\n";
}
