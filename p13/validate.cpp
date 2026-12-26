#define TESTING
#include "triangular.cpp"
int main(){
 initialize();
 Rep r;int rows=0;mt19937 rnd(23156);
 int coranks[6]={};
 while(cin>>r.s[0]){for(int j=1;j<p;j++)cin>>r.s[j];cin>>r.w>>r.name;
   Census c;c.s=r.s;c.n=rows;c.prepare();
   int corank=r.name.back()-'0';
   assert(0<=corank && corank<=5);
   ++coranks[corank];
   if(c.n==0){
    for(int u=0;u<13;u++)for(int v=0;v<13;v++){
     unsigned char b[16]={};
     for(int i=0;i<13;i++)b[i]=(u*i+v*i*i)%13;
     c.check(load(b));
    }
    assert(c.finalc==169);cerr<<"affine count "<<c.finalc<<endl;
   }
   for(int tt=0;tt<2;tt++){
     int x[6],u[8];x[0]=1;u[0]=1;
     for(int k=1;k<=5;k++)x[k]=rnd()%13;
     for(int k=1;k<=6;k++)u[k]=rnd()%13;
     u[7]=u[6]*u[6]%13;
     int M[6][6]={},Q=0;
     for(int i=1;i<13;i++){
      int t=u[6]*xp[i][6];
      for(int k=1;k<=5;k++)t+=u[k]*xp[i][k]-x[k]*xp[i][12-k];
      t=mod(t);
      Q+=xp[(t+i*c.s[i])%13][2];
      M[0][0]+=7*t*t;
      for(int j=1;j<=5;j++){
       M[0][j]+=t*xp[i][j];
       M[j][0]+=t*xp[c.s[i]][j];
       for(int k=1;k<=5;k++)M[j][k]+=xp[c.s[i]][j]*xp[i][k];
      }
     }
     for(auto&row:M)for(auto&j:row)j%=13;
     for(int j=0;j<=5;j++){
       int z=0;for(int i=0;i<=7;i++)for(int k=0;k<=5;k++)z+=c.C[j][i][k]*x[k]*u[i];
       for(int i=1;i<=5;i++)for(int k=1;k<=5;k++)z+=c.K[j][i][k]*x[i]*x[k];
       if(j==0){assert(z%13==7*Q%13);continue;}
       if(j==1){assert(z%13==(M[0][1]*M[1][0]+7*c.A*c.B)%13); continue;}
       int perm[6]={0,1,2,3,4,5},D=0;
       do{
        int q=1;for(int a=0;a<=j;a++){q=q*M[a][perm[a]]%13;for(int b=0;b<a;b++)if(perm[b]>perm[a])q=-q;}D+=q;
       }while(next_permutation(perm,perm+j+1));
       assert(z%13==mod(D));
       if(j==5){
         // As a polynomial in u[6], the top border is a square
         // times a scalar, a constant, or identically zero.
         int a=c.C[j][7][0],linear=0;
         for(int k=0;k<=5;k++)linear+=c.C[j][6][k]*x[k];
         int constant=mod(z-a*u[7]-linear*u[6]);
         if(corank==0){
           assert(a && mod(linear*linear-4*a*constant)==0);
         }else{
           assert(!a && !mod(linear));
           if(corank>1)assert(!constant);
         }
       }
     }
   }
   rows++;
 }
 const int expected[6]={9000,995,25,5,0,1};
 assert(equal(coranks,coranks+6,expected));
 cerr<<"B5 corank counts and sampled top equations checked"<<endl;
 cerr<<"direct determinant expansion checked for two random phases each of "<<rows<<" classes"<<endl;
}
