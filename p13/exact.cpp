#define TESTING
#include "triangular.cpp"
int main(){
 initialize();
 vector<Rep> reps;Rep r;
 while(cin>>r.s[0]){for(int j=1;j<p;j++)cin>>r.s[j];cin>>r.w>>r.name;reps.push_back(r);}
 mt19937 rnd(413);int count=0;
 for(int n=0;n<2000;n++){
   int idx=rnd()%reps.size();Census c;c.s=reps[idx].s;c.prepare();
   int x[6],u[8];x[0]=1;u[0]=1;
   for(int k=1;k<=5;k++)x[k]=rnd()%13;
   for(int k=1;k<=6;k++)u[k]=rnd()%13;
   u[7]=u[6]*u[6]%13;
   int t[13]={},h[13][13]={},l[13][13][13]={},nxt[13][13][13];
   for(int i=1;i<13;i++){
      t[i]=u[6]*xp[i][6];
      for(int k=1;k<=5;k++)t[i]+=u[k]*xp[i][k]-x[k]*xp[i][12-k];
      t[i]=mod(t[i]);
   }
   for(int i=0;i<13;i++)for(int j=0;j<13;j++)h[i][j]=mod(i*c.s[j]+t[j]),l[i][j][h[i][j]]=1;
   int e[7][13]={},tr[7][13]={};e[0][0]=1;
   int fact=1;
   for(int k=1;k<=6;k++){
     if(k!=1){
      memset(nxt,0,sizeof nxt);
      for(int i=0;i<13;i++)for(int j=0;j<13;j++)for(int m=0;m<13;m++)for(int a=0;a<13;a++)nxt[i][j][(a+h[m][j])%13]+=l[i][m][a];
      memcpy(l,nxt,sizeof l);
     }
     for(int i=0;i<13;i++)for(int j=0;j<13;j++)tr[k][j]+=l[i][i][j];
     int iv=1;while(iv*k%169!=1)iv++;
     for(int r=1;r<=k;r++)for(int i=0;i<13;i++)for(int j=0;j<13;j++)e[k][(i+j)%13]=(e[k][(i+j)%13]+(r%2?1:-1)*tr[r][i]*e[k-r][j])%169;
     for(int &a:e[k])a=a*iv%169;
     if(k==1)continue;
     int d=k-1;fact=fact*d%13;
     int vf[12]={};
     for(int i=11;i>=0;i--){
      for(int j=11;j>=1;j--)vf[j]=(vf[j]+vf[j-1])%169;
      vf[0]=(vf[0]+e[k][i]-e[k][12])%169;
     }
     int v=99,w=0;
     for(int i=0;i<12;i++)if(vf[i]){
       bool q=vf[i]%13==0;
       if(v>i+12*q){v=i+12*q;w=mod(q?-vf[i]/13:vf[i]);}
     }
     int z=0;for(int i=0;i<=7;i++)for(int j=0;j<=5;j++)z+=c.C[d][i][j]*x[j]*u[i];
     for(int i=1;i<=5;i++)for(int j=1;j<=5;j++)z+=c.K[d][i][j]*x[i]*x[j];
     int goal=d*(d+1)/2+2;
     assert(v>=goal);
     int multiple=1;for(int i=1;i<=d;i++)for(int j=1;j<=i;j++)multiple=multiple*j%13;
     int got=(v==goal?w*multiple%13:0), want=mod(d==1?-z:z);
     assert(got==want);
     count++;
   }
 }
 cout<<count<<" leading coefficient identities checked directly against trace powers."<<endl;
}
