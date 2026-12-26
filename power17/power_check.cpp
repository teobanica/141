// Compare the three low-order filters with direct expansion of principal
// minors, for random diagonal lists from each type. Compile without OpenMP.
#define main census_main
#include "power17.cpp"
#undef main
template<int d> void validate(mt19937& rng){
 Engine<d> E;E.setup();E.prep();int tests=0;
 for(int typ=0;typ<4;typ++){
   int count=0;
   for(int trial=0;trial<100000&&count<120;trial++){
    fullrow b{};
    if(typ==1)iota(b.begin(),b.end(),0);
    if(typ>=2){
      int eps=rng()%2?1:16,r=1;
      for(int i=1;i<17;i++)if(chi[i]==eps){b[r++]=i;if(typ==2)b[r++]=i;}
    }
    shuffle(b.begin()+(typ==1),b.end(),rng);
    halfrow a{},c{};
    for(int j=0;j<8;j++){a[j]=b[x[0][j]];c[j]=b[x[1][j]];}
    Moments l,r;
    int alpha=E.record(a,0,l)+E.record(c,1,r);
    if(alpha%17)continue;
    int Q[17][17]={};
    for(int i=0;i<17;i++)for(int j=0;j<17;j++)Q[i][j]=mod((i-j)*xp[j][d]+b[j]);
    int p4=0,p5=0,p6=0;
    for(int i=0;i<17;i++)for(int j=0;j<i;j++){
     int S=(b[i]+b[j])%17,T=(Q[i][j]+Q[j][i])%17;
     p4+=xp[S][4]-xp[T][4];p5+=xp[S][5]-xp[T][5];
     for(int k=0;k<j;k++){
      p6+=xp[(S+b[k])%17][6]-xp[(T+b[k])%17][6]
        -xp[(b[i]+Q[j][k]+Q[k][j])%17][6]-xp[(b[j]+Q[i][k]+Q[k][i])%17][6]
        +xp[(Q[i][j]+Q[j][k]+Q[k][i])%17][6]+xp[(Q[i][k]+Q[k][j]+Q[j][i])%17][6];
     }
    }
    int z4=mod(E.fourth(l,r)),z5=mod(E.fifth(l,r,b[0])),z6=mod(E.sixth(l,r));
    assert(z4==mod(-2*p4*inv[24%17]));
    assert(z5==mod(6*p5*inv[120%17]));
    assert(z6==mod(2*p6*inv[720%17]-(d==7?z4*9:0)));
    count++;
   }
   assert(count==120);tests+=count;
 }
 cout<<"d = "<<d<<", "<<tests<<" direct minor comparisons passed."<<endl;
}
int main(){
 for(int i=0;i<17;i++){
  xp[i][0]=1;for(int j=1;j<32;j++)xp[i][j]=xp[i][j-1]*i%17;
  chi[i]=xp[i][8];inv[i]=xp[i][15];
 }
 int n[2]={};for(int i=1;i<=16;i++){int side=chi[i]==1?0:1;x[side][n[side]++]=i;}
 mt19937 rnd(152923);
 validate<3>(rnd);validate<5>(rnd);validate<7>(rnd);validate<9>(rnd);validate<11>(rnd);validate<13>(rnd);
}
