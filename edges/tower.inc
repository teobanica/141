// Higher residues for the quintic with a quadratic opposite side.
__device__ ll checks[2][5];
__device__ __forceinline__ int md(int a){return (unsigned)a%17u;}
__device__ __noinline__ int final5(int*y,int A,int a,int b,int c,int d,int F,int M){
 int e[17]={},z=0;
 #pragma unroll
 for(int i=1;i<17;i++){
  int j=y[i],v=md(i*j+A*i*(d+i*(c+i*(b+i*(a+i))))+j*(M+j*F));
  e[i]=v;z+=v*v*v;
 }
 if(md(z))return 0;
 int w[8]={};
 for(int i=1;i<17;i++){
  int f=e[i],s=f;
  for(int j=2;j<8;j++){s=md(s*f);w[j]+=s;}
 }
 assert(!md(w[2])&&!md(w[3]));
 for(int j=4;j<8;j++)if(md(w[j]))return 1;
 int bins[17]={};
 for(int i=1;i<17;i++)for(int j=0;j<i;j++){
  int h=e[i]+e[j];bins[md(h)]++;bins[md(h+289-(i-j)*(y[i]-y[j]))]--;
 }
 for(int i=1;i<17;i++)if((bins[i]-bins[0])%17)return 2;
 return 3;
}
__device__ __noinline__ void complete5(int*y,int m[][11],int A,int a,int b,int c,int d,int typ,int *n,int q5,int *g){
 int v=m[2][1],u=m[1][2];
 int beta=md(A*(m[1][5]+a*m[1][4]+b*m[1][3]+c*u));
 int h=md(9*m[2][2]+A*(m[1][6]+a*m[1][5]+b*m[1][4]+c*m[1][3]+d*u));
 int r=md(m[3][1]+A*(m[2][5]+a*m[2][4]+b*m[2][3]+c*m[2][2]+d*v));
 int s=md(v+beta);
 int F=0,step=17;
 if(typ){
  if(v&&beta){F=md(8*u*iv[beta]);if(!F)return;}
  else if(v&&u)return;
  else if(!s&&r){F=md((17-h)*iv[r]);if(!F)return;}
  else{F=1;step=1;}
 }else if(u&&v)return;
 for(;F<=16;F+=step){
  int k=md(h+r*F);
  if(!s&&k)continue;
  for(int M=md((17-k)*iv[s]);M<17;M+=s?17:1){
   if(typ&&md(q5+F*F*(9*M*g[5]+3*F*g[8]+5*a*g[5])))continue;
   int q=final5(y,A,a,b,c,d,F,M);
   if(q==3){printf("hit %d %d %d %d %d %d %d ",A,a,b,c,d,F,M);for(int j=0;j<=16;j++)printf("%d ",y[j]);printf("\n");}
   n[1]++;n[2]+=q>0;n[3]+=q>1;n[4]+=q>2;
  }
 }
}
__constant__ int pow5[17][11];
__global__ void test5(const Perm *list){
 __shared__ int y[17],m[8][11],g[32],w[49][32];
 int t=threadIdx.x;bool flip=blockIdx.x&1;
 const U*p=list[blockIdx.x/2].a;
 if(t<=16){if(flip)y[p[t]]=t;else y[t]=p[t];}
 __syncthreads();
 int diff=0;for(int i=1;i<17;i++)diff+=y[i]!=i;
 if(!diff)return;
 for(int l=t;l<70;l+=32){
  int a=1+l/10,b=1+l%10,z=0;
  for(int i=1;i<=16;i++)z+=pow5[y[i]][a]*pow5[i][b];
  m[a][b]=md(z);
 }
 __syncthreads();
 assert(!m[1][1]);
 // g[1..7]=Delta, g[8]=row5->6 in Delta5, g[9..18]=columns 6,7,
 // g[19..28]=single-column replacements in Delta3 and Delta4.
 int k=0,j=0,r=0;
 if(t>=1&&t<=7)k=t;
 if(t==8)k=5;
 if(t>=9&&t<=12){k=6;j=6;r=t-2;}
 if(t>=13&&t<=18){k=7;j=6+(t-13)/3;r=8+(t-13)%3;}
 if(t>=19&&t<=24){k=3;j=1+(t-19)%3;r=4+(t-19)/3;}
 if(t>=25&&t<=28){k=4;j=t-24;r=5;}
 for(int a=0;a<k;a++)for(int b=0;b<k;b++)w[7*a+b][t]=m[t==8&&a==4?6:a+1][b+1==j?r:b+1];
 int det=1;
 for(int i=0;i<k;i++){
  int l=i;while(l<k&&!w[l*7+i][t])l++;if(l==k){det=0;break;}
  if(l!=i){
   det=17-det;
   for(int b=i;b<k;b++){int u=w[l*7+b][t];w[l*7+b][t]=w[i*7+b][t];w[i*7+b][t]=u;}
  }
  int q=w[i*7+i][t];det=md(det*q);
  for(int a=i+1;a<k;a++){
   int h=17-md(w[a*7+i][t]*iv[q]);
   for(int b=i+1;b<k;b++)w[7*a+b][t]=md(w[7*a+b][t]+h*w[7*i+b][t]);
  }
 }
 g[t]=det;
 __syncthreads();
 int A=t%16+1,typ=t/16;
 if(!g[5]&&g[8])return;
 if(!typ&&g[2])return;
 if(typ&&!g[4]&&g[28])return;
 int fixed=typ&&g[4],cnt[5]={};
 for(int a=fixed?md((17-g[28])*iv[g[4]]):0;a<17;a+=fixed?17:1){
  int u9=md(2*a);
  for(int b=0;b<17;b++){
   int u8=md(2*b+a*a);
   int r8=g[7]*u8*u8+15*(u8*(g[13]+u9*g[16])+u9*(g[14]+u9*g[17])+g[15]+u9*g[18]);
   if(md(r8))continue;
   int z=md(6*b*b+12*a*a*b+a*a*a*a);
   int r7=md((z+15*b*b)*g[6]+15*(2*a*b*g[9]+u8*g[10]+u9*g[11]+g[12]));
   int l7=md(8*a*g[6]+13*g[9]);
   if(!l7&&r7)continue;
   for(int c=md((17-r7)*iv[l7]);c<17;c+=l7?17:1){
    int W=md(z+12*a*c);
    int d0=md(4*(W+12*iv[A]*iv[g[5]]*g[8]));
    for(int d=g[5]?d0:0;d<17;d+=g[5]?17:1){
     {
      int f=md(4*d+W),T1=md(3*b+3*a*a),T2=md(3*a),T4=md(3*c+6*a*b+a*a*a);
      int l=md(d+T2*c+T1*b);
      int q4=(17-f+4*l)*g[3]+4*((a*g[19]+g[22])+T2*(a*g[20]+g[23])+T1*(a*g[21]+g[24]));
      if(!typ&&md(g[4]+md(A*A*A*A)*md(q4)))continue;
      int q5=(17-f+4*(l+T4*a))*g[4]+4*(g[25]+T2*g[26]+T1*g[27]+T4*g[28]);
      if(!typ&&md(q5))continue;
     cnt[0]++;
     complete5(y,m,A,a,b,c,d,typ,cnt,md(md(A*A*A)*5*md(q5)),g);
     }
    }
   }
  }
 }
 for(int k=0;k<5;k++)if(cnt[k])atomicAdd(&checks[typ][k],(ll)cnt[k]);
}
