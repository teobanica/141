// Check the least slope in Section 3 independently by counting closed walks.
// All phases for the identity at 5 and 7. A deterministic sample at 11, 13, 17.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
using namespace std;
using Count = int64_t;
template<int p> struct Test {
    static constexpr int m=(p-1)/2;
    using P=array<int,p>;
    int choose[p][p]{};
    Test(){
        for(int i=0;i<p;i++){
            choose[i][0]=1;
            for(int j=1;j<=i;j++)choose[i][j]=choose[i-1][j]+choose[i-1][j-1];
        }
    }
    // Degree from forward differences of a function on F_p.
    int degree(P f){
        for(int r=p-1;r>=0;--r){
            int sum=0;
            for(int j=0;j<=r;j++)sum+=((r-j)%2?-1:1)*choose[r][j]*f[j];
            if(sum%p)return r;
        }
        return -100;
    }
    int predicted(const P &t){
        int deficit=0;
        P power=t;
        for(int k=1;k<=m;k++){
            deficit=max(deficit,degree(power)-2*k);
            for(int i=0;i<p;i++)power[i]=power[i]*t[i]%p;
        }
        return 2*m-deficit;
    }
    // Valuation, capped above m^2. Walk totals are bounded by p^m.
    int val(const Count (&c)[p]){
        int v=m*m+1;
        for(int j=0;j<p-1;j++){
            Count a=0;
            for(int i=j;i<p-1;i++)a+=choose[i][j]*(c[i]-c[p-1]);
            if(!a)continue;
            int w=j;
            while(a%p==0){a/=p;w+=p-1;}
            v=min(v,w);
        }
        return v;
    }
    void check(const P &t,int a,int b){
        int target=predicted(t);
        int h[p][p];
        for(int i=0;i<p;i++)for(int j=0;j<p;j++)
            h[i][j]=(i*(a*j+b)+t[j])%p;
        Count c[m+1][p]{};
        for(int i=0;i<p;i++){
            c[1][h[i][i]]++;
            Count f[p][p]{},g[p][p];
            for(int j=0;j<p;j++)f[j][h[i][j]]=1;
            for(int k=2;k<=m;k++){
                for(int j=0;j<p;j++)for(int r=0;r<p;r++)
                    c[k][(r+h[j][i])%p]+=f[j][r];
                if(k==m)break;
                for(auto &row:g)fill_n(row,p,0);
                for(int j=0;j<p;j++)for(int z=0;z<p;z++)for(int r=0;r<p;r++)
                    g[z][(r+h[j][z])%p]+=f[j][r];
                for(int j=0;j<p;j++)copy_n(g[j],p,f[j]);
            }
        }
        bool attained=target==2*m, ok=true;
        for(int k=1;k<=m;k++){
            int twice=2*val(c[k]);
            ok&=(twice>=k*target);
            attained|=(twice==k*target);
        }
        if(!ok||!attained){
            cerr<<"Slope mismatch at p="<<p<<", a="<<a<<", b="<<b<<", phase";
            for(int v:t)cerr<<" "<<v;
            cerr<<endl;exit(1);
        }
    }
    void run(){
        int total=0;
        P t{};
        if(p<=7){
            int n=1;
            for(int i=1;i<p;i++)n*=p;
            for(int r=0;r<n;r++){
                int u=r;
                for(int i=1;i<p;i++){t[i]=u%p;u/=p;}
                check(t,1,0);total++;
            }
        }else{
            mt19937 gen(2026+p);
            for(int d=1;d<p;d++)for(int repeat=0;repeat<32;repeat++){
                P coeff{};
                for(int i=1;i<d;i++)coeff[i]=gen()%p;
                coeff[d]=1+gen()%(p-1);
                for(int i=0;i<p;i++){
                    t[i]=0;
                    for(int j=d;j>=0;j--)t[i]=(i*t[i]+coeff[j])%p;
                }
                int a=1+gen()%(p-1),b=gen()%p;
                check(t,a,b);total++;
            }
        }
        cout<<"p="<<p<<"   affine slopes verified: "<<total<<endl;
    }
};
int main(){
    Test<5>().run();Test<7>().run();Test<11>().run();Test<13>().run();Test<17>().run();
}
