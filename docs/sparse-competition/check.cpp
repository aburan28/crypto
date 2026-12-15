// Exhaust cosets and integrate the four-by-four comparison law two ways.
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
using namespace std;
using R=long double;
void check(bool test){if(!test) throw logic_error("identity");}
void coset(int n){
    long long good=0,ordinary=0;
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++)
    for(int k=j+1;k<n;k++) for(int t=k+1;t<n;t++){
        array<int,4> a{i,j,k,t};
        int roots=0;
        for(int r=0;r<4;r++){
            int hits=0;
            for(int x=0;x<4;x++) for(int y=x+1;y<4;y++)
            for(int z=y+1;z<4;z++) hits+=((a[x]^a[y]^a[z])==a[r]);
            check(hits<=1);
            roots+=hits;
        }
        check(roots==0 || roots==4);
        if(roots) good++; else ordinary++;
    }
    check(good*(n-3)==good+ordinary);
    cout<<n<<" "<<good<<" "<<ordinary<<endl;
}
using Poly=array<R,17>;
void law(R u){
    // Truncate both distributions to 0..11 and normalize.
    array<R,13> p{};
    p[0]=exp(-u);
    R norm=p[0];
    for(int i=1;i<12;i++){p[i]=p[i-1]*u/i;norm+=p[i];}
    for(auto& x:p)x/=norm;
    Poly mix{};
    R mark=0;
    for(int a=0;a<12;a++) for(int b=0;b<12;b++)
    for(int c=0;c<12;c++) for(int d=0;d<12;d++){
        int freq[13]{};
        for(int i:{a,b,c,d}) freq[i+1]++;
        R row[5]{};
        for(int i=0;i<12;i++) row[freq[i]]+=p[i];
        Poly f{1};
        for(int j=0;j<4;j++){
            Poly next{};
            for(int i=0;i<=4*j;i++) for(int t=0;t<=4;t++) next[i+t]+=f[i]*row[t];
            f=next;
        }
        R w=p[a]*p[b]*p[c]*p[d];
        for(int j=0;j<=16;j++) mix[j]+=w*f[j];
        mark+=w*(-expm1l(f[0]-1));
    }
    // Independently distribute labeled balls of both types by degree.
    Poly dp[5][5]{};
    dp[0][0][0]=1;
    for(int i=0;i<=12;i++){
        Poly next[5][5]{};
        for(int a=0;a<=4;a++) for(int b=0;b<=4;b++){
            R x=1;
            for(int r=0;r<=4-a;r++){
                R y=1;
                for(int t=0;t<=4-b;t++){
                    for(int j=0;j<=a*b;j++) next[a+r][b+t][j+r*t]+=dp[a][b][j]*x*y;
                    y*=p[i]*(4-b-t)/(t+1);
                }
                x*=(i?p[i-1]:0)*(4-a-r)/(r+1);
            }
        }
        for(int a=0;a<=4;a++) for(int b=0;b<=4;b++) dp[a][b]=next[a][b];
    }
    R mean=0,adj=0;
    for(int j=0;j<=16;j++){
        check(abs(dp[4][4][j]-mix[j])<1e-12L);
        mean+=j*mix[j];
    }
    for(int i=0;i<12;i++) adj+=p[i]*p[i+1];
    check(abs(mean-16*adj)<1e-12L);
    cout<<u<<" "<<1-mix[0]<<" "<<1-pow(1-adj,16)<<" "<<mean<<" "<<mark<<endl;
}
int main(){
    cout<<"coset good ordinary"<<endl;
    for(int n:{4,8,16,32,64}) coset(n);
    cout<<fixed<<setprecision(7)<<"u hit independent_cells mean hit_at_pool_mean_one"<<endl;
    for(R u:{0.125L,0.5L,1.L,2.L}) law(u);
}
