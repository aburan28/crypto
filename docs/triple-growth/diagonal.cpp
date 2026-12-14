// Independent check. Order the 15 padded letter columns lexicographically.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
using namespace std;
using Vector=array<long long,15>;
Vector a[5]{};
map<long long,int> totals;

long long divisor(){
    Vector m[4];
    for(int i=0;i<4;++i) for(int j=0;j<15;++j) m[i][j]=a[i+1][j]-a[0][j];
    // Unimodular operations to diagonal form. No divisibility order needed.
    for(int s=0;s<4;++s) {
        while(true) {
            int r=-1,c=-1;
            for(int i=s;i<4;++i) for(int j=s;j<15;++j)
                if(m[i][j] && (r<0 || abs(m[i][j])<abs(m[r][c]))) {r=i;c=j;}
            if(r<0) break;
            swap(m[r],m[s]);
            for(auto& row:m) swap(row[c],row[s]);
            bool again=false;
            for(int i=s+1;i<4;++i) {
                auto q=m[i][s]/m[s][s];
                for(int j=s;j<15;++j) m[i][j]-=q*m[s][j];
                again|=m[i][s]!=0;
            }
            for(int j=s+1;j<15;++j) {
                auto q=m[s][j]/m[s][s];
                for(int i=s;i<4;++i) m[i][j]-=q*m[i][s];
                again|=m[s][j]!=0;
            }
            if(!again) break;
        }
    }
    long long g=0;
    for(int i=0;i<4;++i) {
        long long prod=1;
        for(int j=0;j<4;++j) if(j!=i) prod*=m[j][j];
        g=gcd(g,prod);
    }
    return g;
}
void inspect(){
    long long g=divisor();
    ++totals[g];
    if(g==1 || g==2 || g==3) return;
    int used=0,common=0,pure=0;
    for(int j=0;j<15;++j) {
        int mass=0,odd=0;
        for(int i=0;i<5;++i) {
            mass+=a[i][j];
            pure+=a[i][j]==3;
            if(i) odd+=a[i][j]&1;
        }
        used+=mass>0;
        common+=odd==4;
    }
    if(g==6 && pure>=3) return;
    if(g==9 && pure>=4) return;
    if(g==4 && (used==4 || common)) {
        for(int i=1;i<5;++i) if(count(a[i].begin(),a[i].end(),1)==3)
            throw logic_error("second distinct row");
        return;
    }
    throw logic_error("local lemma");
}
void fill_row(int i,int j,int left) {
    if(j==15) {
        if(left) return;
        for(int h=0;h<i;++h) {
            int common=0;
            for(int t=0;t<15;++t) if(a[i][t] && a[h][t]) {
                ++common;
                if(a[i][t]>=2 && a[h][t]>=2) return;
            }
            if(common>=2) return;
        }
        if(i==4) inspect();
        else fill_row(i+1,0,3);
        return;
    }
    bool tied=j>0;
    for(int h=0;h<i && tied;++h) tied=a[h][j]==a[h][j-1];
    for(int x=0;x<=left && (!tied || x<=a[i][j-1]);++x) {
        a[i][j]=x;
        fill_row(i,j+1,left-x);
    }
}
int main(){
    a[0][0]=a[0][1]=a[0][2]=1;
    fill_row(1,0,3);
    for(auto [g,n]:totals) cout<<g<<" "<<n<<"\n";
}
