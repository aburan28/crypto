// Encode C_m times a three-dimensional prime-field space, first factor fastest.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
using Row=array<long long,7>;
struct Fiber {
    vector<Row> rows;
    array<int,3> profile{};
    int rank() const {
        auto m=rows;
        int r=0;
        for(int j=0;j<7;++j) {
            int s=r;
            while(s<int(m.size()) && !m[s][j]) ++s;
            if(s==int(m.size())) continue;
            swap(m[s],m[r]);
            for(int i=r+1;i<int(m.size());++i) if(m[i][j]){
                auto c=m[i][j];
                for(int h=j;h<7;++h) m[i][h]=m[i][h]*m[r][j]-m[r][h]*c;
            }
            ++r;
        }
        return r;
    }
};
void check(int m,int p,vector<int> a,int x,int y) {
    map<int,Fiber> bins;
    for(int i=0;i<int(a.size());++i) for(int j=0;j<=i;++j) for(int h=0;h<=j;++h) {
        int w=1,s=0;
        for(int d:{m,p,p,p}){
            s+=w*((a[i]/w+a[j]/w+a[h]/w)%d);
            w*=d;
        }
        Row r{};
        ++r[i];++r[j];++r[h];
        auto& f=bins[s];
        f.rows.push_back(r);
        ++f.profile[(i==j)+(j==h)];
    }
    auto& l=bins.at(x);
    auto& u=bins.at(y);
    if(l.profile!=u.profile || l.rank()>=u.rank()) throw logic_error("seed");
    cout<<"p "<<p<<" profile";
    for(int b:l.profile) cout<<" "<<b;
    cout<<" ranks "<<l.rank()<<" "<<u.rank()<<"\n";
}
int main(){
    check(2,3,{0,1,4,2,25,19},0,1);
    check(4,2,{0,4,8,12,16,1,23},0,16);
}
