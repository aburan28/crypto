#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <vector>
using Vec=std::array<long long,4>;
int rank(std::vector<Vec> m) {
    int r=0;
    for(int c=0;c<4;c++) {
        int j=r;
        while(j<int(m.size()) && !m[j][c]) ++j;
        if(j==int(m.size())) continue;
        std::swap(m[j],m[r]);
        for(int i=r+1;i<int(m.size());i++) {
            long long k=m[i][c];
            for(int d=c;d<4;d++) m[i][d]=m[i][d]*m[r][c]-k*m[r][d];
        }
        r++;
    }
    return r;
}
Vec pt(int i) {return {1,i,0,0};}
struct Plane {Vec a,b; int wt;};
int main() {
    std::vector<Plane> planes{{pt(0),pt(1),2}};
    for(int i=0;i<16;i++) for(int j=0;j<2;j++)
        planes.push_back({pt(i),{0,0,1,i+j},1+(i+2*j)%3});
    int m=planes.size();
    // Point type weights sum to 12. Same pool for either endpoint.
    int w[]={1,2,3,1,2,3};
    constexpr int q=12;
    using Key=std::array<int,2>;
    std::map<Key,long double> ab,ay,by;
    int light=0,heavy=0,contained=0,concurrent=0,same=0,repeat=0;
    long double kept=0,before=0;
    for(int y=0;y<6;y++) for(int z=0;z<6;z++) {
        if(y==z) {same+=w[y]*w[z]; repeat+=w[y]; continue;}
        std::vector<int> ids;
        std::vector<Vec> meet(m);
        std::map<Vec,int> load;
        int beta=0;
        for(int i=0;i<m;i++) {
            auto a=planes[i];
            if((y+z)%5==0 && i>4) continue;
            if((y+2*z+i)%7==0) continue;
            int r=rank({a.a,a.b,pt(y),pt(z)});
            assert(r==2 || r==3);
            if(r==2) contained++;
            meet[i]=r==2?pt(y):a.a;
            assert(rank({a.a,a.b,meet[i]})==2);
            assert(rank({pt(y),pt(z),meet[i]})==2);
            load[meet[i]]+=a.wt;
            assert(load[meet[i]]<=q);
            ids.push_back(i);
            beta+=a.wt;
        }
        if(beta<=2*q) {light++;continue;}
        heavy++;
        before+=w[y]*w[z]*beta;
        int good=0;
        for(int i:ids) for(int j:ids) {
            if(meet[i]==meet[j]) {concurrent++;continue;}
            assert(i!=j);
            auto a=planes[i],b=planes[j];
            int d=rank({a.a,a.b,b.a,b.b});
            assert(rank({a.a,a.b,b.a,b.b,pt(y),pt(z)})==d);
            good+=a.wt*b.wt;
            long double v=1.L*w[y]*w[z]*a.wt*b.wt/beta;
            ab[{i,j}]+=v/(a.wt*b.wt);
            ay[{i,y}]+=v/(a.wt*w[y]);
            by[{j,y}]+=v/(b.wt*w[y]);
            kept+=v;
        }
        assert(2*good>=beta*beta);
    }
    assert(heavy && light && concurrent && contained && 2*kept>=before);
    assert(same==28 && repeat==12);
    for(auto table:{&ab,&ay,&by}) for(auto entry:*table)
        assert(entry.second<=q+1e-12L);
    std::cout<<"ordered pairs light "<<light<<" heavy "<<heavy
             <<" contained "<<contained<<" concurrent draws "<<concurrent
             <<"\nsame type "<<same<<" literal repeats "<<repeat
             <<"\ntransfer weight "<<before<<" retained "<<kept<<"\n";
    // Exponents in thousandths, theta=3/5-epsilon.
    for(int e=1;e<600;e++) {
        int t=600-e,n=1800-e;
        assert(2*n+t-400-4000<0);
        assert(5*t-3000<0);
        assert(2*n-3000-t<0);
    }
    std::cout<<"exponent checks 599\n";
}
