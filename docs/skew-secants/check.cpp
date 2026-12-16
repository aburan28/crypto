#include <array>
#include <vector>
#include <numeric>
#include <cassert>
#include <iostream>
#include <map>
using namespace std;
using Mat=array<int,4>;
using Pt=array<int,2>;
int det(Mat m){return m[0]*m[3]-m[1]*m[2];}
Mat sub(Mat a,Mat b){for(int i=0;i<4;++i) a[i]-=b[i];return a;}
Pt act(Mat m,Pt x){return {m[0]*x[0]+m[1]*x[1],m[2]*x[0]+m[3]*x[1]};}
bool equalPt(Pt a,Pt b){return a[0]*b[1]==a[1]*b[0];}
template<size_t n> array<int,n> normalize(array<int,n> a){
    int d=0;
    for(int v:a) d=gcd(d,v);
    assert(d);
    for(int v:a) if(v){if(v<0)d=-d;break;}
    for(int &v:a)v/=d;
    return a;
}
int main(){
    vector<Pt> p;
    for(int a=-7;a<=7;++a) for(int b=-7;b<=7;++b)
        if(gcd(a,b)==1 && (a>0 || (!a && b>0))) p.push_back({a,b});
    vector<Mat> mats;
    map<Mat,int> mult;
    for(int a=-2;a<=2;++a) for(int b=-2;b<=2;++b)
    for(int c=-2;c<=2;++c) for(int d=-2;d<=2;++d){
        Mat m{a,b,c,d};if(!det(m))continue;
        mats.push_back(m);++mult[normalize(m)];
    }
    long same=0,skew=0;
    array<long,3> hist{};
    for(auto u:mats) for(auto v:mats) if(u<v){
        int num=0;
        for(auto x:p) num+=equalPt(act(u,x),act(v,x));
        if(normalize(u)==normalize(v)){
            ++same;assert(num==int(p.size()) && det(sub(u,v)));
        }else{
            assert(num<=2);++hist[num];
            skew+=det(sub(u,v))!=0;
        }
    }
    // A skew triple is a frame. Relative coordinates of two more
    // graphs in the ruling must recover the same scalar class.
    long changes=0;
    for(auto [m,k]:mult) if(k>=4){
        for(int i:{-2,-1,1,2}) for(int j:{-2,-1,1,2}) if(i!=j){
            // Graph(rM) = Graph(iM) component + Graph(jM) component.
            // In the two domain bases, coordinates are (j-r)x,(r-i)x
            // with common denominator j-i.
            for(int r:{-2,-1,1,2}) if(r!=i && r!=j)
            for(auto x:p){
                auto y=act(m,x);
                for(int h=0;h<2;++h){
                    assert((j-r)*x[h]+(r-i)*x[h]==(j-i)*x[h]);
                    assert(i*(j-r)*y[h]+j*(r-i)*y[h]==r*(j-i)*y[h]);
                }
                assert((r-i)*(j-r)!=0);
                ++changes;
            }
        }
    }
    // Sharp obstruction to the two-agreement bound without grouping.
    // A pencil of scalar graphs meets all sampled opposite transversals.
    long complete=0;
    for(int r=1;r<=100;++r) for(auto x:p){
        assert(equalPt(act({r,0,0,r},x),x));++complete;
    }
    cout<<"directions "<<p.size()<<" matrices "<<mats.size()<<" projectivities "<<mult.size()<<"\n"
        <<"scalar pairs "<<same<<" other skew pairs "<<skew<<"\n"
        <<"agreements 0 1 2: "<<hist[0]<<" "<<hist[1]<<" "<<hist[2]<<"\n"
        <<"frame changes "<<changes<<" complete incidences "<<complete<<"\n";
}
