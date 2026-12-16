#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
using namespace std;
using Z=long long;
struct Fraction {
    Z n=0,d=1;
    void add(Z a,Z b){
        Z g=gcd(b,d);
        n=n*(b/g)+a*(d/g);
        d*=b/g;
        g=gcd(n,d);
        n/=g;
        d/=g;
    }
};
struct Law {
    map<int,Z> marg[4];
    map<pair<int,int>,Z> joint[4][4];
    Z total=0;
    void record(array<int,4> a,Z count){
        total+=count;
        for(int i=0;i<4;i++){
            marg[i][a[i]]+=count;
            for(int j=i+1;j<4;j++) joint[i][j][{a[i],a[j]}]+=count;
        }
    }
    Fraction hs(int i,int j){
        Fraction f;
        for(auto [xy,w]:joint[i][j])
            f.add(w*w,marg[i].at(xy.first)*marg[j].at(xy.second));
        return f;
    }
};
int main(){
    Law law;
    for(int x=0;x<512;x++) for(int y=0;y<512;y++) if(x%64!=y%64){
        int i=x/128,j=y/128;
        int r=(1<<j)-(1<<i),t=(y/64)%2-(x/64)%2;
        law.record({x,y,r,t},i==j?67:11);
    }
    assert(law.marg[2].size()==13 && law.marg[3].size()==3);
    for(int i=0;i<4;i++) for(int j=i+1;j<4;j++){
        Fraction h=law.hs(i,j);
        assert(h.n*100<=199*h.d);
        cout<<"XYRT"[i]<<"XYRT"[j]<<" "<<h.n<<"/"<<h.d<<"\n";
    }
    Fraction sum;
    for(int i=0;i<4;i++){
        Z m=0,q=0;
        for(auto [xy,w]:law.joint[0][1]) if(xy.first/128==i){
            m+=w;
            if(xy.second/128==i) q+=w;
        }
        sum.add(q*q,m*m);
    }
    assert(sum.n*law.total>2*law.marg[2].at(0)*sum.d);
    cout<<"retention squares "<<sum.n<<"/"<<sum.d<<" violate local bound\n";

    // Equal weights at -2,2. Encode t by 3t for integral keys.
    Law pairLaw;
    for(int x:{-2,2}){
        int y=-x;
        pairLaw.record({x,y,y/x,3*(1-y)/(1-x)},1);
    }
    int cases=0;
    for(int axis:{2,3}){
        auto &labels=pairLaw.marg[axis];
        for(unsigned mask=0;mask<(1u<<labels.size());mask++){
            Fraction f;
            Z mass=0;
            int bit=0;
            for(auto [label,w]:labels) if(mask&(1u<<bit++)){
                mass+=w;
                for(auto [xy,count]:pairLaw.joint[0][1]){
                    auto [x,y]=xy;
                    int value=axis==2?y/x:3*(1-y)/(1-x);
                    if(value==label)
                        f.add(count*count,pairLaw.marg[0].at(x)*pairLaw.marg[1].at(y));
                }
            }
            assert(f.n*pairLaw.total<=2*mass*f.d);
            cases++;
        }
    }
    cout<<cases<<" local subset checks passed\n";
}
