#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <random>
#include <vector>
using namespace std;
using V=array<int,4>;
using I=array<int,3>;
int det(V a,V b,V c,V d) {
    V p{0,1,2,3};
    int s=0;
    do {
        int sign=1;
        for(int i=0;i<4;i++) for(int j=0;j<i;j++)
            if(p[i]>p[j]) sign=-sign;
        s+=sign*a[p[0]]*b[p[1]]*c[p[2]]*d[p[3]];
    } while(next_permutation(p.begin(),p.end()));
    return s;
}
int main() {
    vector<V> points;
    for(int m=1;m<16;m++) points.push_back({m&1,m>>1&1,m>>2&1,m>>3&1});
    map<int,pair<V,V>> lines;
    for(auto a:points) for(auto b:points) if(a!=b) {
        int mask=0;
        for(int j=0;j<15;j++) {
            bool in=true;
            for(auto d:points) if(det(a,b,points[j],d)) {in=false;break;}
            if(in) mask|=1<<j;
        }
        lines[mask]={a,b};
    }
    I n{int(lines.size()),15,15};
    auto id=[](I x){return 225*x[0]+15*x[1]+x[2];};
    vector<I> triples;
    vector<int> zero;
    int hits=0;
    for(auto [mask,ab]:lines) {
        int i=int(zero.size())/225;
        for(int j=0;j<15;j++) for(int k=0;k<15;k++) {
            triples.push_back({i,j,k});
            bool z=!det(ab.first,ab.second,points[j],points[k]);
            bool defect=j==k || (mask>>j&1) || (mask>>k&1);
            assert(!defect || z);
            zero.push_back(z);
            hits+=z&&!defect;
        }
    }
    mt19937 rng(8224);
    int multi=0,miss=0,all=0,forced=0;
    for(int trial=0;trial<80;trial++) {
        array<vector<int>,3> group,wt;
        for(int r=0;r<3;r++) {
            int bins=1+rng()%n[r];
            for(int i=0;i<n[r];i++) {
                group[r].push_back(rng()%bins);
                wt[r].push_back(1+rng()%5);
            }
        }
        // Universal quantification directly on finite categories.
        array<vector<int>,8> test;
        for(int mask=0;mask<8;mask++) {
            auto key=[&](I x) {
                for(int r=0;r<3;r++) if(mask>>r&1) x[r]=group[r][x[r]];
                return id(x);
            };
            vector<int> ok(zero.size(),1);
            for(I x:triples) ok[key(x)]&=zero[id(x)];
            for(I x:triples) test[mask].push_back(ok[key(x)]);
        }
        array<vector<int>,3> partial,errors;
        for(int r=0;r<3;r++) {
            partial[r].resize(zero.size());
            errors[r].resize(zero.size());
        }
        for(I x:triples) {
            int i=id(x),e=0,f=0;
            for(int r=0;r<3;r++) {
                e+=test[1<<r][i];
                f+=test[7^(1<<r)][i];
            }
            int s=f?1:e;
            assert(!s || zero[i]);
            int err=zero[i]-s;
            if(f) forced++;
            if(err==1) miss++;
            if(err<0) multi++;
            if(err==-2) all++;
            for(int r=0;r<3;r++) {
                I key=x;
                key[r]=0;
                int w=wt[r][x[r]];
                if(zero[i] && !test[1<<r][i]) partial[r][id(key)]+=w;
                if(err) errors[r][id(key)]+=w;
                if(err<0 && test[1<<r][i]) {
                    // Find one fixed other piece whose queries cover this
                    // whole error piece by nonuniversal zeros.
                    bool found=false;
                    for(int j=0;j<3;j++) if(j!=r && test[1<<j][i])
                        for(int u=0;u<n[j];u++) if(group[j][u]==group[j][x[j]]) {
                            I y=x;
                            y[j]=u;
                            assert(zero[id(y)]);
                            found|=!test[1<<r][id(y)];
                        }
                    assert(found);
                }
            }
        }
        for(int r=0;r<3;r++) {
            int q=*max_element(partial[r].begin(),partial[r].end());
            for(int v:errors[r]) assert(v<=19*q);
        }
    }
    assert(hits && forced && miss && multi && all);
    cout<<"planes "<<n[0]<<" triples "<<triples.size()<<" primitive "<<hits
        <<"\npartitions 80 forced "<<forced<<" missed "<<miss
        <<" multiple "<<multi<<" including triple "<<all<<"\n";
}
