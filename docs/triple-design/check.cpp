#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
#include <gmpxx.h>
using namespace std;
using Z=mpz_class;
using Edge=array<int,3>;
struct Basis{
    int n,def=0;
    vector<vector<Z>> pivot;
    explicit Basis(int size):n(size),pivot(n){}
    void add(vector<Z> row){
        for(int i=0;i<n;++i) if(row[i]!=0){
            auto &p=pivot[i];
            if(p.empty()){p=move(row);return;}
            Z a=p[i], b=row[i], d=0;
            for(int j=i;j<n;++j){
                row[j]=a*row[j]-b*p[j];
                d=gcd(d,row[j]);
            }
            if(d>1) for(int j=i+1;j<n;++j) row[j]/=d;
        }
        ++def;
    }
};
int bits(int mask){return __builtin_popcount(unsigned(mask));}
constexpr int n=13, total=1<<n;
struct Row{int mask; vector<Z> v;};
struct Stats{long count=0, excess=0, loss=0, mixed=0, active=0;};
int shape(int a,int b,int c){
    array<int,3> v{a,b,c};
    int key=n;
    do{
        for(int r=2;r<n;++r) if((v[2]-v[0]-r*(v[1]-v[0]))%n==0)
            key=min(key,r);
    }while(next_permutation(v.begin(),v.end()));
    return key;
}
int main(){
    vector<Row> rows;
    for(int i=0;i<n;++i) for(int j=i;j<n;++j) for(int l=j;l<n;++l)
        if((i+j+l)%n==0){
            vector<Z> v(n);
            ++v[i]; ++v[j]; ++v[l];
            rows.push_back({(1<<i)|(1<<j)|(1<<l),v});
        }
    vector<int> d(total);
    for(int s=0;s<total;++s){
        Basis full(n);
        for(auto &r:rows) if(!(r.mask&~s)) full.add(r.v);
        d[s]=full.def;
    }
    cout<<"N=13 t=0, all disjoint base/triple combinations\n"
        <<"base shape count sum_J sum_residual_loss sum_mixed_rows positive_loss\n";
    for(int k=5;k<=9;++k){
        array<Stats,n> hist{};
        for(int s=0;s<total;++s) if(bits(s)==k){
            Basis old(n);
            for(auto &r:rows) if(!(r.mask&~s)) old.add(r.v);
            vector<vector<vector<Z>>> residual(n);
            array<int,n> dim{};
            for(int i=0;i<n;++i) if(!(s&(1<<i))){
                Basis single=old;
                const vector<Z>* pivot=nullptr;
                for(auto &r:rows) if((r.mask&~s)==(1<<i)){
                    if(!pivot){pivot=&r.v;continue;}
                    vector<Z> v(n);
                    for(int j=0;j<n;++j) v[j]=(*pivot)[i]*r.v[j]-r.v[i]*(*pivot)[j];
                    assert(v[i]==0);
                    residual[i].push_back(v);
                    single.add(v);
                }
                assert(single.def==d[s|(1<<i)]);
                dim[i]=int(residual[i].size())-single.def+old.def;
            }
            for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) for(int l=j+1;l<n;++l){
                int t=(1<<i)|(1<<j)|(1<<l);
                if(t&s) continue;
                int mixed=0;
                for(auto &r:rows) if(!(r.mask&~(s|t)) && bits(r.mask&t)>1) ++mixed;
                int excess=d[s|t]+2*d[s]-d[s|(1<<i)]-d[s|(1<<j)]-d[s|(1<<l)];
                Basis joined=old;
                int nr=0;
                for(int u:{i,j,l}) for(auto &v:residual[u]){joined.add(v);++nr;}
                int loss=dim[i]+dim[j]+dim[l]-(nr-joined.def+old.def);
                assert(0<=loss && loss<=excess && excess<=loss+mixed);
                auto &q=hist[shape(i,j,l)];
                ++q.count;q.excess+=excess;q.loss+=loss;q.mixed+=mixed;q.active+=loss>0;
            }
        }
        for(int r=2;r<n;++r) if(hist[r].count){
            auto q=hist[r];
            cout<<k<<" "<<r<<" "<<q.count<<" "<<q.excess<<" "<<q.loss<<" "
                <<q.mixed<<" "<<q.active<<"\n";
        }
    }
}
