// Exhaust all 8-subsets containing zero. No plane or star enumeration here.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <random>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>
using namespace std;
using Row=array<int,8>;
using Rows=vector<Row>;
int row_rank(const Rows& rows,int p) {
    Row pivots[8]{};
    int result=0;
    for(auto x:rows) {
        for(int& a:x) a%=p;
        for(int i=0;i<8;i++) if(x[i]) {
            Row& b=pivots[i];
            if(!b[i]) { b=x; result++; break; }
            int v=x[i];
            for(int j=i;j<8;j++) x[j]=(x[j]*b[i]-v*b[j])%p;
        }
    }
    return result;
}
struct Fiber {
    Rows rows;
    int distinct=0,pure=0;
    void add(int a,int b,int c) {
        Row r{}; r[a]++; r[b]++; r[c]++;
        rows.push_back(r);
        distinct+=a<b && b<c;
        pure+=a==c;
    }
    void append(Rows& differences) const {
        for(size_t i=1;i<rows.size();i++) {
            Row r=rows[i];
            for(int j=0;j<8;j++) r[j]-=rows.front()[j];
            differences.push_back(r);
        }
    }
};

void run(vector<int> moduli,int samples=0) {
    int N=1;
    for(int m:moduli) { N*=m; cout<<"C"<<m; }
    vector<vector<int>> plus_table(N,vector<int>(N));
    for(int a=0;a<N;a++) for(int b=0;b<N;b++) {
        int scale=1;
        for(int m:moduli) {
            plus_table[a][b]+=scale*((a/scale+b/scale)%m);
            scale*=m;
        }
    }
    long long total=0, counts[4]={};
    Row y{};
    auto visit=[&](auto& self,int pos)->void {
        if(pos<8) {
            for(int i=y[pos-1]+1;i<=N-8+pos;i++) {
                y[pos]=i; self(self,pos+1);
            }
            return;
        }
        total++;
        vector<Fiber> fibers(N);
        for(int i=0;i<8;i++) for(int j=i;j<8;j++) for(int l=j;l<8;l++)
            fibers[plus_table[plus_table[y[i]][y[j]]][y[l]]].add(i,j,l);
        bool hit=false;
        map<tuple<size_t,int,int>,vector<pair<int,int>>> seen;
        for(int i=0;i<N;i++) {
            auto& f=fibers[i];
            if(!f.distinct || f.rows.size()<4) continue;
            int r=row_rank(f.rows,10007);
            auto& bucket=seen[{f.rows.size(),f.distinct,f.pure}];
            for(auto [j,s]:bucket) if(r!=s) {
                Rows d;
                f.append(d); fibers[j].append(d);
                int a=row_rank(d,2), b=row_rank(d,3);
                if(a<2 || b<2 || (a==2 && b==2)) throw logic_error("unexpected ranks");
                counts[a==2 ? 1 : b==2 ? 2 : 3]++;
                hit=true;
            }
            bucket.emplace_back(i,r);
        }
        counts[0]+=hit;
    };
    if(!samples) visit(visit,1);
    else {
        mt19937 rng(8192);
        vector<int> perm(N);
        iota(perm.begin(),perm.end(),0);
        for(int t=0;t<samples;t++) {
            for(int i=0;i<8;i++) {
                swap(perm[i],perm[i+rng()%(N-i)]);
                y[i]=perm[i];
            }
            visit(visit,8);
        }
    }
    auto lift=[&](long long n) {
        if(samples) return n;
        if(n*N%8) throw logic_error("translation");
        return n*N/8;
    };
    cout<<" "<<lift(total);
    for(auto c:counts) cout<<" "<<lift(c);
    cout<<endl;
}
int main() {
    cout<<"group subsets A W2 W3 Wother\n";
    for(vector<int> g:vector<vector<int>>{{8},{4,2},{2,2,2},{9},{3,3},{10},{12},{6,2},
            {14},{15},{16},{8,2},{4,4},{4,2,2},{2,2,2,2},{18},{6,3},{10,2}}) run(g);
    cout<<"group samples A W2 W3 Wother\n";
    for(vector<int> g:vector<vector<int>>{{4,2,2,2},{3,2,2,2},{2,3,3,3},{4,2,2,2,2}}) run(g,10000);
}
