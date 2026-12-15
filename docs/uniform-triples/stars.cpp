// Fix ABC and select a neighbor at each of its three positions. Introduce
// unused letters in first-occurrence order. Check the support budget.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <tuple>
using namespace std;

using Row=array<int,9>;
Row rows[4]={{1,1,1}};
map<tuple<int,int,int,int>,int> counts;

void check(int s) {
    Row d[3];
    int c=3;
    for(int i=0;i<3;i++) {
        int support=0;
        for(int j=0;j<s;j++) {
            d[i][j]=rows[i+1][j]-rows[0][j];
            support+=rows[i+1][j]>0;
        }
        c=min(c,support);
    }
    int g=0;
    for(int i=0;i<s;i++) for(int j=0;j<i;j++) for(int l=0;l<j;l++) {
        int det=0;
        for(int a=0;a<3;a++) {
            int b=(a+1)%3,t=(a+2)%3;
            det+=d[a][i]*(d[b][j]*d[t][l]-d[b][l]*d[t][j]);
        }
        g=gcd(g,det);
    }
    if(!g) {
        if(s!=3 || c!=1) throw logic_error("exceptional star");
        counts[{0,3,2,2}]++;
        return;
    }
    int extra=0;
    for(int p=2,m=g;p<=m;p++) if(m%p==0) {
        while(m%p==0) m/=p;
        int rank=0;
        for(int a=0;a<3;a++) for(int j=0;j<s;j++) {
            if(d[a][j]%p) rank=max(rank,1);
            for(int b=0;b<a;b++) for(int i=0;i<j;i++)
                if((d[a][j]*d[b][i]-d[a][i]*d[b][j])%p) rank=2;
        }
        extra+=3-rank;
    }
    if(s+c+3*extra>12) throw logic_error("support budget");
    if(s+c+3*extra==12) {
        if(g==1 && s==9 && c==3) { /* disjoint private pairs */ }
        else if(g==2 && s==6 && c==3) {
            // No fifth distinct triple on this support respects cancellation.
            for(int i=0;i<s;i++) for(int j=0;j<i;j++) for(int l=0;l<j;l++) {
                bool allowed=true;
                for(auto& r:rows) if(r[i]+r[j]+r[l]>1) allowed=false;
                if(allowed) throw logic_error("extension inside support");
            }
        } else if(g==4 && s==4 && c==2) {
            for(int i=0;i<3;i++) if(rows[i+1][i]!=2 || rows[i+1][3]!=1)
                throw logic_error("expected common odd letter");
        } else throw logic_error("unclassified equality");
    }
    counts[{g,s,c,extra}]++;
}

void visit(int depth,int used) {
    if(depth==3) { check(used); return; }
    for(int i=0;i<=used;i++) for(int j=i;j<=max(used,i+1);j++) {
        Row r{};
        r[depth]++; r[i]++; r[j]++;
        bool ok=true;
        for(int a=0;a<=depth;a++) {
            int common=0;
            for(int b=0;b<9;b++) common+=min(r[b],rows[a][b]);
            if(common>1) ok=false;
        }
        if(ok) {
            rows[depth+1]=r;
            visit(depth+1,max(used,j+1));
        }
    }
}
int main() {
    visit(0,3);
    int total=0;
    cout<<"g s c extra patterns\n";
    for(auto& [key,v]:counts) {
        auto [g,s,c,e]=key;
        total+=v;
        cout<<g<<" "<<s<<" "<<c<<" "<<e<<" "<<v<<"\n";
    }
    cout<<"total "<<total<<"\n";
}
