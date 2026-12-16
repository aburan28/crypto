// Generate connected binary bases of five triples on nine positions.
// New labels are consecutive. The enumeration allows duplicate histories.
#include <algorithm>
#include <array>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;
using V=vector<int>;
int wt(int a) { return __builtin_popcount(unsigned(a)); }
void require(bool b) { if(!b) throw logic_error("grid check"); }
int bases=0,extensions=0,grids=0;
void test(V rows) {
    // It suffices to consider the full set of permissible odd sums
    // if it is independent or consists of just the grid.
    bases++;
    V space{0};
    for(int x:rows) {
        int n=space.size();
        for(int j=0;j<n;j++) space.push_back(space[j]^x);
    }
    V all=rows;
    for(int x:space) if(wt(x)==3) {
        bool ok=true;
        for(int a:rows) if(wt(a&x)>1) ok=false;
        if(ok) all.push_back(x);
    }
    if(all.size()<6) return;
    for(int i=1;i<512;i<<=1) {
        int num=0;
        for(int a:all) num+=bool(a&i);
        if(num<2) return;
    }
    extensions++;
    // Prove independence over Q via full rank modulo 101.
    int basis[9][9]{},rank=0;
    for(int a:all) {
        int v[9];
        for(int j=0;j<9;j++) v[j]=(a>>j)&1;
        for(int i=0;i<9;i++) if(v[i]) {
            if(!basis[i][i]) { copy(v,v+9,basis[i]); rank++; break; }
            int m=v[i];
            for(int j=i;j<9;j++) v[j]=(v[j]*basis[i][i]-m*basis[i][j])%101;
        }
    }
    if(rank==int(all.size())) return;
    require(all.size()==6);
    V left,right;
    for(int x:all) (x==all[0] || !(x&all[0]) ? left : right).push_back(x);
    require(left.size()==3 && right.size()==3);
    for(auto part:{left,right}) require((part[0]|part[1]|part[2])==511);
    for(int x:left) for(int y:right) require(wt(x&y)==1);
    grids++;
}
void visit(V& rows,int used) {
    if(rows.size()==5) { if(used==9) test(rows); return; }
    if(used+2*(5-int(rows.size()))<9) return;
    for(int a=0;a<used;a++) for(int b=a+1;b<=min(used,8);b++)
        for(int c=b+1;c<=min(8,max(used,b+1));c++) {
            int x=(1<<a)|(1<<b)|(1<<c);
            bool ok=true;
            for(int y:rows) if(wt(x&y)>1) ok=false;
            for(int mask=1;mask<(1<<rows.size());mask++) {
                int t=x;
                for(int i=0;i<int(rows.size());i++) if(mask>>i&1) t^=rows[i];
                if(!t) ok=false;
            }
            if(!ok) continue;
            rows.push_back(x); visit(rows,max(used,c+1)); rows.pop_back();
        }
}
// Independent check of the binary row coset and difference constraints.
void coset() {
    V lines;
    for(int i=0;i<3;i++) {
        lines.push_back(7<<(3*i));
        lines.push_back(73<<i);
    }
    set<int> even{0};
    for(int x:lines) {
        set<int> old=even;
        for(int y:old) even.insert(y^x^lines[0]);
    }
    require(even.size()==16);
    set<int> columns;
    int fours=0,sixes=0;
    for(int x:even) {
        fours+=wt(x)==4; sixes+=wt(x)==6;
        int y=x^lines[0];
        if(wt(y)<=3) require(count(lines.begin(),lines.end(),y)==1);
        if(wt(x)==6) require(count(lines.begin(),lines.end(),511^x)==1);
    }
    for(int i=0;i<9;i++) {
        int col=0;
        for(int x:even) col=2*col+((x>>i)&1);
        require(col!=0 && columns.insert(col).second);
    }
    require(fours==9 && sixes==6);
    cout<<"grid space "<<even.size()<<" fours "<<fours<<" sixes "<<sixes
        <<" distinct nonzero columns "<<columns.size()<<endl;
}
int main() {
    coset();
    V a{7};
    visit(a,3);
    require(grids>0);
    cout<<"bases "<<bases<<" candidates "<<extensions<<" grid histories "<<grids<<endl;
}
