#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <vector>
using namespace std;
using I=__int128_t;
using Group=vector<int>;
constexpr int scale=5040*840;
struct Term {
    vector<int> factors;
    long long d=0,w=0;
};
vector<Term> terms;
void load() {
    ifstream in("coeff.txt");
    long long upper[2][4]{},absolute[4]{};
    for(string label;in>>label;) {
        Term t;
        replace(label.begin(),label.end(),'x',' ');
        istringstream parts(label);
        for(string s;parts>>s;) if(s!="1")
            t.factors.push_back(s=="Z"?0:stoi(s.substr(1)));
        long long mass=0;
        for(int j=1;j<=8;++j) {
            long long c;
            if(!(in>>c)) throw logic_error("input");
            t.d+=(840/j)*c;t.w+=840*c;
            mass+=840*abs(c);
        }
        int r=t.factors.size();
        if(r<4) {
            upper[0][r]+=max(0LL,t.d);
            upper[1][r]+=max(0LL,t.w);
            absolute[r]+=mass;
        }
        terms.push_back(t);
    }
    if(terms.size()!=118) throw logic_error("coeff.txt");
    for(auto& u:upper) {
        cout<<"positive ceilings";
        for(auto v:u) cout<<" "<<(v+scale-1)/scale;
        cout<<"\n";
    }
    cout<<"absolute ceilings";
    for(auto v:absolute) cout<<" "<<(v+scale-1)/scale;
    cout<<"\n";
}
long long tested=0,families[4]{};
vector<Group> ties[2];
void check(const Group& g,int n) {
    ++tested;
    int h[73];
    for(int k=0;k<=72;++k) {
        h[k]=1;
        for(int x:g) h[k]*=gcd(k,x);
    }
    I d=0,w=0;
    for(auto& t:terms) {
        I m=1;
        for(int k:t.factors) m*=h[k];
        d+=m*t.d; w+=m*t.w;
    }
    if(d<0 || w<d || (d*n)%scale || (w*n)%scale) throw logic_error("count");
    if(n==2*h[2]) {++families[0];return;}
    if(n==3*h[2]) {++families[3];return;}
    if(n==3*h[3]) {++families[1];return;}
    if(n==4*h[3] && h[2]==4) {++families[2];return;}
    I den=I(n)*n*n*n*scale;
    if(192*d>=den || 162*w>=den) {
        for(int x:g) cout<<"C"<<x;
        cout<<" "<<long(d*n/scale)<<" "<<long(w*n/scale)<<"\n";
        if(192*d>=den) ties[0].push_back(g);
        if(162*w>=den) ties[1].push_back(g);
    }
}
void chains(Group& g,int n,int last){
    check(g,n);
    for(int d=last==1?2:last;d<=32767/n;d+=last) {
        g.push_back(d);chains(g,n*d,d);g.pop_back();
    }
}
// For base x C_p^r substitute X=p^r in each kernel-size product.
// Print ascending coefficients of 6 times A/n and W/n.
void polynomial(Group base,int p) {
    long long a[5]{},b[5]{};
    for(auto& t:terms) {
        long long v=1;
        int k=0;
        for(int m:t.factors) {
            for(int d:base) v*=gcd(d,m);
            k+=m%p==0;
        }
        a[k]+=t.d*v;b[k]+=t.w*v;
    }
    for(int d:base) cout<<"C"<<d;
    cout<<" with C"<<p<<"^r";
    for(auto u:{a,b}) {
        cout<<" |";
        for(int i=0;i<=4;++i) {
            if(6*u[i]%scale) throw logic_error("scale");
            cout<<" "<<6*u[i]/scale;
        }
    }
    cout<<"\n";
}
int main(){
    load();
    polynomial({4},2);
    polynomial({9},3);
    polynomial({2,2},3);
    polynomial({3},2);
    Group g;
    chains(g,1,1);
    cout<<"tested "<<tested<<" families";
    for(auto v:families) cout<<" "<<v;
    cout<<" exceptions "<<ties[0].size()<<" "<<ties[1].size()<<"\n";
    if(!ties[0].empty() || ties[1]!=vector<Group>{{4,4},{13}})
        throw logic_error("exception list");
}
