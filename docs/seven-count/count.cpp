// Arbitrary-precision evaluation of coeff.txt and an independent eight-gap formula.
#include <algorithm>
#include <array>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>
using namespace std;
using Z=mpz_class;
using Group=vector<Z>;
struct Term {
    vector<int> factors; // 0 denotes a free generator.
    array<long long,9> coefficients{};
};
vector<Term> read_table() {
    ifstream input("coeff.txt");
    vector<Term> table;
    for(string type;input>>type;) {
        Term t;
        replace(type.begin(),type.end(),'x',' ');
        istringstream in(type);
        for(string s;in>>s;) {
            if(s=="1") continue;
            t.factors.push_back(s=="Z"?0:stoi(s.substr(1)));
        }
        for(int j=1;j<=8;++j)
            if(!(input>>t.coefficients[j])) throw logic_error("short row");
        table.push_back(t);
    }
    if(table.size()!=118) throw logic_error("expected coeff.txt in current directory");
    return table;
}
struct GroupData {
    Group f;
    Z n=1;
    map<int,Z> cache;
    explicit GroupData(const Group& g):f(g) {
        for(auto& d:f) {
            if(d<1) throw invalid_argument("positive orders required");
            n*=d;
        }
        cache[0]=n;
    }
    Z H(int k) {
        auto it=cache.find(k);
        if(it!=cache.end()) return it->second;
        Z z=1;
        for(auto& d:f) z*=gcd(d,Z(k));
        return cache[k]=z;
    }
    Z eight() {
        Z e=H(4)-H(2), good=n*e;
        array<Z,10> exact{};
        for(int k=1;k<=9;++k) {
            if(k%2) exact[k]=4*e*H(k);
            else exact[k]=e*H(k)+H(2)*(H(2*k)-H(k))+2*(H(4*k)-H(2*k));
            for(int d=1;d<k;++d) if(k%d==0) exact[k]-=exact[d];
            if(k!=8) good-=exact[k];
        }
        if(n*good%8!=0) throw logic_error("parameter count");
        return n*good/8;
    }
    void output(const vector<Term>& table) {
        array<Z,9> a{};
        for(auto& t:table) {
            Z maps=1;
            for(int d:t.factors) maps*=H(d);
            for(int j=1;j<=8;++j) a[j]+=maps*Z(long(t.coefficients[j]));
        }
        Z pairs=0;
        mpz_bin_ui(a[0].get_mpz_t(),n.get_mpz_t(),7);
        for(int j=1;j<=8;++j) {
            a[j]*=n;
            if(a[j]<0 || a[j]%(5040*j)!=0) throw logic_error("bin");
            a[j]/=5040*j;
            a[0]-=a[j];
            pairs+=j*a[j];
        }
        if(a[0]<0 || a[5]!=n*(H(13)-1) || a[7]!=0 || a[8]!=eight())
            throw logic_error("structural check");
        for(auto& d:f) cout<<"C"<<d;
        for(auto& x:a) cout<<" "<<x;
        cout<<" "<<pairs<<"\n";
    }
};
int main(int argc,char** argv) {
    auto table=read_table();
    if(argc>1) {
        Group f;
        for(int i=1;i<argc;++i) f.emplace_back(argv[i],10);
        GroupData(f).output(table);
        return 0;
    }
    string line;
    while(getline(cin,line)) {
        istringstream in(line);
        Group f;
        for(Z x;in>>x;) f.push_back(x);
        if(!f.empty()) GroupData(f).output(table);
    }
}
