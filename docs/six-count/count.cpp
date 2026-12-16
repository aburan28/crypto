// Exact formula and finite extremal check. Factor orders may be arbitrary.
#include <functional>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using Z=mpz_class;
using Group=vector<Z>;
Z size_of(const Group& f) {
    Z n=1;
    for(auto& d:f) n*=d;
    return n;
}
Z witnesses(const Group& f) {
    Z n=size_of(f);
    Z e[22]{};
    for(int j=1;j<=21;++j) {
        e[j]=1;
        for(auto& d:f) e[j]*=gcd(d,Z(j));
        for(int i=1;i<j;++i) if(j%i==0) e[j]-=e[i];
    }
    Z B=e[2]+1,T=e[3]+1;
    Z one=(T-1)*(n-3*B-(T-3)-2*e[4])-2*e[9];
    Z ten=e[7]*(n-7-6*e[2]-2*e[3]);
    Z eleven=n-e[15],twelve=n-e[18]-e[21];
    for(int i=1;i<=12;++i) eleven-=e[i];
    for(int i=1;i<=15;++i) twelve-=e[i];
    Z finite=3*e[12]+e[16]+(B-2)*e[8]+3*e[9]+4*e[14]+e[10];
    Z main_term=(B-1)*(T-1)*(T-3)*(T-5);
    if(main_term%4!=0 || one<0 || ten<0 || eleven<0 || twelve<0)
        throw logic_error("invalid count");
    return n*(one+ten+eleven+twelve+finite+main_term/4);
}

void print_group(const Group& f) {
    if(f.empty()) cout<<"C1";
    for(auto& d:f) cout<<"C"<<d;
}
// Enumerate invariant-factor chains with product <= limit.
void extend(Group& f,int remaining,int last,const function<void(const Group&)>& visit) {
    visit(f);
    for(int d=last==1?2:last;d<=remaining;d+=last) {
        f.push_back(d);
        extend(f,remaining/d,d,visit);
        f.pop_back();
    }
}

int main(int argc,char** argv) {
    Group f;
    if(argc>1) {
        for(int i=1;i<argc;++i) {
            Z d(argv[i],10);
            if(d<1) throw invalid_argument("positive cyclic orders required");
            f.push_back(d);
        }
        cout<<witnesses(f)<<"\n";
        return 0;
    }
    int total=0,exceptional=0;
    Z best=0,den=1;
    vector<Group> winners;
    extend(f,255,1,[&](const Group& g) {
        ++total;
        Z w=witnesses(g),n=size_of(g),n4=n*n*n*n;
        if(!g.empty() && g.back()==6 && n%4!=0) {
            ++exceptional;
            Z t=n/2;
            if(32*w!=16*t*(t-1)*(t-1)*(t-3)) throw logic_error("family");
            return;
        }
        if(w*den>best*n4) {best=w;den=n4;winners.clear();}
        if(w*den==best*n4) winners.push_back(g);
    });
    cout<<"groups "<<total<<" family "<<exceptional<<" outside maximum "<<mpq_class(best)/den<<" at";
    for(auto& g:winners) {cout<<" ";print_group(g);}
    cout<<"\n";
    extend(f,24,1,[&](const Group& g) {
        print_group(g);cout<<" "<<witnesses(g)<<"\n";
    });
    for(Group g:vector<Group>{{3,9},{3,3,3},{7,7},{3,3,6}}) {
        print_group(g);cout<<" "<<witnesses(g)<<"\n";
    }
}
