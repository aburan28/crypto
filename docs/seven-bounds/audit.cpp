// Primary decompositions and separate evaluations of all eight bins.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <vector>
using namespace std;
using Int=__int128_t;
struct Row {
    vector<int> indices;
    array<int,8> coeff;
};
vector<Row> rows;
void read_rows() {
    ifstream in("coeff.txt");
    for(string line;getline(in,line);) {
        istringstream data(line);
        Row r;
        string factors;
        data>>factors;
        for(size_t i=0;i<factors.size();){
            auto end=factors.find('x',i);
            auto s=factors.substr(i,end-i);
            if(s!="1") r.indices.push_back(s=="Z"?0:stoi(s.substr(1)));
            if(end==string::npos) break;
            i=end+1;
        }
        for(int& c:r.coeff) if(!(data>>c)) throw logic_error("row");
        rows.push_back(r);
    }
    if(rows.size()!=118) throw logic_error("file");
}
int total=0;
vector<int> factors;
// Each entry is a prime power. Count choices by divisibility.
void verify(int n) {
    ++total;
    array<int,73> killed{};
    killed.fill(1);
    for(int d:factors) {
        int p=2;
        while(d%p) ++p;
        for(int m=p;m<=d;m*=p)
            for(int k=0;k<=72;k+=m) killed[k]*=p;
    }
    if(killed[0]!=n) throw logic_error("order");
    array<Int,8> bins{};
    for(auto& r:rows) {
        Int maps=n;
        for(int k:r.indices) maps*=killed[k];
        for(int i=0;i<8;++i) bins[i]+=maps*r.coeff[i];
    }
    Int a=0,w=0;
    for(int i=0;i<8;++i) {
        int div=5040*(i+1);
        if(bins[i]<0 || bins[i]%div) throw logic_error("bin");
        bins[i]/=div;
        a+=bins[i];
        w+=bins[i]*(i+1);
    }
    Int den=Int(n)*n*n*n*n;
    if(162*a>=den || 64*w>=den || bins[6]) throw logic_error("global");
    if(3*killed[3]!=n && 512*a>=3*den) throw logic_error("second");
    if(3*killed[3]!=n && !(4*killed[3]==n && killed[2]==4) && 192*a>=den)
        throw logic_error("third");
    if(2*killed[2]!=n && 162*w>=den) {
        if(!((n==13 && w==2340) || (n==16 && w==6912) || (n==27 && w==94770)))
            throw logic_error("exception");
        cout<<"exception";
        for(int x:factors) cout<<" "<<x;
        cout<<" W "<<long(w)<<"\n";
    }
}
void split(int n,int remaining,int p,int cap) {
    if(remaining==1) {verify(n);return;}
    if(remaining%p!=0) {
        while(remaining%p) ++p;
        cap=remaining;
    }
    for(int d=p;d<=cap && remaining%d==0;d*=p) {
        factors.push_back(d);
        split(n,remaining/d,p,d);
        factors.pop_back();
    }
}
int main(){
    read_rows();
    for(int n=1;n<32768;++n) split(n,n,2,n);
    if(total!=73579) throw logic_error("group count");
    cout<<total<<" groups checked\n";
}
