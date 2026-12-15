// Exhaust all concrete coverings on nine labels, including every permutation
// of the six nonanchor labels. Compute determinantal divisors directly.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>
using namespace std;
using Row=array<int,11>;
using Key=tuple<int,int,int>;
map<Key,int> counts;
Row anchor{1,1,1};
int extensions=0;
void require(bool ok){ if(!ok) throw logic_error("pattern failure"); }
int common(const Row& a,const Row& b) {
    int result=0;
    for(int j=0;j<11;j++) result+=min(a[j],b[j]);
    return result;
}
Row triple(int a,int b,int c) {
    Row r{}; r[a]++; r[b]++; r[c]++; return r;
}
void boundary(const array<Row,3>& star) {
    // Orient one free variable in each outside pair. The other equals
    // the sum of the two opposite anchor letters minus this variable.
    array<Row,11> form{};
    for(int i:{0,1,2,9,10}) form[i][i]=1;
    for(int i=0;i<3;i++) {
        vector<int> endpoints;
        for(int j=3;j<9;j++) if(star[i][j]) endpoints.push_back(j);
        require(endpoints.size()==2);
        int a=endpoints[0],b=endpoints[1];
        form[a][a]=1; form[b][a]=-1;
        form[b][(i+1)%3]=form[b][(i+2)%3]=1;
    }
    for(int i=0;i<9;i++) for(int j=i;j<11;j++) for(int k=j;k<11;k++) {
        Row x=triple(i,j,k);
        if(common(x,anchor)>1) continue;
        bool ok=true;
        for(auto& r:star) if(common(x,r)>1) ok=false;
        if(!ok) continue;
        int g=0;
        for(int t=0;t<11;t++) g=gcd(g,form[i][t]+form[j][t]+form[k][t]-anchor[t]);
        require(g==1);
        extensions++;
    }
}
void check(array<Row,3> star) {
    Row mask=anchor;
    auto d=star;
    for(auto& r:d) for(int j=0;j<9;j++) {
        mask[j]|=r[j]; r[j]-=anchor[j];
    }
    int s=count_if(mask.begin(),mask.end(),[](int x){return x!=0;});
    int g2=0,g3=0;
    for(int i=0;i<9;i++) for(int j=0;j<i;j++) {
        Row minor{};
        for(int a=0;a<3;a++) {
            int b=(a+1)%3,c=(a+2)%3;
            minor[a]=d[b][i]*d[c][j]-d[c][i]*d[b][j];
            g2=gcd(g2,minor[a]);
        }
        for(int l=0;l<j;l++)
            g3=gcd(g3,minor[0]*d[0][l]+minor[1]*d[1][l]+minor[2]*d[2][l]);
    }
    require(g2>0);
    if(g3==0) {
        for(int i=0;i<3;i++) require(star[i][i]==3);
    } else if(g2==1 && g3==1) {
        if(s==9) boundary(star);
    } else if(g2==1 && g3==2) require(s<=6);
    else if(g2==2 && g3==4) {
        require(s==4);
        for(int i=0;i<3;i++) require(star[i][i]==2);
    } else require(g2==1 && s<=5);
    counts[{g2,g3,s}]++;
}
int main() {
    vector<Row> choices[3];
    for(int i=0;i<3;i++) for(int a=0;a<9;a++) for(int b=a;b<9;b++) {
        auto r=triple(i,a,b);
        if(common(r,anchor)==1) choices[i].push_back(r);
    }
    for(auto a:choices[0]) for(auto b:choices[1]) if(common(a,b)<=1)
        for(auto c:choices[2]) if(common(a,c)<=1 && common(b,c)<=1) check({a,b,c});
    int total=0;
    cout<<"g2 g3 support concrete\n";
    for(auto [key,n]:counts) {
        auto [g2,g3,s]=key;
        cout<<g2<<" "<<g3<<" "<<s<<" "<<n<<'\n';
        total+=n;
    }
    cout<<"total "<<total<<" extension checks "<<extensions<<'\n';
}
