// Fix ABC. Name all further letters in order of first occurrence.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
using namespace std;
using Row=array<int,15>;
Row rows[5],diffs[4];
map<int,int> histogram;
int stars=0,small=0;

int divisor(int n){
    for(int i=0;i<4;++i) for(int j=0;j<n;++j) diffs[i][j]=rows[i+1][j]-rows[0][j];
    int g=0;
    for(int omit=0;omit<4;++omit) {
        auto& a=diffs[(omit+1)%4];
        auto& b=diffs[(omit+2)%4];
        auto& c=diffs[(omit+3)%4];
        for(int i=0;i<n;++i) for(int j=0;j<i;++j) for(int k=0;k<j;++k) {
            int det=a[i]*(b[j]*c[k]-b[k]*c[j])-a[j]*(b[i]*c[k]-b[k]*c[i])
                   +a[k]*(b[i]*c[j]-b[j]*c[i]);
            g=gcd(g,det);
            if(g==1) return 1;
        }
    }
    return g;
}
void check(int n){
    int g=divisor(n);
    ++histogram[g];
    if(g>=1 && g<=3) return;
    int pure=0,odd[15]{},repeats=0;
    for(int i=1;i<5;++i) {
        int top=*max_element(rows[i].begin(),rows[i].end());
        pure+=top==3;
        if(top>=2) {
            ++repeats;
            for(int j=0;j<n;++j) odd[j]+=rows[i][j]%2;
        }
    }
    if(g==6 && pure>=3) return;
    if(g==9 && pure>=4) return;
    if(g==4 && repeats==4) {
        if(*max_element(odd,odd+n)==4) {++stars;return;}
        if(n==4) {++small;return;}
    }
    throw logic_error("local lemma");
}
void extend(int depth,int n) {
    if(depth==5) {check(n);return;}
    for(int a=0;a<=n;++a) for(int b=a;b<=max(n,a+1);++b)
        for(int c=b;c<=max(n,b+1);++c) {
            Row v{};++v[a];++v[b];++v[c];
            bool ok=true;
            for(int i=0;i<depth;++i) {
                int shared=0;
                for(int j=0;j<n;++j) shared+=min(v[j],rows[i][j]);
                if(shared>1) ok=false;
            }
            if(ok) {rows[depth]=v;extend(depth+1,max(n,c+1));}
        }
}
int main(){
    rows[0][0]=rows[0][1]=rows[0][2]=1;
    extend(1,3);
    for(auto [g,n]:histogram) cout<<g<<" "<<n<<"\n";
    cout<<"common odd "<<stars<<" four letters "<<small<<"\n";
}
