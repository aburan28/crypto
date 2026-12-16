// Directly enumerate four ordered letters in a bounded group K.
// Check the entire incidence distribution and its quadratic statistics.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;
using V=vector<int>;
void require(bool b) { if(!b) throw logic_error("block check"); }
void test(V factors) {
    int n=1;
    for(int m:factors) { cout<<"C"<<m; n*=m; }
    vector<V> plus_table(n,V(n));
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
        int stride=1;
        for(int m:factors) {
            plus_table[i][j]+=stride*((i/stride+j/stride)%m);
            stride*=m;
        }
    }
    auto add=[&](int a,int b){ return plus_table[a][b]; };
    V color(n);
    set<int> H;
    for(int i=0;i<n;i++) H.insert(color[i]=add(i,i));
    int h=H.size(),B=0;
    for(int v:H) B+=!color[v];
    map<V,long long> freq;
    for(int i=0;i<n;i++) for(int j=0;j<n;j++)
        for(int k=0;k<n;k++) for(int l=0;l<n;l++) {
            int s=add(add(i,j),add(k,l));
            V match;
            for(int x:{i,j,k,l}) if(color[color[x]]==s) match.push_back(color[x]);
            if(match.empty()) continue;
            sort(match.begin(),match.end());
            freq[match]++;
        }
    // Check absent signatures too.
    long long q=n/h,unit=q*q*q;
    map<V,long long> predicted;
    auto put=[&](V v,long long w){ if(w) predicted[v]=w*unit; };
    for(int v:H) {
        put({v,v,v,v},1);
        put({v},4*(h-B)*(h-2*B));
        put({v,v},6*(h-B));
        for(int w:H) if(w>v && color[w]==color[v]) {
            put({v,w},12*(h-B));
            put({v,v,w,w},6);
            for(int x:H) if(x>w && color[x]==color[v])
                for(int y:H) if(y>x && color[y]==color[v] && add(x,y)==add(v,w))
                    put({v,w,x,y},24);
        }
    }
    require(freq==predicted);
    for(int v:H) {
        long long hits=0,mass=0,squares=0;
        for(auto& [a,num]:freq) if(a.size()!=4 || a.front()!=a.back()) {
            int b=count(a.begin(),a.end(),v);
            hits+=num*(b!=0); mass+=num*b; squares+=num*b*b;
        }
        require(hits==unit*(h-1)*(4*h-2));
        require(mass==unit*4*(h*h-1));
        require(squares==mass+unit*12*(h-1));
        for(int w:H) if(w!=v) {
            long long cross=0;
            for(auto& [a,num]:freq)
                cross+=num*count(a.begin(),a.end(),v)*count(a.begin(),a.end(),w);
            require(cross==(color[w]==color[v] ? 12*h*unit : 0));
        }
    }
    cout<<" h="<<h<<" B="<<B<<" signatures="<<freq.size()<<" tuples="<<n*n*n*n<<'\n';
}
int main() {
    for(int n=1;n<=24;n++) test({n});
    for(V f:vector<V>{{2,2},{4,4},{4,8},{4,4,2},{3,3},{3,4},{3,8},{5,4},{6,4},{4,4,4}})
        test(f);
}
