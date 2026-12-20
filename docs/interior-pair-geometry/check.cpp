// Exact affine geometry, independent of the scalar inequalities.
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <vector>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using V=array<int,3>;
V diff(int a,int b){
    V v{};
    for(int k=0;k<3;k++)v[k]=((a>>k)&1)-((b>>k)&1);
    return v;
}
V cross(V a,V b){
    V v{};
    for(int i=0;i<3;i++){
        int j=(i+1)%3,k=(i+2)%3;
        v[i]=a[j]*b[k]-a[k]*b[j];
    }
    return v;
}
V line(int a,int b,int u){
    V v=cross(diff(b,a),diff(u,a)), w=cross(diff(a,b),diff(u,a));
    return min(v,w);
}
int main(){
    int axes=0;
    int pairs=0, choices=0, degreeTests=0;
    for(int u=0;u<7;u++){
        set<V> incoming;
        for(int v=0;v<7;v++)if(v!=u)
            assert(incoming.insert(min(diff(u,v),diff(v,u))).second);
    }
    set<V> labels;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(i!=j)
        labels.insert(diff(i,j));
    for(V w:labels){
        set<int> used;
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(diff(i,j)==w){
            assert(used.insert(i).second);
            assert(used.insert(j).second);
        }
    }
    for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){
        ++pairs;
        set<V> classes;
        for(int u=0;u<7;u++)if(u!=a&&u!=b){
            V c=line(a,b,u);
            assert(c!=V{});
            classes.insert(c);
        }
        assert(classes.size()>=3);
        // For an edge between two distinct classes, any heavy
        // contacts on its unsigned label belong to a third one.
        for(int i=0;i<7;i++)for(int j=0;j<7;j++){
            V u=line(a,b,i),v=line(a,b,j);
            if(u==V{}||v==V{}||u==v)continue;
            for(int h:{a,b})for(int k=0;k<7;k++)
                if(diff(i,j)==diff(h,k)||diff(j,i)==diff(h,k)){
                    V w=line(a,b,k);
                    assert(w!=u&&w!=v&&w!=V{});
                }
        }
        int horizontal=0;
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)
            if(i!=a&&i!=b&&j!=a&&j!=b&&diff(i,j)==diff(a,b))horizontal++;
        if(horizontal>=2){
            ++axes;
            assert(__builtin_popcount(a^b)==1 && classes.size()==3);
        }
        for(V c:classes){
            vector<int> group;
            for(int u=0;u<7;u++)if(line(a,b,u)==c)group.push_back(u);
            assert(group.size()<=2);
            // For every light vertex, enumerate all neighbors on
            // unsigned labels used by this class for heavy contacts.
            set<V> contacts;
            for(int u:group)for(int h:{a,b})
                contacts.insert(min(diff(u,h),diff(h,u)));
            for(int i=0;i<7;i++)if(i!=a&&i!=b){
                set<V> neighbors;
                for(int j=0;j<7;j++)if(j!=a&&j!=b&&j!=i){
                    if(contacts.count(min(diff(i,j),diff(j,i))))
                        neighbors.insert(line(a,b,j));
                }
                assert(neighbors.size()<=2);
                if(line(a,b,i)==c)assert(neighbors.empty());
                degreeTests++;
            }
            // No further light class in the first plane.
            for(V e:classes)assert(e==c || cross(c,e)!=V{});
            // Two members of this class can also have opposite
            // projections. Their step never meets a heavy site.
            for(int i:group)for(int j:group)if(i!=j)
                for(int h:{a,b})for(int v=0;v<7;v++)if(v!=a&&v!=b)
                    assert(diff(i,j)!=diff(h,v));
            bool independent=false;
            for(V e:classes)if(cross(c,e)!=V{}){
                independent=true;
                choices++;
            }
            assert(independent);
            for(int u:group)for(int h:{a,b}){
                V w=diff(u,h);
                for(int v=0;v<7;v++)for(int g:{a,b})
                    if(diff(v,g)==w||diff(g,v)==w)assert(line(a,b,v)==c);
            }
            for(int u:group)for(int v=0;v<7;v++)
                if(u!=v&&cross(diff(u,v),diff(a,b))==V{}){
                    assert(line(a,b,v)==c);
                    assert(diff(u,v)==diff(a,b)||diff(u,v)==diff(b,a));
                }
        }
    }
    cout<<axes<<" two-edge axes verified\n";
    cout<<labels.size()<<" directed matchings, "<<pairs<<" pairs, "
        <<choices<<" ordered independent classes, "<<degreeTests<<" degree tests\n";
}
