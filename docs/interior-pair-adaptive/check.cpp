// Classify actual directed differences without the quotient branching code.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
#include <vector>
#include <gmpxx.h>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using V=array<int,3>;
using Q=mpq_class;
V step(int i,int j){
    V v{};
    for(int k=0;k<3;k++)v[k]=((i>>k)&1)-((j>>k)&1);
    return v;
}
V label(int i,int j){return min(step(i,j),step(j,i));}
Q square(Q x){return x*x;}
int main(){
    map<V,vector<pair<int,int>>> edges;
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)edges[label(i,j)].push_back({i,j});
    int ties=0,branches[4]{},pairs=0,tests=0,cases=0;
    for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){
        ++pairs;
        // Build the three classes from disjoint pairs in the full cube.
        vector<int> seen(8),index(8);
        seen[a]=seen[b]=1;
        int next=0;
        for(int i=0;i<8;i++)if(!seen[i]){
            int j=i^a^b;
            assert(i!=j&&!seen[j]);
            seen[i]=seen[j]=1;
            index[i]=index[j]=++next;
        }
        assert(next==3);
        set<int> present(index.begin(),index.begin()+7);
        assert(present.size()==4);
        for(auto &[d,list]:edges){
            set<int> used;
            set<pair<int,int>> kinds;
            for(auto [i,j]:list){
                assert(used.insert(i).second&&used.insert(j).second);
                kinds.insert(minmax(index[i],index[j]));
            }
            for(auto [x,y]:kinds)for(auto [v,w]:kinds){
                if(x==y)assert(v==w);
                else if(x!=v||y!=w){
                    set<int> distinct{x,y,v,w};
                    assert(distinct.size()==4);
                }
            }
            if(d==label(a,b))for(auto [x,y]:kinds)assert(x==y);
            ++tests;
        }
        // Sum the tangent ceiling edge by edge on 6 orderings and
        // rational mass/arrival fixtures, including the split boundary.
        array<int,3> order{1,2,3};
        do{
            for(int m:{1,3,25,1000})for(int k:{1,19,20,21,26,27,39,40,41,1000,0})
            for(int n:{2,3})for(int seed=0;seed<5;seed++){

                Q U=Q(64)/(15625+seed*173);
                // Exact tie D/C = m(m+1)/(20(m+1)^2-m).
                Q r=k?Q(Q(1)/k):Q(Q(m)*(m+1)/(20*(m+1)*(m+1)-m));
                Q C=U/(m+1+r),B=m*C,D=C*r;
                Q K2=square(1/B+1/C)*B*C*D/U;
                Q K3=square(1/B+1/C+1/D)*B*C*D/U;
                assert(K2*K3==square(K2+(B+C)/U));
                assert(K2<=2&&K2>=r);
                if(k==0)assert(20*K2==1);
                if(n==2?20*K2>1:20*K2<1)continue;
                if(20*K2==1)ties++;
                branches[n]++;
                if(n==3)assert(20*K3<=441);
                Q size[4]{},arrival[4]{},mass[7]{},weight=0,H=0;
                for(int i=0;i<3;i++){
                    int j=order[i];
                    size[j]=i==0?B:i==1?C:D;
                    arrival[j]=Q((seed*(i+1))%5)/4;
                    if(i<n){weight+=1/size[j];H+=1-arrival[j];}
                    Q rem=size[j];
                    for(int v=0;v<7;v++)if(index[v]==j){
                        mass[v]=((v^a^b)<7&&v<(v^a^b))?Q(rem*(seed+1)/6):rem;
                        rem-=mass[v];
                    }
                    assert(rem==0);
                }
                auto selected=[&](int x){return n==3||x!=order[2];};
                Q cost=0;
                for(int i=0;i<7;i++)for(int j=0;j<i;j++){
                    int x=index[i],y=index[j];
                    if(!x||!y||label(i,j)==label(a,b))continue;
                    int multiplicity=selected(x)+selected(y);
                    if(!multiplicity)continue;
                    Q s,w;
                    if(x==y){s=square(U)/2;w=2/size[x];}
                    else{
                        int z=6-x-y;
                        s=Q(5,4)*arrival[z]*size[z]+Q(25,8)*size[x]*size[y];
                        w=weight;
                    }
                    cost+=square(w)*mass[i]*mass[j]*s/multiplicity;
                }
                Q bound=n==2?Q(Q(63,1000)*(2-H)+Q(1,25)):Q(Q(69,5)*(3-H)+Q(16,5));
                assert(cost<=U*bound);
                ++cases;
            }
        }while(next_permutation(order.begin(),order.end()));
    }
    assert(ties&&branches[2]&&branches[3]);
    cout<<branches[2]<<" two-class and "<<branches[3]<<" three-class checks including "<<ties<<" tie visits\n";
    cout<<pairs<<" pairs, "<<tests<<" unsigned label partitions, "
        <<cases<<" rational pooled bounds passed\n";
}
