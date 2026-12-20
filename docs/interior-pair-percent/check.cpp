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
// Generate heavy submatrices with a prescribed mutual entry and
// split the rest of the light mass between loops and other entries.
void contacts(){
    int count=0;
    Q L(1,100);
    for(int i=1;i<=9;i++)for(int j=0;j<=12;j++)
    for(int n=0;n<=8;n++)for(int m=0;m+n<=8;m++)for(int tail:{0,1,2}){
        Q U=L*(9+i)/18,a=(1-U)*(20-i)/20,b=1-a-U;
        Q c=n*U/8,d=m*U/8,r=Q(j)/16,v=b*r;
        Q u=1-(v+c)/a,w=1-r-d/b;
        Q s=a*u+b*w+(U-c-d)*tail/2;
        Q x=square(u)/s,y=square(w)/s;
        Q S=1-2*v,k=(1-(v+L)/a)/S,h=(1-r-L/b)/S;
        Q p=k/a-square(k),q=h/b-square(h);
        if(p<0||q<0)continue;
        Q X=square(k)*(S+2*L),Y=square(h)*(S+2*L);
        Q gain=2*L*min({Q(p+q),Q(p+square(h)),Q(q+square(k))});
        assert(x>=X&&y>=Y&&x+y>=X+Y+gain);
        assert(a*x+b*y>=a*X+b*Y+b*gain);
        assert(x<2&&y<2);
        auto circle=[](Q t)->Q{return t/(1-square(t)/8);};
        assert(circle(x)+circle(y)>=circle(X)+circle(Y)+gain*(1+3*square(min(X,Y))/8));
        count++;
    }
    cout<<count<<" joint contact fixtures passed\n";
}
int main(){
    contacts();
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
            for(int m:{1,3,25,1000})for(int k:{1,2,3,5,8,9,10,16,17,18,1000,0,-1})
            for(int mode:{0,1,2})for(int seed=0;seed<5;seed++){

                Q U=Q(1)/(100+seed*10);
                // Solve for the two switching surfaces.
                int den=k==0?9:2;
                Q r=k>0?Q(Q(1)/k):Q(Q(m)*(m+1)/(den*(m+1)*(m+1)-m));
                Q C=U/(m+1+r),B=m*C,D=C*r;
                Q K2=square(1/B+1/C)*B*C*D/U;
                Q K3=square(1/B+1/C+1/D)*B*C*D/U;
                assert(K2*K3==square(K2+(B+C)/U));
                assert(K2<=2&&K2>=r);
                if(k<=0)assert(den*K2==1);
                if(mode==0&&9*K2>1)continue;
                if(mode==1&&(9*K2<1||2*K2>1))continue;
                if(mode==2&&2*K2<1)continue;
                if(9*K2==1||2*K2==1)ties++;
                branches[mode]++;
                if(mode==2)assert(2*K3<=9);
                Q lambda=mode==0?Q(0):mode==1?Q(3,10):Q(1);
                Q size[4]{},arrival[4]{},mass[7]{},weight=0,H=0;
                for(int i=0;i<3;i++){
                    int j=order[i];
                    size[j]=i==0?B:i==1?C:D;
                    arrival[j]=Q((seed*(i+1))%5)/4;
                    Q coeff=i<2?Q(1):lambda;
                    weight+=coeff/size[j];
                    H+=coeff*(1-arrival[j]);
                    Q rem=size[j];
                    for(int v=0;v<7;v++)if(index[v]==j){
                        mass[v]=((v^a^b)<7&&v<(v^a^b))?Q(rem*(seed+1)/6):rem;
                        rem-=mass[v];
                    }
                    assert(rem==0);
                }
                auto selected=[&](int x){return mode!=0||x!=order[2];};
                Q K=square(weight)*B*C*D/U;
                assert(K*K2==square(K2+lambda*(B+C)/U));
                if(mode==1){
                    assert(900*K<=1369);
                    assert(10*weight*B*C<=37*U);
                    assert(10*weight*B*D<=13*U);
                    assert(10*weight*C*D<=13*U);
                }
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
                Q bound;
                if(!mode)bound=(139*(2-H)+91)/1000;
                if(mode==1)bound=(951*(3-H)+275)/1000;
                if(mode==2)bound=(2813*(3-H)+450)/1000;
                assert(cost<=U*bound);
                ++cases;
            }
        }while(next_permutation(order.begin(),order.end()));
    }
    assert(ties&&branches[0]&&branches[1]&&branches[2]);
    cout<<branches[0]<<" sparse, "<<branches[1]<<" fractional, "<<branches[2]<<" full checks including "<<ties<<" tie visits\n";
    cout<<pairs<<" pairs, "<<tests<<" unsigned label partitions, "
        <<cases<<" rational pooled bounds passed\n";
}
