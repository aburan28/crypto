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
    int count=0,slices=0;
    Q L(324,10000);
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
        for(int cut=0;cut<16;cut++){
            Q A=L*cut/16,T=L*(cut+1)/16;
            if(c+d<A||c+d>T)continue;
            Q V=S-2*A,F=d+(T-d)/3;
            Q K=std::max(Q(0),Q((1-(v+T)/a)/V));
            Q J=std::max(Q(0),Q((1-r-F/b)/V));
            Q P=K/a-square(K),R=J/b-square(J);
            if(P<0||R<0)continue;
            Q W=std::max(Q(0),Q(F-A));
            Q xx=square(K)*(V+2*(T-A)),yy=square(J)*(V+2*W);
            Q H=std::min({Q(P*T+R*F),Q(square(J)*T+R*F),Q(P*T+square(K)*F),
                         Q(P*F+square(J)*(T-F)+square(K)*F)});
            Q one=H+square(J)*(F-W-A);
            Q two=std::min(Q(K/a),Q(J/b))*F-square(K)*(T-A)-square(J)*W;
            assert(x>=xx&&y>=yy&&x+y>=xx+yy+2*std::max({Q(0),one,two}));
            slices++;
        }
        count++;
    }
    cout<<slices<<" exact slice checks, "<<count<<" joint contact fixtures passed\n";
}
// Generate six arbitrary other entries in addition to a distinguished
// step. Check the unrelaxed denominators before the common slack bound.
void slack(){
    int rows=0,tests=0;
    for(int h=0;h<=40;h++)for(int a=0;a<=h;a++)for(int t=0;t<=8;t++){
        Q z=Q(a)/20,total=Q(h)/20;
        Q loss=square(z)/8,sum=z;
        for(int k=0;k<6;k++){
            Q x=(total-z)*((t+3*k)%6+1);
            // The six weights consist of two groups of three.
            x/=3*(2*(t%3)+5);
            sum+=x;
            loss+=square(x)/8;
        }
        assert(sum==total);
        Q excess=std::max(Q(0),Q(z-Q(2,7)));
        assert(loss>=square(total)/56+7*square(excess)/48);
        ++rows;
    }
    for(int tilt:{4,5,6})for(int p=0;p<=16;p++)for(int k=0;k<=32;k++)
    for(int l=k;l<=32;l++){
        Q old=0;
        for(int j:{k,l}){
            Q z=Q(j)/16,m=2+Q(p)/16;
            Q penalty=m/14+7*square(std::max(Q(0),Q(z-Q(4,7))))/192;
            Q now=(m-penalty)*(10+8*z/tilt);
            assert(old<=now);
            old=now;
        }
        ++tests;
    }
    cout<<rows<<" slack rows, "<<tests<<" monotonicity checks passed"<<endl;
}
int main(){
    slack();
    contacts();
    map<V,vector<pair<int,int>>> edges;
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)edges[label(i,j)].push_back({i,j});
    int high=0,ties=0,branches[5]{},pairs=0,tests=0,cases=0;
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
            for(int m:{1,3,25,1000})for(int k:{1,2,3,5,8,9,10,16,17,18,1000,0,-1,-2,-3})
            for(int mode:{0,1,2,3,4})for(int seed=0;seed<5;seed++){

                Q U=Q(324-8*seed)/10000;
                // Solve for the four switching surfaces.
                Q den=k==0?Q(20):k==-1?Q(50,9):k==-2?Q(2):Q(100,9);
                Q r=k>0?Q(Q(1)/k):Q(Q(m)*(m+1)/(den*(m+1)*(m+1)-m));
                Q C=U/(m+1+r),B=m*C,D=C*r;
                Q K2=square(1/B+1/C)*B*C*D/U;
                Q K3=square(1/B+1/C+1/D)*B*C*D/U;
                assert(K2*K3==square(K2+(B+C)/U));
                assert(K2<=2&&K2>=r);
                if(k<=0)assert(den*K2==1);
                if(mode==0&&20*K2>1)continue;
                if(mode==1&&(20*K2<1||100*K2>9))continue;
                if(mode==2&&(50*K2<9||2*K2>1))continue;
                if(mode==4&&(100*K2<9||50*K2>9))continue;
                if(mode==3&&2*K2<1)continue;
                if(100*K2==9||50*K2==9||20*K2==1||2*K2==1)ties++;
                branches[mode]++;
                if(mode==3)assert(2*K3<=9);
                Q lambda=mode==0?Q(0):mode==1?Q(7,50):mode==4?Q(23,100):mode==2?Q(43,100):Q(7,10);
                Q eta=mode==1?Q(53,10000):mode==4?Q(151,10000):mode==2?Q(601,10000):mode==3?Q(1023,5000):lambda;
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
                Q share=(B+C)/U;
                assert(K2*share<=1);
                if(K2>=1)assert(4*share<=7-3*K2);
                Q x=weight*B*D/U,y=weight*C*D/U;
                assert(square(x)+square(y)<=square(std::min(K2,Q(1))+lambda));
                Q bc=1/B+1/C+eta/D;
                assert(3*K2<=4);
                assert(square(lambda+eta)<=4*eta);
                Q split=0;
                for(int i=0;i<7;i++)for(int j=0;j<i;j++){
                    int x=index[i];
                    if(x&&x==index[j]&&x!=order[2]&&label(i,j)==label(a,b))
                        split+=2*mass[i]*mass[j]/square(size[x]);
                }
                int part=mode==4?7:mode;
                bool rich=5*split>3;
                bool dense=4*split>3&&(mode<=1||mode==4);
                if(rich){
                    high++;
                    part=mode==0?(dense?6:4):mode==1?(dense?10:5):mode==2?9:mode==3?12:dense?11:8;
                }
                int price[]={0,60,46,41,0,60,0,56,56,46,60,56,41};
                Q rho=Q(price[part])/100;
                Q cost=0;
                map<V,Q> product;
                for(int i=0;i<7;i++)for(int j=0;j<i;j++){
                    int x=index[i],y=index[j];
                    if(x&&y&&x!=y)product[label(i,j)]+=mass[i]*mass[j];
                }
                for(int i=0;i<7;i++)for(int j=0;j<i;j++){
                    int x=index[i],y=index[j];
                    if(!x||!y||label(i,j)==label(a,b))continue;
                    int multiplicity=selected(x)+selected(y);
                    if(!multiplicity)continue;
                    Q s,w;
                    if(x==y){
                        assert(!rich);
                        s=square(U)/2;
                        w=2*(x==order[2]?lambda:Q(1))/size[x];
                    }else{
                        int z=6-x-y;
                        Q d=product.at(label(i,j)),factor=d/(size[x]*size[y]);
                        assert(factor<=1);
                        if(rich){
                            if(z==order[2])assert(factor<=(dense?Q(5,8):Q(7,10)));
                            else assert(factor<=(dense?Q(43,50):Q(19,20)));
                        }
                        bool steep=(mode==1||mode==2||mode==4)&&z!=order[2];
                        Q f=steep?Q(10,9):Q(5,4),g=steep?Q(50,9):Q(25,8);
                        // Assign the entire arrival allowance to each label for this
                        // fixture. Use the uniform matching ceiling on the first term.
                        Q ceiling=1;
                        if(rich)ceiling=z==order[2]?(dense?Q(5,8):Q(7,10)):(dense?Q(43,50):Q(19,20));
                        s=f*ceiling*arrival[z]*size[z]+g*d;
                        w=z==order[2]?bc:weight;
                        Q direct=(x==order[2]?lambda:Q(1))/size[x]+(y==order[2]?lambda:Q(1))/size[y];
                        assert(direct>=rho*w);
                    }
                    cost+=square(w)*mass[i]*mass[j]*s/multiplicity;
                }
                int slope[]={63,402,1149,1807,60,382,54,633,601,1092,345,544,1716},constant[]={99,98,193,272,59,48,52,109,63,138,43,57,210};
                Q bound=(slope[part]*(2+lambda-H)+constant[part])/1000;
                assert(cost<=U*bound);
                ++cases;
            }
        }while(next_permutation(order.begin(),order.end()));
    }
    assert(high>0);
    cout<<high<<" high split checks passed\n";
    assert(ties&&branches[0]&&branches[1]&&branches[2]&&branches[3]);
    cout<<branches[0]<<" sparse, "<<branches[1]<<" low, "<<branches[4]<<" middle, "<<branches[2]<<" high, "<<branches[3]<<" full checks including "<<ties<<" tie visits\n";
    cout<<pairs<<" pairs, "<<tests<<" unsigned label partitions, "
        <<cases<<" rational pooled bounds passed\n";
}
