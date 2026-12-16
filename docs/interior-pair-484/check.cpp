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
    Q L(121,2500);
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
    int hits[20]{},pairs=0,tests=0,cases=0,internal=0,crossings=0;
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
        array<int,3> order{1,2,3};
        do{
            for(int m:{1,3,25,1000})for(int k:{1,2,3,5,9,17,1000,-1,-2,-3,-4})
            for(int seed=0;seed<6;seed++){
                Q U=Q(484-14*seed)/10000;
                Q den=k==-4?Q(100,3):k==-1?Q(25,2):k==-2?Q(5):Q(2);
                Q ratio=k>0?Q(Q(1)/k):Q(Q(m)*(m+1)/(den*(m+1)*(m+1)-m));
                Q C=U/(m+1+ratio),B=m*C,D=C*ratio;
                Q K=square(1/B+1/C)*B*C*D/U;
                assert(ratio<=K&&3*K<=4);
                if(k<0)assert(K*den==1);
                Q size[4]{},mass[7]{},split=0;
                for(int i=0;i<3;i++){
                    int j=order[i];
                    Q rem=size[j]=i==0?B:i==1?C:D;
                    for(int v=0;v<7;v++)if(index[v]==j){
                        mass[v]=((v^a^b)<7&&v<(v^a^b))?Q(rem*(seed+1)/10):rem;
                        rem-=mass[v];
                        int h=v^a^b;
                        if(i<2&&h<v&&label(h,v)==label(a,b))
                            split+=2*mass[v]*mass[h]/square(size[j]);
                    }
                    assert(rem==0);
                }
                for(int mode=0;mode<5;mode++){
                    Q cuts[]={0,Q(3,100),Q(2,25),Q(1,5),Q(1,2),Q(4,3)};
                    if(K<cuts[mode]||K>cuts[mode+1])continue;
                    int row=2*split<=1?0:4*split<=3?1:8*split<=7?2:3;
                    int n=5*row+mode;
                    hits[n]++;cases++;
                    int weights[]={0,50,120,400,1000},scale[]={989,935,878,780,650};
                    int rates[]={24380,25466,27240,48290,74761,18285,19100,20430,27410,56071,15238,15917,17025,22842,46726,13714,14325,15323,20558,42053};
                    int offsets[]={0,0,0,0,0,0,3916,21531,83522,74761,0,5405,20696,74753,70276,0,2937,16148,62642,56071};
                    Q v=Q(scale[mode])/1000,lambda=Q(weights[mode])/1000;
                    Q rate=Q(rates[n])/1000000,extra=Q(offsets[n])/4000000;
                    Q w[]={0,v,v,v};
                    w[order[2]]=v*lambda;
                    Q total=0;
                    for(int x=1;x<=3;x++)total+=w[x]/size[x];
                    for(auto &[d,list]:edges){
                        if(d==label(a,b))continue;
                        Q P=0,light=0,heavy=0,energy=0,need=0;
                        int z=0;
                        for(auto [i,j]:list){
                            int x=index[i],y=index[j];
                            if(!x||!y){
                                int u=x?i:j;
                                heavy+=mass[u]*((seed+u+i)%4)/7;
                                continue;
                            }
                            Q q=std::min(mass[i],mass[j])*((seed+i+2*j)%5)/9;
                            P+=mass[i]*mass[j];
                            light+=q;
                            need+=q*(w[x]/size[x]+w[y]/size[y]);
                            energy+=square(q)/(mass[i]*mass[j]);
                            if(x!=y)z=6-x-y;
                        }
                        if(!P)continue;
                        Q s=heavy+light;
                        if(z){
                            bool side=z!=order[2];
                            Q fee=v*(rate+(side?extra:Q(0)));
                            Q direct=total-w[z]/size[z];
                            assert(P*(direct+size[z]*square(total)/(4*(1-w[z])))<=2*fee);
                            assert((need+w[z]*heavy/size[z])*s<=square(heavy)/size[z]+2*fee*energy);
                            crossings++;
                        }else{
                            assert(!row&&!heavy&&need*s<=2*v*rate*energy);
                            internal++;
                        }
                    }
                }
            }
        }while(next_permutation(order.begin(),order.end()));
    }
    for(int h:hits)assert(h>0);
    cout<<pairs<<" pairs, "<<tests<<" unsigned partitions, "<<cases<<" mass fixtures, "
        <<crossings<<" crossing and "<<internal<<" internal checks passed\n";
}
