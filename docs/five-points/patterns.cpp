#include <gmpxx.h>
#include <algorithm>
#include <cstdlib>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using Q=mpq_class;
struct P:vector<Q>{
    P(int a=0){if(a)push_back(a);}
    void trim(){while(size()&&back()==0)pop_back();}
};
P operator+(P a,const P& b){
    a.resize(max(a.size(),b.size()));
    for(size_t i=0;i<b.size();i++)a[i]+=b[i];
    a.trim();return a;
}
P operator*(const P& a,const P& b){
    P z;z.resize(a.size()+b.size());
    for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++)z[i+j]+=a[i]*b[j];
    z.trim();return z;
}
P operator-(const P& a,const P& b){return a+P(-1)*b;}
P divide(P a,const P& b,bool rem=false){
    assert(b.size());
    P z;z.resize(a.size());
    while(a.size()>=b.size()){
        size_t k=a.size()-b.size();Q f=a.back()/b.back();z[k]=f;
        for(size_t j=0;j<b.size();j++)a[j+k]-=f*b[j];
        a.trim();
    }
    if(rem)return a;
    assert(a.empty());z.trim();return z;
}
P common(P a,P b){
    while(b.size()){P c=divide(a,b,true);a=b;b=c;}
    if(a.size()){Q c=a.back();for(auto& v:a)v/=c;}
    return a;
}
P strip(P a,const P& b){
    while(a.size()>1){
        P d=common(a,b);
        if(d.size()==1)break;
        a=divide(a,d);
    }
    return a;
}
// Expressions a+b theta with theta^2=D.
P D;
struct E{
    P a,b;
    E(P u=0,P v=0):a(u),b(v){}
};
E operator+(E x,E y){return {x.a+y.a,x.b+y.b};}
E operator-(E x,E y){return {x.a-y.a,x.b-y.b};}
E operator*(E x,E y){return {x.a*y.a+D*x.b*y.b,x.a*y.b+x.b*y.a};}
P normE(E x){return x.a*x.a-D*x.b*x.b;}
struct F{
    E a,b;
    F(E n,E d=E(1)):a(n),b(d){}
    F(int n):F(E(n)){}
};
F operator/(F x,F y){return {x.a*y.b,x.b*y.a};}
F operator*(F x,F y){return {x.a*y.a,x.b*y.b};}
F operator-(F x,F y){return {x.a*y.b-x.b*y.a,x.b*y.b};}
F flip(F x){return F(1)-x;}
const int I[]={0,2,0,1,0,1,0,1,2,3};
const int J[]={1,3,2,3,3,2,4,4,4,4};
struct Event {E eq;int i,j;};
int cases=0,bad=0,multi=0;
void verify(const vector<Event>& events,const vector<bool>& holds,int chart){
    int group[10],spec[10]={},same[10][10]={};
    for(int i=0;i<10;i++)group[i]=i;
    for(int k=0;k<(int)events.size();k++)if(holds[k]){
        int i=events[k].i,j=events[k].j;
        if(i==j){spec[i]++;continue;}
        same[i][j]++;
        int a=group[i],b=group[j];
        for(int& v:group)if(v==b)v=a;
    }
    assert(same[1][0]==2);
    int hit=0,sp=0,missing=0;
    for(int i=0;i<10;i++)if(group[i]==group[0]){
        sp+=spec[i];
        for(int j=0;j<i;j++)hit+=same[i][j]==2;
    }else missing++;
    cases++;
    bool payment=(group[2]!=group[0]&&group[3]!=group[0])||
                 (group[4]!=group[0]&&group[5]!=group[0]);
    if(hit>=2){
        multi++;
        if(hit!=2 || sp!=0 || !payment)bad++;
    }else if(sp && (!payment || (sp>=2 && missing<3)))bad++;
    if(bad) {cerr<<"uncovered case in chart "<<chart<<endl;exit(1);}
}
bool zero(P a,const P& d){return a.empty()||(d.size()&&divide(a,d,true).empty());}
void split(vector<P>& pieces,P f){
    if(f.size()<2)return;
    size_t n=pieces.size();
    for(size_t i=0;i<n;i++){
        P d=common(pieces[i],f);
        if(d.size()<=1)continue;
        if(d.size()!=pieces[i].size()){
            pieces.push_back(divide(pieces[i],d));pieces[i]=d;
        }
        f=strip(f,d);
    }
    if(f.size()>1){
        P deriv;for(size_t i=1;i<f.size();i++)deriv.push_back(f[i]*i);
        pieces.push_back(divide(f,common(f,deriv)));
    }
}
void run(vector<F> z,int chart){
    vector<E> avoid;
    for(int i=0;i<5;i++){
        avoid.push_back(z[i].a);avoid.push_back(z[i].b);avoid.push_back(flip(z[i]).a);
        for(int j=0;j<i;j++)avoid.push_back((z[i]-z[j]).a);
    }
    for(auto& a:avoid)if(normE(a).empty())return;
    vector<Event> events;
    for(int side=0;side<2;side++){
        vector<F> ratios;
        for(int i=0;i<10;i++){
            F r=z[I[i]]/z[J[i]];
            events.push_back({r.a+r.b,i,i});
            for(int j=0;j<i;j++){
                F t=ratios[j];
                events.push_back({(r-t).a*(r*t-F(1)).a,i,j});
            }
            ratios.push_back(r);
        }
        for(auto& x:z)x=flip(x);
    }
    vector<P> pieces;
    vector<E> tests=avoid;
    for(auto& e:events)tests.push_back(e.eq);
    vector<bool> generic;
    for(auto& e:events)generic.push_back(normE(e.eq).empty());
    verify(events,generic,chart);
    // Refine all exceptional parameter sets.
    for(auto& a:tests){
        P t=D.empty()?a.a:normE(a),u=a.b;
        for(auto& ban:avoid)if(ban.b.empty()){t=strip(t,ban.a);u=strip(u,ban.a);}
        split(pieces,t);split(pieces,u);
    }
    for(size_t i=0;i<pieces.size();i++){
        P d=pieces[i];
        int pivot=-1;
        for(int j=0;j<(int)tests.size();j++)
            if(zero(normE(tests[j]),d)&&!zero(tests[j].b,d)){pivot=j;break;}
        if(pivot>=0){
            auto g=tests[pivot];
            for(auto& a:tests)if(zero(normE(a),d)&&!zero(a.b,d)){
                P h=common(d,g.a*a.b-g.b*a.a);
                if(h.size()>1&&h.size()<d.size()){
                    pieces.push_back(divide(d,h));d=h;
                }
            }
        }
        for(int sign:{1,-1}){
            vector<bool> holds;
            bool valid=true;
            for(int j=0;j<(int)tests.size();j++){
                auto a=tests[j];
                bool yes=zero(D.empty()?a.a:normE(a),d);
                if(yes&&!zero(a.b,d)){
                    auto g=tests[pivot];
                    yes=zero(g.a*a.b-P(sign)*g.b*a.a,d);
                }
                if(j<(int)avoid.size()){if(yes){valid=false;break;}}
                else holds.push_back(yes);
            }
            if(valid)verify(events,holds,chart);
            if(pivot<0)break;
        }
    }
}
int main(){
    P s;s.push_back(0);s.push_back(1);
    E S(s);
    F x(S+E(1),E(1)-S),y=F(E(-1)*S)*x;
    vector<F> z={x,y,x/F(S),y/F(S)};
    int chart=0;
    for(int side=0;side<2;side++)for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int k=0;k<4;k++)if(j!=k){
        auto f=[&](F a){return side?flip(a):a;};
        auto v=z;v.push_back(f(f(z[i])*f(z[j])/f(z[k])));
        run(v,chart++);
    }
    cout<<"internal "<<cases<<endl;
    // External special pair x, -x. Variable d=(1+x)/(1-x).
    F X(S-E(1),S+E(1)),d(S);
    auto outside=[&](F h){
        F Y=F(1)-(X-h);
        run({X,Y,X/h,Y/h,F(-1)*X},chart++);
    };
    for(F t:{d,1/d,d*d})outside((d-1-2*t)/(d-(-1)));
    outside(-1/d);outside(-1*d);outside(-1/(d*d));
    for(F u:{d,d*d})outside((d-1)/(d-(-1)-2*u));
    outside((d*(d-1))/(d*(d-(-1))-2));
    // d=-st or d=-1/(st) with 2t=d-1-(d+1)s
    E theta(0,1);
    auto root=[&](E A,E B,E C){
        D=(B*B-E(4)*A*C).a;return F(theta-B,E(2)*A);
    };
    // For d=-st discard s=-1, leaving s=2d/(d+1).
    outside((2*d)/(d-(-1)));
    outside(root(S*(S+E(1)),S*(E(1)-S),E(-2)));
    cout<<"external cumulative "<<cases<<endl;
    // Two collisions
    F a=root(S-E(1),E(-1)*S*(S+E(1)),S*(S+E(1)));
    F b=F(S)-a-(-1),c=a/F(S);
    run({a,b,c,b/F(S),c*a/b},chart++);
    assert(chart==108 && cases==1737 && multi==2 && bad==0);
    cout<<"charts "<<chart<<" cases "<<cases<<" multi "<<multi<<" bad "<<bad<<"\n";
}
