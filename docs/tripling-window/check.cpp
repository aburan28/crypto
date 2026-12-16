#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <stdexcept>
#include <cmath>
using namespace std;
using Row=array<int,9>;
using Rows=vector<Row>;
void check(bool b){ if(!b) throw logic_error("verification failed"); }
int meet(Row x,Row y){
    int n=0;
    for(int i=0;i<9;i++) n+=min(x[i],y[i]);
    return n;
}
long bases,covered,dependent;
bool independent(const Rows& rows){
    Row piv[9]{};
    for(Row x:rows){
        int i=0;
        for(;i<9;i++) if(x[i]){
            if(!piv[i][i]) {piv[i]=x;break;}
            int a=x[i];
            for(int j=i;j<9;j++) x[j]=(x[j]*piv[i][i]-a*piv[i][j])%101;
        }
        if(i==9) return false;
    }
    return true;
}
void test(const Rows& rows,int s){
    bases++;
    Rows all=rows;
    int bound=s==9?81:27;
    for(int i=0;i<bound;i++){
        int a=i,total=1;
        Row x{};
        for(int j=int(rows.size())-1;j>=0;j--){
            int b=j?a%3:(total%3+3)%3;
            a/=3;
            total-=b;
            for(int h=0;h<s;h++) x[h]=(x[h]+b*rows[j][h])%3;
        }
        int wt=0;
        for(int b:x) wt+=b==1;
        if(wt!=3 || count(x.begin(),x.end(),2)) continue;
        bool ok=true;
        for(auto y:rows) if(meet(x,y)>1) ok=false;
        if(ok && find(all.begin(),all.end(),x)==all.end()) all.push_back(x);
    }
    if(all.size()<rows.size()+1) return;
    for(int j=0;j<s;j++){
        int n=0;
        for(auto x:all) n+=x[j]!=0;
        if(n<2) return;
    }
    covered++;
    if(independent(all)) return;
    dependent++;
    check(s==9 && all.size()==6);
    Rows a,b;
    for(auto x:all) (x==all.front() || !meet(x,all.front())?a:b).push_back(x);
    check(a.size()==3 && b.size()==3);
    for(auto part:{a,b}) for(auto x:part) for(auto y:part)
        if(x!=y) check(!meet(x,y));
    for(auto x:a) for(auto y:b) check(meet(x,y)==1);
}
void visit(Rows& rows,int used,int s){
    int left=(s+1)/2-int(rows.size());
    if(!left){if(used==s) test(rows,s);return;}
    if(used+2*left<s) return;
    for(int i=0;i<used;i++) for(int j=i+1;j<=min(used,s-1);j++)
        for(int h=j+1;h<=min(s-1,max(used,j+1));h++){
            Row x{};
            x[i]=x[j]=x[h]=1;
            bool ok=true;
            for(auto y:rows) if(meet(x,y)>1) ok=false;
            if(ok){
                rows.push_back(x);
                visit(rows,max(used,h+1),s);
                rows.pop_back();
            }
        }
}
void occupancy();
int main(){
    for(int s:{7,9}){
        bases=covered=dependent=0;
        Rows rows{s==7?Row{2,1}:Row{1,1,1}};
        visit(rows,s==7?2:3,s);
        cout<<s<<" sites, histories "<<bases<<", covered "<<covered<<", dependent candidates "<<dependent<<endl;
    }
    occupancy();
}
// Exact multinomial factorial moments up to roundoff, with three planted balls.
using Real=long double;
Real binomial(int n,int j,Real p){
    if(j<0 || j>n) return 0;
    return exp(lgammal(n+1.L)-lgammal(j+1.L)-lgammal(n-j+1.L)
               +j*log(p)+(n-j)*log1p(-p));
}
void occupancy(){
    cout<<"bins k ratios for factorial orders 1,2,3"<<endl;
    for(int l:{8,16,32,64}) for(int k:{l*l,l*l*l,2*l*l*l}){
        Real sums[4]{};
        for(int m=3;2*m<=k;m++){
            Real p=binomial(k-3,m-3,1.L/l);
            for(int j=1;j<=3;j++){
                p*=(l-j)*binomial(k-j*m,m,1.L/(l-j));
                sums[j]+=p;
            }
        }
        cout<<l<<" "<<k;
        for(int j=1;j<=3;j++){
            Real r=sums[j]*sqrt(j+1.L)*pow(sqrt(2*acos(-1.L)*k/l)/l,j);
            if(l==64 && k>=l*l*l) check(abs(r-1)<0.12L);
            cout<<" "<<double(r);
        }
        cout<<endl;
    }
}
