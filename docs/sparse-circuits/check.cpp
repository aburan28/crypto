// Binary near-extremal bases, ternary grid partitions and two small circuits.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
using V=vector<int>;
void check(bool x){if(!x)throw logic_error("certificate");}
int wt(int x){return __builtin_popcount(unsigned(x));}
int histories;
void visit(V& rows,int used,int s){
    int left=(s+1)/3+1-int(rows.size());
    if(used+3*left<s)return;
    if(!left){
        histories++;
        for(int mask=0;mask<(1<<rows.size());mask++)if(wt(mask)>=3 && wt(mask)%2){
            int x=0;
            for(int j=0;j<int(rows.size());j++)if((mask>>j)&1)x^=rows[j];
            bool possible=wt(x)<=3;
            for(int y:rows)if(wt(x&y)>1)possible=false;
            check(!possible);
        }
        return;
    }
    for(int a=0;a<=min(s-1,used);a++)
    for(int b=a+1;b<=min(s-1,max(a+1,used));b++)
    for(int c=b+1;c<=min(s-1,max(b+1,used));c++){
        int x=(1<<a)|(1<<b)|(1<<c);
        bool ok=true;
        for(int y:rows)if(wt(x&y)>1)ok=false;
        if(ok){rows.push_back(x);visit(rows,max(used,c+1),s);rows.pop_back();}
    }
}
int dim(V rows){
    array<array<int,9>,9> piv{};
    int r=0;
    for(int x:rows){
        array<int,9> a{};
        for(int j=0;j<9;j++)a[j]=((x>>j)&1)-((rows.front()>>j)&1);
        for(int i=0;i<9;i++)if(a[i]){
            if(!piv[i][i]){piv[i]=a;r++;break;}
            int d=a[i];
            for(int j=i;j<9;j++)a[j]=(a[j]*piv[i][i]-d*piv[i][j])%3;
        }
    }
    return r;
}
void grid(){
    V lines{7,56,448,73,146,292};
    int tests=0,pass=0;
    V order(9);iota(order.begin(),order.end(),0);
    do{
        if(order[0]!=0 || order[1]>order[2] || order[3]>order[6] || order[1]>order[3])continue;
        V other;
        for(int line:lines){
            int t=0;
            for(int i=0;i<9;i++)if((line>>i)&1)t|=1<<order[i];
            other.push_back(t);
        }
        // Compare differences, allowing the new grid its own target.
        // Compute the joint span by representing it via explicit row pairs below.
        bool ok=true;
        for(int x:other){
            // A vector belongs to the difference space iff it is additive
            // in row and column coordinates and its diagonal sum is zero.
            int a[9];
            for(int j=0;j<9;j++)a[j]=((x>>j)&1)-((other.front()>>j)&1);
            for(int j=0;j<9;j++)if((a[j]-a[j/3*3]-a[j%3]+a[0])%3)ok=false;
            if((a[0]+a[4]+a[8])%3)ok=false;
        }
        tests++;
        if(ok){
            pass++;
            for(int x:other)check(count(lines.begin(),lines.end(),x)==1);
        }
    }while(next_permutation(order.begin(),order.end()));
    check(dim(lines)==4 && tests==5040 && pass==1);
    cout<<"grid "<<tests<<" "<<pass<<endl;
}
void fibers(V x,int n,int target,int abc,int doubles){
    int a=0,b=0;
    for(int i:x)for(int j:x)if(j>=i)for(int t:x)if(t>=j && (i+j+t)%n==target){
        check(i!=t);
        if(i==j || j==t)b++;else a++;
    }
    cout<<"fiber "<<n<<" "<<a<<" "<<b<<endl;
    check(a==abc && b==doubles);
}
int main(){
    for(int s:{5,8,11})for(int j:{1,2}){
        V rows{1};if(j==2)rows.push_back(2);
        histories=0;visit(rows,j,s);
        cout<<"sites "<<s<<" singletons "<<j<<" histories "<<histories<<endl;
    }
    grid();
    fibers({0,101,7,108,14},202,14,1,4);
    fibers({0,19,4,15,11,90},101,19,2,3);
}
