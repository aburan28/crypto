#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <vector>

using Flat=std::uint32_t;
int size(Flat f) {return __builtin_popcount(f);}
Flat bit(int i){return Flat(1)<<i;}
Flat add(Flat f,int i){
    Flat g=f;
    while(f){g|=bit(__builtin_ctz(f)^i);f&=f-1;}
    return g;
}
Flat span(Flat f,Flat g){
    while(g){f=add(f,__builtin_ctz(g));g&=g-1;}
    return f;
}
bool sub(Flat a,Flat b){return (a&b)==a;}
int main(){
    // Check both kinds of sections over F_2 in vector dimension five.
    std::set<Flat> lines,planes;
    for(int i=1;i<32;i++)for(int j=1;j<i;j++)
        lines.insert(add(add(1,i),j));
    for(auto l:lines)for(int k=1;k<32;k++)
        if(!(l&bit(k)))planes.insert(add(l,k));
    assert(lines.size()==155 && planes.size()==155);
    std::vector<Flat> groups;
    Flat axis=*lines.begin();
    for(auto p:planes)if(sub(axis,p))groups.push_back(p);
    assert(groups.size()==7);
    for(auto p:planes)if(!sub(axis,p)){groups.push_back(p);break;}
    const int R=groups.size();
    long long singles=0,sections=0,contained=0,pairs=0,high=0;
    // Nonuniform point and line weights. At each pair a participating
    // group pays its own cap, even when many sections occur together.
    long long heavyA=0,heavyY=0,charged=0,whole=0;
    std::array<int,8> caps{8,7,6,5,4,3,2,1};
    int capSum=0;
    for(int c:caps)capSum+=c;
    for(auto p:groups){
        int am=0,ym=0;
        for(auto l:lines)if(size(l&p)>1){
            am+=1+(l%7);
            int sum=0;
            for(int y=1;y<32;y++)if(span(l,p)&bit(y))sum+=1+y%3;
            ym=std::max(ym,sum);
        }
        heavyA=std::max<long long>(heavyA,am);
        heavyY=std::max<long long>(heavyY,ym);
    }
    for(auto l:lines){
        int k=0;
        for(auto p:groups)k+=sub(l,p);
        pairs+=k*(k-1);
        if(k*k>4*R)high+=k;
        for(int y=1;y<32;y++){
            Flat d=add(l,y);
            if(d==l)continue;
            int local=0,count=0;
            for(int i=0;i<R;i++){
                Flat p=groups[i],h=p&d;
                if(size(h)==2){singles++;continue;}
                if(size(h)!=4)continue;
                if(h==l){contained++;continue;}
                assert(size(l&p)==2 && size(span(l,p))==16);
                assert(sub(d,span(l,p)));
                local+=caps[i];count++;sections++;
            }
            int wt=(1+l%7)*(1+y%3);
            charged+=wt*local;
            whole+=wt*local*count;
        }
    }
    assert(pairs<=R*(R-1) && high>0 && high*high<=R*R*R);
    assert(charged<=heavyA*heavyY*capSum && whole>charged);
    std::cout<<"groups "<<R<<" singles "<<singles<<" sections "<<sections
             <<" contained "<<contained<<" high incidences "<<high
             <<"\nindividual charge "<<charged<<" whole-fiber charge "<<whole
             <<" product bound "<<heavyA*heavyY*capSum<<"\n";

    using Real=long double;
    int tested=0;
    for(int r=1;r<=4096;r*=2){
        Real W=0,H=0,squares=0;
        for(int i=1;i<=r;i++){
            Real m=1.L/(1+std::sqrt(Real(i)));
            H+=m;
            W=std::max(W,H/std::sqrt(Real(i)));
            Real divisor=r/std::sqrt(Real(i));
            assert(m/divisor<=W/r+1e-14L);
            squares+=divisor*divisor;
        }
        assert(squares<=Real(r)*r*(1+std::log(Real(r)))+1e-8L);
        Real b=65536,n=r*b;
        for(int B=1;B<=r;B*=2){
            Real terminal=n*std::sqrt(Real(B)/r)/(b*std::sqrt(B*b));
            assert(std::abs(terminal-std::sqrt(n)/b)<1e-12L);
            tested++;
        }
    }
    std::cout<<"strip scalings "<<tested<<"\n";
}
