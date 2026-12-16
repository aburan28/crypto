// Entire unsigned radius-three census of the fixed public fixture.
// No target, scalar or query interface. Only counts and hashes leave memory.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <openssl/evp.h>
#include <sstream>
#include <source_location>
#include <stdexcept>
#include <vector>
using U = uint64_t;
using V = std::vector<U>;
constexpr U p=(U(1)<<61)-1,A=p-3,B=0x54aa66b458b77ec;
void check(bool ok,std::source_location loc=std::source_location::current()){
    if(!ok) throw std::logic_error("census check at line "+std::to_string(loc.line()));
}
U add(U a,U b){ U x=a+b;return x>=p?x-p:x; }
U sub(U a,U b){ return a<b?a+p-b:a-b; }
U mul(U a,U b){
    __uint128_t t=__uint128_t(a)*b;
    return add(U(t)&p,U(t>>61));
}
U sq(U x){ return mul(x,x); }
U inv(U x){
    check(x!=0);
    U r=1;
    for(U n=p-2,y=x;n;n>>=1,y=sq(y)) if(n&1) r=mul(r,y);
    check(mul(r,x)==1);
    return r;
}
U root(U x){ for(int j=0;j<59;++j) x=sq(x); return x; }
U cubic(U x){ return add(mul(x,add(sq(x),A)),B); }
struct Label { U x,y; };
Label lift(U x){
    U f=cubic(x), y=root(f);
    check(y && sq(y)==f);
    return {x,y};
}
std::vector<Label> alphabet(){
    // Ten inverse images under T(X)=X^2-2.
    V level{0};
    for(int j=0;j<10;++j){
        V next;
        for(U v:level){
            U w=root(add(v,2));
            check(w && sub(sq(w),2)==v);
            next.push_back(w);
            next.push_back(p-w);
        }
        level.swap(next);
    }
    std::sort(level.begin(),level.end());
    check(level.size()==1024 && std::adjacent_find(level.begin(),level.end())==level.end());
    std::vector<Label> a;
    for(U x:level){
        U f=cubic(x);
        check(f!=0);
        if(sq(root(f))==f) a.push_back(lift(x));
    }
    check(a.size()==486);
    return a;
}

// The quadratic in the third abscissa has leading coefficient (a-b)^2.
// At a=b take the finite root of the remaining linear equation.
U tangent(Label a){
    U x=a.x;
    U c=sub(sq(sub(sq(x),A)),mul(8,mul(B,x)));
    return mul(c,inv(mul(4,cubic(x))));
}
std::array<U,2> both(Label a,Label b,U invsq){
    U mid=add(mul(add(a.x,b.x),add(mul(a.x,b.x),A)),add(B,B));
    U d=mul(add(a.y,a.y),b.y);
    return {mul(add(mid,d),invsq),mul(sub(mid,d),invsq)};
}
std::string digest(const V& a){
    auto ctx=EVP_MD_CTX_new();
    check(ctx && EVP_DigestInit_ex(ctx,EVP_sha256(),nullptr)==1);
    std::array<U,4096> buf;
    for(size_t i=0;i<a.size();i+=buf.size()){
        size_t n=std::min(a.size()-i,buf.size());
        for(size_t j=0;j<n;++j)
            buf[j]=(std::endian::native==std::endian::little)?__builtin_bswap64(a[i+j]):a[i+j];
        check(EVP_DigestUpdate(ctx,buf.data(),n*sizeof(U))==1);
    }
    unsigned char md[EVP_MAX_MD_SIZE]; unsigned n=0;
    check(EVP_DigestFinal_ex(ctx,md,&n)==1 && n==32);
    EVP_MD_CTX_free(ctx);
    std::ostringstream out;
    for(unsigned j=0;j<n;++j) out<<std::hex<<std::setw(2)<<std::setfill('0')<<int(md[j]);
    return out.str();
}
void summarize(V& v){
    std::sort(v.begin(),v.end());
    size_t repeated=0;
    for(size_t j=1;j<v.size();++j) repeated+=v[j]==v[j-1];
    std::cout<<v.size()<<','<<repeated<<','<<digest(v)<<'\n';
    check(repeated==0);
}
int main(){
    std::cout<<std::unitbuf;
    const auto a=alphabet();
    const size_t b=a.size(),distinct=4*b*(b-1)*(b-2)/6;
    V pairs,all;
    all.reserve(b+b*b+b+2*b*(b-1)+distinct);
    for(Label u:a) all.push_back(u.x);
    // Pair an already lifted pair abscissa with the remaining alphabet.
    // Invert the full product of squared differences for each fixed pair.
    auto extend=[&](Label w,size_t start,size_t omit){
        V pre{1};
        pre.reserve(b+1);
        for(size_t k=start;k<b;++k) pre.push_back(mul(pre.back(),sq(sub(w.x,a[k].x))));
        U z=inv(pre.back());
        for(size_t k=b;k-->start;){
            const U f=mul(z,pre[k-start]);
            z=mul(z,sq(sub(w.x,a[k].x)));
            auto roots=both(w,a[k],f);
            check(roots[0]!=roots[1]);
            if(k==omit) check((roots[0]==a[k].x)!=(roots[1]==a[k].x));
            for(U t:roots) if(k!=omit || t!=a[k].x) all.push_back(t);
        }
        check(z==1);
    };
    for(size_t i=0;i<b;++i){
        U w=tangent(a[i]);
        pairs.push_back(w);
        // 2i +/- k, and only 3i when i=k.
        extend(lift(w),0,i);
        for(size_t j=i+1;j<b;++j){
            auto roots=both(a[i],a[j],inv(sq(sub(a[i].x,a[j].x))));
            for(U x:roots) {
                pairs.push_back(x);
                if(j+1<b) extend(lift(x),j+1,b);
            }
        }
    }
    check(pairs.size()==b*b && all.size()==2*b+2*b*(b-1)+distinct);
    std::cout<<"set,classes,repeated_x,sha256_sorted_u64be\npairs,";
    summarize(pairs);
    all.insert(all.end(),pairs.begin(),pairs.end());
    std::cout<<"ball_without_origin,";
    summarize(all);
}
