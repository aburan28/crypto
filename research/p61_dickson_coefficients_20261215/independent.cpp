#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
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

// Four fixed coefficients. Arithmetic and the inverse tree above are from
// #8376 quadratic.cpp. No external points, words or parameter inputs.
#include <omp.h>
#ifdef __SSE2__
#include <emmintrin.h>
#endif
using I=uint32_t;
using Points=std::vector<Label>;
using Panel=std::array<Label,4>;
using Word=std::array<int,7>;
constexpr Label zero{p,p};
bool equal(Label a,Label b){ return a.x==b.x && a.y==b.y; }
Label neg(Label a){ return a.x==p ? zero : Label{a.x,p-a.y}; }
Label plus(Label a,Label b){
    if(a.x==p) return b;
    if(b.x==p) return a;
    U d=sub(b.x,a.x), n=sub(b.y,a.y);
    if(!d){
        if(n) return zero;
        d=add(a.y,a.y);
        U s=sq(a.x);
        n=add(add(s,s),add(s,A));
    }
    U m=mul(n,inv(d)),x=sub(sub(sq(m),a.x),b.x);
    return {x,sub(mul(m,sub(a.x,x)),a.y)};
}
Panel fixed(const Points& a){
    U x=20261215;
    while(sq(root(cubic(x)))!=cubic(x)) ++x;
    Panel t{zero,lift(x),zero,zero};
    t[1].y=std::min(t[1].y,p-t[1].y);
    for(int i=0;i<7;++i){
        t[2]=plus(t[2],"++--+-+"[i]=='+'?a[i]:neg(a[i]));
        t[3]=plus(t[3],a[0]);
    }
    return t;
}
struct Count {
    U multisets=0, ordered=0, mixed=0;
    std::array<U,7> z{};
    bool operator==(const Count&) const=default;
    void merge(const Count& x){
        multisets+=x.multisets;ordered+=x.ordered;mixed+=x.mixed;
        for(int j=0;j<7;++j) z[j]=add(z[j],x.z[j]);
    }
};
using Counts=std::array<Count,4>;
struct Model {
    int b,n;
    Points a,pairs;
    std::vector<std::array<U,7>> weights;
    Label pair(int i,int j) const { return pairs[i*n+j]; }
    explicit Model(const Points& all,int axes): b(axes),n(2*b),a(n),pairs(n*n),weights(n){
        for(int i=0;i<b;++i){
            // Flip the local orientation on every odd axis.
            a[i]=i%2 ? neg(all[i]) : all[i];
            a[i+b]=neg(a[i]);
            for(int j=0;j<7;++j)
                weights[i+b][j]=weights[i][j]=inv(sub(1,mul(j+1,a[i].x)));
        }
        for(int i=0;i<n;++i) for(int j=i;j<n;++j)
            pairs[i*n+j]=pairs[j*n+i]=plus(a[i],a[j]);
    }
    void record(Count& c,Word ids,bool ordered) const {
        bool canonical=std::is_sorted(ids.begin(),ids.end());
        std::sort(ids.begin(),ids.end());
        U ways=1;
        if(!ordered){
            ways=5040;
            int d=1;
            for(int i=1;i<7;++i){
                d=ids[i]==ids[i-1]?d+1:1;
                check(ways%d==0);
                ways/=d;
            }
        }
        c.multisets+=(!ordered||canonical);
        c.ordered+=ways;
        if(ids[0]!=ids[6]) c.mixed+=ways;
        for(int j=0;j<7;++j){
            U w=ways;
            for(int i:ids) w=mul(w,weights[i][j]);
            c.z[j]=add(c.z[j],w);
        }
    }
};
// Exact four-axis ordered-word reference, including zero partial sums.
Counts brute(const Model& h,const Panel& t){
    check(h.n==8);
    Counts result{};
    for(I w=0;w<(1u<<21);++w){
        Word ids{};
        for(int j=0;j<7;++j) ids[j]=(w>>(3*j))&7;
        Label x=plus(h.pair(ids[0],ids[1]),h.pair(ids[2],ids[3]));
        Label y=plus(h.pair(ids[4],ids[5]),h.a[ids[6]]);
        Label s=plus(x,y);
        for(int j=0;j<4;++j) if(equal(s,t[j])) h.record(result[j],ids,true);
    }
    return result;
}
// Direct low-bit buckets. One aligned tag line per bucket. Retain all
// ties in the payload line or a linked spill list. Tags are only a filter.
struct alignas(64) Bucket {
    I tags[16], payload[16];
    unsigned mask(I t) const {
        unsigned out=0;
#ifdef __SSE2__
        __m128i v=_mm_set1_epi32(std::bit_cast<int>(t));
        for(unsigned j=0;j<16;j+=4){
            __m128i f=_mm_load_si128(reinterpret_cast<const __m128i*>(tags+j));
            out|=unsigned(_mm_movemask_ps(_mm_castsi128_ps(_mm_cmpeq_epi32(v,f))))<<j;
        }
#else
        for(int j=0;j<16;++j) out|=unsigned(tags[j]==t)<<j;
#endif
        return out;
    }
};
struct Spill { I tag, payload, next; };
struct Index {
    unsigned bits;
    I mask;
    std::vector<Bucket> table;
    std::vector<I> head;
    std::vector<Spill> spill;
    explicit Index(unsigned n):bits(n),mask((1u<<n)-1),table(mask+1),head(mask+1){
        spill.reserve(n==26 ? 1u<<26 : 512);
    }
    I tag(U x) const {
        if(bits==3) return 1+((x>>3)&3);  // Force false hits on tiny controls.
        return std::max(1u,I(x>>bits));
    }
    void hint(U x) const { __builtin_prefetch(&table[x&mask],0,1); }
    void insert(U x,I id){
        I h=x&mask;
        Bucket& b=table[h];
        unsigned free=b.mask(0);
        if(free){
            int pos=std::countr_zero(free);
            b.tags[pos]=tag(x);
            b.payload[pos]=id;
        } else {
            check(spill.size()<spill.capacity());
            spill.push_back({tag(x),id,head[h]});
            head[h]=I(spill.size());
        }
    }
    template<class F> void visit(U x,F callback) const {
        I h=x&mask,t=tag(x);
        const Bucket& b=table[h];
        for(unsigned m=b.mask(t);m;m&=m-1)
            callback(b.payload[std::countr_zero(m)]);
        if(b.tags[15])
            for(I i=head[h];i;i=spill[i-1].next)
                if(spill[i-1].tag==t) callback(spill[i-1].payload);
    }
};
// The fixed summand and contiguous tail of a row of pair sums give all
// required abscissae with one inversion. Handle all exceptions separately.
template<bool minus,class F>
void batch(Label a,const Label* row,int n,const Index& index,F callback){
    U pre[973],xs[972];
    pre[0]=1;
    for(int j=0;j<n;++j){
        U d=(a.x==p||row[j].x==p)?0:sub(a.x,row[j].x);
        pre[j+1]=d?mul(pre[j],d):pre[j];
    }
    U w=inv(pre[n]);
    for(int j=n-1;j>=0;--j){
        Label b=row[j];
        if(minus) b=neg(b);
        if(a.x==p||b.x==p||a.x==b.x) xs[j]=plus(a,b).x;
        else {
            U m=mul(sub(a.y,b.y),mul(w,pre[j]));
            xs[j]=sub(sub(sq(m),a.x),b.x);
        }
        if(a.x!=p&&b.x!=p&&a.x!=b.x) w=mul(w,sub(a.x,b.x));
        index.hint(xs[j]);
    }
    check(w==1);
    for(int j=0;j<n;++j) callback(j,xs[j]);
}
struct Stats {
    Counts result{};
    U probes=0,tags=0,exact=0;
};
U choose(U n,U k){
    U c=1;
    for(U i=1;i<=k;++i) c=c*(n+1-i)/i;
    return c;
}
Counts folded(const Model& h,const Panel& t,bool full){
    Index index(full?26:3);
    U inserted=0;
    for(int c=0;c<4;++c) for(int i=0;i<h.n;++i){
        Label base=plus(t[c],neg(h.a[i]));
        for(int j=i;j<h.n;++j){
            I key=(I(c)<<30)|(I(i)<<20)|(I(j)<<10);
            batch<true>(base,&h.pairs[j*h.n+j],h.n-j,index,[&](int v,U x){
                index.insert(x,key|I(j+v));
            });
            inserted+=h.n-j;
        }
    }
    check(inserted==4*choose(h.n+2,3));
    std::cerr<<"axes="<<h.b<<" shifted_triples="<<inserted<<" spill="<<index.spill.size()<<'\n';
    Stats total;
#pragma omp parallel num_threads(4)
    {
        Stats local;
#pragma omp for schedule(dynamic,1)
        for(int i=0;i<h.b;++i) for(int j=i;j<h.b;++j){
            Label first=h.pair(i,j);
            for(int k=j;k<h.b;++k){
                batch<false>(first,&h.pairs[k*h.n+k],h.b-k,index,[&](int v,U x){
                    int l=k+v;
                    index.visit(x,[&](I id){
                        ++local.tags;
                        int c=id>>30,r=(id>>20)&1023,s=(id>>10)&1023,u=id&1023;
                        Label rest=plus(h.pair(r,s),h.a[u]);
                        Label left=plus(first,h.pair(k,l));
                        // Check both orientations as full points, even for
                        // self-opposite sums. The signed triples remain fixed.
                        for(int sign=0;sign<2;++sign){
                            if(!equal(plus(rest,sign?neg(left):left),t[c])) continue;
                            ++local.exact;
                            // Keep the four largest indices of the majority
                            // sign, with no distinction between equal copies.
                            auto late=[&](int a){return a/h.b==sign && a%h.b>i;};
                            if(late(r)||late(s)||late(u)) continue;
                            int d=sign*h.b;
                            h.record(local.result[c],{i+d,j+d,k+d,l+d,r,s,u},false);
                        }
                    });
                });
                local.probes+=h.b-k;
            }
        }
#pragma omp critical
        {
            total.probes+=local.probes;
            total.tags+=local.tags;
            total.exact+=local.exact;
            for(int c=0;c<4;++c) total.result[c].merge(local.result[c]);
        }
    }
    check(total.probes==choose(h.b+3,4));
    if(!full) check(total.tags>total.exact);
    std::cerr<<"axes="<<h.b<<" probes="<<total.probes<<" tag_matches="<<total.tags
             <<" exact_orientations="<<total.exact<<'\n';
    return total.result;
}
int main(){
    auto a=alphabet();
    for(auto& v:a) v.y=std::min(v.y,p-v.y);
    Panel t=fixed(a);
#ifdef SMALL
    Model tiny(a,4);
    t=Panel{zero,a[0],plus(tiny.pair(0,0),a[3]),t[3]};
    auto counts=folded(tiny,t,false);
    check(counts==brute(tiny,t));
    check(counts[2].mixed>=2520);
#else
    Model full(a,486);
    auto counts=folded(full,t,true);
    check(counts[2].mixed>=5040);
#endif
    check(counts[3].ordered==counts[3].mixed+1);
    std::cout<<"case,x,y,multisets,ordered,mixed,z1,z2,z3,z4,z5,z6,z7\n";
    for(int j=0;j<4;++j){
        Count c=counts[j];
        std::cout<<j<<','<<t[j].x<<','<<t[j].y<<','<<c.multisets<<','<<c.ordered<<','<<c.mixed;
        for(U v:c.z) std::cout<<','<<v;
        std::cout<<'\n';
    }
}
