// Append after #8385 independent.cpp up to, but excluding, "Panel fixed(".
// This checks the frozen combinatorial panel only. No point or rank inputs.
#include <atomic>
#include <limits>
#include <map>
#include <type_traits>

namespace {
#ifdef SMALL
constexpr int b=4, bits=4, samples=3432;
#else
constexpr int b=486, bits=29, samples=128;
constexpr U frozen[]={
#include "ranks.inc"
};
static_assert(std::size(frozen)==samples);
#endif
constexpr int n=2*b;
using Triple=std::array<int,3>;
constexpr std::array<int,4> order{0,3,1,2};

constexpr U choose(int m,int k){
    if(m<k) return 0;
    U v=1;
    for(int j=1;j<=k;++j) v=v*U(m+1-j)/j;
    return v;
}
constexpr U multisets(int labels,int length){ return choose(labels+length-1,length); }
constexpr U words=multisets(n,7), triples=multisets(n,3), quads=multisets(b,4);
static_assert(words==(b==4?3432ULL:166186360755052560ULL));
static_assert(quads==(b==4?35ULL:2353329126ULL));
static_assert(quads<std::numeric_limits<I>::max() && triples*quads<p);

// Reverse and complement the strictly increasing digits id[i]+i.
// Their combinatorial number is the distance from the end in lex order.
U distance_from_end(const int* ids,int len,int first,int alphabet_size){
    U v=0;
    for(int j=0;j<len;++j)
        v+=choose(alphabet_size+len-2-(ids[j]-first)-j,len-j);
    return v;
}
Word unrank(U id){
    check(id<words);
    Word w{};
    U left=id;
    int lo=0;
    for(int j=0;j<7;++j){
        while(lo<n){
            U block=multisets(n-lo,6-j);
            if(left<block) break;
            left-=block;
            ++lo;
        }
        check(lo<n);
        w[j]=lo;
    }
    check(left==0 && distance_from_end(w.data(),7,0,n)+id+1==words);
    return w;
}
int negatives(Triple t){ return int(t[0]>=b)+int(t[1]>=b)+int(t[2]>=b); }
Triple first_triple(const Word& w){
    // The majority sign is forced. Keep the smallest occurrences of
    // that sign needed in the triple and all occurrences of the other.
    int pos=int(std::lower_bound(w.begin(),w.end(),b)-w.begin());
    int keep=pos>=4?pos-4:pos;
    Triple t;
    for(int i=0;i<3;++i) t[i]=i<keep?w[i]:w[pos+i-keep];
    return t;
}
U before(Triple t){
    int m=negatives(t),k=3-m;
    U end=0;
    for(int g:order){
        end+=multisets(b,3-g)*multisets(b,g);
        if(g==m) break;
    }
    U tail=distance_from_end(t.data(),k,0,b)*multisets(b,m)
          +distance_from_end(t.data()+k,m,b,b);
    check(tail<end && end<=triples);
    return end-1-tail;
}

struct Alphabet {
    Points a,pairs;
    Alphabet():a(alphabet()),pairs(n*n){
        a.resize(b);
        a.reserve(n);
        for(int i=0;i<b;++i){
            a[i].y=std::min(a[i].y,p-a[i].y);
            a.push_back(neg(a[i]));
        }
        for(int i=0;i<n;++i) for(int j=i;j<n;++j)
            pairs[n*i+j]=pairs[n*j+i]=plus(a[i],a[j]);
    }
    Label pair(int i,int j) const { return pairs[n*i+j]; }
    const Label* suffix(int j,int k) const { return &pairs[n*j+k]; }
    Label planted(const Word& w) const {
        Label x=plus(pair(w[0],w[1]),pair(w[2],w[3]));
        Label y=plus(pair(w[4],w[5]),a[w[6]]);
        Label q=plus(x,y);
        check(q.x<p && sq(q.y)==cubic(q.x));
        return q;
    }
};

// All 61 key bits, including the all-ones identity tag, are retained.
// Tiny controls use shorter prefixes with correspondingly wider payloads.
using Low=std::conditional_t<bits==29,I,U>;
constexpr I bins=I(1)<<bits;
constexpr int shift=61-bits;
constexpr U mask=(U(1)<<shift)-1;
static_assert(shift<=std::numeric_limits<Low>::digits);
static_assert(std::atomic_ref<I>::is_always_lock_free);
I high(U key){ return I(key>>shift); }
Low low(U key){ return Low(key&mask); }
struct Index {
    std::vector<I> offset;
    std::vector<Low> data;
    Index():offset(bins+1) {}
    void count(U x){
        std::atomic_ref<I>(offset[high(x)]).fetch_add(1,std::memory_order_relaxed);
    }
    void ends(){
        U total=0;
        for(I i=0;i<bins;++i){
            total+=offset[i];
            check(total<=quads);
            offset[i]=I(total);
        }
        check(total==quads);
        offset[bins]=I(total);
        data.resize(total);
    }
    void put(U x){
        I slot=std::atomic_ref<I>(offset[high(x)]).fetch_sub(1,std::memory_order_relaxed)-1;
        check(slot<quads);
        data[slot]=low(x);
    }
    void validate() const {
        check(offset[0]==0 && offset[bins]==quads);
        check(std::is_sorted(offset.begin(),offset.end()));
    }
    U matches(U key,I lo,I hi) const {
        U z=0;
        Low want=low(key);
        for(I i=lo;i<hi;++i) z+=data[i]==want;
        return z;
    }
};

// Add a common point to a contiguous row of pair sums. Exclude the
// identity and equal abscissae from both passes of the batch inversion.
template<bool write>
void keys(const Index& index,U* out,Label a,const Label* row,int length){
    U pre[n+1];
    pre[0]=1;
    for(int j=0;j<length;++j){
        U x=row[j].x;
        pre[j+1]=(a.x==p||x==p||a.x==x)?pre[j]:mul(pre[j],sub(x,a.x));
    }
    U z=inv(pre[length]);
    for(int j=length-1;j>=0;--j){
        Label c=row[j];
        if(a.x==p||c.x==p||a.x==c.x) out[j]=plus(a,c).x;
        else {
            U slope=mul(sub(c.y,a.y),mul(z,pre[j]));
            out[j]=sub(sub(sq(slope),a.x),c.x);
            z=mul(z,sub(c.x,a.x));
        }
        __builtin_prefetch(index.offset.data()+high(out[j]),write?1:0,1);
    }
    check(z==1);
}
template<bool fill>
void traverse(const Alphabet& h,Index& index){
    U visits=0;
#pragma omp parallel for num_threads(4) schedule(dynamic,1) reduction(+:visits)
    for(int i=0;i<b;++i){
        U x[b];
        for(int j=i;j<b;++j) for(int k=j;k<b;++k){
            int length=b-k;
            keys<true>(index,x,h.pair(i,j),h.suffix(k,k),length);
            for(int a=0;a<length;++a){
                if constexpr(fill) index.put(x[a]);
                else index.count(x[a]);
            }
            visits+=length;
        }
    }
    check(visits==quads);
}

struct Receipt {
    U id,rank;
    Triple t;
    U earlier,pairs=0,ties=0;
};
Receipt measure(const Alphabet& h,const Index& index,U id,U rank){
    Word w=unrank(rank);
    Triple t=first_triple(w);
    Receipt ans{id,rank,t,before(t)};
    Label minus_q=neg(h.planted(w));
    U seen=0,x[n];
    I lo[n],hi[n];
    for(int g:order){
        // Nondecreasing i,j,k with exactly g negative IDs. Negating
        // the whole difference leaves its abscissa unchanged.
        for(int i=g==3?b:0;i<(g==3?n:b);++i){
            Label base=plus(minus_q,h.a[i]);
            for(int j=g>=2?std::max(i,b):i;j<(g>=2?n:b);++j){
                int first=g?std::max(j,b):j;
                bool last=g==negatives(t) && i==t[0] && j==t[1];
                int stop=last?t[2]+1:(g?n:b);
                int len=stop-first;
                check(len>0);
                keys<false>(index,x,base,h.suffix(j,first),len);
                for(int a=0;a<len;++a){
                    I u=high(x[a]);
                    lo[a]=index.offset[u];
                    hi[a]=index.offset[u+1];
                    if(lo[a]!=hi[a]) __builtin_prefetch(index.data.data()+lo[a],0,1);
                }
                int earlier=len-int(last);
                for(int a=0;a<earlier;++a) ans.pairs+=index.matches(x[a],lo[a],hi[a]);
                seen+=earlier;
                if(last){
                    ans.ties=index.matches(x[earlier],lo[earlier],hi[earlier]);
                    check(seen==ans.earlier && ans.ties>0);
                    return ans;
                }
            }
        }
    }
    throw std::logic_error("missing planted triple");
}

#ifdef SMALL
// A separate reference starts from every triple and both orientations
// of every positive quadruple. Count incidences directly by full point.
// The first triple for each sorted word gives its canonical split.
void direct(const Alphabet& h,const std::vector<Receipt>& rows){
    std::vector<Triple> ts;
    for(int i=0;i<n;++i) for(int j=i;j<n;++j) for(int k=j;k<n;++k)
        ts.push_back({i,j,k});
    std::sort(ts.begin(),ts.end(),[](Triple a,Triple c){
        auto group=[](Triple x){
            return std::find(order.begin(),order.end(),negatives(x))-order.begin();
        };
        return group(a)==group(c)?a<c:group(a)<group(c);
    });
    check(ts.size()==triples);
    using Table=std::array<U,triples>;
    std::map<std::pair<U,U>,Table> by_point;
    std::map<Word,size_t> plant;
    for(int i=0;i<b;++i) for(int j=i;j<b;++j)
        for(int k=j;k<b;++k) for(int l=k;l<b;++l){
            Label d=plus(plus(plus(h.a[i],h.a[j]),h.a[k]),h.a[l]);
            check(d.x!=p && d.y!=0);
            for(int sign:{0,b}) for(size_t t=0;t<ts.size();++t){
                auto [r,s,v]=ts[t];
                Word w{r,s,v,i+sign,j+sign,k+sign,l+sign};
                std::sort(w.begin(),w.end());
                auto [it,fresh]=plant.emplace(w,t);
                if(!fresh) it->second=std::min(it->second,t);
                Label q=sign?neg(d):d;
                for(int a:ts[t]) q=plus(q,h.a[a]);
                ++by_point[{q.x,q.y}][t];
            }
        }
    check(plant.size()==words);
    size_t id=0;
    for(const auto& [w,t]:plant){
        const auto& row=rows[id];
        check(row.id==id && row.rank==id && row.earlier==t && row.t==ts[t]);
        check(unrank(id)==w);
        Label q=zero;
        for(int a:w) q=plus(q,h.a[a]);
        const auto& hits=by_point.at({q.x,q.y});
        U earlier=0;
        for(size_t i=0;i<t;++i) earlier+=hits[i];
        check(row.pairs==earlier && row.ties==hits[t]);
        ++id;
    }
}
void artificial_ties(){
    Index index;
    std::array<U,quads> x{};
    constexpr U probes[]={0,1,2,(U{1}<<shift)+1,p-1,p};
    for(size_t i=0;i<x.size();++i){
        x[i]=probes[i%std::size(probes)];
        index.count(x[i]);
    }
    index.ends();
    for(U v:x) index.put(v);
    index.validate();
    for(U v:probes){
        I h=high(v);
        U actual=index.matches(v,index.offset[h],index.offset[h+1]);
        check(actual>1 && actual==U(std::count(x.begin(),x.end(),v)));
    }
}
#endif
} // namespace

int main(){
    const Alphabet h;
    Index index;
    traverse<false>(h,index);
    index.ends();
    traverse<true>(h,index);
    index.validate();
    std::vector<Receipt> rows(samples);
#pragma omp parallel for num_threads(4) schedule(dynamic,1)
    for(int i=0;i<samples;++i){
#ifdef SMALL
        rows[i]=measure(h,index,i,i);
#else
        rows[i]=measure(h,index,i,frozen[i]);
#endif
    }
#ifdef SMALL
    direct(h,rows);
    artificial_ties();
#endif
    std::cout<<"id,rank,i,j,k,before,pairs,ties\n";
    for(const auto& r:rows)
        std::cout<<r.id<<','<<r.rank<<','<<r.t[0]<<','<<r.t[1]<<','<<r.t[2]
                 <<','<<r.earlier<<','<<r.pairs<<','<<r.ties<<'\n';
    std::cout.flush();
    check(std::cout.good());
}
