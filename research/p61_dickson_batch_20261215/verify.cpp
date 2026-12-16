// Append to #8385 independent.cpp up to, but excluding, "struct Count {".
// Re-evaluate the two fixed streams. The deterministic challenges support
// an arithmetic replay only, with no inference of interactive soundness.
#include <charconv>
#include <fstream>
#include <string>
#include <utility>

namespace {
#ifdef SMALL
constexpr bool tiny = true;
#else
constexpr bool tiny = false;
#endif
constexpr int axes = tiny ? 4 : 486;
constexpr int letters = 2*axes;
constexpr U expected = tiny ? 49 : 2; // #8385 exact_x with the Rust signs
constexpr U triples = 4 * U(letters) * (letters+1) * (letters+2) / 6;
constexpr U quads = U(axes) * (axes+1) * (axes+2) * (axes+3) / 24;
static_assert(triples == (tiny ? 480 : 614110896));
static_assert(quads == (tiny ? 35 : 2353329126));
static_assert(__uint128_t(triples)*quads < p);
static_assert(p == (U{1} << 61) - 1);

using Challenges = std::array<U,61>;
struct Round { U claim,constant,quadratic,next; };
struct Proof {
    Challenges r{};
    std::array<Round,61> rows{};
};
U challenge(int i) {
    if (tiny && i%5 < 2) return i%5;
    U x = i+2;
    return (x*x*x*x*x*x*x + 20261215) % p;
}
std::array<U,6> fields(const std::string& line) {
    const char* pos = line.data();
    const char* end = pos + line.size();
    std::array<U,6> f{};
    for (size_t i=0; i<f.size(); ++i) {
        if (i) {
            check(pos<end && *pos==',');
            ++pos;
        }
        auto [next,ec] = std::from_chars(pos,end,f[i]);
        check(ec==std::errc{} && f[i]<p);
        pos = next;
    }
    check(pos==end);
    return f;
}
Proof transcript() {
    std::ifstream file("proof.csv");
    std::string line;
    check(bool(std::getline(file,line)) && line=="round,claim,constant,quadratic,challenge,next");
    Proof proof;
    U claim=expected;
    for (int i=0; i<61; ++i) {
        check(bool(std::getline(file,line)));
        auto [round,s,a,c,r,next] = fields(line);
        check(round==U(i) && s==claim && r==challenge(i));
        U linear = sub(sub(s,add(a,a)),c);
        auto g = [=](U t) {return add(a,mul(t,add(linear,mul(t,c))));};
        check(add(g(0),g(1))==s && g(r)==next);
        proof.r[i]=r;
        proof.rows[i]={s,a,c,next};
        claim=next;
    }
    check(file.peek()==std::char_traits<char>::eof() && !file.bad());
    return proof;
}

// Eight independent partial products, low bits first. The last chunk
// uses five bits. The identity sentinel p is the all-ones key.
struct Weights {
    std::array<std::array<U,256>,8> block{};
    explicit Weights(const Challenges& r) {
        for (int k=0; k<8; ++k) {
            int width = k==7 ? 5 : 8;
            auto& w=block[k];
            w[0]=1;
            for (int j=0; j<width; ++j) {
                U one=r[8*k+j];
                for (int t=0; t<(1<<j); ++t) {
                    w[t+(1<<j)]=mul(w[t],one);
                    w[t]=sub(w[t],w[t+(1<<j)]);
                }
            }
            U total=0;
            for (int t=0; t<(1<<width); ++t) {
                U ref=1;
                for (int j=0; j<width; ++j) {
                    U factor=r[8*k+j];
                    if (!(t&(1<<j))) factor=(p+1-factor)%p;
                    ref=U(__uint128_t(ref)*factor%p);
                }
                check(w[t]==ref);
                total=add(total,w[t]);
            }
            check(total==1);
        }
        U all_one=1, all_zero=1;
        for (U x:r) {
            all_one=mul(all_one,x);
            all_zero=mul(all_zero,sub(1,x));
        }
        check((*this)(p)==all_one && (*this)(0)==all_zero);
    }
    U operator()(U x) const {
        const U a=mul(block[0][x&255],block[1][(x>>8)&255]);
        const U b=mul(block[2][(x>>16)&255],block[3][(x>>24)&255]);
        const U c=mul(block[4][(x>>32)&255],block[5][(x>>40)&255]);
        const U d=mul(block[6][(x>>48)&255],block[7][x>>56]);
        return mul(mul(a,b),mul(c,d));
    }
};

struct Fixture {
    Points a, pairs;
    Panel t;
    Fixture():a(alphabet()),pairs(letters*letters) {
        for (auto& v:a) v.y=std::min(v.y,p-v.y);
        t=fixed(a);
        if (tiny) t={zero,a[0],plus(plus(a[0],a[0]),a[3]),t[3]};
        for (Label v:t) check(equal(v,zero) || (v.x<p && v.y<p && sq(v.y)==cubic(v.x)));
        a.resize(axes);
        a.reserve(letters);
        for (int i=0; i<axes; ++i) a.push_back(neg(a[i]));
        for (int i=0; i<letters; ++i) for (int j=i; j<letters; ++j)
            pairs[i*letters+j]=pairs[j*letters+i]=plus(a[i],a[j]);
    }
    const Label* tail(int j) const { return &pairs[j*letters+j]; }
};
struct Total {
    U count=0, value=0;
    void merge(Total x) {
        count+=x.count;
        value=add(value,x.value);
    }
};
// One reciprocal for a row of x-coordinates. Skip the identity and equal
// abscissae in both scans, and use the complete law on those entries.
template<bool subtract>
Total row(Label a,const Label* rest,int n,const Weights& w) {
    U prefix[letters+1];
    prefix[0]=1;
    for (int i=0; i<n; ++i) {
        U x=rest[i].x;
        prefix[i+1]=(a.x==p || x==p || a.x==x) ? prefix[i] : mul(prefix[i],sub(x,a.x));
    }
    U z=inv(prefix[n]), sum=0;
    for (int i=n-1; i>=0; --i) {
        Label b=rest[i];
        if constexpr (subtract) b=neg(b);
        U key;
        if (a.x==p || b.x==p || a.x==b.x) key=plus(a,b).x;
        else {
            U slope=mul(sub(b.y,a.y),mul(z,prefix[i]));
            key=sub(sub(sq(slope),a.x),b.x);
            z=mul(z,sub(b.x,a.x));
        }
        sum=add(sum,w(key));
    }
    check(z==1);
    return {U(n),sum};
}
std::pair<Total,Total> stream(const Fixture& f,const Weights& w) {
    Total left,right;
#pragma omp parallel num_threads(4)
    {
        Total u,v;
        // Keys of (t-i) - (j+k), one copy for each translated triple.
#pragma omp for schedule(dynamic,1) nowait
        for (int s=0; s<4*letters; ++s) {
            int i=s%letters;
            Label start=plus(f.t[s/letters],neg(f.a[i]));
            for (int j=i; j<letters; ++j)
                u.merge(row<true>(start,f.tail(j),letters-j,w));
        }
        // Keys of (i+j)+(k+l) on the all-positive half only.
#pragma omp for schedule(dynamic,1)
        for (int i=0; i<axes; ++i)
            for (int j=i; j<axes; ++j)
                for (int k=j; k<axes; ++k)
                    v.merge(row<false>(f.pairs[i*letters+j],f.tail(k),axes-k,w));
#pragma omp critical
        {
            left.merge(u);
            right.merge(v);
        }
    }
    check(left.count==triples && right.count==quads);
    return {left,right};
}

#ifdef SMALL
// Exhaust the 480 x 35 fixed pairs only on the four-axis control. Each
// entry keeps its own low-bit weight, including equal keys with distinct
// indices. The remaining high bits are compared directly, without folding.
struct Item { U key,weight=1; };
void compare_messages(const Fixture& f,const Proof& proof,Total left,Total right) {
    std::vector<Item> u,v;
    for (Label t:f.t)
        for (int i=0; i<letters; ++i)
            for (int j=i; j<letters; ++j)
                for (int k=j; k<letters; ++k) {
                    Label three=plus(plus(f.a[i],f.a[j]),f.a[k]);
                    u.push_back({plus(t,neg(three)).x});
                }
    for (int i=0; i<axes; ++i)
        for (int j=i; j<axes; ++j)
            for (int k=j; k<axes; ++k)
                for (int l=k; l<axes; ++l)
                    v.push_back({plus(plus(plus(f.a[i],f.a[j]),f.a[k]),f.a[l]).x});
    check(u.size()==triples && v.size()==quads);
    for (unsigned i=0; i<61; ++i) {
        U s=0,a=0,c=0;
        for (auto x:u) for (auto y:v) {
            U j=x.key>>i, k=y.key>>i;
            if ((j>>1)!=(k>>1)) continue;
            U mass=mul(x.weight,y.weight);
            if (j==k) {
                s=add(s,mass);
                if (!(j&1)) a=add(a,mass);
                c=add(c,mass);
            } else c=sub(c,mass);
        }
        const auto& g=proof.rows[i];
        check(g.claim==s && g.constant==a && g.quadratic==c);
        for (auto* list:{&u,&v})
            for (auto& item:*list) {
                U factor=(item.key>>i)&1 ? proof.r[i] : sub(1,proof.r[i]);
                item.weight=mul(item.weight,factor);
            }
    }
    U a=0,b=0;
    for (auto x:u) a=add(a,x.weight);
    for (auto y:v) b=add(b,y.weight);
    check(a==left.value && b==right.value);
}
#endif
} // namespace

int main() try {
    // Lucas-Lehmer check for the Mersenne prime of exponent 61.
    U s=4;
    for (int j=0; j<59; ++j) s=sub(sq(s),2);
    check(s==0);
    const Proof proof=transcript();
    const Fixture f;
    const Weights w(proof.r);
    auto [left,right]=stream(f,w);
#ifdef SMALL
    compare_messages(f,proof,left,right);
#endif
    U product=mul(left.value,right.value);
    check(product==proof.rows.back().next);
    std::cout<<"triples,quads,left,right,product\n"
             <<left.count<<','<<right.count<<','<<left.value<<','<<right.value<<','<<product<<'\n';
    std::cout.flush();
    check(std::cout.good());
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"fixed-panel verification failed: "<<e.what()<<'\n';
    return 1;
}
