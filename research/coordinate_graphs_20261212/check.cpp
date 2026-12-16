// Sparse polynomials over the prime field. All named variables have weight one.
#include <gmpxx.h>
#include <openssl/ec.h>
#include <openssl/obj_mac.h>
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <vector>

using Z = mpz_class;
using Exp = std::array<unsigned,8>; // x,y,r,s,u,v,w,m
using Values = std::array<Z,8>;
Z p;
void require(bool ok, const char *message) {
    if (!ok) throw std::runtime_error(message);
}
Z mod(Z a) {
    mpz_mod(a.get_mpz_t(),a.get_mpz_t(),p.get_mpz_t());
    return a;
}
struct Poly {
    std::map<Exp,Z> terms;
    Poly() = default;
    Poly(const Z& c) { add({},c); }
    Poly(int c) : Poly(Z(c)) {}
    static Poly var(int i) {
        Exp e{};
        e.at(i)=1;
        Poly a;
        a.add(e,1);
        return a;
    }
    void add(const Exp& e, const Z& c) {
        Z v=mod(terms[e]+c);
        if (v==0) terms.erase(e);
        else terms[e]=v;
    }
    unsigned degree() const {
        unsigned d=0;
        for (const auto& [e,c]:terms) d=std::max(d,std::accumulate(e.begin(),e.end(),0U));
        return d;
    }
    Z evaluate(const Values& input) const {
        Z sum=0;
        for (const auto& [e,c]:terms) {
            Z v=c;
            for (unsigned i=0;i<e.size();++i)
                for (unsigned j=0;j<e[i];++j) v=mod(v*input[i]);
            sum+=v;
        }
        return mod(sum);
    }
};
Poly operator+(Poly a,const Poly& b) {
    for (const auto& [e,c]:b.terms) a.add(e,c);
    return a;
}
Poly operator-(Poly a,const Poly& b) {
    for (const auto& [e,c]:b.terms) a.add(e,-c);
    return a;
}
Poly operator*(const Poly& a,const Poly& b) {
    Poly out;
    for (const auto& [i,c]:a.terms) for (const auto& [j,d]:b.terms) {
        Exp e{};
        for (unsigned k=0;k<e.size();++k) e[k]=i[k]+j[k];
        out.add(e,c*d);
    }
    return out;
}

struct Graph {
    const char *name;
    std::vector<Poly> equations;
    void record(const char *curve, bool dbl, const std::vector<Poly>& common) const {
        unsigned degree=0, support=0, max_support=0;
        auto all=common;
        all.insert(all.end(),equations.begin(),equations.end());
        Exp used{};
        for (const auto& eq:all) {
            degree=std::max(degree,eq.degree());
            support+=eq.terms.size();
            max_support=std::max(max_support,unsigned(eq.terms.size()));
            for (const auto& [e,c]:eq.terms)
                for (unsigned i=0;i<used.size();++i) used[i]|=e[i];
        }
        unsigned vars=std::count_if(used.begin(),used.end(),[](unsigned n){return n!=0;});
        std::cout << curve << ',' << (dbl?"double":"add") << ',' << name << ','
                  << common.size() << ',' << vars << ',' << all.size() << ','
                  << degree << ',' << support << ',' << max_support << '\n';
    }
};

Z integer(const BIGNUM* x) {
    unsigned char bytes[66];
    require(BN_bn2binpad(x,bytes,66)==66,"field size");
    Z z;
    mpz_import(z.get_mpz_t(),66,1,1,1,0,bytes);
    return z;
}
void check(int nid, const char *label) {
    std::unique_ptr<EC_GROUP,decltype(&EC_GROUP_free)> group(
        EC_GROUP_new_by_curve_name(nid),EC_GROUP_free);
    auto *e=group.get();
    require(e,"curve");
    using Num=std::unique_ptr<BIGNUM,decltype(&BN_free)>;
    Num h(BN_new(),BN_free), j(BN_new(),BN_free), k(BN_new(),BN_free);
    require(h && j && k && EC_GROUP_get_curve(e,h.get(),j.get(),k.get(),nullptr),"parameters");
    p=integer(h.get());
    const Poly a(integer(j.get())), b(integer(k.get()));
    const Poly x=Poly::var(0), y=Poly::var(1), r=Poly::var(2), s=Poly::var(3),
               u=Poly::var(4), v=Poly::var(5), w=Poly::var(6), m=Poly::var(7);
    using Point=std::unique_ptr<EC_POINT,decltype(&EC_POINT_free)>;
    Point left(EC_POINT_new(e),EC_POINT_free), right(EC_POINT_new(e),EC_POINT_free),
          result(EC_POINT_new(e),EC_POINT_free);
    require(left && right && result,"allocation");
    const auto *g=EC_GROUP_get0_generator(e);
    auto read=[&](const EC_POINT* q, Z& X,Z& Y) {
        require(EC_POINT_get_affine_coordinates(e,q,h.get(),j.get(),nullptr),"finite point");
        X=integer(h.get());
        Y=integer(j.get());
    };
    for (bool dbl:{true,false}) {
        const Poly N=dbl ? 3*x*x+a : s-y, D=dbl ? 2*y : r-x, L=dbl ? 2*x : x+r;
        const Poly A=N*N-L*D*D, B=N*(x*D*D-A)-y*D*D*D;
        const Poly U=u*D*D-A, V=v*D*D*D-B, T=(v+y)*D-N*(x-u);
        require((V-D*D*T+N*U).terms.empty(),"triangular identity");
        require((U*D-(u*D*D*D-A*D)).terms.empty(),"homogeneous identity");
        const std::vector<Graph> graphs={
            {"homogeneous",{u*D*D*D-A*D,V}},
            {"jacobian",{U,V}},
            {"affine_triangular",{U,T}},
            {"affine_inline",{u+L-w*N*w*N,v+y-w*N*(x-u)}},
            {"affine_slope",{m*D-N,u+L-m*m,v+y-m*(x-u)}}
        };
        const Poly guard=w*D-1;
        for (const auto& graph:graphs) {
            graph.record(label,dbl,{guard});
            std::vector<Poly> inputs{guard,y*y-x*x*x-a*x-b};
            if (!dbl) inputs.push_back(s*s-r*r*r-a*r-b);
            graph.record(label,dbl,inputs);
        }
        require(EC_POINT_copy(left.get(),g),"initial point");
        for (int i=1;i<=4096;++i) {
            require(EC_POINT_add(e,right.get(),left.get(),g,nullptr),"advance");
            require(EC_POINT_add(e,result.get(),left.get(),dbl?left.get():right.get(),nullptr),"reference");
            Values f{};
            read(left.get(),f[0],f[1]);
            read(right.get(),f[2],f[3]);
            read(result.get(),f[4],f[5]);
            const Z den=D.evaluate(f);
            require(mpz_invert(f[6].get_mpz_t(),den.get_mpz_t(),p.get_mpz_t()),"unexpected pole");
            f[7]=mod(f[6]*N.evaluate(f));
            require(guard.evaluate(f)==0,"guard");
            for (const auto& graph:graphs) {
                for (const auto& eq:graph.equations) require(eq.evaluate(f)==0,"equation");
                if (i==1) {
                    for (int column:{4,5}) {
                        auto bad=f;
                        bad[column]+=1;
                        require(std::any_of(graph.equations.begin(),graph.equations.end(),
                            [&](const Poly& eq){return eq.evaluate(bad)!=0;}),"mutated output");
                    }
                }
            }
            require(EC_POINT_copy(left.get(),right.get()),"copy");
        }
        Values pole{};
        pole[6]=1;
        require(guard.evaluate(pole)!=0,"pole admitted");
    }
}
int main() {
    std::cout << "curve,operation,graph,common_equations,variables,equations,max_degree,total_terms,max_terms\n";
    check(NID_secp224r1,"P-224");
    check(NID_X9_62_prime256v1,"P-256");
    check(NID_secp384r1,"P-384");
    check(NID_secp521r1,"P-521");
    check(NID_secp256k1,"secp256k1");
}
