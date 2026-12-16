// Independent integer check of both message factorizations. H_0=1.
// An index in a polynomial is a partition. Its value denotes a product of H_j.
#include <algorithm>
#include <functional>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>
using Z=mpz_class;
using Part=std::vector<int>;
using Poly=std::map<Part,Z>;
using Matrix=std::vector<std::vector<Z>>;
void check(bool ok) { if(!ok) throw std::logic_error("partition check"); }
int wt(const Part& p) { return std::accumulate(p.begin(),p.end(),0); }
int len(const Part& p) { return static_cast<int>(p.size()); }
Part append(Part p,int j) {
    if(j) p.insert(std::lower_bound(p.begin(),p.end(),j,std::greater<int>()),j);
    return p;
}
Part join(Part p,const Part& q) {
    for(int j:q) p=append(p,j);
    return p;
}
Part conjugate(const Part& p) {
    Part q(p.front());
    for(int i:p) for(int j=0;j<i;++j) ++q[j];
    return q;
}
std::vector<Part> partitions(int weight) {
    std::vector<Part> ret;
    Part p;
    std::function<void(int,int)> add=[&](int n,int cap){
        if(n==0) ret.push_back(p);
        for(int i=1;i<=std::min(n,cap);++i) {
            p.push_back(i);
            add(n-i,i);
            p.pop_back();
        }
    };
    add(weight,weight);
    check(std::is_sorted(ret.begin(),ret.end()));
    return ret;
}
Z bin(int n,int k) {
    if(k<0 || k>n) return 0;
    Z z;
    mpz_bin_uiui(z.get_mpz_t(),n,k);
    return z;
}
Z value(const Poly& p,const Part& a) {
    auto it=p.find(a);
    return it==p.end()? Z(0):it->second;
}
void add(Poly& to,const Poly& from,const Z& scale) {
    if(scale==0) return;
    for(const auto& [a,v]:from) if(v!=0) to[a]+=scale*v;
}

// Exhaust the positions of ones in each row. Columns with equal margins
// remain distinct. This calculation does not use the operator matrices.
int margins(const Part& r,Part& c,int i=0) {
    if(i==len(r)) return wt(c)==0;
    int total=0;
    for(int mask=0;mask<(1<<len(c));++mask) {
        if(__builtin_popcount(mask)!=r[i]) continue;
        bool ok=true;
        for(int j=0;j<len(c);++j) if(mask>>j&1) ok &= (--c[j]>=0);
        if(ok) total+=margins(r,c,i+1);
        for(int j=0;j<len(c);++j) c[j]+=(mask>>j)&1;
    }
    return total;
}

struct Fields {
    std::vector<Poly> create;
    std::map<std::tuple<Part,Part,int>,Poly> memo;
    using Shifts=std::map<std::pair<int,Part>,Z>;
    std::map<std::pair<int,Part>,Shifts> saved;
    explicit Fields(int h):create(h+1) {
        // Extract u^n from H(1+u)/H(1), retaining degrees through 4h.
        std::vector<Poly> inverse(4*h+1);
        inverse[0][{}]=1;
        for(int t=1;t<=4*h;++t) for(int j=1;j<=t;++j)
            for(const auto& [p,c]:inverse[t-j]) inverse[t][append(p,j)]-=c;
        create[0][{}]=1;
        for(int n=1;n<=h;++n) for(int j=n;j<=4*h;++j)
            for(int t=0;t+j<=4*h;++t)
                for(const auto& [p,c]:inverse[t]) create[n][append(p,j)]+=bin(j,n)*c;
    }
    const Shifts& shift(int n,const Part& b) {
        // For one u and one v the interaction is
        // 1 + (u - u^2 + ...)(v + v^2 + ...), at z=1 by homogeneity.
        auto [it,fresh]=saved.try_emplace({n,b});
        Shifts& m=it->second;
        if(fresh) {
            m[{0,{}}]=1;
            for(int k:b) {
                Shifts next;
                for(const auto& [key,c]:m) {
                    const auto& [spent,p]=key;
                    next[{spent,append(p,k)}]+=c;
                    for(int j=1;spent+j<=n;++j) for(int l=1;l<=k;++l)
                        next[{spent+j,append(p,k-l)}]+=(j%2?c:-c);
                }
                m.swap(next);
            }
        }
        return m;
    }
    const Poly& field(const Part& a,const Part& b,int cap) {
        auto [it,fresh]=memo.try_emplace({a,b,cap});
        Poly& out=it->second;
        if(!fresh) return out;
        if(a.empty()) {
            if(wt(b)<=cap) out[b]=1;
            return out;
        }
        const int n=a.front();
        const Part rest(a.begin()+1,a.end());
        for(const auto& [key,c]:shift(n,b)) {
            const auto& [spent,p]=key;
            if(c==0 || (rest.empty() && wt(p)+n-spent>cap)) continue;
            // Only the original variables interact. Multiplying the
            // creation polynomial AFTER recursion enforces this rule.
            const auto& tail=field(rest,p,cap);
            if(tail.empty()) continue;
            for(const auto& [q,d]:create[n-spent]) if(d!=0 && wt(q)<=cap)
                for(const auto& [r,e]:tail) if(e!=0 && wt(q)+wt(r)<=cap)
                    out[join(q,r)]+=c*d*e;
        }
        return out;
    }
};

// One lower-triangular correction is used identically on both cuts.
std::vector<Poly> dual(const std::vector<Part>& basis,Fields& f,int& max_g) {
    const int size=basis.size();
    std::vector<Poly> rows(size);
    for(int x=0;x<size;++x) {
        const Part a=conjugate(basis[x]);
        Poly raw;
        raw[{}]=1;
        for(int k:a) {
            Poly next;
            for(int j=1;j<=k;++j) for(const auto& [p,c]:raw)
                next[append(p,j)]+=c*bin(k-1,j-1);
            raw.swap(next);
        }
        rows[x]=raw;
        for(int v=0;v<size;++v) {
            Part columns=basis[v];
            const int g=margins(a,columns);
            max_g=std::max(max_g,g);
            Z direct=0;
            for(const auto& [p,c]:raw) direct+=c*value(f.field(p,columns,0),{});
            check(direct==g && (v<x || g==(v==x)));
            if(v<x) add(rows[x],rows[v],-g);
        }
        for(int v=0;v<size;++v) {
            Z pairing=0;
            for(const auto& [p,c]:rows[x]) pairing+=c*value(f.field(p,basis[v],0),{});
            check(pairing==(v==x));
        }
    }
    return rows;
}

// Test complete alphabets, including partitions outside the binary prefix.
// A table for each cut accumulates all pairs (i,sigma) independently.
void test(int h) {
    const auto basis=partitions(h);
    int q=basis.size(),max_g=0;
    Fields f(h);
    const auto a=dual(basis,f,max_g);
    const int cells=q*q*q*q;
    using Cube=std::vector<Matrix>;
    Cube cut(2,Matrix(4*h+1,std::vector<Z>(cells)));
    std::vector<int> deleted(cells);
    long terms=0,nonzero=0,even_checks=0;
    Z largest=0;
    for(int t=0;t<=4*h;++t) for(const Part& sigma:partitions(t)) {
        // X,Y are coefficient tables indexed by (x,y), etc. First index
        // selects the field. The second selects the h-weight state.
        std::vector<Z> b_in(q*q),b_out(q*q);
        Matrix x_in(2*h+1,std::vector<Z>(q*q)),x_out=x_in;
        for(int u=0;u<q;++u) {
            const Poly& in=f.field(basis[u],sigma,h);
            for(int v=0;v<q;++v) {
                b_in[u*q+v]=value(in,basis[v]);
                b_out[u*q+v]=value(f.field(basis[u],basis[v],4*h),sigma);
            }
            for(const auto& [p,coeff]:a[u]) if(coeff!=0) {
                const auto& from=f.field(p,sigma,h);
                for(int v=0;v<q;++v) {
                    const Z i0=value(from,basis[v]),o0=value(f.field(p,basis[v],4*h),sigma);
                    if(i0==0 && o0==0) continue;
                    for(int i=0;i<=wt(p)+h;++i) {
                        Z factor=coeff*bin(wt(p)+h,i);
                        if(i%2) factor=-factor;
                        x_in[i][u*q+v]+=factor*i0;
                        x_out[i][u*q+v]+=factor*o0;
                    }
                }
            }
        }
        for(int i=0;i<=2*h;++i) {
            // Row t=s+i, column t=2h-s-i, store s shifted by 2h.
            const int row=t-i+2*h,col=4*h-i-t;
            for(int side:{0,1}) {
                const int s=side?col:row;
                if(s<0 || s>4*h) continue;
                ++terms;
                const auto& xmat=side?x_in[i]:x_out[i];
                const auto& bmat=side?b_out:b_in;
                for(int l=0;l<q*q;++l) if(xmat[l]!=0)
                    for(int r=0;r<q*q;++r) if(bmat[r]!=0) {
                        int x=l/q,y=l%q,u=r%q,v=r/q;
                        if(side) std::swap(y,u);
                        const int j=((x*q+y)*q+u)*q+v;
                        cut[side][s][j]+=xmat[l]*bmat[r];
                        if(!side && i==0 && t==0 && mpz_odd_p(xmat[l].get_mpz_t())
                            && mpz_odd_p(bmat[r].get_mpz_t())) deleted[j]^=1;
                    }
            }
        }
    }
    check(cut[0]==cut[1]);
    for(int j=0;j<cells;++j) {
        const bool diagonal=j/(q*q*q)==j%q && j/(q*q)%q==j/q%q;
        Z sum=0;
        for(int s=0;s<=4*h;++s) {
            const Z& v=cut[0][s][j];
            if(v!=0) ++nonzero;
            if(abs(v)>largest) largest=abs(v);
            sum+=v;
        }
        check(sum==diagonal);
        for(int mod:{2,4,6,256}) {
            int residue=0;
            for(int s=0;s<=4*h;++s)
                residue=(residue+mpz_fdiv_ui(cut[1][s][j].get_mpz_t(),mod))%mod;
            check(residue==diagonal);
            ++even_checks;
        }
    }
    const int errors=std::accumulate(deleted.begin(),deleted.end(),0);
    check(errors>0);
    std::cout<<h<<','<<q<<','<<max_g<<','<<terms<<','<<cells*(4*h+1)
             <<','<<nonzero<<','<<largest<<','<<cells<<','<<even_checks<<','<<errors<<'\n';
}
int main() {
    std::cout<<"h,states,max_margin,messages_both_cuts,piece_checks,nonzero_pieces,"
                "max_abs_piece,delta_checks,even_residue_checks,deleted_mod2_errors\n";
    for(int h=1;h<=4;++h) test(h);
    return 0;
}
