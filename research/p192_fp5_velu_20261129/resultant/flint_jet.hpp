// SPDX-License-Identifier: GPL-3.0-or-later
// Short-Weierstrass kernel polynomial via the B-D-L-S I/J/K identity.
// See PROTOCOL.md for the source identity, normalization and cost boundary.
#pragma once
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_mod.h>
#include <flint/fq.h>
#include <flint/fq_poly.h>
#include <flint/fmpz_mod_poly.h>
#include <array>
#include <memory>
#include <set>

namespace rjet {
struct Context {
    fq_ctx_t v;
    Context(const Field& f) {
        fmpz_t p,c;fmpz_init(p);fmpz_init(c);fmpz_set_mpz(p,f.r.p.get_mpz_t());
        fmpz_mod_ctx_t pc;fmpz_mod_ctx_init(pc,p);
        fmpz_mod_poly_t m;fmpz_mod_poly_init(m,pc);
        for(size_t i=0;i<f.modulus.size();++i){fmpz_set_mpz(c,f.modulus[i].get_mpz_t());fmpz_mod_poly_set_coeff_fmpz(m,i,c,pc);}
        fq_ctx_init_modulus(v,m,pc,"z");
        fmpz_mod_poly_clear(m,pc);fmpz_mod_ctx_clear(pc);fmpz_clear(c);fmpz_clear(p);
    }
    ~Context(){fq_ctx_clear(v);}
    Context(const Context&)=delete;Context& operator=(const Context&)=delete;
};
struct FE {
    const Context* c;fq_t v;
    explicit FE(const Context& ctx):c(&ctx){fq_init(v,c->v);fq_zero(v,c->v);}
    FE(const Context& ctx,long n):FE(ctx){fq_set_si(v,n,c->v);}
    FE(const Context& ctx,const P& a):FE(ctx){
        fmpz_poly_t p;fmpz_poly_init(p);fmpz_t n;fmpz_init(n);
        for(size_t i=0;i<a.size();++i){fmpz_set_mpz(n,a[i].get_mpz_t());fmpz_poly_set_coeff_fmpz(p,i,n);}
        fq_set_fmpz_poly(v,p,c->v);fmpz_clear(n);fmpz_poly_clear(p);
    }
    FE(const FE& a):FE(*a.c){fq_set(v,a.v,c->v);}
    FE(FE&& a) noexcept:FE(*a.c){fq_swap(v,a.v,c->v);}
    FE& operator=(const FE& a){require(c==a.c,"field context mismatch");fq_set(v,a.v,c->v);return *this;}
    FE& operator=(FE&& a){require(c==a.c,"field context mismatch");fq_swap(v,a.v,c->v);return *this;}
    ~FE(){fq_clear(v,c->v);}
    bool zero()const{return fq_is_zero(v,c->v);}
    bool operator==(const FE& a)const{return c==a.c&&fq_equal(v,a.v,c->v);}
    FE operator+(const FE& a)const{require(c==a.c,"field context mismatch");FE r(*c);fq_add(r.v,v,a.v,c->v);return r;}
    FE operator-(const FE& a)const{require(c==a.c,"field context mismatch");FE r(*c);fq_sub(r.v,v,a.v,c->v);return r;}
    FE operator-()const{FE r(*c);fq_neg(r.v,v,c->v);return r;}
    FE operator*(const FE& a)const{require(c==a.c,"field context mismatch");FE r(*c);fq_mul(r.v,v,a.v,c->v);return r;}
    FE scale(long n)const{FE r(*c);fq_mul_si(r.v,v,n,c->v);return r;}
    FE inverse()const{require(!zero(),"zero field inverse");FE r(*c);fq_inv(r.v,v,c->v);return r;}
    P coefficients()const{
        fmpz_poly_t p;fmpz_poly_init(p);fq_get_fmpz_poly(p,v,c->v);P out(fmpz_poly_length(p));
        for(size_t i=0;i<out.size();++i)fmpz_get_mpz(out[i].get_mpz_t(),fmpz_poly_get_coeff_ptr(p,static_cast<slong>(i)));
        fmpz_poly_clear(p);trim(out);return out;
    }
    Z base()const{fmpz_t n;fmpz_init(n);int ok=fq_get_fmpz(n,v,c->v);Z r;if(ok)fmpz_get_mpz(r.get_mpz_t(),n);fmpz_clear(n);require(ok,"FLINT value does not descend");return r;}
};
struct FP {
    const Context* c;fq_poly_t v;
    explicit FP(const Context& ctx):c(&ctx){fq_poly_init(v,c->v);}
    FP(const FP& a):FP(*a.c){fq_poly_set(v,a.v,c->v);}
    FP(FP&& a) noexcept:FP(*a.c){fq_poly_swap(v,a.v,c->v);}
    FP& operator=(const FP& a){require(c==a.c,"polynomial context mismatch");fq_poly_set(v,a.v,c->v);return *this;}
    FP& operator=(FP&& a){require(c==a.c,"polynomial context mismatch");fq_poly_swap(v,a.v,c->v);return *this;}
    ~FP(){fq_poly_clear(v,c->v);}
    FP operator+(const FP& a)const{FP r(*c);fq_poly_add(r.v,v,a.v,c->v);return r;}
    FP operator*(const FP& a)const{FP r(*c);fq_poly_mul(r.v,v,a.v,c->v);return r;}
    FP scale(const FE& a)const{FP r(*c);fq_poly_scalar_mul_fq(r.v,v,a.v,c->v);return r;}
    FP rem(const FP& a)const{FP r(*c);fq_poly_rem(r.v,v,a.v,c->v);return r;}
    void set(size_t i,const FE& a){fq_poly_set_coeff(v,i,a.v,c->v);}
    FE get(size_t i)const{FE a(*c);fq_poly_get_coeff(a.v,v,i,c->v);return a;}
};
using Jet=std::array<FE,4>;
using PJet=std::array<FP,4>;
inline Jet zero(const Context& c){return {FE(c),FE(c),FE(c),FE(c)};}
inline PJet pzero(const Context& c){return {FP(c),FP(c),FP(c),FP(c)};}
inline Jet one(const Context& c){auto r=zero(c);r[0]=FE(c,1);return r;}
inline PJet pone(const Context& c){auto r=pzero(c);r[0].set(0,FE(c,1));return r;}
inline Jet mul(const Jet& a,const Jet& b){auto r=zero(*a[0].c);for(size_t k=0;k<4;++k)for(size_t i=0;i<=k;++i)r[k]=r[k]+a[i]*b[k-i];return r;}
inline PJet mul(const PJet& a,const PJet& b){auto r=pzero(*a[0].c);for(size_t k=0;k<4;++k)for(size_t i=0;i<=k;++i)r[k]=r[k]+a[i]*b[k-i];return r;}
inline Jet horner(const std::vector<FE>& d,const FE& x){auto r=zero(*x.c);for(auto i=d.rbegin();i!=d.rend();++i){for(size_t k=3;k>0;--k)r[k]=r[k]*x+r[k-1];r[0]=r[0]*x+*i;}return r;}
inline PJet product(const std::vector<PJet>& a,size_t begin,size_t end,const Context& c){if(begin==end)return pone(c);if(end-begin==1)return a[begin];size_t mid=(begin+end)/2;return mul(product(a,begin,mid,c),product(a,mid,end,c));}

struct FPoint {
    bool infinity;FE x,y;
    FPoint(const Context& c,const Point& p):infinity(p.infinity),x(c,p.x),y(c,p.y){}
    FPoint(const Context& c):infinity(true),x(c),y(c){}
    FPoint(FE xx,FE yy):infinity(false),x(std::move(xx)),y(std::move(yy)){}
};
struct Formula {
    const Context& c;unsigned ell;FE a,b,s1,ta,tb;
    Formula(const Context& ctx,unsigned n,const Curve& e,const Z& sum,const Z& aa,const Z& bb):
      c(ctx),ell(n),a(c,e.f.scalar(e.a)),b(c,e.f.scalar(e.b)),s1(c,e.f.scalar(sum)),ta(c,e.f.scalar(aa)),tb(c,e.f.scalar(bb)){}
    bool on(const FPoint& p,bool target=false)const{return p.infinity||p.y*p.y==p.x*p.x*p.x+(target?ta:a)*p.x+(target?tb:b);}
    FPoint image(const FPoint& q,const Jet& d)const{
        if(q.infinity||d[0].zero())return FPoint(c);
        const FE& x=q.x;const FE& y=q.y;FE inv=d[0].inverse();
        FE l=d[1]*inv,u2=d[2]*inv,u3=d[3]*inv,s2=l*l-u2.scale(2),s3=l*l*l-(l*u2).scale(3)+u3.scale(3);
        FE f=x*x*x+a*x+b,fp=(x*x).scale(3)+a,fpp=x.scale(6);
        FE xo=x.scale(ell)-s1.scale(2)-(fp*l).scale(2)+(f*s2).scale(4);
        FE yo=y*(FE(c,ell)-(fpp*l).scale(2)+(fp*s2).scale(6)-(f*s3).scale(8));
        return FPoint(std::move(xo),std::move(yo));
    }
};

struct Tree {
    FP h;std::unique_ptr<Tree> left,right;
    Tree(const std::vector<FE>& x,size_t begin,size_t end):h(*x.at(begin).c){
        require(begin<end,"empty remainder tree");if(end-begin==1){h.set(0,-x[begin]);h.set(1,FE(*h.c,1));}
        else{size_t mid=(begin+end)/2;left=std::make_unique<Tree>(x,begin,mid);right=std::make_unique<Tree>(x,mid,end);h=left->h*right->h;}
    }
    Jet resultant(const PJet& in)const{
        auto r=pzero(*h.c);for(size_t i=0;i<4;++i)r[i]=in[i].rem(h);
        if(!left)return {r[0].get(0),r[1].get(0),r[2].get(0),r[3].get(0)};
        return mul(left->resultant(r),right->resultant(r));
    }
};
struct Resultant {
    const Curve& e;const Context& c;unsigned ell;
    std::vector<unsigned> I,Jj,K;std::vector<FE> xi,xj,xk;
    std::vector<std::array<FP,3>> factors;std::unique_ptr<Tree> tree;
    FE delta_inverse,s1;Z target_a,target_b;
    Resultant(const Curve& curve,const Point& kernel,unsigned degree,const Context& ctx):
      e(curve),c(ctx),ell(degree),delta_inverse(c,1),s1(c){
        require(ell>=3&&ell%2==1,"odd prime degree required");
        for(unsigned d=3;d<=ell/d;d+=2)require(ell%d!=0,"prime degree required");
        require(e.nonsingular()&&e.on(kernel)&&!kernel.infinity&&e.times(kernel,Z(ell)).infinity,"kernel exact prime order");
        unsigned root=0;while((root+1)*(root+1)<=ell-1)++root;unsigned b=root/2;
        if(b){unsigned count=(ell-1)/(4*b);for(unsigned i=0;i<count;++i)I.push_back(2*b*(2*i+1));for(unsigned j=1;j<2*b;j+=2)Jj.push_back(j);for(unsigned k=4*b*count+1;k<ell-1;k+=2)K.push_back(k);}
        else for(unsigned k=1;k<ell-1;k+=2)K.push_back(k);
        std::set<unsigned> covered;for(auto i:I)for(auto j:Jj){require(i>j&&i+j<ell,"I/J range");require(covered.insert(i-j).second&&covered.insert(i+j).second,"I/J repeated index");}
        for(auto k:K)require(covered.insert(k).second,"K repeated index");
        require(covered.size()==(ell-1)/2,"index partition size");for(unsigned k=1;k<ell-1;k+=2)require(covered.count(k),"index partition gap");
        auto import=[&](const std::vector<unsigned>& indices,std::vector<FE>& xs){for(auto n:indices){Point q=e.times(kernel,Z(n));require(!q.infinity,"setup kernel pole");xs.emplace_back(c,q.x);}};
        import(I,xi);import(Jj,xj);import(K,xk);if(!xi.empty())tree=std::make_unique<Tree>(xi,0,xi.size());
        FE a(c,e.f.scalar(e.a)),bcurve(c,e.f.scalar(e.b)),onef(c,1);
        for(const auto& y:xj){
            FP f0(c),f1(c),f2(c);f0.set(0,y*y);f0.set(1,y.scale(-2));f0.set(2,onef);
            f1.set(0,(a*y).scale(-2)+bcurve.scale(-4));f1.set(1,(y*y+a).scale(-2));f1.set(2,y.scale(-2));
            f2.set(0,a*a-(bcurve*y).scale(4));f2.set(1,(a*y).scale(-2)+bcurve.scale(-4));f2.set(2,y*y);
            factors.push_back({std::move(f0),std::move(f1),std::move(f2)});
        }
        auto top=unnormalized(FE(c),true);delta_inverse=top[0].inverse();for(auto& v:top)v=v*delta_inverse;
        require(top[0]==onef,"monic reciprocal kernel polynomial");s1=-top[1];
        FE s2=s1*s1-top[2].scale(2),s3=s1*s1*s1-(s1*top[2]).scale(3)-top[3].scale(3);
        // All top coefficients must descend for this base-field map contract.
        for(const auto& v:top)(void)v.base();long n=(ell-1)/2;
        target_a=(a-(s2.scale(6)+a.scale(2*n)).scale(5)).base();
        target_b=(bcurve-(s3.scale(10)+(a*s1).scale(6)+bcurve.scale(4*n)).scale(7)).base();
        require((Curve{e.f,target_a,target_b}).nonsingular(),"resultant target singular");
    }
    Jet unnormalized(const FE& x,bool reciprocal=false)const{
        std::vector<PJet> polynomials;polynomials.reserve(factors.size());
        for(const auto& f:factors){auto q=pzero(c);if(reciprocal){q[0]=f[0];q[1]=f[1];q[2]=f[2];}
          else{q[0]=f[0].scale(x*x)+f[1].scale(x)+f[2];q[1]=f[0].scale(x.scale(2))+f[1];q[2]=f[0];}polynomials.push_back(std::move(q));}
        Jet r=tree?tree->resultant(product(polynomials,0,polynomials.size(),c)):one(c);
        for(const auto& k:xk){auto q=zero(c);q[0]=reciprocal?FE(c,1):x-k;q[1]=reciprocal?-k:FE(c,1);r=mul(r,q);}return r;
    }
    Jet evaluate(const FE& x)const{auto r=unnormalized(x);for(auto& v:r)v=v*delta_inverse;return r;}
    Point image(const Point& q,const Jet& d)const{
        Formula formula(c,ell,e,s1.base(),target_a,target_b);auto r=formula.image(FPoint(c,q),d);
        return {r.infinity,r.x.coefficients(),r.y.coefficients()};
    }
    Point apply(const Point& q)const{require(e.on(q),"resultant source guard");if(q.infinity)return {};Point r=image(q,evaluate(FE(c,q.x)));require((Curve{e.f,target_a,target_b}).on(r),"resultant target guard");return r;}
};
} // namespace rjet
