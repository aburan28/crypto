// Compare affine doubling and EFD dbl-2001-b with OpenSSL at public points.
#include <openssl/ec.h>
#include <openssl/obj_mac.h>
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <memory>
#include <stdexcept>

using Z = mpz_class;
const Z p=(Z(1)<<256)-(Z(1)<<224)+(Z(1)<<192)+(Z(1)<<96)-1;

void check(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}
Z mod(Z x) {
    mpz_mod(x.get_mpz_t(),x.get_mpz_t(),p.get_mpz_t());
    return x;
}
Z inverse(const Z& x) {
    Z r;
    check(mpz_invert(r.get_mpz_t(),x.get_mpz_t(),p.get_mpz_t()),"zero denominator");
    return r;
}
struct Affine {
    Z x,y;
    bool operator==(const Affine&) const = default;
};
struct Jacobian { Z x,y,z; };
struct Counts {
    int mul=0, sqr=0, inv=0;
    Z M(const Z& x,const Z& y) { ++mul; return mod(x*y); }
    Z S(const Z& x) { ++sqr; return mod(x*x); }
    Z I(const Z& x) { ++inv; return inverse(x); }
    bool operator==(const Counts&) const = default;
};
Affine affine(const Affine& u) {
    Counts c;
    Z m=c.M(3*c.S(u.x)-3,c.I(2*u.y));
    Z x=mod(c.S(m)-2*u.x);
    Z y=mod(c.M(m,u.x-x)-u.y);
    check(c==Counts{2,2,1},"affine count");
    return {x,y};
}
Jacobian projective(const Jacobian& u) {
    Counts c;
    Z d=c.S(u.z), g=c.S(u.y), b=c.M(u.x,g);
    Z a=3*c.M(u.x-d,u.x+d);
    Z x=mod(c.S(a)-8*b);
    Z z=mod(c.S(u.y+u.z)-g-d);
    Z y=mod(c.M(a,4*b-x)-8*c.S(g));
    check(c==Counts{3,5,0},"Jacobian count");
    return {x,y,z};
}
Affine normalize(const Jacobian& u) {
    Counts c;
    Z r=c.I(u.z), rr=c.S(r), rrr=c.M(rr,r);
    Affine v{c.M(rr,u.x),c.M(rrr,u.y)};
    check(c==Counts{3,1,1},"normalization count");
    return v;
}
Z to_int(const BIGNUM* n) {
    std::array<unsigned char,32> bytes{};
    check(BN_bn2binpad(n,bytes.data(),32)==32,"encoding");
    Z v;
    mpz_import(v.get_mpz_t(),32,1,1,1,0,bytes.data());
    return v;
}
int main() {
    using Group=std::unique_ptr<EC_GROUP,decltype(&EC_GROUP_free)>;
    using Point=std::unique_ptr<EC_POINT,decltype(&EC_POINT_free)>;
    using Num=std::unique_ptr<BIGNUM,decltype(&BN_free)>;
    Group group(EC_GROUP_new_by_curve_name(NID_X9_62_prime256v1),EC_GROUP_free);
    auto* e=group.get();
    check(e,"group");
    Point u(EC_POINT_new(e),EC_POINT_free), v(EC_POINT_new(e),EC_POINT_free);
    Num x(BN_new(),BN_free), y(BN_new(),BN_free);
    check(u && v && x && y,"allocation");
    check(EC_GROUP_get_curve(e,x.get(),y.get(),nullptr,nullptr)==1,"parameters");
    check(to_int(x.get())==p && to_int(y.get())==p-3,"P-256 modulus and a");
    auto read=[&](const EC_POINT* point) {
        check(EC_POINT_get_affine_coordinates(e,point,x.get(),y.get(),nullptr)==1,"affine");
        return Affine{to_int(x.get()),to_int(y.get())};
    };
    check(EC_POINT_set_to_infinity(e,u.get())==1,"identity");
    check(EC_POINT_dbl(e,v.get(),u.get(),nullptr)==1 &&
          EC_POINT_is_at_infinity(e,v.get())==1,"identity double");
    auto inf=projective({1,1,0});
    check(inf.z==0 && inf.x!=0 && mod(inf.y*inf.y-inf.x*inf.x*inf.x)==0,"infinity");
    const std::array<Z,8> scales{1,2,3,7,Z(1)<<64,(Z(1)<<128)+1,p-2,p-1};
    for (int i=1; i<=65536; ++i) {
        check(EC_POINT_add(e,u.get(),u.get(),EC_GROUP_get0_generator(e),nullptr)==1,"step");
        check(EC_POINT_dbl(e,v.get(),u.get(),nullptr)==1,"OpenSSL double");
        const auto a=read(u.get()), expected=read(v.get());
        check(affine(a)==expected,"affine mismatch");
        for (const Z& z:scales) {
            Jacobian j{mod(a.x*z*z),mod(a.y*z*z*z),z};
            auto w=projective(j);
            check(w.z==mod(2*j.y*z),"denominator");
            check(normalize(w)==expected,"Jacobian mismatch");
        }
    }
    std::cout << "65536 affine and 524288 Jacobian checks passed against OpenSSL.\n"
              << "Infinity passed. Counts (M,S,I): affine (2,2,1), "
              << "Jacobian (3,5,0), normalization (3,1,1).\n";
}
