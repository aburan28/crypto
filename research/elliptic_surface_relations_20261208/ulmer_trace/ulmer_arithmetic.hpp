#pragma once

#include <array>
#include <cassert>
#include <cstdint>

using U=std::uint64_t;
using F=std::array<int,4>;
using Quad=std::array<int,2>;

// Operation counters. They accumulate only while `on` is set, so the
// existing replays are unchanged: nothing reads them and nothing prints
// them. `field_mul` counts multiplications in F_(p^4), which is the
// primitive every other operation here is built from (pow, inv, the
// Frobenius map and the group law all reduce to it).
//
// `fp_mul` and `fp_reduce` count the same work one level down, in the
// base field: one F_(p^2) multiplication `qm` performs five F_p
// multiplications and two reductions, and one F_(p^4) multiplication
// performs five of those. Counting at `qm` therefore gives an exact
// F_p-multiplication count for anything built on this field, which is
// what lets an F_(p^4) arm and an F_p-only arm be compared in one unit.
struct Counters {
    U field_mul = 0, group_add = 0, frobenius = 0;
    U fp_mul = 0, fp_reduce = 0;
    bool on = false;
    void reset() {
        field_mul = group_add = frobenius = 0;
        fp_mul = fp_reduce = 0;
    }
};
inline Counters counters;

struct PauseFieldCount {
    explicit PauseFieldCount(bool pause = true) : previous(counters.on) {
        if (pause) counters.on = false;
    }
    ~PauseFieldCount() { counters.on = previous; }
    bool previous;
};

struct Field {
 int p,ns; U q; Quad c;
 bool fast=false;
 Quad eta_frobenius{};
 bool fixed_basis=false;
 int m(std::int64_t x)const {if(counters.on)++counters.fp_reduce;x%=p;return x<0?x+p:x;}
 std::int64_t product(std::int64_t x,std::int64_t y)const {
  if(fast&&counters.on)++counters.fp_mul;
  return x*y;
 }
 int pm(int x,int y)const{return m(product(x,y));}
 Quad qm(Quad x,Quad y)const{
  if(fast&&fixed_basis){
   if(counters.on)counters.fp_mul+=4;
   return {m(x[0]*y[0]-x[1]*y[1]),m(x[0]*y[1]+x[1]*y[0])};
  }
  if(counters.on)counters.fp_mul+=5;
  return {m(x[0]*y[0]+std::int64_t(ns)*x[1]*y[1]),m(x[0]*y[1]+x[1]*y[0])};
 }
 Quad qp(Quad a,Quad b)const{return {m(a[0]+b[0]),m(a[1]+b[1])};}
 Quad qn(Quad a)const{return {m(-a[0]),m(-a[1])};}
 Quad qs(Quad a,int s)const{return {pm(a[0],s),pm(a[1],s)};}
 Quad times_c(Quad a)const{
  if(fast&&fixed_basis)return {m(a[0]-a[1]),m(a[0]+a[1])};
  return qm(c,a);
 }
 int qnorm(Quad a)const{
  if(fast&&fixed_basis)return m(product(a[0],a[0])+product(a[1],a[1]));
  return m(pm(a[0],a[0])-pm(ns,pm(a[1],a[1])));
 }
 F of(int n)const{return {m(n),0,0,0};}
 F add(F a,F b)const{for(int i=0;i<4;i++)a[i]=m(a[i]+b[i]);return a;}
 F neg(F a)const{for(int& x:a)x=m(-x);return a;}
 F sub(F a,F b)const{return add(a,neg(b));}
 F mul(F a,F b)const{
  if(counters.on)++counters.field_mul;
  Quad a0{a[0],a[1]},a1{a[2],a[3]},b0{b[0],b[1]},b1{b[2],b[3]};
  if(fast){
   const Quad zero{};
   if(a1==zero && a[1]==0)return {pm(a[0],b[0]),b[1]?pm(a[0],b[1]):0,
                                  b[2]?pm(a[0],b[2]):0,b[3]?pm(a[0],b[3]):0};
   if(b1==zero && b[1]==0)return {pm(b[0],a[0]),a[1]?pm(b[0],a[1]):0,
                                  a[2]?pm(b[0],a[2]):0,a[3]?pm(b[0],a[3]):0};
   if(a1==zero || b1==zero){
    const auto low=qm(a0,b0);
    const auto high=a1==zero ? (b1==zero?zero:qm(a0,b1)) : qm(a1,b0);
    return {low[0],low[1],high[0],high[1]};
   }
  }
  const auto t=qp(qm(a0,b0),times_c(qm(a1,b1))),u=qp(qm(a0,b1),qm(a1,b0));
  return {t[0],t[1],u[0],u[1]};
 }
 F pow(F a,U n)const{F r=of(1);while(n){if(n&1)r=mul(r,a);a=mul(a,a);n>>=1;}return r;}
 Quad qinv(Quad a)const {
  if(a[1]==0)return {pow(of(a[0]),p-2)[0],0};
  const int inverse=pow(of(qnorm(a)),p-2)[0];
  return qs({a[0],m(-a[1])},inverse);
 }
 F inv(F a)const {
  assert(fast ? a!=F{} : a!=of(0));
  if(!fast)return pow(a,q-2);
  const Quad low{a[0],a[1]},high{a[2],a[3]};
  if(high==Quad{}){
   const auto b=qinv(low);
   return {b[0],b[1],0,0};
  }
  const auto inverse=qinv(qp(qm(low,low),qn(times_c(qm(high,high)))));
  const auto x=qm(low,inverse),y=qn(qm(high,inverse));
  return {x[0],x[1],y[0],y[1]};
 }
 F frobenius(F a)const {
  if(!fast)return pow(a,p);
  const Quad high{a[2],m(-a[3])};
  const Quad twist=high==Quad{} ? Quad{} : qm(eta_frobenius,high);
  return {a[0],m(-a[1]),twist[0],twist[1]};
 }
 void use_tower_arithmetic(){
  fast=true;
  if(fixed_basis){
   const int scale=pow(of(-4),(p-3)/8)[0];
   eta_frobenius={scale,scale};
   return;
  }
  const F power=pow({c[0],c[1],0,0},(p-1)/2);
  eta_frobenius={power[0],power[1]};
 }
 F idx(U n)const{F r{};for(int& x:r){x=n%p;n/=p;}return r;}
};
struct Point {
 F x{},y{};bool infinity=true;
 bool operator==(const Point& b)const{return infinity==b.infinity&&(infinity||(x==b.x&&y==b.y));}
 bool operator<(const Point& b)const{if(infinity!=b.infinity)return infinity<b.infinity;if(infinity)return false;return x==b.x?y<b.y:x<b.x;}
};
struct Curve {
 Field f; F a2,a4;
 Point neg(Point a)const{if(!a.infinity)a.y=f.neg(a.y);return a;}
 bool on(Point u)const{return u.infinity||f.mul(u.y,u.y)==f.mul(u.x,f.add(f.mul(u.x,f.add(u.x,a2)),a4));}
 F slope(Point a,Point b)const{
  F top,bot;
  if(a.x==b.x){assert(a.y==b.y);
   top=f.add(f.add(f.mul(f.of(3),f.mul(a.x,a.x)),f.mul(f.of(2),f.mul(a2,a.x))),a4);
   bot=f.mul(f.of(2),a.y);
  }else{top=f.sub(b.y,a.y);bot=f.sub(b.x,a.x);}
  return f.mul(top,f.inv(bot));
 }
 Point add(Point a,Point b)const{
  if(counters.on)++counters.group_add;
  if(a.infinity)return b;
  if(b.infinity)return a;
  if(a.x==b.x&&f.add(a.y,b.y)==f.of(0))return {};
  const F s=slope(a,b),x=f.sub(f.sub(f.sub(f.mul(s,s),a2),a.x),b.x);
  return {x,f.sub(f.mul(s,f.sub(a.x,x)),a.y),false};
 }
 Point mul(Point a,int n)const{Point r;while(n){if(n&1)r=add(r,a);n>>=1;if(n)a=add(a,a);}return r;}
 Point fr(Point a)const{
  if(counters.on)++counters.frobenius;
  return a.infinity?a:Point{f.frobenius(a.x),f.frobenius(a.y),false};
 }
};

inline Point trace(const Curve& E,const Point P){
 const auto P1=E.fr(P), P2=E.fr(P1), P3=E.fr(P2);
 return E.add(E.add(P,P2),E.add(P1,P3));
}
inline Point ulmer(const Field& f,int u,int d,F z){
 const F x=f.mul(f.of(u),z);
 return {x,f.mul(x,f.pow(f.add(x,f.of(1)),d/2)),false};
}

inline Field make_field(int p) {
  Field f{p,1,U(p)*p*p*p,{1,0}};
  for(int k=2;k<p;k++)if(f.pow(f.of(k),(p-1)/2)==f.of(-1)){f.ns=k;break;}
  assert(f.ns>1);
  for(int k=p;k<p*p;k++){
   const F b=f.idx(k);
   if(f.pow(b,(p*p-1)/2)==f.of(-1)){f.c={b[0],b[1]};break;}
  }
  assert(f.c[1]!=0);
  return f;
}

inline F square_root(const Field& field, const F value, const F nonresidue, U field_size) {
    U odd = field_size - 1;
    int power = 0;
    while (!(odd & 1)) {
        odd /= 2;
        ++power;
    }
    F correction = field.pow(nonresidue, odd);
    F remainder = field.pow(value, odd);
    F root = field.pow(value, (odd + 1) / 2);
    while (remainder != field.of(1)) {
        int exponent = 0;
        F probe = remainder;
        while (probe != field.of(1)) {
            probe = field.mul(probe, probe);
            ++exponent;
        }
        assert(exponent < power);
        const F step = field.pow(correction, U(1) << (power - exponent - 1));
        correction = field.mul(step, step);
        root = field.mul(root, step);
        remainder = field.mul(remainder, correction);
        power = exponent;
    }
    const PauseFieldCount check(field.fast);
    assert(field.mul(root, root) == value);
    return root;
}

