#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>
#include <numeric>
#include <string>
#include <random>
using U=std::uint64_t;
using F=std::array<int,4>;
using Quad=std::array<int,2>;
struct Field {
 int p,ns; U q; Quad c;
 int m(std::int64_t x)const {x%=p;return x<0?x+p:x;}
 Quad qm(Quad x,Quad y)const{return {m(x[0]*y[0]+std::int64_t(ns)*x[1]*y[1]),m(x[0]*y[1]+x[1]*y[0])};}
 Quad qp(Quad a,Quad b)const{return {m(a[0]+b[0]),m(a[1]+b[1])};}
 F of(int n)const{return {m(n),0,0,0};}
 F add(F a,F b)const{for(int i=0;i<4;i++)a[i]=m(a[i]+b[i]);return a;}
 F neg(F a)const{for(int& x:a)x=m(-x);return a;}
 F sub(F a,F b)const{return add(a,neg(b));}
 F mul(F a,F b)const{
  Quad a0{a[0],a[1]},a1{a[2],a[3]},b0{b[0],b[1]},b1{b[2],b[3]};
  const auto t=qp(qm(a0,b0),qm(c,qm(a1,b1))),u=qp(qm(a0,b1),qm(a1,b0));
  return {t[0],t[1],u[0],u[1]};
 }
 F pow(F a,U n)const{F r=of(1);while(n){if(n&1)r=mul(r,a);a=mul(a,a);n>>=1;}return r;}
 F inv(F a)const{assert(a!=of(0));return pow(a,q-2);}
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
  if(a.infinity)return b;
  if(b.infinity)return a;
  if(a.x==b.x&&f.add(a.y,b.y)==f.of(0))return {};
  const F s=slope(a,b),x=f.sub(f.sub(f.sub(f.mul(s,s),a2),a.x),b.x);
  return {x,f.sub(f.mul(s,f.sub(a.x,x)),a.y),false};
 }
 Point mul(Point a,int n)const{Point r;while(n){if(n&1)r=add(r,a);n>>=1;if(n)a=add(a,a);}return r;}
 Point fr(Point a)const{return a.infinity?a:Point{f.pow(a.x,f.p),f.pow(a.y,f.p),false};}
};

Point trace(const Curve& E,const Point P){
 const auto P1=E.fr(P), P2=E.fr(P1), P3=E.fr(P2);
 return E.add(E.add(P,P2),E.add(P1,P3));
}
Point ulmer(const Field& f,int u,int d,F z){
 const F x=f.mul(f.of(u),z);
 return {x,f.mul(x,f.pow(f.add(x,f.of(1)),d/2)),false};
}


int replay_lift(){
 std::mt19937_64 rng(20261208);
 for(const int p:{7,11,19,31,43,101,211}){
  const int d=p*p+1;
  Field f{p,1,U(p)*p*p*p,{1,0}};
  for(int k=2;k<p;k++)if(f.pow(f.of(k),(p-1)/2)==f.of(-1)){f.ns=k;break;}
  assert(f.ns>1);
  for(int k=p;k<p*p;k++){
   const F b=f.idx(k);
   if(f.pow(b,(p*p-1)/2)==f.of(-1)){f.c={b[0],b[1]};break;}
  }
  assert(f.c[1]!=0);
  std::set<int> seen;
  int fibres=0, targets=0, nonzero=0, trials=0,max_trials=0,minus=0,order_max=0;
  for(int u=2;u<p;u++){
   const int t=u*u%p;if(t==1||!seen.insert(t).second)continue;
   const Curve E{f,f.of(1+t),f.of(t)};
   const Point T{f.of(0),f.of(0),false}, O;
   std::vector<Point> group{O};
   std::vector<std::vector<int>> roots(p);
   for(int y=0;y<p;y++)roots[y*y%p].push_back(y);
   for(int x=0;x<p;x++)for(const int y:roots[x*(x+1)*(x+t)%p])
    group.push_back({f.of(x),f.of(y),false});
   assert(group.size()%4==0);
   int odd=group.size(),cof=1;while(odd%2==0){odd/=2;cof*=2;}
   order_max=std::max(order_max,odd);
   Point P0;
   int attempts=0;
   std::uniform_int_distribution<U> sample(1,f.q-1);
   for(;;){
    ++attempts;
    const auto z=f.pow(f.idx(sample(rng)),p*p-1);
    P0=ulmer(f,u,d,z);
    assert(E.on(P0));
    if(E.fr(E.fr(P0))==E.add(P0,T))break;
   }
   trials+=attempts;max_trials=std::max(max_trials,attempts);
   const Point C=trace(E,P0);
   int odd_projector=1%odd;
   for(int factor=cof;factor>1;factor/=2)
    odd_projector=static_cast<int>(U(odd_projector)*((odd+1)/2)%odd);
   odd_projector*=cof;
   const Point C_odd=E.mul(C,odd_projector), C_two=E.add(C,E.neg(C_odd));
   assert(E.mul(C_two,cof)==O);
   assert(!(C==O)&&E.fr(C)==C);
   std::set<Point> odd_targets;
   for(const auto& A:group)odd_targets.insert(E.mul(A,cof));
   assert(int(odd_targets.size())==odd);
   for(const auto& Q:odd_targets){
    const int inverse_four = ((odd%4==1?3:1)*odd+1)/4;
    const Point delta=E.add(Q,E.neg(C_odd)), R=E.mul(delta,inverse_four);
    assert(E.fr(R)==R&&E.mul(R,4)==delta);
    const Point P=E.add(P0,R);
    assert(!P.infinity&&E.fr(E.fr(P))==E.add(P,T));
    const F z=f.mul(P.x,f.inv(f.of(u)));
    assert(f.pow(z,d)==f.of(1));
    const Point section=ulmer(f,u,d,z);
    const bool negative=!(section==P);
    assert((negative?E.neg(section):section)==P);
    const Point lifted=trace(E,negative?E.neg(section):section);
    assert(lifted==E.add(Q,C_two)&&E.mul(lifted,odd_projector)==Q);
    ++targets; nonzero+=!(Q==O); minus+=negative;
   }
   ++fibres;
  }
  std::cout<<p<<' '<<fibres<<' '<<targets<<' '<<nonzero<<' '<<trials<<' '<<max_trials<<' '<<minus<<' '<<order_max<<'\n';
 }
 return 0;
}

F square_root(const Field& field, const F value, const F nonresidue) {
    U odd = field.q - 1;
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
    assert(field.mul(root, root) == value);
    return root;
}

Point sample_point(const Curve& curve, const F nonresidue,
                   std::mt19937_64& rng, U& trials) {
    const Field& field = curve.f;
    std::uniform_int_distribution<U> sample(0, 2 * field.q);
    for (;;) {
        ++trials;
        const U index = sample(rng);
        if (index == 2 * field.q) return {};
        const F x = field.idx(index / 2);
        const F rhs = field.mul(x, field.add(field.mul(x, field.add(x, curve.a2)), curve.a4));
        if (rhs == field.of(0)) {
            if (index % 2) continue;
            return {x, field.of(0), false};
        }
        if (field.pow(rhs, (field.q - 1) / 2) != field.of(1)) continue;
        const F root = square_root(field, rhs, nonresidue);
        return {x, index % 2 ? field.neg(root) : root, false};
    }
}

F weighted_multiplier(const Curve& curve, const Point& calibration,
                      const Point& generator, int order, U exponent) {
    const Field& field = curve.f;
    const F inverse_x = field.inv(calibration.x);
    std::vector<F> projected;
    projected.reserve(order);
    Point marked = calibration;
    F norm = field.of(1);
    for (int j = 0; j < order; ++j) {
        assert(!marked.infinity && marked.x != field.of(0));
        const F value = field.pow(field.mul(marked.x, inverse_x), exponent);
        projected.push_back(value);
        norm = field.mul(norm, value);
        marked = curve.add(marked, generator);
    }
    assert(marked == calibration && projected.front() == field.of(1));

    F weighted = field.of(1), translated = field.of(1);
    for (int j = 0; j < order; ++j) {
        weighted = field.mul(weighted, field.pow(projected[j], j));
        translated = field.mul(translated, field.pow(projected[(j + 1) % order], j));
    }
    const F multiplier = field.inv(norm);
    assert(field.pow(multiplier, order) == field.of(1));
    assert(translated == field.mul(weighted, multiplier));
    return multiplier;
}

F line_quotient(const Curve& curve, const Point& left, const Point& right,
                const Point& sum, const Point& at) {
    const Field& field = curve.f;
    if (left.infinity || right.infinity) return field.of(1);
    const F offset = field.sub(at.x, left.x);
    if (sum.infinity) return offset;
    const F line = field.sub(field.sub(at.y, left.y),
                             field.mul(curve.slope(left, right), offset));
    return field.mul(line, field.inv(field.sub(at.x, sum.x)));
}

F miller(const Curve& curve, const Point& generator, int order, const Point& at) {
    const Field& field = curve.f;
    F value = field.of(1);
    Point accumulated;
    int bit = 1;
    while (bit <= order / 2) bit *= 2;
    for (; bit != 0; bit /= 2) {
        const Point doubled = curve.add(accumulated, accumulated);
        value = field.mul(field.mul(value, value),
                          line_quotient(curve, accumulated, accumulated, doubled, at));
        accumulated = doubled;
        if (order & bit) {
            const Point sum = curve.add(accumulated, generator);
            value = field.mul(value, line_quotient(curve, accumulated, generator, sum, at));
            accumulated = sum;
        }
    }
    assert(accumulated.infinity);
    return value;
}

void check_unramified_control(const Curve& curve, const Point& calibration,
                               const Point& generator, int order) {
    const Field& field = curve.f;
    const Point doubled = curve.add(generator, generator);
    std::vector<F> values;
    values.reserve(order);
    Point marked = calibration;
    for (int j = 0; j < order; ++j) {
        values.push_back(line_quotient(curve, generator, generator, doubled, curve.neg(marked)));
        marked = curve.add(marked, generator);
    }
    assert(marked == calibration);
    F weighted = field.of(1), translated = field.of(1);
    for (int j = 0; j < order; ++j) {
        weighted = field.mul(weighted, field.pow(values[j], j));
        translated = field.mul(translated, field.pow(values[(j + 1) % order], j));
    }
    const Point opposite = curve.neg(generator);
    const F original_miller = miller(curve, opposite, order, calibration);
    const F shifted_miller = miller(curve, opposite, order, curve.add(calibration, generator));
    assert(field.mul(weighted, original_miller) == field.mul(translated, shifted_miller));
    const F ratio = field.mul(translated, field.inv(weighted));
    assert(field.pow(ratio, (field.q - 1) / order) == field.of(1));
}

enum class TorsionMode { active, inactive, compare, weighted };

int replay_torsion(TorsionMode mode){
 const bool compare = mode == TorsionMode::compare;
 const bool weighted = mode == TorsionMode::weighted;
 const bool inactive = mode == TorsionMode::inactive || compare;
 std::mt19937_64 rng(20261208), direct_rng(20261209);
 int cases=0,runs=0,zero_generator=0;
 int zero_direct = 0;
 U marking_trials = 0, direct_trials = 0, nonresidue_trials = 0;
 int p,u,t,r,n;
 while(std::cin>>p>>u>>t>>r>>n){
  const int d=p*p+1;
  assert(t==u*u%p&&n%r==0&&d%r==0);
  Field f{p,1,U(p)*p*p*p,{1,0}};
  for(int k=2;k<p;k++)if(f.pow(f.of(k),(p-1)/2)==f.of(-1)){f.ns=k;break;}
  assert(f.ns>1);
  for(int k=p;k<p*p;k++){
   const F b=f.idx(k);
   if(f.pow(b,(p*p-1)/2)==f.of(-1)){f.c={b[0],b[1]};break;}
  }
  assert(f.c[1]!=0);
  const Curve E{f,f.of(1+t),f.of(t)};
  const Point T{f.of(0),f.of(0),false}, O;
  std::vector<std::vector<int>> roots(p);
  for(int y=0;y<p;y++)roots[y*y%p].push_back(y);
  std::vector<Point> group{O};
  for(int x=0;x<p;x++)for(const int y:roots[((x*(x+1))%p)*(x+t)%p])
   group.push_back({f.of(x),f.of(y),false});
  assert(static_cast<int>(group.size())==n);
  Point G;
  for(const auto& b:group){G=E.mul(b,n/r);if(!(G==O))break;}
  assert(!(G==O)&&E.mul(G,r)==O);
  std::uniform_int_distribution<U> sample(1,f.q-1);

  const int tr=p+1-n;
  const int n2=inactive ? (p-1)*(p-1)+tr*tr : (p+1)*(p+1)-tr*tr;
  assert(n2%r==0&&p*p%r==r-1&&p%r!=1);
  F nonresidue{};
  if (compare) {
   do {
    ++nonresidue_trials;
    nonresidue = f.idx(sample(direct_rng));
   } while (f.pow(nonresidue, (f.q - 1) / 2) != f.of(-1));
  }
  for(int attempt=0;attempt<4;++attempt){
   Point A;
   for(;;){
    ++marking_trials;
    const F Z=f.pow(f.idx(sample(rng)),p*p-1);
    A=ulmer(f,u,d,Z);
    const Point signed_mark = inactive ? E.neg(A) : A;
    if(E.fr(E.fr(A))==E.add(signed_mark,T))break;
   }
   if (weighted) {
    check_unramified_control(E, A, G, r);
    const Point translated = E.add(A, T);
    assert(E.fr(E.fr(translated)) == E.add(translated, T));
    const F multiplier = weighted_multiplier(E, A, G, r, d / r);
    const F shifted = weighted_multiplier(E, translated, G, r, d / r);
    assert(f.mul(shifted, multiplier) == f.of(1));
    const bool nontrivial = multiplier != f.of(1);
    assert((shifted != multiplier) == nontrivial);
    std::cout << p << ' ' << t << ' ' << r << ' ' << attempt << ' ' << nontrivial << '\n';
    ++runs;
    zero_generator += !nontrivial;
    continue;
   }
   const Point B=E.mul(A,2*n2/r);
   assert(E.mul(B,r)==O);
   if(inactive){
    assert(trace(E,A)==O);
    assert(E.fr(B)==E.mul(B,p%r));
    assert(E.fr(E.fr(B))==E.neg(B));
    if(!(B==O)) assert(!(E.fr(B)==B));
   }else{
    assert(E.fr(B)==B&&E.fr(E.fr(B))==B);
   }
   assert(E.mul(E.add(B,G),r)==O);
   std::cout<<p<<' '<<t<<' '<<r<<' '<<attempt<<' '<<(B==O);
   if (compare) {
    const Point sampled = sample_point(E, nonresidue, direct_rng, direct_trials);
    assert(E.on(sampled));
    const Point anti = E.add(sampled, E.neg(E.fr(E.fr(sampled))));
    const Point direct = E.mul(anti, n2 / r);
    assert(E.mul(direct, r) == O && E.fr(direct) == E.mul(direct, p % r));
    assert(E.fr(E.fr(direct)) == E.neg(direct));
    zero_direct += direct == O;
    std::cout << ' ' << (direct == O);
   }
   std::cout << '\n';
   runs++;
   zero_generator+=(B==O);
  }
  cases++;
 }
 if (compare) {
  std::cerr << cases << " fibers; " << runs << " paired samples; identity Ulmer/direct "
            << zero_generator << '/' << zero_direct << "; trials Ulmer/direct/nonresidue "
            << marking_trials << '/' << direct_trials << '/' << nonresidue_trials << '\n';
 } else if (weighted) {
  std::cerr << cases << " fibers, " << runs << " calibrations, "
            << runs - zero_generator << " multipliers changed by the two-torsion shift, "
            << runs << " trivial reduced multipliers in the Miller control\n";
 } else {
  std::cerr<<cases<<" fibers, "<<runs<<" calibrations, "
           <<zero_generator<<" identity components\n";
 }
 return 0;
}

int main(int argc, char** argv){
    if (argc == 2) {
        const std::string mode(argv[1]);
        if (mode == "lift") return replay_lift();
        if (mode == "active") return replay_torsion(TorsionMode::active);
        if (mode == "inactive") return replay_torsion(TorsionMode::inactive);
        if (mode == "compare") return replay_torsion(TorsionMode::compare);
        if (mode == "weighted") return replay_torsion(TorsionMode::weighted);
    }
    std::cerr << "usage: ulmer_trace lift|active|inactive|compare|weighted\n";
    return 2;
}
