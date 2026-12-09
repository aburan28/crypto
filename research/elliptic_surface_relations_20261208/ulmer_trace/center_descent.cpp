#include "ulmer_projective.hpp"

#include <iostream>
#include <numeric>
#include <random>

Projective conjugate(const Field& field, Projective projective) {
    for (auto& value:projective) value=field.pow(value,field.p);
    return projective;
}

bool equivalent(const Field& field,const Projective& a,const Projective& b) {
    const Projective zero{};
    return a!=zero && b!=zero && cross(field,a,b)==zero;
}

Projective chord(const Curve& curve,const Point& X,const Point& torsion) {
    const Field& f=curve.f;
    return cross(f,coordinates(f,X),coordinates(f,curve.add(X,torsion)));
}

Projective descended_center(const Curve& curve,const Point& P,const Point& A,
                            const Point& conjugate_A,const Point& T) {
    const Point negative=curve.neg(P);
    const Point first=curve.add(curve.neg(A),negative);
    const Point second=curve.add(curve.neg(conjugate_A),negative);
    return cross(curve.f,chord(curve,first,T),chord(curve,second,T));
}

Projective target_line(const Curve& curve,const Projective& center,const Point& lift,const Point& P) {
    return cross(curve.f,center,coordinates(curve.f,curve.add(lift,curve.neg(P))));
}

int main() {
    std::mt19937_64 rng(20261208);
    int p,u,t,r,n,gx,gy;
    while (std::cin>>p>>u>>t>>r>>n>>gx>>gy) {
        const Field f=make_field(p);
        const Curve curve{f,f.of(1+t),f.of(t)};
        const Point G{f.of(gx),f.of(gy),false},T{f.of(0),f.of(0),false},O;
        assert(curve.on(G) && curve.mul(G,r)==O && !(G==O));
        assert(n%r==0 && std::gcd(n/r,r)==1 && t==u*u%p);
        const int d=p*p+1;
        std::uniform_int_distribution<U> sample(1,f.q-1);
        for (int calibration=0;calibration<4;++calibration) {
            Point A;
            do {
                A=ulmer(f,u,d,f.pow(f.idx(sample(rng)),p*p-1));
            } while (!(curve.fr(curve.fr(A))==curve.add(A,T)));
            const Point conjugate_A=curve.fr(A);
            const Point delta=curve.add(A,curve.neg(conjugate_A));
            assert(!curve.mul(delta,2).infinity);

            int rational=0, lines=0, extensions=0, disagreements=0;
            Point multiple;
            for (int i=0;i<r;++i) {
                const Point translated=curve.add(multiple,T);
                const Projective base=descended_center(curve,multiple,A,conjugate_A,T);
                assert(equivalent(f,base,descended_center(curve,translated,A,conjugate_A,T)));
                for (const Point& P : {multiple,translated}) {
                    const Point X=curve.neg(curve.add(A,P));
                    const auto original=pencil_center(f,X,curve.add(X,T));
                    assert(rational_projective(f,base)==original && plane_cubic(curve,original)!=0);
                    ++rational;
                    for (const Point& lift : {O,T,G}) {
                        const Projective line=target_line(curve,base,lift,P);
                        assert(line!=Projective{} && equivalent(f,line,conjugate(f,line)));
                        ++lines;
                    }
                }
                multiple=curve.add(multiple,G);
            }
            assert(multiple==O);

            Point P=curve.add(A,A);
            for (int i=0;i<8;++i) {
                const Point conjugate_P=curve.fr(P);
                assert(!(P==conjugate_P) && curve.fr(conjugate_P)==P);
                const Projective center=descended_center(curve,P,A,conjugate_A,T);
                const Projective other=descended_center(curve,conjugate_P,A,conjugate_A,T);
                assert(equivalent(f,conjugate(f,center),other));
                assert(equivalent(f,center,descended_center(curve,curve.add(P,T),A,conjugate_A,T)));
                for (const Point& lift : {O,T,G}) {
                    const Projective first=target_line(curve,center,lift,P);
                    const Projective second=target_line(curve,other,lift,conjugate_P);
                    assert(equivalent(f,conjugate(f,first),second));
                }
                const Point X=curve.neg(curve.add(A,P));
                const Projective raw=chord(curve,X,T);
                const Projective original=cross(f,raw,conjugate(f,raw));
                assert(original!=Projective{} && equivalent(f,conjugate(f,original),original));
                disagreements+=!equivalent(f,original,center);
                ++extensions;
                P=curve.add(P,G);
            }
            std::cout<<p<<' '<<t<<' '<<r<<' '<<calibration<<' '<<rational<<' '
                     <<lines<<' '<<extensions<<' '<<disagreements<<'\n';
        }
    }
}
