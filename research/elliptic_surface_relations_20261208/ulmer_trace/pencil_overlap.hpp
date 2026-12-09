#pragma once

#include "pencil_branch.hpp"

inline Projective tangent_at(const Curve& curve,const Point& point) {
    const Field& f=curve.f;
    if (point.infinity) return {f.of(1),f.of(0),f.of(0)};
    const int x=point.x[0],y=point.y[0], alpha=curve.a2[0],beta=curve.a4[0];
    return {f.of(f.m(1LL*y*y-1LL*alpha*x*x-2LL*beta*x)),
            f.of(f.m(-3LL*x*x-2LL*alpha*x-beta)), f.of(2*y)};
}

inline Point order_four(const Curve& curve,const std::set<Point>& kernel) {
    const Point O;
    for (const auto& point:kernel) {
        const Point twice=curve.add(point,point);
        if (!(twice==O) && curve.add(twice,twice)==O) return point;
    }
    return O;
}

inline std::optional<Line> overlap_center(const Curve& curve,const Point& point,const Point& W) {
    const Point other=curve.add(point,W);
    if (curve.mul(point,3).infinity || curve.mul(other,3).infinity) return std::nullopt;
    const Line center=rational_projective(curve.f,
        cross(curve.f,tangent_at(curve,point),tangent_at(curve,other)));
    if (plane_cubic(curve,center)==0) return std::nullopt;
    return center;
}

inline std::optional<Point> invert_active_center(const Curve& curve,const Line& center) {
    const Field& f=curve.f;
    const auto [cz,cx,cy]=center;
    if (cy==0) return std::nullopt;
    const int alpha=curve.a2[0], beta=curve.a4[0];
    const Polynomial line{f.m(-2LL*beta*cz),cx};
    const Polynomial residual{f.m(-4LL*beta),0,1};
    const Polynomial incidence=combine(f,multiply(f,{alpha,1},multiply(f,line,line)),
                                       residual,f.m(-1LL*cy*cy));
    Polynomial quadratic=incidence;
    if (incidence.size()==4) {
        const QuotientRing ring(f,incidence);
        Polynomial power{1}, current{0,1};
        for (int exponent=f.p; exponent!=0; exponent/=2) {
            if (exponent%2!=0) power=ring.mul(power,current);
            if (exponent>1) current=ring.mul(current,current);
        }
        const Polynomial linear=gcd_polynomial(f,incidence,ring.sub(power,{0,1}));
        if (linear.size()!=2) return std::nullopt;
        quadratic=divide_polynomial(f,incidence,linear).first;
    }
    if (quadratic.size()!=3) return std::nullopt;
    const int delta=f.m(1LL*quadratic[1]*quadratic[1]-4LL*quadratic[2]*quadratic[0]);
    if (f.pow(f.of(delta),(f.p-1)/2)!=f.of(-1)) return std::nullopt;
    const F ns_inverse=f.pow(f.of(f.ns),f.p-2);
    const F quadratic_root=square_root(f,f.mul(f.of(delta),ns_inverse),f.of(f.ns),f.p);
    const F u=f.mul(f.add(f.of(-quadratic[1]),{0,quadratic_root[0],0,0}),
                    f.pow(f.of(2*quadratic[2]),f.p-2));
    assert(f.pow(u,U(f.p)*f.p)==u && f.pow(u,f.p)!=u);
    const F lift_delta=f.sub(f.mul(u,u),f.of(4*beta));
    if (f.pow(lift_delta,(U(f.p)*f.p-1)/2)!=f.of(-1)) return std::nullopt;
    const F ns2{f.c[0],f.c[1],0,0};
    const F lift_root=square_root(f,f.mul(lift_delta,f.inv(ns2)),ns2,U(f.p)*f.p);
    const F x=f.mul(f.add(u,f.mul(lift_root,{0,0,1,0})),f.pow(f.of(2),f.p-2));
    const F v=f.mul(f.mul(f.add(u,f.of(alpha)),f.sub(f.mul(f.of(cx),u),f.of(2*beta*cz))),
                    f.pow(f.of(cy),f.p-2));
    const F y=f.mul(v,f.inv(f.sub(f.of(1),f.mul(f.of(beta),f.inv(f.mul(x,x))))));
    const Point X{x,y,false}, T{f.of(0),f.of(0),false};
    const Point mate=curve.add(X,T);
    assert(curve.on(X) && curve.fr(curve.fr(X))==mate);
    assert(pencil_center(f,X,mate)==center);
    return X;
}
