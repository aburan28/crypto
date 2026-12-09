#pragma once

#include "pencil_polynomial.hpp"
#include "ulmer_projective.hpp"

#include <set>

struct BranchForm {
    Polynomial a, b; // Residual discriminant A(x)+B(x)y.

    int at(const Field& f, const Point& point) const {
        if (point.infinity) return a.size() == 4 ? a.back() : 0;
        return f.m(evaluate(f,a,point.x[0]) + 1LL*point.y[0]*evaluate(f,b,point.x[0]));
    }

    Polynomial at(const QuotientRing& ring, const Polynomial& x, const Polynomial& y) const {
        return ring.add(ring.eval(a,x),ring.mul(ring.eval(b,x),y));
    }
};

inline BranchForm residual_branch_form(const Curve& curve, const Line& center) {
    const Field& f = curve.f;
    const auto [z,x,y] = center;
    const int alpha = curve.a2[0], beta = curve.a4[0], constant = plane_cubic(curve,center);
    const int d0 = f.m(1LL*y*y - 1LL*alpha*x*x - 2LL*beta*x*z);
    const int d1 = f.m(-3LL*x*x - 2LL*alpha*x*z - 1LL*beta*z*z);
    const int d2 = f.m(2LL*y*z);
    const int square = f.m(1LL*d2*d2);
    BranchForm form{
        {
            f.m(1LL*d0*d0 + 4LL*constant*beta*x),
            f.m(2LL*d0*d1 + 1LL*beta*square + 4LL*constant*(1LL*beta*z+2LL*alpha*x)),
            f.m(1LL*d1*d1 + 1LL*alpha*square + 12LL*constant*x),
            f.m(square - 4LL*constant*z),
        },
        {
            f.m(2LL*d0*d2 - 8LL*constant*y),
            f.m(2LL*d1*d2),
        },
    };
    trim(form.a);
    trim(form.b);
    return form;
}

struct LiftBranchCertificate {
    bool complete = false;
    int checked = 0, exceptional_coordinates = 0, overlapping_shifts = 0, overlap_points = 0;
    int paired_coordinates = 0, singleton_points = 0;
};

inline Polynomial translated_branch(const Curve& curve, const BranchForm& branch,
        const QuotientRing& ring, const Polynomial& x, const Polynomial& y,
        const Polynomial& inverse_x, const Point& shift) {
    const Field& f = curve.f;
    const Polynomial cubic{0,curve.a4[0],curve.a2[0],1};
    const Polynomial slope = ring.mul(ring.sub(y,{shift.y[0]}),inverse_x);
    const Polynomial shifted_x = ring.sub(ring.sub(ring.mul(slope,slope),x),{f.m(curve.a2[0]+shift.x[0])});
    const Polynomial shifted_y = ring.sub(ring.mul(slope,ring.sub(x,shifted_x)),y);
    assert(ring.mul(shifted_y,shifted_y) == ring.eval(cubic,shifted_x));
    return branch.at(ring,shifted_x,shifted_y);
}

inline LiftBranchCertificate certify_lift_branches(
        const Curve& curve, const BranchForm& branch, const std::set<Point>& kernel) {
    const Field& f = curve.f;
    const Polynomial cubic{0,curve.a4[0],curve.a2[0],1};
    Polynomial norm = combine(f,multiply(f,branch.a,branch.a),
                              multiply(f,cubic,multiply(f,branch.b,branch.b)),-1);
    LiftBranchCertificate result;
    if (norm.size() != 7) return result;
    int pair_x = 0, pair_square = 0;
    const int excess = gcd_degree(f,norm,derivative(f,norm));
    if (excess != 0) {
        if (excess != 1 || branch.b.size() != 2) return result;
        pair_x = f.m(-1LL*branch.b[0]*f.pow(f.of(branch.b[1]),f.p-2)[0]);
        pair_square = evaluate(f,cubic,pair_x);
        if (pair_square == 0 || evaluate(f,branch.a,pair_x) != 0) return result;
        const Polynomial factor{f.m(-pair_x),1};
        const auto first = divide_polynomial(f,norm,factor);
        auto [unpaired,remainder] = divide_polynomial(f,first.first,factor);
        if (!first.second.empty() || !remainder.empty() || evaluate(f,unpaired,pair_x) == 0 ||
            gcd_degree(f,unpaired,derivative(f,unpaired)) != 0) return result;
        result.paired_coordinates = 1;
        norm = std::move(unpaired);
    }
    result.complete = true;
    Polynomial uncovered=norm;
    Polynomial uncovered_pair=result.paired_coordinates ? Polynomial{f.m(-pair_square),0,1} : Polynomial{1};
    auto remove_covered = [&](Polynomial& remaining,const Polynomial& covered) {
        remaining=divide_polynomial(f,remaining,gcd_polynomial(f,remaining,covered)).first;
    };

    for (const Point& shift : kernel) {
        if (shift.infinity) continue;
        ++result.checked;
        Polynomial modulus = norm;
        const int sx = shift.x[0];
        const Polynomial denominator{f.m(-sx),1};
        int common = 0;
        if (result.paired_coordinates != 0) {
            if (pair_x == sx) {
                ++result.exceptional_coordinates;
                if (branch.at(f,curve.add(shift,shift))==0) {
                    ++common;
                    remove_covered(uncovered_pair,{f.m(-shift.y[0]),1});
                }
                if (branch.at(f,{})==0) {
                    ++common;
                    remove_covered(uncovered_pair,{shift.y[0],1});
                }
            } else {
                const Polynomial pair_modulus{f.m(-pair_square),0,1};
                const QuotientRing residue(f,pair_modulus);
                const int inverse=f.pow(f.of(pair_x-sx),f.p-2)[0];
                const auto shared=gcd_polynomial(f,pair_modulus,
                    translated_branch(curve,branch,residue,{pair_x},{0,1},{inverse},shift));
                common+=static_cast<int>(shared.size())-1;
                remove_covered(uncovered_pair,shared);
            }
        }
        if (evaluate(f,norm,sx) == 0) {
            // This root represents exactly one of the two rational points
            // above sx, since the norm sextic is squarefree.
            ++result.exceptional_coordinates;
            const int b = evaluate(f,branch.b,sx);
            assert(b != 0);
            const int y = f.m(-1LL*evaluate(f,branch.a,sx)*f.pow(f.of(b),f.p-2)[0]);
            const Point pole{f.of(sx),f.of(y),false};
            assert(curve.on(pole) && branch.at(f,pole) == 0);
            if (branch.at(f,curve.add(pole,shift))==0) {
                ++common;
                remove_covered(uncovered,denominator);
            }
            auto [quotient,remainder] = divide_polynomial(f,norm,denominator);
            assert(remainder.empty());
            modulus = std::move(quotient);
        }

        const QuotientRing ring(f,modulus);
        const Polynomial x{0,1};
        const auto inverse_b = ring.inverse(branch.b);
        const auto inverse_x = ring.inverse(denominator);
        assert(inverse_b && inverse_x);
        const Polynomial y = ring.scale(ring.mul(branch.a,*inverse_b),-1);
        assert(ring.mul(y,y) == ring.eval(cubic,x));
        const auto shared=gcd_polynomial(f,modulus,translated_branch(curve,branch,ring,x,y,*inverse_x,shift));
        common+=static_cast<int>(shared.size())-1;
        remove_covered(uncovered,shared);
        result.overlapping_shifts += common != 0;
        result.overlap_points += common;
    }
    result.singleton_points=static_cast<int>(uncovered.size()+uncovered_pair.size())-2;
    return result;
}
