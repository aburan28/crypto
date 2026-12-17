#pragma once

#include "pencil_polynomial.hpp"
#include "ulmer_projective.hpp"

#include <iostream>
#include <stdexcept>

struct InterpolationWork {
    U maps = 0, trials = 0, max_trials = 0, sections = 0;
    U vertical = 0, infinity = 0, powers = 0, gcds = 0, rational = 0, outside = 0;

    U double_samples = 0, radicals = 0, witnesses = 0;

    void report() const {
        for (U value : {maps,trials,max_trials,sections,vertical,infinity,
                        powers,gcds,rational,outside,double_samples,radicals,witnesses})
            std::cout << ' ' << value;
    }
};

// All coordinates here are rational on E' in the |3O| embedding.
// The first projection and J fix a linear map from H2 to the joint
// intersection line on U=B-J. The scan is used only by the caller.
class JointInterpolation {
    const Curve& quotient_;
    const Field& f;
    const int a, t, alpha, beta, jx, jy;
    const Line H;
    InterpolationWork& work;
    std::array<Line,3> matrix{};

    int inv(int x) const {
        assert(x != 0);
        return f.pow(f.of(x),f.p-2)[0];
    }
    int sq(int x) const { return f.pm(x,x); }
    int cube(int x) const { return f.pm(sq(x),x); }

    Line project(const Line& l) const {
        return {f.m(f.pm(a,l[0])-f.pm(2*t,l[1])),
                f.pm(beta,l[0]),f.pm(-2*t,f.pm(beta,l[2]))};
    }
    int dot(const Line& u, const Line& v) const {
        return f.m(f.pm(u[0],v[0])+f.pm(u[1],v[1])+f.pm(u[2],v[2]));
    }
    Line wedge(const Line& u, const Line& v) const {
        Line result{};
        for (int i = 0; i < 3; ++i) {
            const int j = (i+1)%3, k = (i+2)%3;
            result[i] = f.m(f.pm(u[j],v[k])-f.pm(u[k],v[j]));
        }
        return result;
    }

    // Return the coefficients in H2 of -g(B). The minus sign is
    // common to all samples. No quadratic root has to be chosen.
    std::optional<Line> sample(int x, int y) const {
        const auto [c,l,v] = wedge(H,{1,x,y});
        if (!v || x == jx) return {};
        const int iv = inv(v), m = f.pm(-l,iv), b = f.pm(-c,iv);
        const int s = f.m(sq(m)-alpha-x);
        const int d = f.m(beta-f.pm(2*m,b)-f.pm(s,x));
        const int norm = f.m(d-f.pm(s,jx)+sq(jx));
        if (!norm) return {};
        // The divided determinant specializes to a derivative at
        // a double root. The algebra below remains valid there.
        work.double_samples += sq(s) == f.pm(4,d);

        // u^2=s*u-d. The two evaluations of u give Q and R.
        // f(Q)=-(Q+J) has coordinates X,Y linear in u.
        const QuotientRing ring(f,{d,f.m(-s),1});
        const Polynomial inverse = ring.scale({f.m(s-jx),f.p-1},inv(norm));
        const auto slope = ring.mul({f.m(b-jy),m},inverse);
        auto X = ring.sub(ring.mul(slope,slope),{f.m(alpha+jx),1});
        auto Y = ring.add({jy},ring.mul(slope,ring.sub(X,{jx})));
        X.resize(2);
        Y.resize(2);
        auto row = wedge({1,X[0],Y[0]},{0,X[1],Y[1]});
        const int ell = dot(wedge(H,{1,jx,f.m(-jy)}),{1,x,y});
        const int factor = f.pm(cube(ell),inv(f.pm(sq(v),cube(x-jx))));
        for (int& value : row) value = f.pm(value,factor);
        return row;
    }

    void build(const Point& generator, const Point& J) {
        ++work.maps;
        Point B;
        std::array<Line,3> basis{}, rows{};
        int accepted = 0;
        // For order >=17 at most eight multiples are excluded by
        // poles and at most one more by collinearity (see ULMER.md).
        for (U i = 1; i <= 13; ++i) {
            ++work.trials;
            B = quotient_.add(B,generator);
            if (B.infinity) break;
            auto value = sample(B.x[0],B.y[0]);
            if (!value) continue;
            const Point translated = quotient_.add(B,quotient_.neg(J));
            const Line u{1,translated.x[0],translated.y[0]};
            if (accepted == 3) {
                for (int k = 0; k < 3; ++k) {
                    const Line col{matrix[0][k],matrix[1][k],matrix[2][k]};
                    if (dot(u,col) != (*value)[k])
                        throw std::logic_error("fourth joint sample disagrees");
                }
                work.max_trials = std::max(work.max_trials,i);
                return;
            }
            if (accepted == 2 && !dot(u,wedge(basis[0],basis[1]))) continue;
            basis[accepted] = u;
            rows[accepted++] = *value;
            if (accepted != 3) continue;
            const int scale = inv(dot(basis[0],wedge(basis[1],basis[2])));
            for (int k = 0; k < 3; ++k) {
                const Line cofactor = wedge(basis[(k+1)%3],basis[(k+2)%3]);
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        matrix[r][c] = f.m(matrix[r][c]+f.pm(scale,f.pm(cofactor[r],rows[k][c])));
            }
        }
        throw std::logic_error("insufficient joint interpolation points");
    }

    Polynomial power(const QuotientRing& ring, Polynomial x, int n) const {
        ++work.powers;
        Polynomial result{1};
        for (; n; n /= 2) {
            if (n%2) result = ring.mul(result,x);
            if (n > 1) x = ring.mul(x,x);
        }
        return result;
    }

    Polynomial nonsquare(const Polynomial& roots, const Polynomial& x) const {
        const QuotientRing ring(f,roots);
        const auto symbol = power(ring,x,(f.p-1)/2);
        ++work.gcds;
        return gcd_polynomial(f,roots,ring.add(symbol,{1}));
    }

public:
    JointInterpolation(const Curve& original, const Curve& quotient,
            const Point& generator, const Point& J, const Line& first,
            InterpolationWork& cost)
        : quotient_(quotient), f(quotient.f), a(original.a2[0]), t(original.a4[0]),
          alpha(quotient.a2[0]), beta(quotient.a4[0]), jx(J.x[0]), jy(J.y[0]),
          H(project(first)), work(cost) {
        assert(!J.infinity && jy && !generator.infinity);
        build(generator,J);
    }

    std::vector<Line> centers(const Line& second) const {
        ++work.sections;
        const auto h = project(second);
        const int c = dot(matrix[0],h), l = dot(matrix[1],h), v = dot(matrix[2],h);
        if (!v && !l) {
            if (!c) throw std::logic_error("zero joint section");
            ++work.infinity;
            return {};  // U=O is in the rational isogeny image.
        }

        // Parameterize the affine part by x, or by y for a vertical.
        Polynomial section, x, y;
        if (v) {
            const int iv = inv(v), b = f.pm(-c,iv), m = f.pm(-l,iv);
            x = {0,1};
            y = {b,m};
            section = {f.m(-sq(b)),f.m(beta-f.pm(2*m,b)),f.m(alpha-sq(m)),1};
        } else {
            ++work.vertical;
            const int fixed = f.pm(-c,inv(l));
            x = {fixed};
            y = {0,1};
            section = {f.pm(-fixed,f.m(sq(fixed)+f.pm(alpha,fixed)+beta)),0,1};
        }
        const QuotientRing all(f,section);
        ++work.gcds;
        auto roots = gcd_polynomial(f,section,all.sub(power(all,{0,1},f.p),{0,1}));
        work.rational += roots.size()-1;
        if (roots.size() == 1) return {};
        // U and B differ by J in the image. This also removes both
        // U=+J and U=-J before inverting x(U)-x(J).
        roots = nonsquare(roots,x);
        work.outside += roots.size()-1;
        if (roots.size() == 1) return {};
        const QuotientRing ring(f,roots);
        x = ring.mul({1},x);
        y = ring.mul({1},y);
        const auto inverse = ring.inverse(ring.sub(x,{jx})).value();
        const auto slope = ring.mul(ring.sub(y,{jy}),inverse);
        const auto X = ring.sub(ring.sub(ring.mul(slope,slope),x),{f.m(alpha+jx)});
        const auto Y = ring.sub(ring.mul(slope,ring.sub({jx},X)),{jy});

        // Clear the fourth power of the slope denominator. At D=0
        // the result is M^4, so a vertical cannot pass this filter.
        const auto D = ring.sub(ring.scale(X,H[0]),{H[1]});
        const auto M = ring.sub(ring.scale(Y,H[0]),{H[2]});
        const auto K = ring.sub(ring.scale(X,H[2]),ring.scale(Y,H[1]));
        const auto D2 = ring.mul(D,D);
        const auto s = ring.sub(ring.mul(M,M),ring.mul(ring.add(X,{alpha}),D2));
        const auto d = ring.sub(ring.sub(ring.scale(D2,beta),ring.scale(ring.mul(M,K),2)),
                                ring.mul(s,X));
        const auto disc = ring.sub(ring.mul(s,s),ring.scale(ring.mul(d,D2),4));
        const auto valid = nonsquare(roots,disc);
        if (valid.size() == 1) return {};
        if (valid.size() > 3) throw std::logic_error("joint parity bound exceeded");

        // Recover all surviving parameters, then dualize H B back
        // to the original plane. X,Y still represent B modulo roots.
        std::vector<Line> result;
        const auto emit = [&](int z) {
            const Line B{1,evaluate(f,X,z),evaluate(f,Y,z)};
            const auto [w,m,n] = wedge(H,B);
            const Projective center{f.of(f.m(f.pm(a,w)+f.pm(beta,m))),
                                    f.of(f.pm(-2*t,w)),f.of(f.pm(-2*t,f.pm(beta,n)))};
            result.push_back(rational_projective(f,center));
            ++work.witnesses;
        };
        if (valid.size() == 2) {
            emit(f.pm(-valid[0],inv(valid[1])));
        } else {
            const int delta = f.m(sq(valid[1])-f.pm(4,f.pm(valid[0],valid[2])));
            assert(delta && f.pow(f.of(delta),(f.p-1)/2) == f.of(1));
            ++work.radicals;
            const int radical = square_root(f,f.of(delta),f.of(f.ns),f.p)[0];
            const int scale = inv(f.m(2*valid[2]));
            emit(f.pm(-valid[1]+radical,scale));
            emit(f.pm(-valid[1]-radical,scale));
            if (result[0] == result[1]) throw std::logic_error("duplicate joint center");
        }
        return result;
    }
};
