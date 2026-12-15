#pragma once

#include "pencil_overlap.hpp"

#include <algorithm>
#include <iostream>
#include <set>
#include <vector>

// Count external centers on a rational line by visiting the unique
// rational point of each qualifying quotient fiber.
class ActiveCenterCount {
    struct Chord {
        int v;
        Line coefficients;
    };

public:
    ActiveCenterCount(const Curve& curve, int order)
        : curve_(curve), root_(curve.f.p,-1), minimum_(curve.f.p+1) {
        const auto& f = curve.f;
        const int a = curve.a2[0], t = curve.a4[0];
        for (int i = 0; i <= f.p/2; ++i) root_[f.m(1LL*i*i)] = i;
        for (int z = 1; z < f.p; ++z) {
            if (root_[z] >= 0) continue;
            const int v = f.m(z-a);
            const int w = root_[f.m(1LL*z*(1LL*v*v-4LL*t))];
            if (w < 0) continue;
            assert(w != 0);
            for (int sign : {w,f.p-w})
                chords_.push_back({v,{f.m(2LL*t*z),f.m(-1LL*v*z),sign}});
        }
        assert(2*int(chords_.size()) == order);
    }

    int count(const Line& line, std::set<Line>* centers = nullptr,
            std::vector<Point>* quotient_points = nullptr) {
        const auto& f = curve_.f;
        const int a = curve_.a2[0], t = curve_.a4[0];
        if (quotient_points && inverse_.empty()) {
            inverse_.resize(f.p);
            inverse_[1] = 1;
            for (int i = 2; i < f.p; ++i)
                inverse_[i] = f.m(-1LL*(f.p/i)*inverse_[f.p%i]);
        }
        const auto [l0,l1,l2] = line;
        int hits = 0;
        for (const auto& chord : chords_) {
            const auto [b0,b1,b2] = chord.coefficients;
            const int z = f.m(1LL*l1*b2-1LL*l2*b1);
            const int x = f.m(1LL*l2*b0-1LL*l0*b2);
            const int y = f.m(1LL*l0*b1-1LL*l1*b0);
            assert(x || y || z);
            if (!x || !y) continue;

            // Deflate (v+a)(xv-2tz)^2-y^2(v^2-4t) by its known linear factor.
            const int intercept = f.m(2LL*t*z);
            const int leading = f.m(1LL*x*x);
            const int cross_term = f.m(2LL*x*intercept);
            const int linear = f.m(1LL*(a+chord.v)*leading-cross_term-1LL*y*y);
            const int constant = f.m(1LL*intercept*intercept-1LL*a*cross_term+1LL*chord.v*linear);
            const int delta = f.m(1LL*linear*linear-4LL*leading*constant);
            if (root_[delta] >= 0) continue;
            ++hits;
            if (quotient_points) {
                // Keep one point of the conjugate pair above this center.
                const int radical = root_[f.pm(delta,inverse_[f.ns])];
                assert(radical > 0);
                const int scale = inverse_[f.m(2*leading)];
                const F v{f.pm(-linear,scale),f.pm(radical,scale),0,0};
                const F abscissa = f.add(v,curve_.a2);
                const F numerator = f.sub(f.mul(f.of(x),v),f.of(intercept));
                const F w = f.mul(abscissa,f.mul(numerator,f.of(inverse_[y])));
                quotient_points->push_back({abscissa,w,false});
            }
            if (centers) {
                const Line center = rational_projective(f,{f.of(z),f.of(x),f.of(y)});
                assert(plane_cubic(curve_,center) != 0);
                assert(centers->insert(center).second);
            }
        }
        const auto deviation = 4LL*hits-2LL*int(chords_.size());
        if (f.m(1LL*a*a+12LL*t) != 0)
            assert(deviation*deviation <= 256LL*f.p);
        minimum_ = std::min(minimum_,hits);
        maximum_ = std::max(maximum_,hits);
        ++lines_;
        total_ += hits;
        return hits;
    }

    void report() const {
        std::cout << ' ' << chords_.size() << ' ' << lines_ << ' ' << lines_*chords_.size()
                  << ' ' << total_ << ' ' << minimum_ << ' ' << maximum_;
    }

    int verify_line(const Line& line, U& external) {
        const auto& f = curve_.f;
        std::set<Line> admitted;
        const int hits = count(line,&admitted);
        const int pivot = line[0] ? 0 : (line[1] ? 1 : 2);
        const int i = (pivot+1)%3, j = (pivot+2)%3;
        assert(line[pivot] == 1);
        for (int t = 0; t <= f.p; ++t) {
            Projective coords{};
            coords[i] = f.of(t == f.p ? 1 : t);
            coords[j] = f.of(t == f.p ? 0 : 1);
            coords[pivot] = f.of(f.m(-1LL*line[i]*coords[i][0]-1LL*line[j]*coords[j][0]));
            const Line center = rational_projective(f,coords);
            if (plane_cubic(curve_,center) == 0) continue;
            ++external;
            const bool found = invert_active_center(curve_,center).has_value();
            assert(found == (admitted.erase(center) == 1));
        }
        assert(admitted.empty());
        return hits;
    }

    static void exhaustive(Curve curve, const Point& G, int r, int order) {
        curve.f.use_tower_arithmetic();
        const auto& f = curve.f;
        ActiveCenterCount counter(curve,order);
        std::set<Line> lines;
        Point point;
        for (int i = 0; i < r; ++i) {
            for (const Point& base : {Point{},G}) {
                const auto form = base == point ? tangent_at(curve,base)
                    : cross(f,coordinates(f,base),coordinates(f,point));
                lines.insert(rational_projective(f,form));
            }
            point = curve.add(point,G);
        }
        U external = 0;
        for (const auto& line : lines) counter.verify_line(line,external);
        std::cout << f.p << ' ' << curve.a4[0] << ' ' << r;
        counter.report();
        std::cout << ' ' << external << '\n';
    }

private:
    const Curve& curve_;
    std::vector<int> root_, inverse_;
    std::vector<Chord> chords_;
    int minimum_, maximum_ = 0;
    U lines_ = 0, total_ = 0;
};
