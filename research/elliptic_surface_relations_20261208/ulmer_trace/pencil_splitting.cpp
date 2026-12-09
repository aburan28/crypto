#include "ulmer_projective.hpp"

#include <algorithm>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <vector>

using Polynomial = std::vector<int>;

void trim(Polynomial& values) {
    while (!values.empty() && values.back() == 0) values.pop_back();
}

int evaluate(const Field& f, const Polynomial& values, int x) {
    int result = 0;
    for (auto i = values.rbegin(); i != values.rend(); ++i) result = f.m(1LL*result*x+*i);
    return result;
}

Polynomial interpolate(const Field& f, const std::array<int,7>& samples) {
    Polynomial result(7), basis{1};
    for (int i = 0; i < int(samples.size()); ++i) {
        const int inverse = f.pow(f.of(evaluate(f,basis,i)),f.p-2)[0];
        const int factor = f.m(1LL*(samples[i]-evaluate(f,result,i))*inverse);
        for (int j = 0; j < int(basis.size()); ++j) result[j] = f.m(result[j]+1LL*factor*basis[j]);
        basis.push_back(0);
        for (int j = int(basis.size())-1; j > 0; --j) basis[j] = f.m(basis[j-1]-1LL*i*basis[j]);
        basis[0] = f.m(-1LL*i*basis[0]);
    }
    trim(result);
    return result;
}

int gcd_degree(const Field& f, Polynomial a, Polynomial b) {
    trim(b);
    while (!b.empty()) {
        const int inv = f.pow(f.of(b.back()),f.p-2)[0];
        while (a.size() >= b.size()) {
            const int shift = a.size()-b.size(), scale = f.m(1LL*a.back()*inv);
            for (int i = 0; i < int(b.size()); ++i) a[i+shift] = f.m(a[i+shift]-1LL*scale*b[i]);
            trim(a);
        }
        a.swap(b);
    }
    return static_cast<int>(a.size())-1;
}

struct SplitProfile {
    int simple = 0, triple = 0, split = 0, singleton = 0, empty = 0, rational_branch = 0;
    int subgroup_min = 0, subgroup_max = 0, lift_min = 0, lift_max = 0;
    int full_lifts = 0, lift_pairs = 0;
};

class Projection {
public:
    Projection(const Curve& curve, const Line& center)
        : curve_(curve), f_(curve.f), center_(center) {
        int axis = center_[0] == 0 ? 1 : 0;
        if (center_[axis] == 0) axis = 2;
        assert(center_[axis] == 1 && cubic(center_) != 0);
        fixed_ = axis;
        first_ = (axis+1)%3;
        second_ = (axis+2)%3;

        std::array<int,7> samples{};
        for (int i = 0; i < int(samples.size()); ++i) samples[i] = discriminant(i,1);
        polynomial_ = interpolate(f_,samples);
        assert(!polynomial_.empty());
        assert((polynomial_.size() == 7 ? polynomial_.back() : 0) == discriminant(1,0));
    }

    void check_transposition(const Point& X) const {
        const auto [u,v] = parameter(X);
        assert(v != f_.of(0));
        const F x = f_.mul(u,f_.inv(v));
        assert(f_.pow(x,U(f_.p)*f_.p) == x && f_.pow(x,f_.p) != x);
        F value = f_.of(0);
        for (auto i = polynomial_.rbegin(); i != polynomial_.rend(); ++i) {
            value = f_.add(f_.mul(value,x),f_.of(*i));
        }
        assert(f_.pow(value,(U(f_.p)*f_.p-1)/2) == f_.of(-1));
    }

    SplitProfile analyze(const std::vector<Point>& points,
                         const std::vector<int>& cosets, const std::vector<int>& lifts,
                         int r) const {
        SplitProfile result;
        const int degree = polynomial_.size()-1;
        Polynomial derivative;
        for (int i = 1; i <= degree; ++i) derivative.push_back(f_.m(1LL*i*polynomial_[i]));
        const int finite_double = gcd_degree(f_,polynomial_,derivative);
        const int infinity_order = 6-degree;
        assert(infinity_order <= 2);
        result.simple = degree-2*finite_double + (infinity_order == 1);
        result.triple = finite_double + (infinity_order == 2);
        assert(result.simple >= 0 && result.triple >= 0 && result.simple+2*result.triple == 6);

        std::vector<int> counts(f_.p+1), parameters;
        for (const auto& point : points) {
            const auto [u,v] = parameter(point);
            assert(u != f_.of(0) || v != f_.of(0));
            const int index = v == f_.of(0) ? f_.p : f_.m(1LL*u[0]*f_.pow(v,f_.p-2)[0]);
            parameters.push_back(index);
            ++counts[index];
        }
        std::vector<bool> splits(f_.p+1);
        for (int i = 0; i <= f_.p; ++i) {
            const int delta = i == f_.p ? discriminant(1,0) : evaluate(f_,polynomial_,i);
            if (delta == 0) {
                assert(counts[i] == 1 || counts[i] == 2);
                ++result.rational_branch;
                continue;
            }
            assert(counts[i] == 0 || counts[i] == 1 || counts[i] == 3);
            assert(f_.pow(f_.of(delta),(f_.p-1)/2) == f_.of(counts[i] == 1 ? -1 : 1));
            result.empty += counts[i] == 0;
            result.singleton += counts[i] == 1;
            result.split += counts[i] == 3;
            splits[i] = counts[i] == 3;
        }

        if (result.simple != 0) {
            const int deviation = 6*result.split-(f_.p+1);
            const int allowed_branch = 3*result.simple+2*result.triple;
            const int corrected = std::max(deviation,-deviation-allowed_branch);
            assert(1LL*corrected*corrected <= 1LL*(2+result.simple)*(2+result.simple)*f_.p);
        }

        if (r != 0) {
            const int h = points.size()/r;
            std::vector<int> restricted(h), lift_counts(r);
            for (int i = 0; i < int(points.size()); ++i) {
                if (!splits[parameters[i]]) continue;
                ++restricted[cosets[i]];
                ++lift_counts[lifts[i]];
            }
            assert(std::accumulate(restricted.begin(),restricted.end(),0) == 3*result.split);
            assert(std::accumulate(lift_counts.begin(),lift_counts.end(),0) == 3*result.split);
            result.subgroup_min = *std::min_element(restricted.begin(),restricted.end());
            result.subgroup_max = *std::max_element(restricted.begin(),restricted.end());
            result.lift_min = *std::min_element(lift_counts.begin(),lift_counts.end());
            result.lift_max = *std::max_element(lift_counts.begin(),lift_counts.end());
            result.full_lifts = std::count(lift_counts.begin(),lift_counts.end(),h);
            for (int count : lift_counts) result.lift_pairs += count*(count-1)/2;
            if (result.simple != 0) {
                const int bad_points = 2*result.simple+result.triple;
                for (int count : restricted) {
                    const int corrected = std::max(0,std::abs(2*count-r)-2*bad_points);
                    assert(1LL*corrected*corrected*h*h <= 1LL*(result.simple*h+4)*(result.simple*h+4)*f_.p);
                }
            }
        }
        return result;
    }

private:
    int cubic(const Line& point) const {
        const auto [z,x,y] = point;
        return f_.m(1LL*y*y*z - 1LL*x*x*x - 1LL*curve_.a2[0]*x*x*z - 1LL*curve_.a4[0]*x*z*z);
    }

    int discriminant(int u, int v) const {
        Line point{};
        point[first_] = u;
        point[second_] = v;
        Line plus, minus;
        for (int i = 0; i < 3; ++i) {
            plus[i] = f_.m(point[i]+center_[i]);
            minus[i] = f_.m(point[i]-center_[i]);
        }
        const int a = cubic(center_), d = cubic(point);
        const int sum = cubic(plus)+cubic(minus), diff = cubic(plus)-cubic(minus);
        const int b = f_.m(1LL*(sum-2*d)*((f_.p+1)/2));
        const int c = f_.m(1LL*(diff-2*a)*((f_.p+1)/2));
        auto mul = [&](int x, int y) { return f_.m(1LL*x*y); };
        return f_.m(mul(mul(b,b),mul(c,c)) - 4LL*mul(a,mul(mul(c,c),c))
                    - 4LL*mul(mul(mul(b,b),b),d) - 27LL*mul(mul(a,a),mul(d,d))
                    + 18LL*mul(mul(a,b),mul(c,d)));
    }

    std::array<F,2> parameter(const Point& point) const {
        const auto coord = coordinates(f_,point);
        const F pivot = coord[fixed_];
        return {f_.sub(coord[first_],f_.mul(pivot,f_.of(center_[first_]))),
                f_.sub(coord[second_],f_.mul(pivot,f_.of(center_[second_])))};
    }

    const Curve& curve_;
    const Field& f_;
    Line center_;
    int fixed_, first_, second_;
    Polynomial polynomial_;
};

void record(int p, int t, int r, int mode, int attempt, const SplitProfile& value) {
    std::cout << p << ' ' << t << ' ' << r << ' ' << mode << ' ' << attempt << ' '
              << value.simple << ' ' << value.triple << ' ' << value.split << ' '
              << value.singleton << ' ' << value.empty << ' ' << value.rational_branch << ' '
              << value.subgroup_min << ' ' << value.subgroup_max << ' ' << value.lift_min
              << ' ' << value.lift_max << ' ' << value.full_lifts << ' ' << value.lift_pairs << '\n';
}

int main() {
    std::mt19937_64 marks(20261208), offsets(20261216), kernel_rng(20261217), controls(20261218);
    int p,u,t,r,n,gx,gy;
    while (std::cin >> p >> u >> t >> r >> n >> gx >> gy) {
        const Field f = make_field(p);
        const Curve curve{f,f.of(1+t),f.of(t)};
        const Point T{f.of(0),f.of(0),false}, O;
        assert(p > 7 && t == u*u%p && t != 0 && t != 1);
        std::vector<std::vector<int>> roots(p);
        for (int y = 0; y < p; ++y) roots[f.m(1LL*y*y)].push_back(y);
        std::vector<Point> points{O};
        for (int x = 0; x < p; ++x) {
            const int rhs = f.m(1LL*f.m(1LL*x*(x+1))*(x+t));
            for (int y : roots[rhs]) points.push_back({f.of(x),f.of(y),false});
        }
        std::vector<int> cosets, lifts;
        if (r != 0) {
            assert(n == int(points.size()) && n % r == 0 && std::gcd(n/r,r) == 1);
            const int h = n/r;
            const Point generator{f.of(gx),f.of(gy),false};
            assert(curve.on(generator) && curve.mul(generator,r) == O);
            std::map<Point,int> index;
            for (int i = 0; i < n; ++i) index.emplace(points[i],i);
            auto partition = [&](const std::vector<Point>& subgroup) {
                std::vector<int> labels(n,-1);
                int next = 0;
                for (int i = 0; i < n; ++i) {
                    if (labels[i] >= 0) continue;
                    for (const Point& member : subgroup) {
                        const int j = index.at(curve.add(points[i],member));
                        assert(labels[j] == -1);
                        labels[j] = next;
                    }
                    ++next;
                }
                assert(next*subgroup.size() == points.size());
                return labels;
            };
            std::vector<Point> subgroup{O};
            for (int i = 1; i < r; ++i) subgroup.push_back(curve.add(subgroup.back(),generator));
            cosets = partition(subgroup);
            std::set<Point> kernel{O};
            std::uniform_int_distribution<int> choose(0,n-1);
            while (int(kernel.size()) < h) kernel.insert(curve.mul(points[choose(kernel_rng)],r));
            lifts = partition(std::vector<Point>(kernel.begin(),kernel.end()));
        } else {
            assert(f.m(1LL*t*t-t+1) == 0 && p % 3 == 1);
            const Projection cyclic(curve,Line{0,1,0});
            const auto control = cyclic.analyze(points,cosets,lifts,r);
            assert(control.simple == 0 && control.triple == 3 && control.singleton == 0);
            record(p,t,r,1,0,control);
        }
        const int d = p*p+1;
        std::uniform_int_distribution<U> sample(1,f.q-1);
        std::uniform_int_distribution<int> choose_offset(0,points.size()-1);
        for (int attempt = 0; attempt < 4; ++attempt) {
            Point A;
            do {
                A = ulmer(f,u,d,f.pow(f.idx(sample(marks)),p*p-1));
            } while (!(curve.fr(curve.fr(A)) == curve.add(A,T)));
            const Point X = curve.neg(curve.add(A,points[choose_offset(offsets)]));
            const Point X2 = curve.add(X,T);
            assert(curve.fr(curve.fr(X)) == X2);
            const Line center = pencil_center(f,X,X2);
            const Projection active(curve,center);
            active.check_transposition(X);
            const auto profile = active.analyze(points,cosets,lifts,r);
            assert(profile.simple > 0);
            record(p,t,r,0,attempt,profile);
            const Projection ordinary(curve,random_external_center(curve,center,controls));
            record(p,t,r,2,attempt,ordinary.analyze(points,cosets,lifts,r));
        }
    }
}
