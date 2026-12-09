#include "pencil_overlap.hpp"

#include <algorithm>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <vector>

struct SplitProfile {
    int simple = 0, triple = 0, split = 0, singleton = 0, empty = 0, rational_branch = 0;
    int subgroup_min = 0, subgroup_max = 0, lift_min = 0, lift_max = 0;
    int full_lifts = 0, lift_pairs = 0;
    int even_lifts = 0, odd_lifts = 0;
};

class Projection {
public:
    Projection(const Curve& curve, const Line& center)
        : curve_(curve), f_(curve.f), center_(center) {
        int axis = center_[0] == 0 ? 1 : 0;
        if (center_[axis] == 0) axis = 2;
        assert(center_[axis] == 1 && plane_cubic(curve_,center_) != 0);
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

    void check_branch_form(const BranchForm& branch, const std::vector<Point>& points) const {
        const std::size_t stride=std::max<std::size_t>(1,points.size()/16);
        for (std::size_t i=0; i<points.size(); i+=stride) {
            const auto [u,v]=parameter(points[i]);
            const int line = v == f_.of(0) ? discriminant(1,0)
                : evaluate(f_,polynomial_,f_.m(1LL*u[0]*f_.pow(v,f_.p-2)[0]));
            if (line == 0) continue;
            const int point=branch.at(f_,points[i]);
            assert(point != 0 && f_.pow(f_.of(point),(f_.p-1)/2) == f_.pow(f_.of(line),(f_.p-1)/2));
        }
    }

    SplitProfile analyze(const std::vector<Point>& points,
                         const std::vector<int>& cosets, const std::vector<int>& lifts,
                         int r) const {
        SplitProfile result;
        const int degree = polynomial_.size()-1;
        const int finite_double = gcd_degree(f_,polynomial_,derivative(f_,polynomial_));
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
        std::vector<bool> splits(f_.p+1), ramified(f_.p+1);
        for (int i = 0; i <= f_.p; ++i) {
            const int delta = i == f_.p ? discriminant(1,0) : evaluate(f_,polynomial_,i);
            if (delta == 0) {
                assert(counts[i] == 1 || counts[i] == 2);
                ramified[i] = true;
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
            std::vector<bool> lift_ramified(r);
            for (int i = 0; i < int(points.size()); ++i) {
                if (ramified[parameters[i]]) lift_ramified[lifts[i]]=true;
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
            for (int i=0;i<r;++i) {
                const int count=lift_counts[i];
                result.lift_pairs+=count*(count-1)/2;
                if (!lift_ramified[i]) {
                    result.even_lifts+=count%2==0;
                    result.odd_lifts+=count%2!=0;
                }
            }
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
    int discriminant(int u, int v) const {
        Line point{};
        point[first_] = u;
        point[second_] = v;
        Line plus, minus;
        for (int i = 0; i < 3; ++i) {
            plus[i] = f_.m(point[i]+center_[i]);
            minus[i] = f_.m(point[i]-center_[i]);
        }
        const int a = plane_cubic(curve_,center_), d = plane_cubic(curve_,point);
        const int sum = plane_cubic(curve_,plus)+plane_cubic(curve_,minus), diff = plane_cubic(curve_,plus)-plane_cubic(curve_,minus);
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

void record_lift(int p, int t, int r, int h, int mode, int attempt,
                 const SplitProfile& profile, const LiftBranchCertificate& certificate) {
    if (certificate.complete) {
        assert(profile.simple == 6 && certificate.checked == h-1);
        if (certificate.overlapping_shifts == 0) {
            int ceiling = 1;
            while (ceiling*ceiling < p) ++ceiling;
            assert(h < 31);
            const std::int64_t scale = 1LL << h;
            const std::int64_t difference = 1LL*profile.full_lifts*scale-r;
            assert(h*std::abs(difference) <= scale*((3LL*h+4)*ceiling+12LL*h));
            const std::int64_t points = 3LL*profile.split;
            const std::int64_t spread = 8LL*profile.lift_pairs + 4*points*(1-h) + 1LL*h*h*r;
            assert(std::abs(spread-1LL*h*r) <= (h-1)*(16LL*ceiling+48));
        }
    }
    std::cout << p << ' ' << t << ' ' << r << ' ' << h << ' ' << mode << ' ' << attempt
              << ' ' << profile.simple << ' ' << certificate.complete << ' ' << certificate.checked
              << ' ' << certificate.exceptional_coordinates << ' ' << certificate.overlapping_shifts
              << ' ' << certificate.overlap_points << ' ' << profile.full_lifts << ' '
              << profile.lift_pairs << ' ' << profile.split << ' ' << certificate.paired_coordinates << '\n';
}

int main(int argc, char** argv) {
    const bool check_lifts = argc == 2 && std::string(argv[1]) == "lift-certificates";
    const bool select_overlaps = argc == 2 && std::string(argv[1]) == "overlap-centers";
    if (argc != 1 && !check_lifts && !select_overlaps) {
        std::cerr << "usage: pencil_splitting [lift-certificates|overlap-centers]\n";
        return 2;
    }
    std::mt19937_64 marks(20261208), offsets(20261216), kernel_rng(20261217), controls(20261218);
    int p,u,t,r,n,gx,gy;
    while (std::cin >> p >> u >> t >> r >> n >> gx >> gy) {
        if ((check_lifts || select_overlaps) && r == 0) continue;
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
        std::set<Point> kernel{O};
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
        if (select_overlaps) {
            const Point W=order_four(curve,kernel);
            assert(!W.infinity);
            int candidates=0, active_centers=0;
            int certified=0, with_singleton=0, maximum_overlap=0;
            int even_branch_orbits=0, even_models=0, odd_models=0, checked_lifts=0;
            std::set<Line> distinct;
            std::optional<int> active_splits;
            const int trials=std::min(n,256);
            std::mt19937_64 selector(20261220);
            std::vector<int> order(n);
            std::iota(order.begin(),order.end(),0);
            std::shuffle(order.begin(),order.end(),selector);
            for (int i=0; i<trials; ++i) {
                const Point& R=points[order[i]];
                const auto center=overlap_center(curve,R,W);
                if (!center) continue;
                ++candidates;
                const auto X=invert_active_center(curve,*center);
                if (!X) continue;
                ++active_centers;
                if (!distinct.insert(*center).second) continue;
                const auto form=residual_branch_form(curve,*center);
                const Point first=curve.neg(curve.mul(R,2));
                const Point second=curve.neg(curve.mul(curve.add(R,W),2));
                assert(form.at(f,first)==0 && form.at(f,second)==0 && !(first==second));
                const auto certificate=certify_lift_branches(curve,form,kernel);
                if (certificate.complete) {
                    assert(certificate.overlap_points>=2);
                    ++certified;
                    assert(certificate.overlap_points>=6 || certificate.singleton_points>0);
                    with_singleton+=certificate.singleton_points>0;
                    maximum_overlap=std::max(maximum_overlap,certificate.overlap_points);
                    if (certificate.singleton_points==0 && certificate.overlap_points==6) {
                        ++even_branch_orbits;
                        const auto profile=Projection(curve,*center).analyze(points,cosets,lifts,r);
                        assert(profile.even_lifts==0 || profile.odd_lifts==0);
                        even_models+=profile.even_lifts>0;
                        odd_models+=profile.odd_lifts>0;
                        checked_lifts+=profile.even_lifts+profile.odd_lifts;
                    }
                }
                if (!active_splits) active_splits=Projection(curve,*center).analyze(points,{},{},0).split;
            }
            std::cout<<p<<' '<<t<<' '<<r<<' '<<trials<<' '<<candidates<<' '<<active_centers<<' '
                     <<distinct.size()<<' '<<active_splits.value_or(-1)<<' '<<certified<<' '
                     <<with_singleton<<' '<<maximum_overlap<<' '<<even_branch_orbits<<' '
                     <<even_models<<' '<<odd_models<<' '<<checked_lifts<<'\n';
            continue;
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
            assert(invert_active_center(curve,center).has_value());
            const Projection active(curve,center);
            active.check_transposition(X);
            const auto profile = active.analyze(points,cosets,lifts,r);
            assert(profile.simple > 0);
            const auto ordinary_center = random_external_center(curve,center,controls);
            const Projection ordinary(curve,ordinary_center);
            const auto ordinary_profile = ordinary.analyze(points,cosets,lifts,r);
            if (check_lifts) {
                const auto active_form=residual_branch_form(curve,center);
                const auto ordinary_form=residual_branch_form(curve,ordinary_center);
                active.check_branch_form(active_form,points);
                ordinary.check_branch_form(ordinary_form,points);
                record_lift(p,t,r,n/r,0,attempt,profile,certify_lift_branches(curve,active_form,kernel));
                record_lift(p,t,r,n/r,2,attempt,ordinary_profile,
                            certify_lift_branches(curve,ordinary_form,kernel));
            } else {
                record(p,t,r,0,attempt,profile);
                record(p,t,r,2,attempt,ordinary_profile);
            }
        }
    }
}
