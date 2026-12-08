#include "ulmer_arithmetic.hpp"

#include <algorithm>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <string>
#include <vector>

using Projective = std::array<F,3>;
using Line = std::array<int,3>;

Projective coordinates(const Field& f, const Point& point) {
    return point.infinity ? Projective{f.of(0), f.of(0), f.of(1)}
                          : Projective{f.of(1), point.x, point.y};
}

Projective cross(const Field& f, const Projective& a, const Projective& b) {
    Projective c;
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        c[i] = f.sub(f.mul(a[j], b[k]), f.mul(a[k], b[j]));
    }
    return c;
}

Line rational_projective(const Field& f, Projective form) {
    for (const auto& entry : form) {
        if (entry == f.of(0)) continue;
        const F inverse = f.inv(entry);
        Line line{};
        for (int i = 0; i < 3; ++i) {
            const F value = f.mul(form[i], inverse);
            assert(value == f.of(value[0]));
            line[i] = value[0];
        }
        return line;
    }
    assert(false);
    return {};
}

bool incident(const Field& f, const Line& a, const Line& b) {
    return f.m(std::int64_t(a[0]) * b[0] + std::int64_t(a[1]) * b[1]
               + std::int64_t(a[2]) * b[2]) == 0;
}

F section_value(const Field& f, const Line& line, const Point& at) {
    return f.add(f.of(line[0]), f.add(f.mul(f.of(line[1]), at.x),
                                     f.mul(f.of(line[2]), at.y)));
}

Line opposite_line(const Field& f, const Line& line, const Point& x, const Point& x2) {
    const F first = section_value(f,line,x), second = section_value(f,line,x2);
    const auto a = coordinates(f,x), b = coordinates(f,x2);
    Projective equations;
    for (int j = 0; j < 3; ++j) {
        equations[j] = f.add(f.mul(second,a[j]),f.mul(first,b[j]));
    }
    std::array<Projective,4> rows;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 3; ++j) rows[i][j] = f.of(equations[j][i]);
    }
    const Projective zero{f.of(0),f.of(0),f.of(0)};
    for (int i = 0; i < 4; ++i) {
        for (int j = i+1; j < 4; ++j) {
            const auto candidate = cross(f,rows[i],rows[j]);
            if (candidate == zero) continue;
            const Line other = rational_projective(f,candidate);
            assert(other != line);
            const F left = f.mul(second,section_value(f,other,x));
            const F right = f.mul(first,section_value(f,other,x2));
            assert(f.add(left,right) == f.of(0));
            return other;
        }
    }
    assert(false);
    return {};
}

using Pencil = std::array<Line,2>;
using LinePair = std::pair<Line,Line>;

Pencil pencil_through(const Point& point) {
    return point.infinity ? Pencil{Line{1,0,0},Line{0,1,0}}
                          : Pencil{Line{-point.x[0],1,0},Line{-point.y[0],0,1}};
}

Line pencil_line(const Field& f, const Pencil& basis, int s, int t) {
    Projective coefficients;
    for (int i = 0; i < 3; ++i) coefficients[i] = f.of(f.m(1LL*s*basis[0][i] + 1LL*t*basis[1][i]));
    for (const F& entry : coefficients) {
        if (entry == f.of(0)) continue;
        const int inverse = f.pow(entry,f.p-2)[0];
        return {f.m(1LL*inverse*coefficients[0][0]), f.m(1LL*inverse*coefficients[1][0]),
                f.m(1LL*inverse*coefficients[2][0])};
    }
    assert(false);
    return {};
}

using PencilValues = std::array<std::array<F,2>,2>;

PencilValues evaluations(const Field& f, const Pencil& pencil, const Point& x, const Point& x2) {
    return {{{section_value(f,pencil[0],x),section_value(f,pencil[0],x2)},
             {section_value(f,pencil[1],x),section_value(f,pencil[1],x2)}}};
}

struct IncidenceSolutions {
    bool coincident = false;
    std::set<LinePair> pairs;
};

IncidenceSolutions select_incident_companions(const Field& f,
        const Pencil& from, const Pencil& to,
        const PencilValues& values, const PencilValues& opposite,
        const std::vector<std::vector<int>>& roots) {
    std::array<std::array<F,2>,2> matrix;
    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
        matrix[i][j] = f.add(f.mul(values[i][0],opposite[j][1]),f.mul(values[i][1],opposite[j][0]));
    }
    auto minor = [&](int i, int j, int a, int b) {
        return 1LL*matrix[a][0][i]*matrix[b][1][j] - 1LL*matrix[a][0][j]*matrix[b][1][i];
    };
    Line quadratic{};
    for (int i = 0; i < 4 && quadratic == Line{}; ++i) {
        for (int j = i+1; j < 4 && quadratic == Line{}; ++j) {
            quadratic = {f.m(minor(i,j,0,0)), f.m(minor(i,j,0,1)+minor(i,j,1,0)),
                         f.m(minor(i,j,1,1))};
        }
    }
    IncidenceSolutions result;
    auto try_parameter = [&](int s, int t) {
        const F left = f.add(f.mul(f.of(s),matrix[0][0]),f.mul(f.of(t),matrix[1][0]));
        const F right = f.add(f.mul(f.of(s),matrix[0][1]),f.mul(f.of(t),matrix[1][1]));
        for (int i = 0; i < 4; ++i) {
            if (left[i] == 0 && right[i] == 0) continue;
            const int u = right[i], v = f.m(-left[i]);
            if (f.add(f.mul(left,f.of(u)),f.mul(right,f.of(v))) != f.of(0)) return;
            const Line first = pencil_line(f,from,s,t), second = pencil_line(f,to,u,v);
            assert(first != second);
            result.pairs.emplace(first,second);
            return;
        }
        assert(false);
    };
    const auto [a,b,c] = quadratic;
    if (a == 0) try_parameter(1,0);
    if (a != 0) {
        const int inverse = f.pow(f.of(2*a),f.p-2)[0];
        for (int root : roots[f.m(1LL*b*b-4LL*a*c)]) {
            try_parameter(f.m(1LL*(-b+root)*inverse),1);
        }
    } else if (b != 0) {
        try_parameter(f.m(-1LL*c*f.pow(f.of(b),f.p-2)[0]),1);
    } else if (c == 0) {
        result.coincident = true;
        for (int s = 0; s < f.p; ++s) try_parameter(s,1);
        assert(int(result.pairs.size()) == f.p+1);
    }
    return result;
}

Line tangent(const Curve& curve, const Point& point) {
    if (point.infinity) return {1,0,0};
    const Field& f = curve.f;
    const int x = point.x[0], y = point.y[0], a2 = curve.a2[0], a4 = curve.a4[0];
    return rational_projective(f, {
        f.of(f.m(std::int64_t(y)*y - std::int64_t(a2)*x*x - 2LL*a4*x)),
        f.of(f.m(-3LL*x*x - 2LL*a2*x - a4)),
        f.of(2*y),
    });
}

int main(int argc, char** argv) {
    const bool check_incidence = argc == 2 && std::string(argv[1]) == "anchors";
    if (argc != 1 && !check_incidence) {
        std::cerr << "usage: triple_pencils [anchors]\n";
        return 2;
    }
    std::mt19937_64 marking_rng(20261208), target_rng(20261210);
    int p, u, t, r, n;
    while (std::cin >> p >> u >> t >> r >> n) {
        const int d = p*p + 1;
        const Field f = make_field(p);
        assert(t == u*u%p && t != 0 && t != 1);
        const Curve curve{f, f.of(1+t), f.of(t)};
        const Point T{f.of(0), f.of(0), false}, O;
        std::vector<std::vector<int>> roots(p);
        for (int y = 0; y < p; ++y) roots[y*y%p].push_back(y);
        std::vector<Point> group{O};
        for (int x = 0; x < p; ++x) {
            const int rhs = (x*(x+1)%p)*(x+t)%p;
            for (const int y : roots[rhs]) group.push_back({f.of(x),f.of(y),false});
        }
        assert(int(group.size()) == n && n % r == 0);
        Point G;
        for (const Point& point : group) {
            G = curve.mul(point, n/r);
            if (!(G == O)) break;
        }
        assert(!(G == O) && curve.mul(G,r) == O);
        std::map<Point, int> index;
        for (int i = 0; i < n; ++i) index.emplace(group[i], i);
        std::set<Point> subgroup{O}, anchors{O};
        // Choose the anchor set independently of the target and calibration.
        Point multiple = G;
        for (int j = 1; j < r; ++j) {
            subgroup.insert(multiple);
            if (j*j <= r) anchors.insert(multiple);
            multiple = curve.add(multiple, G);
        }

        // Enumerate rational split divisors once. Each sorted triple with
        // sum zero is the intersection divisor of its unique plane line.
        std::map<Line, std::array<int,3>> split;
        for (int i = 0; i < n; ++i) {
            for (int j = i; j < n; ++j) {
                const int k = index.at(curve.neg(curve.add(group[i], group[j])));
                if (k < j) continue;
                const Line line = i == k ? tangent(curve, group[i])
                    : rational_projective(f, cross(f, coordinates(f,group[i]), coordinates(f,group[k])));
                assert(split.emplace(line, std::array<int,3>{i,j,k}).second);
            }
        }

        std::uniform_int_distribution<U> sample(1,f.q-1);
        std::uniform_int_distribution<int> target(1,r-1);
        for (int attempt = 0; attempt < 4; ++attempt) {
            Point A;
            do {
                A = ulmer(f,u,d,f.pow(f.idx(sample(marking_rng)),p*p-1));
            } while (!(curve.fr(curve.fr(A)) == curve.add(A,T)));
            const Point center_sum = curve.mul(G, target(target_rng));
            const Point target_sum = curve.mul(center_sum, 3);
            const Point B = curve.add(A, center_sum), X = curve.neg(B);
            assert(!(target_sum == O));
            const Point X2 = curve.add(X,T);
            assert(curve.fr(curve.fr(X)) == X2 && !(X == X2));
            const auto chord = cross(f, coordinates(f,X), coordinates(f,X2));
            Projective conjugate;
            for (int i = 0; i < 3; ++i) conjugate[i] = f.pow(chord[i],p);
            const Line center = rational_projective(f,cross(f,chord,conjugate));
            for (const Point& point : group) {
                const auto at = coordinates(f,point);
                assert((center != Line{at[0][0], at[1][0], at[2][0]}));
            }

            if (check_incidence) {
                std::vector<Pencil> pencils;
                std::vector<PencilValues> values;
                std::vector<std::map<F,Line>> references;
                std::vector<bool> anchored_points;
                for (const Point& offset : subgroup) {
                    const Pencil pencil = pencil_through(offset);
                    pencils.push_back(pencil);
                    values.push_back(evaluations(f,pencil,X,X2));
                    anchored_points.push_back(anchors.count(curve.add(center_sum,offset)));
                    std::map<F,Line> lines;
                    for (int s = 0; s <= p; ++s) {
                        const Line line = s == p ? pencil_line(f,pencil,1,0) : pencil_line(f,pencil,s,1);
                        const F ratio = f.pow(section_value(f,line,X),p*p-1);
                        lines.emplace(ratio,line);
                    }
                    assert(int(lines.size()) == p+1);
                    references.push_back(std::move(lines));
                }
                std::set<Line> subgroup_lines;
                for (const auto& [line,triple] : split) {
                    if (subgroup.count(group[triple[0]]) && subgroup.count(group[triple[1]]) &&
                        subgroup.count(group[triple[2]])) subgroup_lines.insert(line);
                }
                std::array<int,3> bounded{};
                int coincident = 0, geometric_solutions = 0;
                std::set<LinePair> subgroup_pairs, doubly_anchored_pairs;
                for (int i = 0; i < r; ++i) for (int j = 0; j < r; ++j) {
                    const auto result = select_incident_companions(f,pencils[i],pencils[j],values[i],values[j],roots);
                    std::set<LinePair> reference;
                    for (const auto& [ratio,line] : references[i]) {
                        const auto match = references[j].find(f.neg(ratio));
                        if (match != references[j].end()) reference.emplace(line,match->second);
                    }
                    assert(result.pairs == reference);
                    if (result.coincident) ++coincident;
                    else {
                        assert(result.pairs.size() <= 2);
                        ++bounded[result.pairs.size()];
                    }
                    geometric_solutions += result.pairs.size();
                    for (const auto& [first,second] : result.pairs) {
                        if (!subgroup_lines.count(first) || !subgroup_lines.count(second)) continue;
                        const LinePair pair = std::minmax(first,second);
                        subgroup_pairs.insert(pair);
                        if (anchored_points[i] && anchored_points[j]) doubly_anchored_pairs.insert(pair);
                    }
                }
                std::cout << p << ' ' << t << ' ' << r << ' ' << attempt << ' ' << r*r << ' '
                          << coincident << ' ' << bounded[0] << ' ' << bounded[1] << ' ' << bounded[2] << ' '
                          << geometric_solutions << ' ' << subgroup_pairs.size() << ' '
                          << doubly_anchored_pairs.size() << '\n';
                continue;
            }

            const F inverse_base = f.inv(B.x);
            std::vector<F> marks;
            std::vector<Point> translated_points;
            for (const Point& point : group) {
                marks.push_back(f.mul(curve.add(B,point).x,inverse_base));
                translated_points.push_back(curve.add(center_sum,point));
            }
            std::map<F,int> classes, split_classes, subgroup_classes;
            std::map<F,int> anchored_classes;
            std::map<F,std::set<int>> subgroup_support;
            std::map<F,Line> first_split;
            std::map<F,int> pencil_classes;
            std::set<int> pencil_points;
            int pencil_split = 0, pencil_subgroup = 0, pencil_anchored = 0;
            int all_subgroup = 0, all_anchored = 0;
            auto inspect = [&](const Line& line) {
                const F value = section_value(f,line,X);
                assert(value != f.of(0));
                const F key = f.pow(value,2*U(p*p-1));
                ++classes[key];
                const bool in_pencil = incident(f,line,center);
                if (in_pencil) ++pencil_classes[key];
                const auto found = split.find(line);
                if (found == split.end()) return;
                const auto& [i,j,k] = found->second;
                assert(f.mul(f.mul(marks[i],marks[j]),marks[k]) == key);
                assert(curve.add(curve.add(translated_points[i],translated_points[j]),
                                 translated_points[k]) == target_sum);
                ++split_classes[key];
                first_split.emplace(key,line);
                const bool in_subgroup = subgroup.count(translated_points[i]) &&
                    subgroup.count(translated_points[j]) && subgroup.count(translated_points[k]);
                const bool anchored = anchors.count(translated_points[i]) &&
                    anchors.count(translated_points[j]) && anchors.count(translated_points[k]);
                all_subgroup += in_subgroup;
                if (in_subgroup) {
                    ++subgroup_classes[key];
                    auto& support = subgroup_support[key];
                    assert(support.insert(i).second);
                    if (j != i) assert(support.insert(j).second);
                    if (k != j) assert(support.insert(k).second);
                }
                all_anchored += anchored;
                if (anchored) ++anchored_classes[key];
                if (!in_pencil) return;
                ++pencil_split;
                pencil_subgroup += in_subgroup;
                pencil_anchored += anchored;
                assert(pencil_points.insert(i).second);
                if (j != i) assert(pencil_points.insert(j).second);
                if (k != j) assert(pencil_points.insert(k).second);
            };
            for (int b = 0; b < p; ++b)
                for (int c = 0; c < p; ++c) inspect({1,b,c});
            for (int c = 0; c < p; ++c) inspect({0,1,c});
            inspect({0,0,1});
            assert(pencil_classes.size() == 1 && pencil_classes.begin()->second == p+1);
            const F special = pencil_classes.begin()->first;
            assert(classes.at(special) == p+2 && int(classes.size()) == (p*p+1)/2);
            for (const auto& [key,count] : classes) if (key != special) assert(count == 2);
            int colliding_pairs = 0, ordinary_colliding_pairs = 0;
            for (const auto& [key,count] : split_classes) {
                const int pairs = count*(count-1)/2;
                colliding_pairs += pairs;
                if (key != special) ordinary_colliding_pairs += pairs;
            }
            int selected_splits = 0;
            for (const auto& [key,line] : first_split) {
                if (key == special) continue;
                const Line other = opposite_line(f,line,X,X2);
                assert(f.pow(section_value(f,other,X),2*U(p*p-1)) == key);
                selected_splits += split.count(other);
            }
            assert(selected_splits == ordinary_colliding_pairs);
            int subgroup_colliding_pairs = 0, collision_anchored = 0;
            for (const auto& entry : subgroup_classes) {
                const int count = entry.second;
                subgroup_colliding_pairs += count*(count-1)/2;
                if (count > 1) collision_anchored += anchored_classes[entry.first];
            }
            std::cout << p << ' ' << t << ' ' << r << ' ' << attempt << ' '
                      << classes.size() << ' ' << split.size() << ' '
                      << colliding_pairs << ' ' << ordinary_colliding_pairs << ' '
                      << pencil_split << ' ' << pencil_subgroup << ' ' << pencil_anchored
                      << ' ' << all_subgroup << ' ' << all_anchored << ' '
                      << subgroup_colliding_pairs << ' ' << collision_anchored << '\n';
        }
    }
}
