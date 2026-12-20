#include "active_center_count.hpp"
#include "joint_interpolation.hpp"

#include <algorithm>
#include <iostream>
#include <iterator>
#include <map>
#include <numeric>
#include <optional>
#include <random>
#include <set>
#include <string>
#include <vector>

struct Work {
    U additions = 0, square_roots = 0;

    Point add(const Curve& curve, const Point& left, const Point& right) {
        ++additions;
        return curve.add(left,right);
    }

    Point scale(const Curve& curve, const Point& point, int scalar) {
        for (int n = scalar; n != 0; n /= 2) additions += (n % 2) + (n > 1);
        return curve.mul(point,scalar);
    }
};

std::optional<int> prime_root(const Field& f, int value, Work& work) {
    ++work.square_roots;
    const F a = f.of(value), one = f.of(1);
    if (a == f.of(0)) return 0;
    if (f.fast && f.p%4 == 3) {
        const int root = f.pow(a,(f.p+1)/4)[0];
        if (f.pm(root,root) == value) return root;
        return std::nullopt;
    }
    if (f.pow(a,(f.p-1)/2) != one) return std::nullopt;
    const F root = square_root(f,a,f.of(f.ns),f.p);
    assert(root == f.of(root[0]));
    return root[0];
}

int ordinate_square(const Curve& curve, int x) {
    const Field& f = curve.f;
    return f.m(f.product(f.m(f.product(x,x+1)),x+curve.a4[0]));
}

Point sample_prime_point(const Curve& curve, std::mt19937_64& rng, Work& work, U& proposals) {
    const Field& f = curve.f;
    std::uniform_int_distribution<int> sample(0,2*f.p);
    for (;;) {
        ++proposals;
        const int slot = sample(rng);
        if (slot == 2*f.p) return {};
        const int x = slot / 2;
        const auto y = prime_root(f,ordinate_square(curve,x),work);
        if (!y || (*y == 0 && slot % 2 != 0)) continue;
        return {f.of(x),f.of(slot % 2 == 0 ? *y : -*y),false};
    }
}

std::optional<std::array<Point,2>> other_intersections(
        const Curve& curve, const Line& line, const Point& known, Work& work) {
    const Field& f = curve.f;
    const Point O;
    const auto [a,b,c] = line;
    if (b == 0 && c == 0) {
        assert(known.infinity);
        return std::array<Point,2>{O,O};
    }
    if (c == 0) {
        if (!known.infinity) return std::array<Point,2>{curve.neg(known),O};
        const int x = f.m(f.product(-a,f.pow(f.of(b),f.p-2)[0]));
        const auto y = prime_root(f,ordinate_square(curve,x),work);
        if (!y) return std::nullopt;
        return std::array<Point,2>{Point{f.of(x),f.of(*y),false},Point{f.of(x),f.of(-*y),false}};
    }
    assert(!known.infinity);
    const int inv = f.pow(f.of(c),f.p-2)[0];
    const int slope = f.m(f.product(-b,inv)), intercept = f.m(f.product(-a,inv));
    const int linear = f.m(curve.a2[0] - f.product(slope,slope) + known.x[0]);
    const int constant = f.m(curve.a4[0] - f.product(f.product(2,slope),intercept)
        + f.product(known.x[0],linear));
    {
        const PauseFieldCount check(f.fast);
        assert(f.m(1LL*known.x[0]*constant - 1LL*intercept*intercept) == 0);
    }
    const auto root = prime_root(f,f.m(f.product(linear,linear)-f.product(4,constant)),work);
    if (!root) return std::nullopt;
    std::array<Point,2> factors;
    for (int i = 0; i < 2; ++i) {
        const int x = f.m(f.product(-linear + (i == 0 ? *root : -*root),(f.p+1)/2));
        factors[i] = {f.of(x),f.of(f.m(f.product(slope,x)+intercept)),false};
        const PauseFieldCount check(f.fast);
        assert(curve.on(factors[i]));
    }
    const PauseFieldCount check(f.fast);
    assert(curve.add(curve.add(known,factors[0]),factors[1]) == O);
    return factors;
}

int mod(std::int64_t value, int modulus) {
    value %= modulus;
    return static_cast<int>(value < 0 ? value + modulus : value);
}

int inverse(int value, int modulus) {
    int result = 1;
    for (int power = modulus-2; power != 0; power /= 2) {
        if (power % 2 != 0) result = mod(1LL*result*value,modulus);
        value = mod(1LL*value*value,modulus);
    }
    return result;
}

struct Term { int variable, sign; };
struct Row { int known = 0; std::vector<Term> terms; };
struct Expression { int root, target, constant; };

class SignedRelations {
public:
    SignedRelations(const Curve& curve, const std::map<Point,int>& anchors, int order)
        : curve_(curve), anchors_(anchors), order_(order) {}

    void add(const std::array<Point,3>& points) {
        add_weighted(points,Point{},0);
        assert(rows_.back().terms.size() <= 2);
    }

    void add_recentered(const std::array<Point,3>& points, const Point& offset,
            bool isolate_correction = false) {
        add_weighted(points,offset,-3,isolate_correction);
    }

    std::optional<int> solve(int& largest_component) const {
        std::vector<std::vector<int>> incident_rows(variable_count());
        std::optional<int> answer;
        auto record = [&](int coefficient, int constant) {
            const int b = mod(coefficient,order_);
            const int c = mod(constant,order_);
            if (b == 0) { assert(c == 0); return; }
            const int scalar = mod(-1LL*c*inverse(b,order_),order_);
            assert(!answer || scalar == *answer);
            answer = scalar;
        };
        for (int i = 0; i < int(rows_.size()); ++i) {
            if (rows_[i].terms.empty()) record(-1,rows_[i].known);
            for (const auto& term : rows_[i].terms) incident_rows[term.variable].push_back(i);
        }
        std::vector<std::optional<Expression>> expressions(variable_count());
        for (int root = 0; root < int(variable_count()); ++root) {
            if (expressions[root]) continue;
            expressions[root] = Expression{1,0,0};
            std::vector<int> queue{root};
            std::optional<Expression> root_constraint;
            for (std::size_t i = 0; i < queue.size(); ++i) {
                const int variable = queue[i];
                for (const int row_index : incident_rows[variable]) {
                    const Row& row = rows_[row_index];
                    if (row.terms.size() == 2) {
                        const Term here = row.terms[row.terms[0].variable == variable ? 0 : 1];
                        const Term other = row.terms[row.terms[0].variable == variable ? 1 : 0];
                        if (!expressions[other.variable]) {
                            assert(other.sign == 1 || other.sign == -1);
                            const Expression known = *expressions[variable];
                            expressions[other.variable] = Expression{
                                mod(-1LL*other.sign*here.sign*known.root,order_),
                                mod(1LL*other.sign*(1-here.sign*known.target),order_),
                                mod(-1LL*other.sign*(row.known+here.sign*known.constant),order_),
                            };
                            queue.push_back(other.variable);
                        }
                    }
                    Expression constraint{0,-1,row.known};
                    for (const Term term : row.terms) {
                        const Expression found = *expressions[term.variable];
                        constraint.root += term.sign*found.root;
                        constraint.target += term.sign*found.target;
                        constraint.constant += term.sign*found.constant;
                    }
                    if (mod(constraint.root,order_) == 0) {
                        record(constraint.target,constraint.constant);
                    } else if (!root_constraint) {
                        root_constraint = constraint;
                    } else {
                        record(mod(1LL*constraint.target*root_constraint->root
                                   - 1LL*root_constraint->target*constraint.root,order_),
                               mod(1LL*constraint.constant*root_constraint->root
                                   - 1LL*root_constraint->constant*constraint.root,order_));
                    }
                }
            }
            largest_component = std::max(largest_component,static_cast<int>(queue.size()));
        }
        return answer;
    }

    std::optional<int> solve_by_elimination(bool reverse = false,
            const std::vector<bool>* retained = nullptr) const {
        using SparseRow = std::pair<std::map<int,int>,int>;
        const int target = variable_count();
        std::vector<SparseRow> basis(target + 1);
        for (std::size_t i = 0; i < rows_.size(); ++i) {
            const auto index = reverse ? rows_.size()-1-i : i;
            if (retained && !(*retained)[index]) continue;
            const auto& row = rows_[index];
            std::map<int,int> coefficients{{target,order_-1}};
            for (const auto& term : row.terms) {
                const int column = reverse ? target-1-term.variable : term.variable;
                const int coefficient = mod(term.sign,order_);
                if (coefficient != 0) coefficients.emplace(column,coefficient);
            }
            int right = mod(-row.known,order_);
            while (!coefficients.empty()) {
                const auto [column,lead] = *coefficients.begin();
                const auto& [pivot,value] = basis[column];
                if (pivot.empty()) break;
                for (const auto& [variable,coefficient] : pivot) {
                    const int updated = mod(coefficients[variable] - 1LL*lead*coefficient,order_);
                    if (updated != 0) coefficients[variable] = updated;
                    else coefficients.erase(variable);
                }
                right = mod(right - 1LL*lead*value,order_);
            }
            if (coefficients.empty()) { assert(right == 0); continue; }
            const auto [column,lead] = *coefficients.begin();
            const int scale = inverse(lead,order_);
            for (auto& entry : coefficients) entry.second = mod(1LL*entry.second*scale,order_);
            basis[column] = {std::move(coefficients),mod(1LL*right*scale,order_)};
        }
        if (basis[target].first.empty()) return std::nullopt;
        return basis[target].second;
    }

    struct Core {
        std::vector<bool> retained, narrow;
        std::size_t row_count = 0, wide_rows = 0, wide_retained = 0, largest_component = 0;
    };

    Core strip_private_columns() const {
        Core core;
        core.retained.assign(rows_.size(),true);
        std::vector<std::vector<std::size_t>> incident(variable_count());
        for (std::size_t i = 0; i < rows_.size(); ++i) {
            const auto& terms = rows_[i].terms;
            core.narrow.push_back(terms.size() <= 2);
            core.wide_rows += terms.size() > 2;
            for (const auto& term : terms) incident[term.variable].push_back(i);
        }
        std::vector<std::size_t> degrees;
        std::vector<std::size_t> leaves;
        for (const auto& list : incident) {
            if (list.size() == 1) leaves.push_back(degrees.size());
            degrees.push_back(list.size());
        }
        for (std::size_t i = 0; i < leaves.size(); ++i) {
            const auto variable = leaves[i];
            if (degrees[variable] != 1) continue;
            const auto& list = incident[variable];
            const auto private_row = std::find_if(list.begin(),list.end(),
                [&](std::size_t row) { return core.retained[row]; });
            assert(private_row != list.end());
            core.retained[*private_row] = false;
            for (const auto& term : rows_[*private_row].terms) {
                assert(degrees[term.variable] > 0);
                if (--degrees[term.variable] == 1) leaves.push_back(term.variable);
            }
        }
        assert(std::none_of(degrees.begin(),degrees.end(),
            [](std::size_t degree) { return degree == 1; }));
        std::vector<bool> seen_rows(rows_.size(),false), seen_columns(incident.size(),false);
        for (std::size_t i = 0; i < rows_.size(); ++i) {
            if (!core.retained[i]) continue;
            ++core.row_count;
            core.wide_retained += !core.narrow[i];
            if (seen_rows[i]) continue;
            seen_rows[i] = true;
            std::vector<std::size_t> component{i};
            for (std::size_t j = 0; j < component.size(); ++j) {
                for (const auto& term : rows_[component[j]].terms) {
                    if (seen_columns[term.variable]) continue;
                    seen_columns[term.variable] = true;
                    for (const auto row : incident[term.variable]) {
                        if (!core.retained[row] || seen_rows[row]) continue;
                        seen_rows[row] = true;
                        component.push_back(row);
                    }
                }
            }
            core.largest_component = std::max(core.largest_component,component.size());
        }
        return core;
    }

    bool has_anchored_row() const {
        return std::any_of(rows_.begin(),rows_.end(),[](const Row& row){return row.terms.empty();});
    }

private:
    std::size_t variable_count() const {
        return labels_.size()+correction_labels_.size();
    }

    void add_weighted(const std::array<Point,3>& points, const Point& offset, int weight,
            bool isolate_correction = false) {
        Row row;
        std::map<int,int> unknown;
        auto append = [&](Point point, int coefficient, bool isolated) {
            const auto known = anchors_.find(point);
            if (known != anchors_.end()) {
                row.known += coefficient*known->second;
                return;
            }
            const Point opposite = curve_.neg(point);
            if (opposite < point) {
                point = opposite;
                coefficient = -coefficient;
            }
            auto& labels = isolated ? correction_labels_ : labels_;
            const int column = labels.emplace(point,variable_count()).first->second;
            unknown[column] += coefficient;
        };
        for (const auto& point : points) append(point,1,false);
        if (weight != 0) append(offset,weight,isolate_correction);
        for (const auto& [column, coefficient] : unknown) {
            if (mod(coefficient,order_) != 0) row.terms.push_back({column,coefficient});
        }
        rows_.push_back(std::move(row));
    }

    const Curve& curve_;
    const std::map<Point,int>& anchors_;
    int order_;
    std::map<Point,int> labels_, correction_labels_;
    std::vector<Row> rows_;
};

struct CandidateStats {
    U lines = 0, split = 0, rows = 0, recoveries = 0, coupled = 0;
    int largest_component = 0;
    Work work;
};

using Anchors = std::map<Point,int>;
struct Lift { Point point, anchor; };
struct RankRowShape {
    Point anchor;
    int repeats;
    int known_residuals;
};

template<class Value>
int repeat_pattern(const Value& anchor, const Value& first, const Value& second) {
    return (first == second ? 1 : 0) + (first == anchor || second == anchor ? 2 : 0);
}

struct TargetEvents {
    bool branch = false, anchor = false, repeated = false;
    std::set<Point> columns;
    std::set<std::array<Point,3>>* combined_rows = nullptr;
    std::vector<Point>* raw_factors = nullptr;
    std::map<std::array<Point,3>,RankRowShape>* rank_shapes = nullptr;

    bool covered() const { return branch || anchor || repeated; }
};

std::optional<int> select_relations(const Curve& curve, const Line& center,
        const Point& translation, const std::vector<Lift>& lifts, const Anchors& anchors,
        int r, int h, int radius, CandidateStats& stats, const std::optional<Point>& evaluation_point,
        TargetEvents* events = nullptr) {
    const Field& f = curve.f;
    const Point inverse_translation = curve.neg(translation);
    const Point projected_translation = stats.work.scale(curve,translation,h);
    const Point target = curve.mul(projected_translation,3);
    const Projective center_coordinates{f.of(center[0]),f.of(center[1]),f.of(center[2])};
    SignedRelations relations(curve,anchors,r);
    std::set<Line> lines;
    std::set<std::array<Point,3>> rows;
    std::optional<F> product;
    for (const auto& lift : lifts) {
        const Point known = stats.work.add(curve,lift.point,inverse_translation);
        const Line line = rational_projective(f,cross(f,center_coordinates,coordinates(f,known)));
        if (!lines.insert(line).second) continue;
        ++stats.lines;
        const auto factors = other_intersections(curve,line,known,stats.work);
        if (!factors) continue;
        ++stats.split;
        if (evaluation_point) {
            const F label = f.pow(section_value(f,line,*evaluation_point),2*U(f.p*f.p-1));
            if (!product) product = label;
            assert(label == *product);
        }
        assert(anchors.count(lift.anchor));
        if (events) {
            events->branch |= known==(*factors)[0] || known==(*factors)[1] || (*factors)[0]==(*factors)[1];
        }
        std::array<Point,3> row{lift.anchor,{},{}};
        for (int i = 0; i < 2; ++i) {
            if (events && events->raw_factors) {
                const Point raw = stats.work.add(curve,(*factors)[i],translation);
                events->raw_factors->push_back(raw);
                row[i+1] = stats.work.scale(curve,raw,h);
            } else {
                row[i+1] = stats.work.add(curve,stats.work.scale(curve,(*factors)[i],h),projected_translation);
            }
            if (events) {
                const Point opposite=curve.neg(row[i+1]);
                events->anchor |= anchors.count(row[i+1]) || anchors.count(opposite);
                events->repeated |= !events->columns.insert(std::min(opposite,row[i+1])).second;
            }
        }
        assert(curve.add(curve.add(row[0],row[1]),row[2]) == target);
        if (events && events->rank_shapes) {
            auto sorted = row;
            std::sort(sorted.begin(),sorted.end());
            events->rank_shapes->try_emplace(sorted,RankRowShape{lift.anchor,
                repeat_pattern(row[0],row[1],row[2]),
                static_cast<int>(anchors.count(row[1])+anchors.count(row[2]))});
        }
        std::sort(row.begin(),row.end());
        if (!rows.insert(row).second) continue;
        ++stats.rows;
        if (events && events->combined_rows) events->combined_rows->insert(row);
        relations.add(row);
    }
    int largest_component = 1;
    const auto recovered = relations.solve(largest_component);
    assert(recovered == relations.solve_by_elimination());
    assert(!recovered || !events || events->covered());
    stats.largest_component = std::max(stats.largest_component,largest_component);
    if (recovered && radius != 0) {
        bool witnessed = false;
        for (int b = 1; b <= std::min(r-1,8*largest_component-4); ++b) {
            const int residue = mod(1LL*b*(*recovered),r);
            if (std::min(residue,r-residue) <= 4*radius*(2*largest_component+1)) witnessed = true;
        }
        assert(witnessed);
    }
    stats.recoveries += recovered.has_value();
    stats.coupled += recovered.has_value() && !relations.has_anchored_row();
    return recovered;
}

class BabyGiant {
public:
    BabyGiant(const Curve& curve, const Point& generator, int order)
        : curve_(curve), order_(order) {
        while (step_*step_ < order) ++step_;
        Point current;
        for (int i = 0; i < step_; ++i) {
            table_.emplace(current,i);
            current = setup_.add(curve_,current,generator);
        }
        giant_ = curve_.neg(current);
    }

    int solve(const Point& target, Work& work) const {
        Point current = target;
        for (int i = 0; i*step_ < order_; ++i) {
            const auto found = table_.find(current);
            if (found != table_.end()) return (i*step_ + found->second) % order_;
            current = work.add(curve_,current,giant_);
        }
        assert(false);
        return 0;
    }

    U additions() const { return setup_.additions; }

private:
    const Curve& curve_;
    int order_, step_ = 1;
    std::map<Point,int> table_;
    Point giant_;
    Work setup_;
};

void report(const CandidateStats& stats) {
    std::cout << ' ' << stats.lines << ' ' << stats.split << ' ' << stats.rows
              << ' ' << stats.recoveries << ' ' << stats.work.additions << ' ' << stats.work.square_roots
              << ' ' << stats.largest_component << ' ' << stats.coupled;
}

void replay_fixed_collision(const Curve& curve, const Point& G, const Point& W,
                            const Line& center, const Point& X, int r, int h) {
    const Point O, projected=curve.mul(G,h);
    const Anchors anchors{{O,0},{projected,1},{curve.neg(projected),r-1}};
    constexpr int m=2, a=2;
    const int bound=(24*h+12)*m+48*h*m*(m-1)/2+12*h*a*m;
    for (int mode : {0,1}) {
        const std::vector<Lift> lifts{{O,O}, mode==0 ? Lift{W,O} : Lift{G,projected}};
        CandidateStats stats;
        int targets=0, branches=0, anchors_seen=0, repetitions=0, covered=0;
        Point P;
        for (int i=1;i<r;++i) {
            P=curve.add(P,G);
            const int scalar=mod(3LL*i,r);
            if (scalar==1 || scalar==r-1) continue;
            TargetEvents events;
            const auto recovered=select_relations(curve,center,P,lifts,anchors,r,h,0,stats,X,&events);
            if (recovered) assert(*recovered==scalar && curve.mul(G,*recovered)==curve.mul(P,3));
            ++targets;
            branches+=events.branch;
            anchors_seen+=events.anchor;
            repetitions+=events.repeated;
            covered+=events.covered();
        }
        assert(branches<=12*m && covered<=bound);
        std::cout<<curve.f.p<<' '<<curve.a4[0]<<' '<<r<<' '<<h<<' '<<mode<<' '<<targets
                 <<' '<<branches<<' '<<anchors_seen<<' '<<repetitions<<' '<<covered
                 <<' '<<stats.recoveries<<' '<<bound<<'\n';
    }
}

void replay_shared_covers(const Curve& curve, const Point& G, const std::set<Point>& kernel,
                          int u, int r, int h, std::mt19937_64& rng) {
    const Field& f=curve.f;
    const Point O, T{f.of(0),f.of(0),false};
    Point W3;
    for (const Point& candidate:kernel) {
        if (!candidate.infinity && curve.mul(candidate,3)==O) { W3=candidate; break; }
    }
    const Point W4=order_four(curve,kernel);
    assert(!W3.infinity && !W4.infinity);
    const Anchors anchors{{O,0}};
    const int d=f.p*f.p+1;
    std::uniform_int_distribution<U> sample(1,f.q-1);
    for (int calibration=0;calibration<8;++calibration) {
        Point X;
        do {
            X=ulmer(f,u,d,f.pow(f.idx(sample(rng)),f.p*f.p-1));
        } while (!(curve.fr(curve.fr(X))==curve.add(X,T)));
        const Point moved3=curve.add(X,W3), moved4=curve.add(X,W4);
        assert(curve.fr(curve.fr(moved3))==curve.add(moved3,T));
        assert(curve.fr(curve.fr(moved4))==curve.add(moved4,T));
        const Line base=pencil_center(f,X,curve.add(X,T)),
            translated3=pencil_center(f,moved3,curve.add(moved3,T)),
            translated4=pencil_center(f,moved4,curve.add(moved4,T));
        Work grading;
        auto residual = [&](const Line& center,const Point& S) {
            const Projective coordinates_center{f.of(center[0]),f.of(center[1]),f.of(center[2])};
            const auto line=rational_projective(f,cross(f,coordinates_center,coordinates(f,S)));
            return other_intersections(curve,line,S,grading);
        };
        auto projected = [&](std::array<Point,2> pair,const Point& P) {
            for (Point& point:pair) point=curve.mul(curve.add(point,P),h);
            std::sort(pair.begin(),pair.end());
            return pair;
        };
        int split=0, matched3=0, split4=0, matched4=0, raw_matched4=0;
        Point P;
        for (int i=1;i<r;++i) {
            P=curve.add(P,G);
            const Point S=curve.neg(P);
            const auto first=residual(base,S);
            const auto third=residual(translated3,curve.add(S,W3));
            const auto fourth=residual(translated4,curve.add(S,W4));
            assert(first.has_value()==third.has_value());
            split4+=fourth.has_value();
            if (!first) continue;
            ++split;
            auto shifted=*first, translated=*third;
            for (Point& point:shifted) point=curve.add(point,W3);
            std::sort(shifted.begin(),shifted.end());
            std::sort(translated.begin(),translated.end());
            assert(shifted==translated);
            const auto left=projected(*first,P), right=projected(*third,P);
            assert(left==right);
            ++matched3;

            const std::array<Point,3> left_row{O,left[0],left[1]}, right_row{O,right[0],right[1]};
            SignedRelations single(curve,anchors,r), paired(curve,anchors,r);
            single.add(left_row);
            paired.add(left_row);
            paired.add(right_row);
            int first_size=0, second_size=0;
            assert(single.solve(first_size)==paired.solve(second_size));
            assert(!paired.solve_by_elimination());

            if (!fourth) continue;
            matched4+=left==projected(*fourth,P);
            shifted=*first;
            translated=*fourth;
            for (Point& point:shifted) point=curve.add(point,W4);
            std::sort(shifted.begin(),shifted.end());
            std::sort(translated.begin(),translated.end());
            raw_matched4+=shifted==translated;
        }
        std::cout<<f.p<<' '<<curve.a4[0]<<' '<<r<<' '<<h<<' '<<calibration
                 <<' '<<!(base==translated3)<<' '<<!(base==translated4)<<' '<<r-1
                 <<' '<<split<<' '<<matched3<<' '<<split4<<' '<<matched4<<' '<<raw_matched4<<'\n';
    }
}

using AffineColumn = std::array<int,2>;
struct ScheduleRow { int anchor; AffineColumn first, second; };

Line sample_external_on_line(const Curve& curve, const Line& line, std::mt19937_64& rng) {
    const Field& f=curve.f;
    int pivot=0;
    if (line[0]==0) pivot=line[1]==0 ? 2 : 1;
    const int first=(pivot+1)%3, second=(pivot+2)%3;
    assert(line[pivot]==1);
    std::uniform_int_distribution<int> parameter(0,f.p);
    for (;;) {
        const int k=parameter(rng);
        Projective point;
        point[first]=f.of(k==f.p ? 1 : k);
        point[second]=f.of(k==f.p ? 0 : 1);
        point[pivot]=f.of(f.m(-1LL*line[first]*point[first][0]-1LL*line[second]*point[second][0]));
        const Line center=rational_projective(f,point);
        assert(incident(f,line,center));
        if (plane_cubic(curve,center)!=0) return center;
    }
}

void replay_split_schedule(const Curve& curve, const Point& G, int r, int h) {
    const Field& f=curve.f;
    const Point O, neg_G=curve.neg(G), projected_G=curve.mul(G,h);
    const Anchors anchors{{O,0},{projected_G,1},{curve.neg(projected_G),r-1}};
    const std::array<ScheduleRow,5> schedule{{
        {0,{1,0},{2,0}},
        {1,{1,0},{2,-1}},
        {-1,{1,1},{2,0}},
        {0,{1,1},{2,-1}},
        {0,{0,0},{3,0}},
    }};
    auto signature = [&](AffineColumn column) {
        const auto [m,b]=column;
        return std::min(AffineColumn{mod(m,r),mod(b,r)},AffineColumn{mod(-m,r),mod(-b,r)});
    };
    auto unsigned_point = [&](const Point& point) { return std::min(point,curve.neg(point)); };
    const std::map<Point,AffineColumn> base_columns{{O,{0,0}},{unsigned_point(projected_G),{0,1}}};
    std::set<AffineColumn> formal_columns{{0,0},{0,1}};
    for (const auto& row:schedule) {
        assert(row.first[0]+row.second[0]==3 && row.anchor+row.first[1]+row.second[1]==0);
        formal_columns.insert(signature(row.first));
        formal_columns.insert(signature(row.second));
    }

    std::mt19937_64 centers(20261221);
    Work grading;
    int targets=0, rows=0, active_rows=0, active_tangents=0, active_targets=0;
    int coincidences=0, active_coincidences=0, recovered=0, active_recovered=0;
    Point P;
    for (int k=1;k<r;++k) {
        P=curve.add(P,G);
        const int scalar=mod(3LL*k,r);
        if (scalar==1 || scalar==r-1) continue;
        ++targets;
        const Point twice=curve.add(P,P), target=curve.add(P,twice);
        const Point negatives=curve.neg(P);
        SignedRelations full(curve,anchors,r), active(curve,anchors,r);
        auto columns=base_columns, active_columns=base_columns;
        bool collision=false, active_collision=false, has_active=false;
        auto insert_column = [&](std::map<Point,AffineColumn>& labels, const Point& point, AffineColumn spec) {
            spec=signature(spec);
            const auto [it,unique]=labels.emplace(unsigned_point(point),spec);
            return !unique && it->second!=spec;
        };
        for (int row_index=0;row_index<int(schedule.size());++row_index) {
            const auto& spec=schedule[row_index];
            const Point raw_anchor=spec.anchor==0 ? O : (spec.anchor==1 ? G : neg_G);
            const Point known=curve.add(raw_anchor,negatives);
            auto raw_factor = [&](AffineColumn column) {
                const auto [m,b]=column;
                const Point term=m==0 ? negatives : curve.mul(P,m-1);
                return curve.add(term,b==0 ? O : (b==1 ? G : neg_G));
            };
            const std::array<Point,2> expected{raw_factor(spec.first),raw_factor(spec.second)};
            const Line line=rational_projective(f,known==expected[0] ? tangent_at(curve,known)
                : cross(f,coordinates(f,known),coordinates(f,expected[0])));
            auto factors=other_intersections(curve,line,known,grading);
            assert(factors);
            if (!((*factors)[0]==expected[0])) std::swap((*factors)[0],(*factors)[1]);
            assert(*factors==expected);
            const std::array<Point,3> row{curve.mul(raw_anchor,h),
                curve.mul(curve.add((*factors)[0],P),h),curve.mul(curve.add((*factors)[1],P),h)};
            assert(curve.add(curve.add(row[0],row[1]),row[2])==curve.mul(target,h));
            collision|=insert_column(columns,row[1],spec.first);
            collision|=insert_column(columns,row[2],spec.second);
            full.add(row);
            ++rows;

            const Line center=sample_external_on_line(curve,line,centers);
            if (!invert_active_center(curve,center)) continue;
            has_active=true;
            ++active_rows;
            active_tangents+=row_index+1==int(schedule.size());
            active_collision|=insert_column(active_columns,row[1],spec.first);
            active_collision|=insert_column(active_columns,row[2],spec.second);
            active.add(row);
        }
        std::set<int> predicted;
        for (const auto& [m,b]:formal_columns) {
            const int value=mod(1LL*m*k+b,r);
            predicted.insert(std::min(value,r-value));
        }
        assert(collision==(predicted.size()<formal_columns.size()));
        coincidences+=collision;
        active_coincidences+=active_collision;
        active_targets+=has_active;
        int full_size=0, active_size=0;
        const auto answer=full.solve(full_size), admitted=active.solve(active_size);
        assert(full.solve_by_elimination()==answer && active.solve_by_elimination()==admitted);
        assert(answer.has_value()==(k==1 || mod(2LL*k+1,r)==0));
        if (answer) assert(collision && *answer==scalar && curve.mul(G,*answer)==target);
        if (admitted) assert(active_collision && admitted==answer);
        recovered+=answer.has_value();
        active_recovered+=admitted.has_value();
    }
    std::cout<<f.p<<' '<<curve.a4[0]<<' '<<r<<' '<<h<<' '<<targets<<' '<<rows<<' '
             <<active_rows<<' '<<active_targets<<' '<<coincidences<<' '<<recovered<<' '
             <<active_coincidences<<' '<<active_recovered<<' '<<active_tangents<<'\n';
}

void replay_adaptive_calibration(const Curve& curve, const Point& G, const Point& T,
        int u, int r, int h, std::mt19937_64& rng) {
    const Field& f = curve.f;
    const Point O, projected_G = curve.mul(G,h);
    const Anchors anchors{{O,0},{projected_G,1},{curve.neg(projected_G),r-1}};
    const std::vector<Lift> lifts{{O,O},{T,O},{G,projected_G},{curve.add(G,T),projected_G}};
    std::array<Point,2> calibrations;
    Work setup, baseline_work;
    U draws = 0;
    std::uniform_int_distribution<U> sample(1,f.q-1);
    for (auto& calibration : calibrations) {
        do {
            ++draws;
            calibration = ulmer(f,u,f.p*f.p+1,f.pow(f.idx(sample(rng)),f.p*f.p-1));
        } while (!(curve.fr(curve.fr(calibration)) == setup.add(curve,calibration,T)));
    }

    int large_multiplier = 1;
    while ((large_multiplier+1)*(large_multiplier+1) <= r) ++large_multiplier;
    const std::array<std::array<int,2>,3> multipliers{{{0,0},{1,1},{1,large_multiplier}}};
    struct Arm {
        CandidateStats candidates;
        U unique_rows = 0, coincidences = 0, recoveries = 0, coupled = 0;
    };
    std::array<Arm,3> arms;
    const BabyGiant baseline(curve,G,r);
    const int inverse_three = inverse(3,r);
    int targets = 0, equal_selectors = 0;
    Point planted;
    for (int k = 1; k < r; ++k) {
        planted = curve.add(planted,G);
        const int expected = mod(3LL*k,r);
        if (expected == 1 || expected == r-1) continue;
        const Point target = curve.mul(planted,3);
        assert(curve.mul(G,expected) == target);
        assert(baseline.solve(target,baseline_work) == expected);
        ++targets;
        for (std::size_t i = 0; i < arms.size(); ++i) {
            auto& arm = arms[i];
            auto& work = arm.candidates.work;
            const Point P = work.scale(curve,target,inverse_three);
            assert(P == planted);
            std::set<std::array<Point,3>> rows;
            TargetEvents events;
            events.combined_rows = &rows;
            bool individual_recovery = false;
            for (std::size_t j = 0; j < calibrations.size(); ++j) {
                const int multiplier = multipliers[i][j];
                const Point shifted = work.scale(curve,P,multiplier);
                const Point X = curve.neg(work.add(curve,calibrations[j],shifted));
                const Line center = pencil_center(f,X,work.add(curve,X,T));
                const auto result = select_relations(curve,center,P,lifts,anchors,
                    r,h,0,arm.candidates,X,&events);
                assert(!result || *result == expected);
                individual_recovery |= result.has_value();

                if (i + 1 == arms.size() && j + 1 == calibrations.size()) {
                    const Point translated = curve.add(calibrations[j],curve.mul(P,multiplier-1));
                    assert(curve.fr(curve.fr(translated)) == curve.add(translated,T));
                    assert(curve.neg(curve.add(translated,P)) == X);
                    Point frobenius_shift = shifted;
                    for (int power = 0; power < 5; ++power) frobenius_shift = curve.fr(frobenius_shift);
                    for (const Point& equivalent_shift : {frobenius_shift,curve.mul(P,multiplier+r)}) {
                        const Point alternate = curve.neg(curve.add(calibrations[j],equivalent_shift));
                        assert(alternate == X);
                        assert(pencil_center(f,alternate,curve.add(alternate,T)) == center);
                    }
                    ++equal_selectors;
                }
            }
            SignedRelations combined(curve,anchors,r);
            for (const auto& row : rows) combined.add(row);
            int largest_component = 0;
            const auto recovered = combined.solve(largest_component);
            assert(combined.solve_by_elimination() == recovered);
            assert(!individual_recovery || recovered.has_value());
            assert(!recovered || (*recovered == expected && events.covered()));
            arm.unique_rows += rows.size();
            arm.coincidences += events.covered();
            arm.recoveries += recovered.has_value();
            arm.coupled += recovered.has_value() && !individual_recovery;
        }
    }
    assert(equal_selectors == targets);
    for (std::size_t i = 0; i < arms.size(); ++i) {
        const auto& arm = arms[i];
        const auto& c = arm.candidates;
        std::cout << f.p << ' ' << curve.a4[0] << ' ' << r << ' ' << h << ' ' << i
                  << ' ' << multipliers[i][0] << ' ' << multipliers[i][1]
                  << ' ' << targets << ' ' << draws << ' ' << setup.additions
                  << ' ' << c.lines << ' ' << c.split << ' ' << arm.unique_rows
                  << ' ' << arm.coincidences << ' ' << arm.recoveries << ' ' << arm.coupled
                  << ' ' << c.work.additions << ' ' << c.work.square_roots
                  << ' ' << baseline.additions() << ' ' << baseline_work.additions
                  << ' ' << (i + 1 == arms.size() ? equal_selectors : 0) << '\n';
    }
}

void replay_forced_joins(const Curve& curve, const Point& G, const Point& T,
        int u, int r, int h, std::mt19937_64& marking_rng, std::mt19937_64& target_rng,
        std::mt19937_64& center_rng) {
    const Field& f = curve.f;
    const Point O, projected_G = curve.mul(G,h);
    const Anchors anchors{{O,0},{projected_G,1},{curve.neg(projected_G),r-1}};
    const std::vector<Lift> lifts{{O,O},{T,O},{G,projected_G},{curve.add(G,T),projected_G}};
    Point calibration;
    U draws = 0;
    std::uniform_int_distribution<U> marking(1,f.q-1);
    do {
        ++draws;
        calibration = ulmer(f,u,f.p*f.p+1,f.pow(f.idx(marking(marking_rng)),f.p*f.p-1));
    } while (!(curve.fr(curve.fr(calibration)) == curve.add(calibration,T)));

    std::set<int> targets;
    std::uniform_int_distribution<int> sample(2,r-2);
    while (int(targets.size()) < std::min(24,r-3)) targets.insert(sample(target_rng));

    const int inverse_three = inverse(3,r), inverse_h = inverse(h,r);
    CandidateStats seed_stats;
    U seed_targets = 0, forced_lines = 0, active_lines = 0;
    U direct_rows = 0, admitted_rows = 0, seed_solves = 0, direct_solves = 0, admitted_solves = 0;
    Work geometry;
    for (int expected : targets) {
        const Point Q = curve.mul(G,expected);
        const Point P = curve.mul(Q,inverse_three);
        const Point X = curve.neg(curve.add(calibration,P));
        const Line center = pencil_center(f,X,curve.add(X,T));
        std::set<std::array<Point,3>> seed_rows;
        TargetEvents events;
        events.combined_rows = &seed_rows;
        const auto seed = select_relations(curve,center,P,lifts,anchors,r,h,0,seed_stats,X,&events);
        assert(!seed || *seed == expected);
        seed_solves += seed.has_value();
        const auto first = std::find_if(events.columns.begin(),events.columns.end(),
            [&](const Point& column) { return !anchors.count(column); });
        if (first == events.columns.end()) {
            direct_solves += seed.has_value();
            admitted_solves += seed.has_value();
            continue;
        }
        ++seed_targets;
        const Point target = curve.mul(Q,h), negative = curve.neg(P);
        const Point V = *first, F = curve.mul(V,inverse_h);
        auto direct = seed_rows, admitted = seed_rows;
        std::map<Line,std::array<Point,3>> lines;
        for (const auto& lift : lifts) {
            const Point S = curve.add(lift.point,negative);
            for (const Point& factor : {F,curve.neg(F)}) {
                const Point projected = curve.mul(factor,h);
                const Point complement = curve.add(target,curve.neg(curve.add(lift.anchor,projected)));
                std::array<Point,3> row{lift.anchor,projected,complement};
                std::sort(row.begin(),row.end());
                direct_rows += direct.insert(row).second;
                for (const Point& representative : {factor,curve.add(factor,T)}) {
                    const Point R = curve.add(representative,negative);
                    const Line line = rational_projective(f,S == R ? tangent_at(curve,S)
                        : cross(f,coordinates(f,S),coordinates(f,R)));
                    const auto [existing,unique] = lines.emplace(line,row);
                    assert(existing->second == row);
                    if (!unique) continue;
                    ++forced_lines;
                    const auto residual = other_intersections(curve,line,S,geometry);
                    assert(residual && ((*residual)[0] == R || (*residual)[1] == R));
                    std::array<Point,3> actual{lift.anchor,{},{}};
                    for (int i = 0; i < 2; ++i) actual[i+1] = curve.mul(curve.add((*residual)[i],P),h);
                    std::sort(actual.begin(),actual.end());
                    assert(actual == row);
                    const auto forced_center = sample_external_on_line(curve,line,center_rng);
                    if (!invert_active_center(curve,forced_center)) continue;
                    ++active_lines;
                    admitted_rows += admitted.insert(actual).second;
                }
            }
        }
        auto solve = [&](const std::set<std::array<Point,3>>& rows) {
            SignedRelations relations(curve,anchors,r);
            for (const auto& row : rows) relations.add(row);
            int component = 0;
            const auto result = relations.solve(component);
            assert(relations.solve_by_elimination() == result);
            assert(!result || *result == expected);
            return result.has_value();
        };
        const bool direct_solve = solve(direct), admitted_solve = solve(admitted);
        assert((!seed || admitted_solve) && (!admitted_solve || direct_solve));
        direct_solves += direct_solve;
        admitted_solves += admitted_solve;
    }
    std::cout << f.p << ' ' << curve.a4[0] << ' ' << r << ' ' << h << ' ' << targets.size()
              << ' ' << draws << ' ' << seed_targets << ' ' << seed_stats.rows
              << ' ' << forced_lines << ' ' << active_lines
              << ' ' << direct_rows << ' ' << admitted_rows << ' ' << seed_solves
              << ' ' << direct_solves << ' ' << admitted_solves << '\n';
}

void replay_branch_conditioned(const Curve& curve, const Point& G, const Point& T,
        int u, int r, int h, std::mt19937_64& rng) {
    const Field& f = curve.f;
    const Point O, negative_G = curve.neg(G), projected_G = curve.mul(G,h);
    const Anchors anchors{{O,0},{projected_G,1},{curve.neg(projected_G),r-1}};
    const std::vector<Lift> lifts{{O,O},{T,O},{G,projected_G},{curve.add(G,T),projected_G}};
    std::uniform_int_distribution<U> sample(1,f.q-1);
    Point A;
    U draws = 0;
    do {
        ++draws;
        A = ulmer(f,u,f.p*f.p+1,f.pow(f.idx(sample(rng)),f.p*f.p-1));
    } while (!(curve.fr(curve.fr(A)) == curve.add(A,T)));

    struct Arm {
        CandidateStats secondary;
        U pencils = 0, new_rows = 0, fresh_columns = 0, solved = 0, added_solves = 0;
    };
    std::array<Arm,2> arms;
    Work common;
    U targets = 0, split_seeds = 0, seed_solves = 0;
    const int inverse_three = inverse(3,r);
    auto unsigned_point = [&](const Point& point) {
        return std::min(point,curve.neg(point));
    };
    auto check_rank = [&](const std::set<std::array<Point,3>>& rows) {
        SignedRelations relations(curve,anchors,r);
        for (const auto& row : rows) relations.add(row);
        int largest = 0;
        const auto result = relations.solve(largest);
        assert(relations.solve_by_elimination() == result);
        return result;
    };
    auto center_at = [&](const Point& offset, Work& work) {
        const Point X = curve.neg(work.add(curve,A,offset));
        return std::pair{pencil_center(f,X,work.add(curve,X,T)),X};
    };

    Point multiple;
    for (int k = 1; k < r; ++k) {
        multiple = curve.add(multiple,G);
        const int expected = mod(3LL*k,r);
        if (expected == 1 || expected == r-1) continue;
        ++targets;
        const Point Q = curve.mul(multiple,3);
        const Point P = common.scale(curve,Q,inverse_three);
        assert(P == multiple);
        const Point known = curve.neg(P);
        const auto seed_center = center_at(P,common).first;
        const Projective center_coordinates{f.of(seed_center[0]),f.of(seed_center[1]),f.of(seed_center[2])};
        const Line seed_line = rational_projective(f,cross(f,center_coordinates,coordinates(f,known)));
        const auto residual = other_intersections(curve,seed_line,known,common);
        if (!residual) continue;
        ++split_seeds;
        const Point projected_P = common.scale(curve,P,h);
        std::array<Point,3> seed{O,{},{}};
        for (int i = 0; i < 2; ++i)
            seed[i+1] = common.add(curve,common.scale(curve,(*residual)[i],h),projected_P);
        assert(curve.add(seed[1],seed[2]) == curve.mul(Q,h));
        const std::set<Point> seed_columns{unsigned_point(seed[1]),unsigned_point(seed[2])};
        std::sort(seed.begin(),seed.end());
        const auto seed_answer = check_rank({seed});
        assert(!seed_answer || *seed_answer == expected);
        seed_solves += seed_answer.has_value();

        for (std::size_t arm_index = 0; arm_index < arms.size(); ++arm_index) {
            auto& arm = arms[arm_index];
            auto& work = arm.secondary.work;
            std::set<std::array<Point,3>> rows{seed};
            TargetEvents events;
            events.columns = seed_columns;
            events.combined_rows = &rows;
            events.branch = known == (*residual)[0] || known == (*residual)[1]
                || (*residual)[0] == (*residual)[1];
            events.anchor = std::any_of(seed_columns.begin(),seed_columns.end(),
                [&](const Point& column) { return anchors.count(column) != 0; });
            events.repeated = seed_columns.size() != 2;
            const std::array<Point,2> shifts = arm_index == 0 ? *residual : std::array<Point,2>{G,negative_G};
            std::set<Line> centers;
            for (const auto& shift : shifts) {
                const auto [center,X] = center_at(work.add(curve,P,shift),work);
                if (!centers.insert(center).second) continue;
                ++arm.pencils;
                select_relations(curve,center,P,lifts,anchors,r,h,0,arm.secondary,X,&events);
            }
            arm.new_rows += rows.size()-1;
            arm.fresh_columns += std::count_if(events.columns.begin(),events.columns.end(),
                [&](const Point& column) { return !seed_columns.count(column) && !anchors.count(column); });
            const auto result = check_rank(rows);
            assert(!seed_answer || result);
            assert(!result || (*result == expected && events.covered()));
            arm.solved += result.has_value();
            arm.added_solves += result.has_value() && !seed_answer;
        }
    }
    for (std::size_t i = 0; i < arms.size(); ++i) {
        const auto& arm = arms[i];
        const auto& stats = arm.secondary;
        std::cout << f.p << ' ' << curve.a4[0] << ' ' << r << ' ' << h << ' ' << i
                  << ' ' << targets << ' ' << split_seeds << ' ' << seed_solves << ' ' << draws
                  << ' ' << common.additions << ' ' << common.square_roots
                  << ' ' << arm.pencils << ' ' << stats.lines << ' ' << stats.split
                  << ' ' << arm.new_rows << ' ' << arm.fresh_columns
                  << ' ' << arm.solved << ' ' << arm.added_solves
                  << ' ' << stats.work.additions << ' ' << stats.work.square_roots << '\n';
    }
}

enum class RankReplay { surface_only, matched_null, witnesses, correction_audit, bank_closure, bank_growth };

class RecenteredAudit {
public:
    RecenteredAudit(const Curve& curve, const Anchors& anchors, int r)
        : curve_(curve), anchors_(anchors), r_(r) {}

    void observe(const std::map<std::array<Point,3>,Point>& rows, std::optional<int> full) {
        SignedRelations actual(curve_,anchors_,r_), known(curve_,anchors_,r_),
            isolated(curve_,anchors_,r_);
        for (const auto& [points,correction] : rows) {
            actual.add_recentered(points,correction);
            isolated.add_recentered(points,correction,true);
            if (anchors_.count(correction)) known.add_recentered(points,correction);
        }
        const auto core = actual.strip_private_columns();
        assert(actual.solve_by_elimination(false,&core.retained) == full);
        assert(actual.solve_by_elimination(true,&core.retained) == full);
        const auto narrow = actual.solve_by_elimination(false,&core.narrow);
        const auto known_result = known.solve_by_elimination();
        const auto isolated_result = isolated.solve_by_elimination();
        assert(!narrow || narrow == full);
        assert(!isolated_result || isolated_result == full);
        assert(!known_result || known_result == isolated_result);
        assert(known.solve_by_elimination(true) == known_result);
        assert(isolated.solve_by_elimination(true) == isolated_result);

        ++transcripts_;
        all_rows_ += rows.size();
        wide_rows_ += core.wide_rows;
        core_rows_ += core.row_count;
        core_wide_ += core.wide_retained;
        empty_core_ += core.row_count == 0;
        largest_component_ = std::max(largest_component_,core.largest_component);
        if (full) largest_solving_component_ = std::max(largest_solving_component_,core.largest_component);
        full_ += full.has_value();
        narrow_ += narrow.has_value();
        known_ += known_result.has_value();
        isolated_ += isolated_result.has_value();
    }

    void report(int h, U targets, U seeded, U seed_solves, U budget_solves) const {
        assert(transcripts_ == seeded);
        std::cout << curve_.f.p << ' ' << curve_.a4[0] << ' ' << r_ << ' ' << h
                  << ' ' << targets << ' ' << seeded << ' ' << seed_solves
                  << ' ' << all_rows_ << ' ' << wide_rows_ << ' ' << core_rows_
                  << ' ' << core_wide_ << ' ' << empty_core_
                  << ' ' << largest_component_ << ' ' << largest_solving_component_
                  << ' ' << full_ << ' ' << narrow_ << ' ' << known_ << ' ' << isolated_
                  << ' ' << budget_solves << '\n';
    }

private:
    const Curve& curve_;
    const Anchors& anchors_;
    int r_;
    U transcripts_ = 0, all_rows_ = 0, wide_rows_ = 0, core_rows_ = 0, core_wide_ = 0, empty_core_ = 0;
    std::size_t largest_component_ = 0, largest_solving_component_ = 0;
    U full_ = 0, narrow_ = 0, known_ = 0, isolated_ = 0;
};

class PointBankClosure {
public:
    using Triple = std::array<Point,3>;
    using Rows = std::map<Triple,Point>;

    PointBankClosure(const Curve& curve, const Anchors& anchors, const Point& projected_G,
            const Point& spread, int r, bool random_controls = true)
        : curve_(curve), anchors_(anchors), generator_(projected_G), primary_{Point{},projected_G,spread},
          r_(r), selected_(r,false), random_banks_(20261229+65536ULL*curve.f.p+curve.a4[0]) {
        std::set<int> known;
        for (const auto& entry : anchors_) known.insert(entry.second);
        std::vector<int> targets;
        for (int k = 1; k < r_; ++k)
            if (!known.count(mod(3LL*k,r_))) targets.push_back(k);
        std::mt19937_64 select_targets(20261228+65536ULL*curve.f.p+curve.a4[0]);
        std::shuffle(targets.begin(),targets.end(),select_targets);
        targets.resize(std::min<std::size_t>(128,targets.size()));
        for (const int k : targets) selected_[k] = true;

        if (!random_controls) return;
        Point point;
        for (int k = 0; k < r_; ++k) {
            subgroup_.push_back(point);
            assert(indices_.emplace(point,k).second);
            point = curve_.add(point,generator_);
        }
        assert(point.infinity);
        for (const auto& [anchor,scalar] : anchors_) assert(indices_.at(anchor) == scalar);
    }

    bool selected(int k) const { return selected_[k]; }

    void observe_two_centers(const Point& target, int expected, const Rows& rows,
            bool solved, U prefix_adds, U baseline) {
        const auto offsets = offsets_in(rows);
        const auto bank = points_in(rows,offsets);
        two_centers_.observe(close(rows,bank,offsets,target,expected,solved),prefix_adds,baseline);
    }

    void observe(const Point& target, int expected, const Triple& seed, const Rows& rows,
            bool seed_solved, bool surface_solved, U seed_adds, U surface_adds, U baseline) {
        const auto offsets = offsets_in(rows);
        const Rows seed_row{{seed,Point{}}};
        const std::set<Point> seed_offsets(seed.begin(),seed.end());
        const auto seed_bank = points_in(seed_row,seed_offsets);
        const auto full_bank = points_in(rows,offsets);
        const auto seed_closed = close(seed_row,seed_bank,seed_offsets,target,expected,seed_solved);
        const auto closed = close(rows,full_bank,offsets,target,expected,surface_solved);
        const auto zero_closed = close(seed_row,full_bank,{Point{}},target,expected,seed_solved);

        seed_solves_ += seed_solved;
        surface_solves_ += surface_solved;
        seed_path_.observe(seed_closed,seed_adds,baseline);
        full_path_.observe(closed,surface_adds,baseline);
        zero_path_.observe(zero_closed,surface_adds,baseline);
        assert(!zero_closed.first || closed.first);
        surface_rows_ += rows.size();
        closed_rows_ += closed.rows;
        core_rows_ += closed.core.row_count;
        largest_core_ = std::max(largest_core_,closed.core.largest_component);
        baseline_adds_ += baseline;
        compare_random_banks(expected,points_in(seed_row,offsets),offsets,full_bank.size());
    }

    void report(int h, U all_targets, U seeded) const {
        assert(seeded == seed_path_.transcripts && seeded == full_path_.transcripts
            && seeded == two_centers_.transcripts && seeded == zero_path_.transcripts);
        assert(all_targets == U(std::count(selected_.begin(),selected_.end(),true)));
        std::cout << curve_.f.p << ' ' << curve_.a4[0] << ' ' << r_ << ' ' << h
                  << ' ' << all_targets << ' ' << seeded << ' ' << seed_solves_ << ' ' << surface_solves_
                  << ' ' << seed_path_.solves << ' ' << full_path_.solves << ' ' << seed_path_.within << ' ' << full_path_.within
                  << ' ' << surface_rows_ << ' ' << closed_rows_ << ' ' << core_rows_ << ' ' << largest_core_
                  << ' ' << seed_path_.completion_adds << ' ' << full_path_.completion_adds
                  << ' ' << seed_path_.prefix_adds << ' ' << full_path_.prefix_adds
                  << ' ' << baseline_adds_ << ' ' << random_rows_;
        for (const U count : random_solves_) std::cout << ' ' << count;
        std::cout << ' ' << seed_path_.first_adds << ' ' << full_path_.first_adds;
        for (const auto& path : {two_centers_,zero_path_})
            std::cout << ' ' << path.solves << ' ' << path.within << ' ' << path.prefix_adds
                      << ' ' << path.completion_adds << ' ' << path.first_adds;
        std::cout << '\n';
    }

private:
    friend class GrowingBankClosure;
    friend class SeedCostReplay;

    struct Completion {
        std::optional<U> first;
        std::optional<int> answer;
        U additions = 0, rows = 0;
        SignedRelations::Core core;
    };

    struct Path {
        U transcripts = 0, solves = 0, within = 0, first_adds = 0, completion_adds = 0, prefix_adds = 0;

        void observe(const Completion& result, U prefix, U baseline) {
            ++transcripts;
            solves += result.first.has_value();
            within += result.first && prefix+*result.first <= baseline;
            if (result.first) first_adds += prefix+*result.first;
            completion_adds += result.additions;
            prefix_adds += prefix;
        }
    };

    static std::set<Point> offsets_in(const Rows& rows) {
        std::set<Point> offsets;
        for (const auto& entry : rows) offsets.insert(entry.second);
        return offsets;
    }

    std::set<Point> points_in(const Rows& rows, const std::set<Point>& offsets) const {
        std::set<Point> bank;
        auto add = [&](const Point& point) {
            bank.insert(point);
            bank.insert(curve_.neg(point));
        };
        for (const auto& anchor : anchors_) add(anchor.first);
        for (const auto& offset : offsets) add(offset);
        for (const auto& entry : rows)
            for (const auto& point : entry.first) add(point);
        return bank;
    }

    Completion close(Rows rows, const std::set<Point>& bank, const std::set<Point>& offsets,
            const Point& target, int expected, bool already_solved, Rows* completed = nullptr,
            bool stop_at_first = false) const {
        SignedRelations system(curve_,anchors_,r_);
        for (const auto& [points,correction] : rows) system.add_recentered(points,correction);
        Completion out;
        if (already_solved) out.first = 0;
        if (stop_at_first && out.first) {
            out.answer = system.solve_by_elimination();
            return out;
        }
        Work work;
        for (const auto& offset : offsets) {
            const Point corrected = offset.infinity ? target
                : work.add(curve_,target,work.scale(curve_,offset,3));
            for (const auto& anchor : primary_) {
                const Point sum = anchor.infinity ? corrected : work.add(curve_,corrected,curve_.neg(anchor));
                for (const auto& first : bank) {
                    const Point last = first.infinity ? sum : work.add(curve_,sum,curve_.neg(first));
                    if (last < first || !bank.count(last)) continue;
                    {
                        const PauseFieldCount check(stop_at_first);
                        assert(curve_.add(curve_.add(anchor,first),last) == corrected);
                    }
                    Triple points{anchor,first,last};
                    std::sort(points.begin(),points.end());
                    const auto [it,inserted] = rows.emplace(points,offset);
                    assert(it->second == offset);
                    if (!inserted) continue;
                    system.add_recentered(points,offset);
                    if (!out.first) {
                        const auto answer = system.solve_by_elimination();
                        if (answer) {
                            out.first = work.additions;
                            if (stop_at_first) {
                                const PauseFieldCount check;
                                assert(*answer == expected && curve_.mul(generator_,*answer) == target);
                                out.answer = answer;
                                out.additions = work.additions;
                                out.rows = rows.size();
                                return out;
                            }
                        }
                    }
                }
            }
        }
        const PauseFieldCount check(stop_at_first);
        const auto answer = system.solve_by_elimination(true);
        out.answer = answer;
        assert(bool(answer) == bool(out.first));
        assert(!answer || (*answer == expected && curve_.mul(generator_,*answer) == target));
        out.additions = work.additions;
        out.rows = rows.size();
        out.core = system.strip_private_columns();
        assert(system.solve_by_elimination(false,&out.core.retained) == answer);
        if (completed) *completed = std::move(rows);
        return out;
    }

    void compare_random_banks(int target, const std::set<Point>& required,
            const std::set<Point>& offsets, std::size_t size) {
        assert(size%2 == 1 && required.size()%2 == 1 && required.size() <= size);
        std::vector<int> optional_labels;
        for (int x = 1; x <= r_/2; ++x)
            if (!required.count(subgroup_[x])) optional_labels.push_back(x);
        for (auto& solves : random_solves_) {
            std::vector<int> selected;
            std::sample(optional_labels.begin(),optional_labels.end(),std::back_inserter(selected),
                (size-required.size())/2,random_banks_);
            std::vector<int> bank;
            std::vector<bool> member(r_,false);
            auto insert = [&](int x) {
                assert(!member[x]);
                member[x] = true;
                bank.push_back(x);
            };
            for (const auto& point : required) insert(indices_.at(point));
            for (const int x : selected) {
                insert(x);
                insert(r_-x);
            }
            assert(bank.size() == size);
            SignedRelations system(curve_,anchors_,r_);
            std::set<std::array<int,3>> seen;
            for (const auto& correction : offsets)
                for (const auto& anchor : primary_) {
                    const int a = indices_.at(anchor);
                    const int sum = mod(target+3LL*indices_.at(correction)-a,r_);
                    for (const int x : bank) {
                        const int y = mod(sum-x,r_);
                        if (y < x || !member[y]) continue;
                        std::array<int,3> row{a,x,y};
                        std::sort(row.begin(),row.end());
                        if (seen.insert(row).second)
                            system.add_recentered({subgroup_[a],subgroup_[x],subgroup_[y]},correction);
                    }
                }
            const auto answer = system.solve_by_elimination();
            assert(answer == system.solve_by_elimination(true));
            assert(!answer || (*answer == target && curve_.mul(generator_,*answer) == subgroup_[target]));
            solves += answer.has_value();
            random_rows_ += seen.size();
        }
    }

    const Curve& curve_;
    const Anchors& anchors_;
    Point generator_;
    std::array<Point,3> primary_;
    int r_;
    std::vector<bool> selected_;
    std::vector<Point> subgroup_;
    std::map<Point,int> indices_;
    std::mt19937_64 random_banks_;
    U seed_solves_ = 0, surface_solves_ = 0;
    U surface_rows_ = 0, closed_rows_ = 0, core_rows_ = 0, largest_core_ = 0;
    U baseline_adds_ = 0, random_rows_ = 0;
    Path seed_path_, two_centers_, full_path_, zero_path_;
    std::array<U,8> random_solves_{};
};

struct FieldCost {
    U mul = 0, reductions = 0, additions = 0;

    FieldCost& operator+=(const FieldCost& other) {
        mul += other.mul;
        reductions += other.reductions;
        additions += other.additions;
        return *this;
    }

    FieldCost operator+(const FieldCost& other) const {
        FieldCost result = *this;
        result += other;
        return result;
    }
};

class CountFieldCost {
public:
    CountFieldCost() : previous_(counters) {
        counters.reset();
        counters.on = true;
    }
    ~CountFieldCost() { counters = previous_; }
    FieldCost cost() const { return {counters.fp_mul,counters.fp_reduce,counters.group_add}; }

private:
    Counters previous_;
};

// Formal seed (0, x, k-x). Each equation is recorded as an affine
// function of k and x that vanishes exactly when the row is available.
class SeedSupport {
    struct Form {
        int target, residual;
        std::int64_t constant;

        Form operator+(Form other) const {
            return {target+other.target,residual+other.residual,constant+other.constant};
        }
        Form operator-(Form other) const {
            return {target-other.target,residual-other.residual,constant-other.constant};
        }
    };

public:
    SeedSupport(int r, const std::set<int>& known, int spread) : r_(r) {
        const Form zero{}, x{0,1,0}, y{1,-1,0}, k{1,0,0};
        std::vector<Form> bank{x,zero-x,y,zero-y};
        for (int scalar : known) {
            const Form anchor{0,0,scalar};
            bank.push_back(anchor);
            add(x - anchor);
            add(y - anchor);
        }
        add(x - y);
        add(x + y);
        for (const Form offset : {zero,x,y}) {
            const Form corrected = k + offset + offset + offset;
            for (int a : {0,1,spread})
                for (const auto& first : bank)
                    for (const auto& last : bank)
                        add(corrected - Form{0,0,a} - first - last);
        }

        for (auto left = slopes_.begin(); left != slopes_.end(); ++left) {
            const auto& [m, intercepts] = *left;
            for (auto right = std::next(left); right != slopes_.end(); ++right) {
                const int scale = inverse(mod(m-right->first,r_),r_);
                for (int c : intercepts)
                    for (int d : right->second) {
                        const int target = mod(1LL*(d-c)*scale,r_);
                        if (independent_.count(target) || known.count(target)) continue;
                        intersections_[target].insert(mod(1LL*m*target+c,r_));
                    }
            }
        }
        for (int scalar : known) independent_.erase(scalar);

        // A row independent of the split uses three anchors or a
        // negated seed pair with a primary anchor.
        std::set<int> direct;
        for (int a : {0,1,spread}) {
            direct.insert(mod(1LL*a*inverse(2,r_),r_));
            for (int b : known)
                for (int c : known) direct.insert(mod(1LL*a+b+c,r_));
        }
        for (int scalar : known) direct.erase(scalar);
        assert(independent_ == direct);
    }

    bool accepts(int k, int x) const {
        if (independent_.count(k)) return true;
        const auto it = intersections_.find(k);
        return it != intersections_.end() && it->second.count(x);
    }

    bool independent(int k) const { return independent_.count(k); }

    std::size_t splits(int k) const {
        if (independent(k)) return r_;
        const auto it = intersections_.find(k);
        return it == intersections_.end() ? 0 : it->second.size();
    }

    void report() const {
        U pairs = 0, largest = 0;
        for (const auto& [target,values] : intersections_) {
            pairs += values.size();
            largest = std::max(largest,U(values.size()));
            for (int x : values) assert(values.count(mod(target-x,r_)));
        }
        std::cout << ' ' << independent_.size() << ' ' << intersections_.size()
                  << ' ' << pairs << ' ' << largest;
    }

private:
    void add(Form condition) {
        const int constant = mod(condition.constant,r_);
        if (condition.residual == 0) {
            if (condition.target != 0)
                independent_.insert(mod(-1LL*constant*inverse(mod(condition.target,r_),r_),r_));
            return;
        }
        const int scale = inverse(mod(-condition.residual,r_),r_);
        const int slope = mod(1LL*scale*condition.target,r_);
        slopes_[slope].insert(mod(1LL*scale*constant,r_));
    }

    int r_;
    std::map<int,std::set<int>> slopes_, intersections_;
    std::set<int> independent_;
};

enum class SeedCenter { quartic, subfield, quotient, fixed_subfield, fixed_quotient, paired };

class SeedCostReplay {
    struct Markings {
        std::array<Point,4> points;
        std::array<FieldCost,4> costs;
        U draws = 0;
    };

    struct Trial {
        bool seeded;
        std::optional<int> answer;
        FieldCost cost;
    };

    struct Totals {
        U seeded = 0, solved = 0, mul_cap = 0, group_cap = 0, cold_mul_cap = 0;
        FieldCost work, fallback;
    };

public:
    static void support(Curve curve, const Point& G, const Point& T, int u, int r, int h,
            std::mt19937_64* rng) {
        const Curve reference = curve;
        curve.f.use_tower_arithmetic();
        const auto [radius,spread] = anchor_bounds(r);
        const std::set<int> known = support_anchors(r,radius,spread);
        const SeedSupport prediction(r,known,spread);
        const Point generator = curve.mul(G,h);
        std::vector<Point> points(r);
        std::map<Point,int> index;
        Anchors anchors;
        for (int k = 0; k < r; ++k) {
            if (k) points[k] = curve.add(points[k-1],generator);
            assert(index.emplace(points[k],k).second);
            if (known.count(k)) anchors.emplace(points[k],k);
        }
        const PointBankClosure bank(curve,anchors,generator,points[spread],r,false);
        std::cout << curve.f.p << ' ' << curve.a4[0] << ' ' << r << ' ' << r-known.size();
        prediction.report();

        U checked = 0, solved = 0, independent = 0, blind_numerator = 0;
        const auto check = [&](int k, PointBankClosure::Triple seed) {
            const int x = index.at(seed[1]);
            assert(seed[0].infinity && curve.add(seed[1],seed[2]) == points[k]);
            std::sort(seed.begin(),seed.end());
            const PointBankClosure::Rows row{{seed,Point{}}};
            const std::set<Point> offsets(seed.begin(),seed.end());
            SignedRelations first(curve,anchors,r);
            first.add(seed);
            const auto closed = bank.close(row,bank.points_in(row,offsets),offsets,
                points[k],k,first.solve_by_elimination().has_value(),nullptr,true);
            assert(closed.answer.has_value() == prediction.accepts(k,x));
            assert(!closed.answer || *closed.answer == k);
            ++checked;
            solved += closed.answer.has_value();
            independent += prediction.independent(k);
            blind_numerator += prediction.splits(k);
        };
        if (rng) {
            const Markings markings = calibrate(reference,curve,T,u,*rng);
            for (int scalar = 1; scalar < r; ++scalar) {
                if (!bank.selected(scalar)) continue;
                const int k = mod(3LL*scalar,r);
                const Point P = curve.mul(G,scalar);
                const Point X = curve.neg(curve.add(markings.points[1],P));
                const Line center = subfield_center(curve.f,X);
                const auto seed = split_seed(curve,center,P,curve.neg(P),h);
                if (seed) check(k,*seed);
            }
        } else {
            for (int k = 1; k < r; ++k) {
                if (known.count(k)) continue;
                for (int x = 0; x < r; ++x)
                    check(k,{Point{},points[x],points[mod(k-x,r)]});
            }
            assert(checked == (r-known.size())*r && solved*r == blind_numerator);
        }
        std::cout << ' ' << checked << ' ' << solved << ' ' << independent
                  << ' ' << blind_numerator << '\n';
    }

    // Projected trace c[h]P and a first split at the unit.
    // Only the opposite pencil supplies previously unspecified factors.
    static void trace_split(Curve curve, const Point& G, const Point& T, int u, int r, int h) {
        curve.f.use_tower_arithmetic();
        const auto& f = curve.f;
        const auto quotient = quotient_model(curve);
        assert(h == 8 && r%2);
        const auto [radius,spread] = anchor_bounds(r);
        const auto known = support_anchors(r,radius,spread);
        const SeedSupport support(r,known,spread);
        const Point generator = curve.mul(G,h);
        Anchors anchors;
        std::vector<Point> points(r);
        std::map<Point,int> index;
        for (int i = 0; i < r; ++i) {
            if (i) points[i] = curve.add(points[i-1],generator);
            assert(index.emplace(points[i],i).second);
            if (known.count(i)) anchors.emplace(points[i],i);
        }
        const PointBankClosure bank(curve,anchors,generator,points[spread],r,false);

        // One nonimage cofactor point and all four rational two-torsion
        // shifts exhaust the nonimage half of the order-eight cofactor.
        Work setup;
        int probes = 0;
        Point base;
        for (int x = 1; x < f.p; ++x) {
            ++probes;
            if (f.pow(f.of(x),(f.p-1)/2) != f.of(-1)) continue;
            const int rhs = f.pm(x,f.m(f.pm(x,x+quotient.a2[0])+quotient.a4[0]));
            const auto y = prime_root(f,rhs,setup);
            if (!y) continue;
            base = quotient.mul({f.of(x),f.of(*y),false},r);
            break;
        }
        std::set<Point> offsets{base};
        for (int x : {0,f.pm(u+1,u+1),f.pm(u-1,u-1)}) {
            const Point torsion{f.of(x),f.of(0),false};
            assert(quotient.on(torsion));
            offsets.insert(quotient.add(base,torsion));
        }
        assert(offsets.size() == 4);
        for (const auto& offset : offsets) {
            assert(!offset.infinity && quotient.mul(offset,h).infinity);
            assert(f.pow(offset.x,(f.p-1)/2) == f.of(-1));
        }

        struct Arm {
            U attempts = 0, lifts = 0, splits = 0, seeded = 0;
            PairCounts actual;
            std::array<PairCounts,8> controls{};
        };
        std::array<Arm,3> arms{};
        const std::array<int,3> coefficients{3,0,-4};
        std::mt19937_64 rng(20261215+65536ULL*f.p+curve.a4[0]);
        std::uniform_int_distribution<int> draw(0,r-1);
        const int inverse_h = inverse(h,r), half = inverse(2,r);
        ActiveCenterCount scan(curve,h*r);
        U targets = 0, direct = 0;
        Point P;
        for (int scalar = 1; scalar < r; ++scalar) {
            P = curve.add(P,G);
            if (!bank.selected(scalar) || anchors.count(points[scalar])) continue;
            ++targets;
            const int k = mod(3LL*scalar,r);
            const Point target = curve.mul(P,3*h), S = curve.neg(P);
            const Seed unit{Point{},generator,curve.add(target,curve.neg(generator))};
            const Line first = forced_line(curve,P,generator,inverse_h);
            const Point image = quotient_image(curve,P), J = quotient.add(image,image);
            // Reference only. The conjugate sum cancels both copies
            // of B_0. Never use the scan to select an offset or seed.
            std::vector<Point> reference;
            scan.count(first,nullptr,&reference);
            std::set<Point> thirds;
            for (const auto& point : reference) {
                const Point third = quotient.neg(quotient.add(point,quotient.fr(point)));
                if (!thirds.insert(third).second)
                    throw std::logic_error("repeated first-line third point");
            }
            const bool baseline = support.accepts(k,1);
            direct += baseline;
            const auto grade = [&](const std::vector<Seed>& seeds, PairCounts& tally) {
                bool single = false;
                for (const auto& seed : seeds) {
                    assert(curve.add(seed[1],seed[2]) == target);
                    single |= support.accepts(k,index.at(seed[1]));
                }
                const auto result = complete_pool(bank,seeds,k);
                assert(!result || *result == k);
                assert(!single || result);
                assert(seeds.size() != 1 || result.has_value() == baseline);
                tally.single_union += single;
                tally.pooled += result.has_value();
            };
            for (int i = 0; i < 3; ++i) {
                const int c = coefficients[i];
                auto& arm = arms[i];
                const Point shift = quotient.mul(image,mod(1LL*c*half,r));
                std::vector<Seed> seeds{unit};
                for (const auto& offset : offsets) {
                    ++arm.attempts;
                    const Point U0 = quotient.add(offset,shift);
                    const Point B = quotient.add(U0,J);
                    assert(c != -4 || B == offset);
                    // Undo B_0 in the plane embedding and intersect its
                    // chord with the prescribed first line.
                    const Point D = quotient.add(B,T);
                    assert(!D.infinity && D.x != F{});
                    const Projective chord{f.of(2*curve.a4[0]),f.sub(curve.a2,D.x),
                                           f.mul(D.y,f.inv(D.x))};
                    const Projective line{f.of(first[0]),f.of(first[1]),f.of(first[2])};
                    const Line center = rational_projective(f,cross(f,line,chord));
                    const auto X = invert_active_center(curve,center);
                    if (X.has_value() != (thirds.count(B) == 1))
                        throw std::logic_error("trace-conditioned incidence disagrees");
                    if (!X) continue;
                    ++arm.lifts;
                    const Point A = curve.neg(curve.add(*X,P));
                    assert(curve.fr(curve.fr(A)) == curve.add(A,T));
                    assert(quotient_image(curve,curve.add(A,curve.fr(A))) == U0);
                    assert(curve.mul(trace(curve,A),h) == curve.mul(P,h*mod(c,r)));
                    const F z = f.mul(A.x,f.inv(f.of(u)));
                    const int d = f.p*f.p+1;
                    assert(f.pow(z,d) == f.of(1));
                    const Point mark = ulmer(f,u,d,z);
                    assert(mark == A || curve.neg(mark) == A);
                    const auto check = split_seed(curve,center,P,S,h).value();
                    assert(check[1] == generator || check[2] == generator);
                    assert(curve.add(check[1],check[2]) == target);
                    const Point other = curve.add(A,S);
                    const Line second = pencil_center(f,other,curve.add(other,T));
                    if (auto seed = split_seed(curve,second,P,S,h)) {
                        ++arm.splits;
                        seeds.push_back(*seed);
                    }
                }
                arm.seeded += seeds.size() > 1;
                grade(seeds,arm.actual);
                for (auto& control : arm.controls) {
                    std::vector<Seed> random{unit};
                    for (std::size_t j = 1; j < seeds.size(); ++j) {
                        const Point factor = points[draw(rng)];
                        random.push_back({Point{},factor,curve.add(target,curve.neg(factor))});
                    }
                    grade(random,control);
                }
            }
        }
        for (int i = 0; i < 3; ++i) {
            const auto& arm = arms[i];
            std::cout << f.p << ' ' << curve.a4[0] << ' ' << r << ' ' << coefficients[i]
                      << ' ' << probes << ' ' << setup.square_roots << ' ' << targets
                      << ' ' << direct << ' ' << arm.attempts << ' ' << arm.lifts
                      << ' ' << arm.splits << ' ' << arm.seeded;
            const auto report = [](const PairCounts& item) {
                std::cout << ' ' << item.single_union << ' ' << item.pooled;
            };
            report(arm.actual);
            for (const auto& control : arm.controls) report(control);
            std::cout << '\n';
        }
    }

    // Complete second-digit blocks. The classifier only sees the
    // three ordered pair counts, the leading sign, length and fiber.
    static void interval_counts(Curve curve, const Point& G, int u, int r, int h) {
        curve.f.use_tower_arithmetic();
        const auto quotient = quotient_model(curve);
        const Point image = quotient_image(curve,G);
        const Point generator = curve.mul(G,h);
        const int inverse_h = inverse(h,r), third = inverse(3,r);
        int largest = 0, span = 1;
        while (span <= r/3) {
            span *= 3;
            ++largest;
        }
        assert(largest >= 4);
        using Triple = std::array<int,3>;
        const auto credit = [](const Triple& choices, const Triple& held) {
            const int best = *std::max_element(choices.begin(),choices.end());
            const int unit = 6/std::count(choices.begin(),choices.end(),best);
            int score = 0;
            for (int i = 0; i < 3; ++i)
                if (choices[i] == best) score += unit*held[i];
            return score;
        };
        for (int length : {largest-1,largest}) for (int sign : {-1,1}) {
            const int width = span/(length == largest ? 9 : 27);
            const int start = 1+sign*3*width-(3*width-1)/2;
            const Point prefix = sign > 0 ? generator : curve.neg(generator);
            std::array<Triple,27> train{}, held{};
            InterpolationWork work;
            for (int j = 0; j < 3; ++j) {
                const int digit = j-1;
                for (int q = 0; q < width; ++q) {
                    const int k = mod(start+j*width+q,r);
                    const auto digits = prefix_digits(k,r);
                    assert(k && int(digits.size()) == length && digits.back() == sign);
                    assert(digits[length-2] == digit);
                    const Point P = curve.mul(G,mod(1LL*k*third,r));
                    const Point J = quotient_image(curve,curve.add(P,P));
                    const Line first = forced_line(curve,P,prefix,inverse_h);
                    const JointInterpolation section(curve,quotient,image,J,first,work);
                    int code = 0;
                    for (int d = -1; d <= 1; ++d) {
                        const Point candidate = curve.mul(generator,mod(3*sign+d,r));
                        const Line second = forced_line(curve,P,candidate,inverse_h);
                        const int pairs = verify_joint(curve,P,u,h,section,first,second,
                            std::nullopt,&prefix,&candidate);
                        assert(pairs <= 2);
                        code = 3*code+pairs;
                    }
                    ++(q%3 ? train : held)[code][j];
                }
            }
            const auto row = [&](char kind) {
                std::cout << kind << ' ' << curve.f.p << ' ' << curve.a4[0] << ' '
                          << r << ' ' << length << ' ' << sign;
            };
            int optimistic = 0, naive = 0, fitted = 0;
            Triple total_train{}, total_held{};
            for (int i = 0; i < 27; ++i) {
                const Triple tuple{i/9,i/3%3,i%3};
                Triple all{};
                row('T');
                for (const auto& block : {tuple,train[i],held[i]})
                    for (int value : block) std::cout << ' ' << value;
                std::cout << '\n';
                for (int j = 0; j < 3; ++j) {
                    total_train[j] += train[i][j];
                    total_held[j] += held[i][j];
                    all[j] = train[i][j]+held[i][j];
                }
                optimistic += credit(all,all);
                naive += credit(tuple,held[i]);
                fitted += credit(train[i],held[i]);
            }
            for (int j = 0; j < 3; ++j)
                assert(total_train[j] == 2*width/3 && total_held[j] == width/3);
            assert(work.maps == U(3*width) && work.sections == U(9*width));
            row('S');
            std::cout << ' ' << width << ' ' << optimistic << ' ' << naive << ' ' << fitted;
            work.report();
            std::cout << '\n';
        }
    }

    static int verify_joint(const Curve& curve, const Point& P, int u, int h,
            const JointInterpolation& section, const Line& first, const Line& second,
            std::optional<int> expected, const Point* prefix = nullptr, const Point* next = nullptr) {
        const auto& f = curve.f;
        const auto centers = section.centers(second);
        if (expected && int(centers.size()) != *expected)
            throw std::logic_error("joint count mismatch");
        const Point T{f.of(0),f.of(0),false};
        const auto check = [&](const Line& center, const Line& line, const Point* factor) {
            assert(incident(f,center,line));
            const auto seed = split_seed(curve,center,P,curve.neg(P),h).value();
            assert(curve.add(seed[1],seed[2]) == curve.mul(P,3*h));
            assert(!factor || seed[1] == *factor || seed[2] == *factor);
        };
        for (const Line& center : centers) {
            const Point X = invert_active_center(curve,center).value();
            const Point A = curve.neg(curve.add(X,P));
            assert(curve.fr(curve.fr(A)) == curve.add(A,T));
            const F z = f.mul(A.x,f.inv(f.of(u)));
            const int d = f.p*f.p+1;
            assert(f.pow(z,d) == f.of(1));
            const Point mark = ulmer(f,u,d,z);
            assert(mark == A || curve.neg(mark) == A);
            const Point other = curve.add(A,curve.neg(P));
            check(pencil_center(f,X,curve.add(X,T)),first,prefix);
            check(pencil_center(f,other,curve.add(other,T)),second,next);
        }
        return int(centers.size());
    }

    static void joint_control(Curve curve, const Point& G, const Point& T,
            int u, int r, int order, bool interpolate_joint) {
        curve.f.use_tower_arithmetic();
        const Field& f = curve.f;
        const Point S = curve.neg(G);
        std::set<Line> lines;
        Point point;
        for (int i = 0; i < r; ++i) {
            const auto line = point == S ? tangent_at(curve,S)
                : cross(f,coordinates(f,S),coordinates(f,point));
            lines.insert(rational_projective(f,line));
            point = curve.add(point,G);
        }

        // Enumerate all norm-one parameters, independently of the
        // quotient count. Include both signs of every active marking.
        const int d = f.p*f.p+1;
        const F eta{0,0,1,0};
        std::map<std::pair<Line,Line>,U> direct;
        U active = 0;
        for (int i = 0; i < d; ++i) {
            const F b = f.idx(i);
            const F z = i == d-1 ? f.of(1) : f.mul(f.add(b,eta),f.inv(f.sub(b,eta)));
            const auto A = ulmer(f,u,d,z);
            if (!(curve.fr(curve.fr(A)) == curve.add(A,T))) continue;
            active += 2;
            const auto seed_line = [&](const Point& mark) {
                const Point X = curve.neg(curve.add(mark,G));
                const Line center = pencil_center(f,X,curve.add(X,T));
                const Projective C{f.of(center[0]),f.of(center[1]),f.of(center[2])};
                return rational_projective(f,cross(f,C,coordinates(f,S)));
            };
            const Line first = seed_line(A), second = seed_line(curve.neg(A));
            if (!lines.count(first) || !lines.count(second)) continue;
            ++direct[{first,second}];
            ++direct[{second,first}];
        }
        assert(active == U(order)*(2*f.p+2-order));

        ActiveCenterCount counter(curve,order);
        const auto quotient = quotient_model(curve);
        const Point shift = quotient_image(curve,curve.add(S,S));
        std::array<U,4> distribution{};
        InterpolationWork work;
        const Point image = interpolate_joint ? quotient_image(curve,G) : Point{};
        for (const auto& first : lines) {
            std::optional<JointInterpolation> section;
            if (interpolate_joint)
                section.emplace(curve,quotient,image,quotient.neg(shift),first,work);
            const auto partners = opposite_centers(curve,quotient,shift,counter,first);
            for (const auto& second : lines) {
                const int pairs = count_incident(f,partners,second);
                const auto key = std::make_pair(first,second);
                assert(direct[key] == 4*U(pairs));
                if (section) verify_joint(curve,G,u,order/r,*section,first,second,pairs);
                ++distribution[pairs];
            }
        }
        std::cout << f.p << ' ' << curve.a4[0] << ' ' << r << ' ' << active << ' ' << lines.size();
        for (U n : distribution) std::cout << ' ' << n;
        if (interpolate_joint) work.report();
        std::cout << '\n';
    }

    static void center_counts(Curve curve, const Point& G, int u, int r, int h,
            bool holdout, bool joint, bool interpolate_joint) {
        curve.f.use_tower_arithmetic();
        ActiveCenterCount counter(curve,r*h);
        const Point generator = curve.mul(G,h);
        const auto [radius,spread] = anchor_bounds(r);
        Anchors anchors;
        const auto known = support_anchors(r,radius,spread);
        for (int k : known)
            anchors.emplace(curve.mul(generator,k),k);
        const PointBankClosure bank(curve,anchors,generator,curve.mul(generator,spread),r,false);
        const int inverse_h = inverse(h,r);
        const std::array<Point,3> units{curve.neg(generator),Point{},generator};
        struct Position {
            std::array<int,3> counts;
            int label;
        };
        struct Score {
            U positions = 0, largest = 0, smallest = 0;
            void add(const std::array<int,3>& values, int label) {
                const auto [low,high] = std::minmax_element(values.begin(),values.end());
                if (values[label] == *high)
                    largest += 6/std::count(values.begin(),values.end(),*high);
                if (values[label] == *low)
                    smallest += 6/std::count(values.begin(),values.end(),*low);
                ++positions;
            }
        };
        Score leading, interior, rotated, penultimate, earlier, vertical;
        std::array<U,4> correct_pairs{}, other_pairs{};
        U unique = 0, unique_correct = 0;
        InterpolationWork work;
        const Point image = interpolate_joint ? quotient_image(curve,G) : Point{};
        const auto quotient = quotient_model(curve);
        std::map<std::size_t,std::vector<Position>> by_position;
        Point P;
        for (int scalar = 1; scalar < r; ++scalar) {
            P = curve.add(P,G);
            const int k = mod(3LL*scalar,r);
            if (known.count(k) || bank.selected(scalar) == holdout) continue;
            const Point target = curve.mul(P,3*h);
            const auto reversed = prefix_digits(k,r);
            Point shift;
            if (joint) shift = quotient_image(curve,curve.neg(curve.add(P,P)));
            Point prefix;
            for (std::size_t i = 0; i+1 < reversed.size(); ++i) {
                const Point tripled = curve.mul(prefix,3);
                const int label = reversed[reversed.size()-1-i]+1;
                if (joint && i == 0) {
                    prefix = units[label];
                    continue;
                }
                Line first{};
                std::vector<Line> opposite;
                std::optional<JointInterpolation> section;
                if (joint) {
                    const Point partner = curve.add(target,curve.neg(prefix));
                    first = forced_line(curve,P,std::min(prefix,partner),inverse_h);
                    opposite = opposite_centers(curve,quotient,shift,counter,first);
                    if (interpolate_joint)
                        section.emplace(curve,quotient,image,quotient.neg(shift),first,work);
                }
                std::array<int,3> counts{};
                bool has_vertical = false;
                for (int j = 0; j < 3; ++j) {
                    const Point next = curve.add(tripled,units[j]);
                    const Point partner = curve.add(target,curve.neg(next));
                    const Line line = forced_line(curve,P,std::min(next,partner),inverse_h);
                    has_vertical |= line[2] == 0;
                    counts[j] = joint ? count_incident(curve.f,opposite,line) : counter.count(line);
                    if (section)
                        verify_joint(curve,P,u,h,*section,first,line,counts[j],&prefix,&next);
                }
                if (joint) {
                    for (int j = 0; j < 3; ++j) {
                        auto& histogram = j == label ? correct_pairs : other_pairs;
                        ++histogram[counts[j]];
                    }
                    if (std::count(counts.begin(),counts.end(),0) == 2) {
                        ++unique;
                        unique_correct += counts[label] != 0;
                    }
                }
                if (i == 0) leading.add(counts,label);
                else {
                    by_position[i].push_back({counts,label});
                    if (i+2 == reversed.size()) penultimate.add(counts,label);
                    else earlier.add(counts,label);
                    if (has_vertical) vertical.add(counts,label);
                }
                prefix = curve.add(tripled,units[label]);
            }
        }
        // Rotate labels to the next target at the same depth and fiber.
        for (const auto& group : by_position) {
            const auto& entries = group.second;
            for (std::size_t i = 0; i < entries.size(); ++i) {
                interior.add(entries[i].counts,entries[i].label);
                rotated.add(entries[i].counts,entries[(i+1)%entries.size()].label);
            }
        }
        std::cout << curve.f.p << ' ' << curve.a4[0] << ' ' << r;
        counter.report();
        assert(interior.positions == penultimate.positions+earlier.positions);
        if (joint) {
            for (U n : correct_pairs) std::cout << ' ' << n;
            for (U n : other_pairs) std::cout << ' ' << n;
            std::cout << ' ' << unique << ' ' << unique_correct;
        } else {
            std::cout << ' ' << leading.positions << ' ' << leading.largest << ' ' << leading.smallest;
        }
        for (const auto& score : {interior,rotated,penultimate,earlier,vertical})
            std::cout << ' ' << score.positions << ' ' << score.largest << ' ' << score.smallest;
        if (interpolate_joint) work.report();
        std::cout << '\n';
    }

    static void prescribed(Curve curve, const Point& G, const Point& T, int u, int r, int h,
            std::mt19937_64& rng) {
        const Curve reference = curve;
        curve.f.use_tower_arithmetic();
        const Markings markings = calibrate(reference,curve,T,u,rng);
        const auto [radius,spread] = anchor_bounds(r);
        const auto known = support_anchors(r,radius,spread);
        const Point generator = curve.mul(G,h);
        std::vector<Point> points(r);
        Anchors anchors;
        for (int i = 0; i < r; ++i) {
            if (i) points[i] = curve.add(points[i-1],generator);
            if (known.count(i)) anchors.emplace(points[i],i);
        }
        const PointBankClosure bank(curve,anchors,generator,points[spread],r,false);
        int digits = 0;
        for (int capacity = 1; capacity < r; capacity *= 3) ++digits;
        Realization realization;
        DigitControl control;
        std::mt19937_64 alternatives(20261215+65536ULL*curve.f.p+curve.a4[0]);
        std::mt19937_64 centers(20261214+65536ULL*curve.f.p+curve.a4[0]);
        const int inverse_h = inverse(h,r);
        U targets = 0, solved = 0, required = 0, maximum = 0, matches = 0;
        U any = 0, one_unit = 0, both_units = 0, complete = 0, split_targets = 0;
        Point P;
        for (int scalar = 1; scalar < r; ++scalar) {
            P = curve.add(P,G);
            const int k = mod(3LL*scalar,r);
            if (known.count(k)) continue;
            ++targets;
            const auto seed_for = [&](int x) {
                Seed seed{Point{},points[mod(x,r)],points[mod(k-x,r)]};
                std::sort(seed.begin(),seed.end());
                return seed;
            };

            // This witness construction takes the graded scalar as input.
            // Its final prefix equals the partner of the positive unit.
            const auto reversed = prefix_digits(k,r);
            assert(!reversed.empty() && int(reversed.size()) <= digits);
            PointBankClosure::Rows seeds{{seed_for(1),Point{}},{seed_for(-1),Point{}}};
            PointBankClosure::Rows steps;
            int prefix = 0;
            for (auto it = reversed.rbegin(); it != reversed.rend(); ++it) {
                const int c = *it < 0 ? -1 : 1;
                const int primary = c-*it;
                assert(primary == 0 || primary == 1);
                const int next = mod(3LL*prefix+*it,r);
                if (std::next(it) != reversed.rend()) seeds.emplace(seed_for(next),Point{});
                Seed row{points[primary],points[next],points[mod(k-c,r)]};
                std::sort(row.begin(),row.end());
                const auto [found,inserted] = steps.emplace(row,points[prefix]);
                assert(inserted || found->second == points[prefix]);
                prefix = next;
            }
            assert(prefix == k-1 && int(seeds.size()) <= digits+1);
            required += seeds.size();
            maximum = std::max(maximum,U(seeds.size()));

            SignedRelations system(curve,anchors,r);
            std::set<Point> offsets;
            for (const auto& [seed,zero] : seeds) {
                assert(zero.infinity);
                offsets.insert(seed.begin(),seed.end());
                system.add(seed);
            }
            const auto labels = bank.points_in(seeds,offsets);
            for (const auto& [row,offset] : steps) {
                assert(offsets.count(offset));
                for (const Point& point : row) assert(labels.count(point));
                const auto sum = curve.add(curve.add(row[0],row[1]),row[2]);
                assert(sum == curve.add(points[k],curve.mul(offset,3)));
                system.add_recentered(row,offset);
            }
            const auto answer = system.solve_by_elimination();
            assert(answer && *answer == k && curve.mul(generator,*answer) == points[k]);
            ++solved;

            // Recover both actual pencils at this input without feeding the
            // prescribed prefixes into either pencil or its splitting rule.
            std::set<Seed> actual;
            for (int sign : {2,3}) {
                const Point X = curve.neg(curve.add(markings.points[sign],P));
                auto split = split_seed(curve,subfield_center(curve.f,X),P,curve.neg(P),h);
                if (!split) continue;
                assert(curve.add((*split)[1],(*split)[2]) == points[k]);
                std::sort(split->begin(),split->end());
                actual.insert(*split);
            }
            split_targets += !actual.empty();
            const U units = actual.count(seed_for(1))+actual.count(seed_for(-1));
            one_unit += units != 0;
            both_units += units == 2;
            U overlap = 0;
            for (const auto& seed : actual) overlap += seeds.count(seed);
            matches += overlap;
            any += overlap != 0;
            complete += overlap == seeds.size();
            if (bank.selected(scalar)) {
                ++realization.targets;
                bool all = true;
                for (const auto& entry : seeds)
                    all &= realize_seed(curve,P,T,u,h,inverse_h,entry.first,centers,realization);
                realization.complete += all;
                const Point target = curve.mul(P,3*h);
                Point previous;
                for (auto it = reversed.rbegin(); std::next(it) != reversed.rend(); ++it) {
                    check_digit(curve,P,T,generator,target,previous,*it,u,h,inverse_h,alternatives,control);
                    const Point unit = *it == 0 ? Point{} : (*it > 0 ? generator : curve.neg(generator));
                    previous = curve.add(curve.mul(previous,3),unit);
                }
            }
        }
        assert(targets == r-known.size() && solved == targets);
        std::cout << curve.f.p << ' ' << curve.a4[0] << ' ' << r << ' ' << digits
                  << ' ' << targets << ' ' << solved << ' ' << required << ' ' << maximum
                  << ' ' << split_targets << ' ' << matches << ' ' << any << ' ' << one_unit
                  << ' ' << both_units << ' ' << complete
                  << ' ' << realization.targets << ' ' << realization.required
                  << ' ' << realization.attempts << ' ' << realization.longest
                  << ' ' << realization.admitted << ' ' << realization.complete
                  << ' ' << control.positions << ' ' << control.correct << ' ' << control.other
                  << ' ' << control.all << ' ' << control.unique << ' ' << control.credit_sixths
                  << ' ' << control.probes.attempts << '\n';
    }

    static void support_orders(int r) {
        assert(r > 5);
        for (int d = 2; 1LL*d*d <= r; ++d) assert(r%d != 0);
        const auto [radius,spread] = anchor_bounds(r);
        const auto known = support_anchors(r,radius,spread);
        std::cout << r << ' ' << radius << ' ' << spread << ' ' << r-known.size();
        SeedSupport(r,known,spread).report();
        std::cout << '\n';
    }

    static void replay(const Curve& reference, const Point& G, const Point& T,
            int u, int r, int h, std::mt19937_64& rng, SeedCenter center_method) {
        Curve curve = reference;
        const bool fixed = center_method == SeedCenter::paired
            || center_method == SeedCenter::fixed_subfield
            || center_method == SeedCenter::fixed_quotient;
        const bool use_quotient = center_method == SeedCenter::quotient
            || center_method == SeedCenter::fixed_quotient;
        FieldCost field_setup, tower_setup, anchor_setup, baseline_setup;
        if (fixed) {
            const int p = curve.f.p;
            assert(p % 8 == 3);
            curve.f = Field{p,p-1,curve.f.q,{1,1}};
            curve.f.fixed_basis = true;
        } else {
            const CountFieldCost count;
            const auto field = make_field(curve.f.p);
            field_setup = count.cost();
            assert(field.c == curve.f.c && field.ns == curve.f.ns);
        }
        {
            const CountFieldCost count;
            curve.f.use_tower_arithmetic();
            tower_setup = count.cost();
        }
        Field generic = curve.f;
        generic.fast = false;
        verify_field(generic,curve.f);
        const auto [radius,spread] = anchor_bounds(r);
        Anchors anchors{{Point{},0}};
        Point projected_G, projected_spread;
        {
            const CountFieldCost count;
            projected_G = curve.mul(G,h);
            projected_spread = curve.mul(projected_G,spread);
            Point next;
            for (int j = 1; j <= radius; ++j) {
                next = curve.add(next,projected_G);
                anchors.emplace(next,j);
                anchors.emplace(curve.neg(next),r-j);
            }
            anchors.emplace(projected_spread,spread);
            anchors.emplace(curve.neg(projected_spread),r-spread);
            anchor_setup = count.cost();
        }
        const PointBankClosure bank(curve,anchors,projected_G,projected_spread,r,false);
        const Markings markings = calibrate(reference,curve,T,u,rng);
        std::optional<Curve> quotient;
        std::array<Point,4> negative_images;
        std::array<FieldCost,4> quotient_setup{};
        if (use_quotient) {
            const CountFieldCost count;
            quotient.emplace(quotient_model(curve));
            const auto coefficients = count.cost();
            for (std::size_t i = 1; i < negative_images.size(); ++i) {
                const CountFieldCost image_count;
                negative_images[i] = quotient->neg(quotient_image(curve,markings.points[i]));
                quotient_setup[i] = coefficients+image_count.cost();
                const PauseFieldCount check;
                const auto& image = negative_images[i];
                assert(quotient->on(image) && !image.infinity);
                assert(image.x[2] == 0 && image.x[3] == 0 && image.y[2] == 0 && image.y[3] == 0);
            }
            negative_images[0] = negative_images[1];
            quotient_setup[0] = quotient_setup[1];
        }
        std::optional<BabyGiant> baseline;
        {
            const CountFieldCost count;
            baseline.emplace(curve,G,r);
            baseline_setup = count.cost();
        }
        if (center_method == SeedCenter::paired) {
            replay_pool(bank,G,h,markings,tower_setup+anchor_setup+markings.costs[3],
                *baseline,baseline_setup);
            return;
        }
        const int third = inverse(3,r);
        std::array<Totals,4> totals{}, direct_totals{};
        std::array<std::vector<std::array<U,3>>,4> direct_wins;
        U targets = 0, direct_targets = 0;
        FieldCost baseline_total, direct_baseline_total;
        Work baseline_work;
        auto price_baseline = [&](const Point& target, int scalar) {
            const CountFieldCost count;
            const int answer = baseline->solve(target,baseline_work);
            assert(answer == scalar);
            return baseline_setup+count.cost();
        };
        Point multiple;
        for (int k = 1; k < r; ++k) {
            multiple = curve.add(multiple,G);
            if (!bank.selected(k)) continue;
            ++targets;
            const Point Q = curve.mul(multiple,3);
            const int expected = mod(3LL*k,r);
            const FieldCost baseline_query = price_baseline(Q,expected);
            const bool direct_eligible = !anchors.count(curve.mul(multiple,h));
            FieldCost direct_baseline;
            if (direct_eligible) {
                ++direct_targets;
                direct_baseline = price_baseline(multiple,k);
                direct_baseline_total += direct_baseline;
            }
            baseline_total += baseline_query;
            Point P;
            FieldCost division;
            {
                const CountFieldCost count;
                P = curve.mul(Q,third);
                division = count.cost();
            }
            assert(P == multiple);
            const auto search_arm = [&](std::size_t i) {
                return search(curve,T,markings.points[i],P,expected,h,bank,center_method,
                    quotient,negative_images[i]);
            };
            const auto exact = search_arm(1);
            const std::array<Trial,4> paths{exact,exact,search_arm(2),search_arm(3)};
            for (std::size_t i = 0; i < paths.size(); ++i) {
                const auto& query = paths[i];
                const FieldCost cost = tower_setup+anchor_setup+markings.costs[i]+quotient_setup[i]+query.cost;
                assert(!query.answer || mod(1LL*(*query.answer)*third,r) == k);
                observe(totals[i],query,cost+division,baseline_query,field_setup);
                if (direct_eligible) {
                    observe(direct_totals[i],query,cost,direct_baseline,field_setup);
                    if (fixed && query.answer && cost.mul <= direct_baseline.mul)
                        direct_wins[i].push_back({U(k),cost.mul,direct_baseline.mul});
                }
            }
        }
        for (std::size_t i = 0; i < totals.size(); ++i) {
            const auto& arm = totals[i];
            const auto& direct = direct_totals[i];
            std::cout << curve.f.p << ' ' << curve.a4[0] << ' ' << r << ' ' << h << ' ' << i
                      << ' ' << (markings.points[i] == markings.points[0]) << ' ' << markings.draws
                      << ' ' << targets << ' ' << arm.seeded << ' ' << arm.solved
                      << ' ' << arm.mul_cap << ' ' << arm.group_cap << ' ' << arm.cold_mul_cap
                      << ' ' << markings.costs[i].mul << ' ' << markings.costs[i].reductions
                      << ' ' << tower_setup.mul << ' ' << anchor_setup.mul << ' ' << field_setup.mul
                      << ' ' << baseline_total.mul << ' ' << baseline_total.reductions << ' ' << baseline_total.additions
                      << ' ' << arm.work.mul << ' ' << arm.work.reductions << ' ' << arm.work.additions
                      << ' ' << arm.fallback.mul << ' ' << arm.fallback.reductions
                      << ' ' << arm.fallback.additions
                      << ' ' << direct_targets << ' ' << direct.seeded << ' ' << direct.solved
                      << ' ' << direct.mul_cap << ' ' << direct.group_cap << ' ' << direct.cold_mul_cap
                      << ' ' << direct_baseline_total.mul << ' ' << direct_baseline_total.reductions
                      << ' ' << direct_baseline_total.additions
                      << ' ' << direct.work.mul << ' ' << direct.work.reductions << ' ' << direct.work.additions
                      << ' ' << direct.fallback.mul << ' ' << direct.fallback.reductions
                      << ' ' << direct.fallback.additions;
            if (use_quotient) std::cout << ' ' << quotient_setup[i].mul << ' ' << quotient_setup[i].reductions;
            for (const auto& win : direct_wins[i])
                std::cout << ' ' << win[0] << ' ' << win[1] << ' ' << win[2];
            std::cout << '\n';
        }
    }

private:
    using Seed = PointBankClosure::Triple;

    struct Realization {
        U targets = 0, required = 0, attempts = 0, admitted = 0, complete = 0;
        int longest = 0;
    };

    static std::vector<int> prefix_digits(int k, int r) {
        int value = k-1;
        if (value > r/2) value -= r;
        std::vector<int> reversed;
        while (value != 0) {
            const int digit = mod(value+1,3)-1;
            reversed.push_back(digit);
            value = (value-digit)/3;
        }
        return reversed;
    }

    static Line forced_line(const Curve& curve, const Point& P, const Point& factor, int inverse_h) {
        const auto& f = curve.f;
        const Point S = curve.neg(P);
        const Point R = curve.add(curve.mul(factor,inverse_h),S);
        return rational_projective(f,S == R ? tangent_at(curve,S)
            : cross(f,coordinates(f,S),coordinates(f,R)));
    }

    static bool realize_seed(const Curve& curve, const Point& P, const Point& T,
            int u, int h, int inverse_h, const Seed& seed, std::mt19937_64& rng,
            Realization& result) {
        ++result.required;
        const Field& f = curve.f;
        const Point S = curve.neg(P);
        const Line line = forced_line(curve,P,seed.front(),inverse_h);
        for (int attempt = 1; attempt <= 64; ++attempt) {
            ++result.attempts;
            result.longest = std::max(result.longest,attempt);
            const Line center = sample_external_on_line(curve,line,rng);
            const auto X = invert_active_center(curve,center);
            if (!X) continue;
            const Point A = curve.neg(curve.add(*X,P));
            assert(curve.fr(curve.fr(A)) == curve.add(A,T));
            const F z = f.mul(A.x,f.inv(f.of(u)));
            const int d = f.p*f.p+1;
            assert(f.pow(z,d) == f.of(1));
            const Point mark = ulmer(f,u,d,z);
            assert(mark == A || curve.neg(mark) == A);
            const Point forward = curve.neg(curve.add(A,P));
            assert(subfield_center(f,forward) == center);
            auto split = split_seed(curve,center,P,S,h);
            assert(split);
            std::sort(split->begin(),split->end());
            assert(*split == seed);
            ++result.admitted;
            return true;
        }
        return false;
    }

    struct DigitControl {
        U positions = 0, correct = 0, other = 0, all = 0, unique = 0, credit_sixths = 0;
        Realization probes;
    };

    static void check_digit(const Curve& curve, const Point& P, const Point& T,
            const Point& generator, const Point& target, const Point& prefix, int correct,
            int u, int h, int inverse_h, std::mt19937_64& rng, DigitControl& control) {
        const Point triple = curve.mul(prefix,3);
        const std::array<Point,3> unit{curve.neg(generator),Point{},generator};
        std::array<U,3> attempts{};
        int admitted = 0;
        for (int i = 0; i < 3; ++i) {
            const Point next = curve.add(triple,unit[i]);
            Seed seed{Point{},next,curve.add(target,curve.neg(next))};
            std::sort(seed.begin(),seed.end());
            const U before = control.probes.attempts;
            const bool active = realize_seed(curve,P,T,u,h,inverse_h,seed,rng,control.probes);
            admitted += active;
            attempts[i] = active ? control.probes.attempts-before : 65;
        }
        const bool hit = attempts[correct+1] <= 64;
        ++control.positions;
        control.correct += hit;
        control.other += admitted-int(hit);
        control.all += admitted == 3;
        control.unique += hit && admitted == 1;
        const U best = *std::min_element(attempts.begin(),attempts.end());
        if (hit && attempts[correct+1] == best)
            control.credit_sixths += 6/std::count(attempts.begin(),attempts.end(),best);
    }

    struct PairCounts {
        U single_union = 0, pooled = 0;
    };

    static std::optional<int> complete_pool(const PointBankClosure& bank,
            const std::vector<Seed>& seeds, int expected) {
        if (seeds.empty()) return std::nullopt;
        const auto& curve = bank.curve_;
        const auto target = curve.add(seeds.front()[1],seeds.front()[2]);
        PointBankClosure::Rows rows;
        std::set<Point> offsets;
        SignedRelations first(curve,bank.anchors_,bank.r_);
        for (auto seed : seeds) {
            std::sort(seed.begin(),seed.end());
            rows.emplace(seed,Point{});
            offsets.insert(seed.begin(),seed.end());
            first.add(seed);
        }
        if (const auto answer = first.solve_by_elimination()) return answer;
        const auto points = bank.points_in(rows,offsets);
        return bank.close(rows,points,offsets,target,expected,false,nullptr,true).answer;
    }

    static void replay_pool(const PointBankClosure& bank, const Point& G, int h,
            const Markings& markings, FieldCost setup, const BabyGiant& baseline,
            FieldCost baseline_setup) {
        const Curve& curve = bank.curve_;
        const int r = bank.r_;
        const auto [radius,spread] = anchor_bounds(r);
        const SeedSupport support(r,support_anchors(r,radius,spread),spread);
        // The table and support oracle grade the observed and control
        // splits. Neither supplies a row to the measured path.
        std::vector<Point> points(r);
        std::map<Point,int> index;
        for (int i = 0; i < r; ++i) {
            if (i) points[i] = curve.add(points[i-1],bank.generator_);
            assert(index.emplace(points[i],i).second);
        }
        std::mt19937_64 rng(20261213+65536ULL*curve.f.p+curve.a4[0]);
        std::uniform_int_distribution<int> draw(0,r-1);
        U targets = 0, both = 0, extra_cap = 0;
        Totals totals;
        PairCounts actual;
        std::array<PairCounts,8> controls{};
        FieldCost baseline_total;
        Work work;
        Point P;
        for (int scalar = 1; scalar < r; ++scalar) {
            P = curve.add(P,G);
            if (!bank.selected(scalar) || bank.anchors_.count(points[scalar])) continue;
            ++targets;
            const int k = mod(3LL*scalar,r);
            FieldCost generic;
            {
                const CountFieldCost count;
                const int answer = baseline.solve(P,work);
                assert(answer == scalar);
                generic = baseline_setup+count.cost();
                baseline_total += generic;
            }
            std::vector<Seed> seeds;
            Trial trial{};
            {
                const CountFieldCost count;
                const Point S = curve.neg(P);
                for (int sign : {2,3}) {
                    const Point X = curve.neg(curve.add(markings.points[sign],P));
                    const auto seed = split_seed(curve,subfield_center(curve.f,X),P,S,h);
                    if (seed) seeds.push_back(*seed);
                }
                trial.seeded = !seeds.empty();
                trial.answer = complete_pool(bank,seeds,k);
                trial.cost = count.cost();
            }
            const auto cost = setup+trial.cost;
            observe(totals,trial,cost,generic,{});
            const auto grade = [&](const std::vector<Seed>& pair, std::optional<int> answer,
                                   PairCounts& counts) {
                bool single = false;
                for (const auto& seed : pair) {
                    const int x = index.at(seed[1]);
                    assert(index.at(seed[2]) == mod(k-x,r));
                    single |= support.accepts(k,x);
                }
                assert(!answer || *answer == k);
                assert(!single || answer);
                assert(pair.size() == 2 || single == answer.has_value());
                counts.single_union += single;
                counts.pooled += answer.has_value();
                return answer && !single;
            };
            PairCounts measured;
            const bool extra = grade(seeds,trial.answer,measured);
            extra_cap += extra && cost.mul <= generic.mul;
            if (seeds.size() != 2) continue;
            ++both;
            actual.single_union += measured.single_union;
            actual.pooled += measured.pooled;
            for (auto& control : controls) {
                std::vector<Seed> pair;
                for (int n = 0; n < 2; ++n) {
                    const int x = draw(rng);
                    pair.push_back({Point{},points[x],points[mod(k-x,r)]});
                }
                grade(pair,complete_pool(bank,pair,k),control);
            }
        }
        std::cout << curve.f.p << ' ' << curve.a4[0] << ' ' << r << ' ' << targets
                  << ' ' << totals.seeded << ' ' << both << ' ' << totals.solved
                  << ' ' << actual.single_union << ' ' << actual.pooled
                  << ' ' << totals.mul_cap << ' ' << extra_cap << ' ' << setup.mul
                  << ' ' << baseline_total.mul << ' ' << totals.work.mul << ' ' << totals.fallback.mul;
        for (const auto& control : controls)
            std::cout << ' ' << control.single_union << ' ' << control.pooled;
        std::cout << '\n';
    }

    static std::pair<int,int> anchor_bounds(int r) {
        int radius = 0, spread = 1;
        while ((1LL << radius) < r) ++radius;
        while (1LL*spread*spread < r) ++spread;
        return {radius,spread};
    }

    static std::set<int> support_anchors(int r, int radius, int spread) {
        std::set<int> known{spread,r-spread};
        for (int i = -radius; i <= radius; ++i) known.insert(mod(i,r));
        return known;
    }

    static void observe(Totals& sum, const Trial& trial, const FieldCost& cost,
            const FieldCost& baseline, const FieldCost& field_setup) {
        sum.seeded += trial.seeded;
        sum.solved += trial.answer.has_value();
        sum.mul_cap += trial.answer && cost.mul <= baseline.mul;
        sum.group_cap += trial.answer && cost.additions <= baseline.additions;
        sum.cold_mul_cap += trial.answer && cost.mul+field_setup.mul <= baseline.mul;
        sum.work += cost;
        sum.fallback += trial.answer ? cost : cost+baseline;
    }

    static void verify_field(const Field& reference, const Field& fast) {
        std::mt19937_64 rng(20261231+fast.p);
        std::uniform_int_distribution<U> sample(1,fast.q-1);
        for (int i = 0; i < 32; ++i) {
            const F x = fast.idx(sample(rng)), y = fast.idx(sample(rng));
            for (const F& value : {x,F{x[0],x[1],0,0},fast.of(x[0])}) {
                assert(fast.mul(value,y) == reference.mul(value,y));
                assert(fast.frobenius(value) == reference.frobenius(value));
                if (value != F{}) assert(fast.inv(value) == reference.inv(value));
            }
        }
    }

    static Quad sqrt_quad(const Field& f, const Quad& value) {
        Work work;
        if (value[1] == 0) {
            if (const auto root = prime_root(f,value[0],work)) return {*root,0};
            const int inverse = f.pow(f.of(f.ns),f.p-2)[0];
            return {0,prime_root(f,f.pm(value[0],inverse),work).value()};
        }
        const int norm_root = prime_root(f,f.qnorm(value),work).value();
        const int half = (f.p+1)/2;
        auto x = prime_root(f,f.pm(f.m(value[0]+norm_root),half),work);
        if (!x || !*x) x = prime_root(f,f.pm(f.m(value[0]-norm_root),half),work);
        const int inverse = f.pow(f.of(f.pm(2,x.value())),f.p-2)[0];
        return {*x,f.pm(value[1],inverse)};
    }

    static Markings calibrate(const Curve& reference, const Curve& curve, const Point& T,
            int u, std::mt19937_64& rng) {
        Markings out{};
        const Field& f = curve.f;
        const Field& old = reference.f;
        const int d = f.p*f.p+1;
        Curve generic = curve;
        generic.f.fast = false;
        // Pair the draws for grading. Native draws are uniform in either basis.
        int beta = 1;
        Quad eta{1,0};
        if (f.fixed_basis) {
            Work grading;
            beta = prime_root(f,f.m(-old.ns),grading).value();
            const Quad mapped_c{old.c[0],f.pm(beta,old.c[1])};
            eta = sqrt_quad(f,f.qm(mapped_c,f.qinv(f.c)));
            assert(f.times_c(f.qm(eta,eta)) == mapped_c);
        }
        const auto map = [&](const F& value) {
            if (!f.fixed_basis) return value;
            const Quad high = f.qm(eta,{value[2],f.pm(beta,value[3])});
            return F{value[0],f.pm(beta,value[1]),high[0],high[1]};
        };
        std::uniform_int_distribution<U> input(1,f.q-1);
        FieldCost norm_cost;
        for (;;) {
            ++out.draws;
            const F raw_old = old.idx(input(rng)), raw = map(raw_old);
            bool legacy_active;
            F legacy_z;
            {
                const CountFieldCost count;
                legacy_z = generic.f.pow(raw,d-2);
                out.points[0] = ulmer(generic.f,u,d,legacy_z);
                const Point& mark = out.points[0];
                legacy_active = generic.fr(generic.fr(mark)) == generic.add(mark,T);
                out.costs[0] += count.cost();
            }
            if (f.fixed_basis) {
                const F original_z = old.pow(raw_old,d-2);
                const Point mark = ulmer(old,u,d,original_z);
                assert(map(original_z) == legacy_z);
                assert(map(mark.x) == out.points[0].x && map(mark.y) == out.points[0].y);
                assert(legacy_active == (reference.fr(reference.fr(mark)) == reference.add(mark,T)));
            }
            F x, a;
            Quad norm;
            bool active;
            {
                const CountFieldCost count;
                const F z = f.mul({raw[0],raw[1],f.m(-raw[2]),f.m(-raw[3])},f.inv(raw));
                x = f.mul(f.of(u),z);
                a = f.add(f.of(1),x);
                const Quad low{a[0],a[1]}, high{a[2],a[3]};
                norm = f.qp(f.qm(low,low),f.qn(f.times_c(f.qm(high,high))));
                active = f.pow(f.of(f.qnorm(norm)),(f.p-1)/2) == f.of(-1);
                norm_cost += count.cost();
                assert(z == legacy_z && active == legacy_active);
            }
            if (!active) continue;
            {
                const CountFieldCost count;
                const F y_factor = f.mul(a,f.pow(f.mul(f.frobenius(a),a),(f.p-1)/2));
                out.points[1] = {x,f.mul(x,y_factor),false};
                out.costs[1] = norm_cost+count.cost();
            }
            {
                const CountFieldCost count;
                const Quad radicand = f.fixed_basis
                    ? f.qs(f.qp(norm,{norm[1],f.m(-norm[0])}),(f.p+1)/2)
                    : f.qm(norm,f.qinv(f.c));
                const Quad root = sqrt_quad(f,radicand);
                out.points[2] = {x,f.mul(x,{0,0,root[0],root[1]}),false};
                out.costs[2] = norm_cost+count.cost();
                out.points[3] = curve.neg(out.points[2]);
                out.costs[3] = norm_cost+count.cost();
            }
            assert(out.points[1] == out.points[0]);
            assert(out.points[2] == out.points[0] || out.points[3] == out.points[0]);
            return out;
        }
    }

    static Line descent_cross(const Field& f, const Line& a, const Line& b) {
        Projective result{};
        for (int i = 0; i < 3; ++i) {
            const int j = (i+1)%3, k = (i+2)%3;
            result[i] = f.of(f.pm(b[j],a[k])-f.pm(b[k],a[j]));
        }
        return rational_projective(f,result);
    }

    static Line subfield_center(const Field& f, const Point& X) {
        assert(!X.infinity);
        const Quad x0{X.x[0],X.x[1]},x1{X.x[2],X.x[3]};
        const Quad y0{X.y[0],X.y[1]},y1{X.y[2],X.y[3]};
        const Quad constant = f.qp(f.qm(x1,y0),f.qn(f.qm(x0,y1)));
        return descent_cross(f,{constant[0],y1[0],f.m(-x1[0])},
            {constant[1],y1[1],f.m(-x1[1])});
    }

    static Curve quotient_model(const Curve& curve) {
        const auto& f = curve.f;
        return {f,f.of(-2*curve.a2[0]),f.of(f.pm(curve.a2[0],curve.a2[0])-4*curve.a4[0])};
    }

    static std::vector<Line> opposite_centers(const Curve& curve, const Curve& quotient,
            const Point& shift, ActiveCenterCount& counter, const Line& first) {
        std::vector<Point> points;
        counter.count(first,nullptr,&points);
        std::vector<Line> centers;
        centers.reserve(points.size());
        for (const auto& D : points) {
            assert(quotient.on(D) && D.x[1] != 0);
            const Point opposite = quotient.add(shift,quotient.neg(D));
            centers.push_back(quotient_image_center(curve,opposite));
        }
        return centers;
    }

    static int count_incident(const Field& f, const std::vector<Line>& centers, const Line& line) {
        int pairs = 0;
        for (const auto& center : centers) pairs += incident(f,line,center);
        assert(pairs <= 3);
        return pairs;
    }

    static Point quotient_image(const Curve& original, const Point& X) {
        const Field& f = original.f;
        assert(!X.infinity && X.x != F{});
        const F inverse = f.inv(X.x), reciprocal = f.mul(original.a4,inverse);
        return {f.add(f.add(X.x,reciprocal),original.a2),
            f.mul(X.y,f.sub(f.of(1),f.mul(reciprocal,inverse))),false};
    }

    static Line quotient_center(const Curve& original, const Curve& quotient,
            const Point& negative_image, const Point& S) {
        const Point image = quotient.add(negative_image,quotient_image(original,S));
        return quotient_image_center(original,image);
    }

    static Line quotient_image_center(const Curve& original, const Point& image) {
        const Field& f = original.f;
        assert(!image.infinity);
        const F v = f.sub(image.x,original.a2);
        const F intercept = f.mul(f.of(2*original.a4[0]),image.y);
        const F slope = f.neg(f.mul(image.y,v));
        const F ordinate = f.sub(f.mul(v,v),f.of(4*original.a4[0]));
        assert(ordinate != F{});
        return descent_cross(f,{intercept[0],slope[0],ordinate[0]},
            {intercept[1],slope[1],ordinate[1]});
    }

    static std::optional<PointBankClosure::Triple> split_seed(const Curve& curve,
            const Line& center, const Point& P, const Point& S, int h) {
        const Projective coords{curve.f.of(center[0]),curve.f.of(center[1]),curve.f.of(center[2])};
        const auto line = rational_projective(curve.f,cross(curve.f,coords,coordinates(curve.f,S)));
        Work work;
        const auto residual = other_intersections(curve,line,S,work);
        if (!residual) return std::nullopt;
        return PointBankClosure::Triple{Point{},curve.mul(curve.add(P,(*residual)[0]),h),
            curve.mul(curve.add(P,(*residual)[1]),h)};
    }

    static Trial search(const Curve& curve, const Point& T, const Point& A, const Point& P,
            int expected, int h, const PointBankClosure& bank, SeedCenter center_method,
            const std::optional<Curve>& quotient, const Point& negative_image) {
        const CountFieldCost count;
        const Point S = curve.neg(P);
        Line center;
        if (quotient) {
            center = quotient_center(curve,*quotient,negative_image,S);
            const PauseFieldCount check;
            const Point X = curve.neg(curve.add(A,P));
            assert(center == pencil_center(curve.f,X,curve.add(X,T)));
        } else {
            const Point X = curve.neg(curve.add(A,P));
            if (center_method == SeedCenter::subfield || center_method == SeedCenter::fixed_subfield) {
                center = subfield_center(curve.f,X);
                const PauseFieldCount check;
                assert(center == pencil_center(curve.f,X,curve.add(X,T)));
            } else {
                center = pencil_center(curve.f,X,curve.add(X,T));
            }
        }
        const auto split = split_seed(curve,center,P,S,h);
        if (!split) return {false,std::nullopt,count.cost()};
        auto seed = *split;
        const Point projected = curve.add(seed[1],seed[2]);
        {
            const PauseFieldCount check;
            assert(projected == curve.mul(P,3*h));
        }
        std::sort(seed.begin(),seed.end());
        SignedRelations first(curve,bank.anchors_,bank.r_);
        first.add(seed);
        if (const auto answer = first.solve_by_elimination()) {
            assert(*answer == expected);
            return {true,answer,count.cost()};
        }
        const PointBankClosure::Rows seed_row{{seed,Point{}}};
        const std::set<Point> offsets(seed.begin(),seed.end());
        const auto closed = bank.close(seed_row,bank.points_in(seed_row,offsets),offsets,
            projected,expected,false,nullptr,true);
        return {true,closed.answer,count.cost()};
    }

};

class GrowingBankClosure {
    using Triple = PointBankClosure::Triple;
    using Rows = PointBankClosure::Rows;

    class Cache {
    public:
        Cache(const PointBankClosure& arm, const Point& target, int expected)
            : arm_(arm), target_(target), expected_(expected), system_(arm.curve_,arm.anchors_,arm.r_) {}

        void extend(const Rows& generated, const std::set<Point>& bank, const std::set<Point>& offsets,
                U prefix, const Rows& restart, bool solved) {
            for (const auto& [points,offset] : generated) add(points,offset,prefix);
            std::set<Point> arrivals;
            std::set_difference(bank.begin(),bank.end(),bank_.begin(),bank_.end(),
                std::inserter(arrivals,arrivals.end()));
            bank_ = bank;
            for (const auto& point : arrivals) {
                const auto waiting = pending_.find(point);
                if (waiting == pending_.end()) continue;
                for (const auto& probe : waiting->second)
                    add({probe.anchor,probe.first,point},probe.offset,prefix);
                outstanding_ -= waiting->second.size();
                pending_.erase(waiting);
            }
            for (const auto& offset : offsets) {
                const auto [saved,new_offset] = sums_.try_emplace(offset);
                const Point corrected = new_offset && !offset.infinity
                    ? work_.add(arm_.curve_,target_,work_.scale(arm_.curve_,offset,3)) : target_;
                for (std::size_t i = 0; i < arm_.primary_.size(); ++i) {
                    const auto& anchor = arm_.primary_[i];
                    auto& sum = saved->second[i];
                    if (new_offset)
                        sum = anchor.infinity ? corrected : work_.add(arm_.curve_,corrected,arm_.curve_.neg(anchor));
                    const auto& scan = new_offset ? bank_ : arrivals;
                    for (const auto& first : scan) {
                        ++probes_;
                        const Point last = first.infinity ? sum : work_.add(arm_.curve_,sum,arm_.curve_.neg(first));
                        if (last < first) continue;
                        if (bank_.count(last)) {
                            add({anchor,first,last},offset,prefix);
                        } else {
                            pending_[last].push_back({anchor,first,offset});
                            peak_ = std::max(peak_,++outstanding_);
                        }
                    }
                }
            }
            assert(sums_.size() == offsets.size());
            assert(probes_ == offsets.size()*arm_.primary_.size()*bank_.size());
            assert(rows_ == restart && first_.has_value() == solved);
        }

        std::optional<U> first() const { return first_; }
        U additions() const { return work_.additions; }
        U peak_pending() const { return peak_; }

    private:
        struct Probe { Point anchor, first, offset; };

        void add(Triple points, const Point& offset, U prefix) {
            std::sort(points.begin(),points.end());
            const auto [it,inserted] = rows_.emplace(points,offset);
            assert(it->second == offset);
            if (!inserted) return;
            system_.add_recentered(points,offset);
            if (first_) return;
            const auto answer = system_.solve_by_elimination();
            if (!answer) return;
            assert(*answer == expected_ && arm_.curve_.mul(arm_.generator_,*answer) == target_);
            first_ = prefix+work_.additions;
        }

        const PointBankClosure& arm_;
        Point target_;
        int expected_;
        SignedRelations system_;
        Rows rows_;
        Work work_;
        std::map<Point,std::array<Point,3>> sums_;
        std::set<Point> bank_;
        std::map<Point,std::vector<Probe>> pending_;
        std::optional<U> first_;
        U outstanding_ = 0, peak_ = 0, probes_ = 0;
    };

public:
    struct Target {
        Target(const PointBankClosure& arm, const Point& point, int scalar, const Triple& seed)
            : target(point), expected(scalar), seed_offsets(seed.begin(),seed.end()),
              immediate(arm,point,scalar), delayed(arm,point,scalar) {}

        Point target;
        int expected;
        std::set<Point> seed_offsets;
        Cache immediate, delayed;
        U repeated_additions = 0;
        int first_stage = -1, best_stage = -1;
        std::optional<U> raw, restart, generation_only;
    };

    GrowingBankClosure(const PointBankClosure& arm, int limit)
        : arm_(arm), first_stage_(limit+1), best_stage_(limit+1) {}

    void observe(Target& test, int stage, const Rows& rows, U prefix, bool raw_solved) const {
        auto offsets = arm_.offsets_in(rows);
        offsets.insert(test.seed_offsets.begin(),test.seed_offsets.end());
        const auto points = arm_.points_in(rows,offsets);
        Rows completed;
        const auto restart = arm_.close(rows,points,offsets,test.target,test.expected,raw_solved,&completed);
        test.repeated_additions += restart.additions;
        if (raw_solved && !test.raw) test.raw = prefix;
        if (restart.first) {
            if (!test.generation_only) {
                test.first_stage = stage;
                test.generation_only = prefix;
            }
            const U cost = prefix+*restart.first;
            if (!test.restart || cost < *test.restart) {
                test.restart = cost;
                test.best_stage = stage;
            }
        }
        test.immediate.extend(rows,points,offsets,prefix,completed,restart.first.has_value());
        assert(test.immediate.additions() == restart.additions);
        if (stage >= 2) {
            test.delayed.extend(rows,points,offsets,prefix,completed,restart.first.has_value());
            assert(test.delayed.additions() == restart.additions);
        }
    }

    void finish(const Target& test, U baseline) {
        ++seeded_;
        const std::array<std::optional<U>,4> results{test.raw,test.restart,test.immediate.first(),test.delayed.first()};
        assert(results[1].has_value() == results[2].has_value() && results[1].has_value() == results[3].has_value());
        for (std::size_t i = 0; i < results.size(); ++i) {
            if (!results[i]) continue;
            ++solved_[i];
            inside_[i] += *results[i] <= baseline;
            first_adds_[i] += *results[i];
        }
        if (test.first_stage >= 0) ++first_stage_[test.first_stage];
        if (test.best_stage >= 0) ++best_stage_[test.best_stage];
        if (test.generation_only) {
            generation_inside_ += *test.generation_only <= baseline;
            generation_adds_ += *test.generation_only;
        }
        baseline_ += baseline;
        repeated_ += test.repeated_additions;
        immediate_ += test.immediate.additions();
        delayed_ += test.delayed.additions();
        immediate_pending_ = std::max(immediate_pending_,test.immediate.peak_pending());
        delayed_pending_ = std::max(delayed_pending_,test.delayed.peak_pending());
    }

    void report(int h, U targets, U seeded) const {
        assert(seeded == seeded_);
        std::cout << arm_.curve_.f.p << ' ' << arm_.curve_.a4[0] << ' ' << arm_.r_ << ' ' << h
                  << ' ' << targets << ' ' << seeded;
        for (const auto& counts : {solved_,inside_,first_adds_})
            for (const U count : counts) std::cout << ' ' << count;
        std::cout << ' ' << baseline_ << ' ' << repeated_ << ' ' << immediate_ << ' ' << delayed_
                  << ' ' << immediate_pending_ << ' ' << delayed_pending_
                  << ' ' << generation_inside_ << ' ' << generation_adds_;
        for (const auto& counts : {first_stage_,best_stage_})
            for (const U count : counts) std::cout << ' ' << count;
        std::cout << '\n';
    }

private:
    const PointBankClosure& arm_;
    std::array<U,4> solved_{}, inside_{}, first_adds_{};
    std::vector<U> first_stage_, best_stage_;
    U seeded_ = 0, baseline_ = 0, repeated_ = 0, immediate_ = 0, delayed_ = 0;
    U immediate_pending_ = 0, delayed_pending_ = 0;
    U generation_inside_ = 0, generation_adds_ = 0;
};

class MatchedRankNull {
public:
    static constexpr int trials = 16;

    MatchedRankNull(const Curve& curve, const Anchors& anchors,
                    const Point& projected_G, int r, RankReplay replay)
        : curve_(curve), anchors_(anchors), r_(r), replay_(replay), known_(r,false),
          rng_(20261226+65536ULL*curve.f.p+curve.a4[0]) {
        Point point;
        for (int i = 0; i < r_; ++i) {
            subgroup_.push_back(point);
            assert(indices_.emplace(point,i).second);
            point = curve_.add(point,projected_G);
        }
        assert(point.infinity);
        for (const auto& [anchor,scalar] : anchors) {
            assert(indices_.at(anchor) == scalar);
            known_[scalar] = true;
            known_indexes_.push_back(scalar);
        }
    }

    void observe(std::size_t arm, const std::array<Point,3>& seed,
            const std::map<std::array<Point,3>,RankRowShape>& active,
            const Point& projected_target, int expected, bool recovered) {
        const int target = indices_.at(projected_target);
        assert(target == expected);
        ++surface_[arm].targets;
        surface_[arm].recoveries += recovered;
        const auto seed_index = encode(seed);
        std::set<ScalarRow> surface{seed_index};
        for (const auto& [points,shape] : active) {
            const auto row = encode(points);
            assert(mod(1LL*row[0]+row[1]+row[2],r_) == target);
            surface.insert(row);
            surface_[arm].rows += row != seed_index;
        }
        assert(surface.size() == 1+active.size()-active.count(seed));
        if (replay_ == RankReplay::witnesses && recovered) {
            audit_witness(surface_witnesses_[arm],surface,seed_index,target);
        }

        for (int conditioned = 0; conditioned < 2; ++conditioned) {
            auto& score = null_[arm][conditioned];
            std::vector<Pool> pools;
            for (const auto& [points,shape] : active) {
                if (points == seed) continue;
                pools.push_back(make_pool(shape,target,conditioned != 0));
            }
            std::stable_sort(pools.begin(),pools.end(),[&](const Pool& a, const Pool& b) {
                return capacity(a) < capacity(b);
            });
            for (int replicate = 0; replicate < trials; ++replicate) {
                std::optional<std::set<ScalarRow>> sample;
                for (int attempt = 0; attempt < 8 && !sample; ++attempt) {
                    sample = draw_transcript(seed_index,pools,target);
                    score.restarts += !sample;
                }
                assert(sample && sample->size() == surface.size());
                SignedRelations relations(curve_,anchors_,r_);
                for (const auto& row : *sample) {
                    assert(mod(1LL*row[0]+row[1]+row[2],r_) == target);
                    relations.add({subgroup_[row[0]],subgroup_[row[1]],subgroup_[row[2]]});
                    score.shared_rows += row != seed_index && surface.count(row) != 0;
                }
                int largest = 0;
                const auto answer = relations.solve(largest);
                assert(answer == relations.solve_by_elimination());
                assert(!answer || (*answer == expected
                    && curve_.mul(subgroup_[1],*answer) == projected_target));
                score.recoveries[replicate] += answer.has_value();
                if (replay_ == RankReplay::witnesses && conditioned == 1 && answer) {
                    audit_witness(null_witnesses_[arm][replicate],*sample,seed_index,target);
                }
            }
        }
    }

    void report(int h, U all_targets, U seeded, U seed_solutions) const {
        for (std::size_t arm = 0; arm < surface_.size(); ++arm) {
            assert(surface_[arm].targets == seeded);
            if (replay_ == RankReplay::witnesses) {
                report_witness(arm,-1,surface_witnesses_[arm],surface_[arm].recoveries);
                for (int replicate = 0; replicate < trials; ++replicate) {
                    report_witness(arm,replicate,null_witnesses_[arm][replicate],
                        null_[arm][1].recoveries[replicate]);
                }
                continue;
            }
            for (std::size_t conditioned = 0; conditioned < null_[arm].size(); ++conditioned) {
                const auto& score = null_[arm][conditioned];
                std::cout << curve_.f.p << ' ' << curve_.a4[0] << ' ' << r_ << ' ' << h
                          << ' ' << arm << ' ' << conditioned << ' ' << all_targets << ' ' << seeded
                          << ' ' << seed_solutions << ' ' << surface_[arm].rows
                          << ' ' << surface_[arm].recoveries << ' ' << score.shared_rows
                          << ' ' << score.restarts;
                for (const U count : score.recoveries) std::cout << ' ' << count;
                std::cout << '\n';
            }
        }
    }

private:
    using ScalarRow = std::array<int,3>;
    enum class WitnessKind { anchored, unary_pair, doubled_pair, binary_pair, three, longer };
    struct WitnessCounts {
        std::array<U,6> kinds{};
        U seed_needed = 0;
        std::size_t max_witness = 0;
    };
    struct Pool {
        int anchor, known, repeats;
        bool broad;
        std::vector<ScalarRow> explicit_rows;
    };
    struct Surface {
        U targets = 0, recoveries = 0, rows = 0;
    };
    struct Null {
        std::array<U,trials> recoveries{};
        U shared_rows = 0, restarts = 0;
    };

    bool determines_target(const std::vector<ScalarRow>& rows, int target) const {
        SignedRelations relations(curve_,anchors_,r_);
        for (const auto& row : rows) {
            relations.add({subgroup_[row[0]],subgroup_[row[1]],subgroup_[row[2]]});
        }
        int largest_component = 0;
        const auto answer = relations.solve(largest_component);
        assert(answer == relations.solve_by_elimination());
        assert(!answer || *answer == target);
        return answer.has_value();
    }

    WitnessKind pair_kind(const ScalarRow& left, const ScalarRow& right, int target) const {
        auto residuals = [&](const ScalarRow& row) {
            std::vector<int> unknown;
            for (const int entry : row)
                if (!known_[entry]) unknown.push_back(entry);
            assert(!unknown.empty() && unknown.size() <= 2);
            return unknown;
        };
        const auto first = residuals(left);
        const auto second = residuals(right);
        auto is_binary = [](const std::vector<int>& residual) {
            return residual.size() == 2 && residual[0] != residual[1];
        };
        if (is_binary(first)) {
            assert(is_binary(second));
            assert(first[0]+second[1] == r_ && first[1]+second[0] == r_);
            const int left_anchor = left[0]+left[1]+left[2]-first[0]-first[1];
            const int right_anchor = right[0]+right[1]+right[2]-second[0]-second[1];
            assert(known_[left_anchor] && known_[right_anchor]);
            assert(mod(2LL*target-left_anchor-right_anchor,r_) == 0);
            return WitnessKind::binary_pair;
        }
        assert(!is_binary(second));
        return first.size() == 2 || second.size() == 2
            ? WitnessKind::doubled_pair : WitnessKind::unary_pair;
    }

    std::pair<WitnessKind,std::size_t> shortest_checked_witness(
            const std::vector<ScalarRow>& rows, int target) const {
        for (const auto& row : rows) {
            if (determines_target({row},target)) {
                assert(std::all_of(row.begin(),row.end(),[&](int entry) { return known_[entry]; }));
                return {WitnessKind::anchored,1};
            }
        }
        for (std::size_t i = 0; i < rows.size(); ++i)
            for (std::size_t j = i+1; j < rows.size(); ++j)
                if (determines_target({rows[i],rows[j]},target))
                    return {pair_kind(rows[i],rows[j],target),2};
        for (std::size_t i = 0; i < rows.size(); ++i)
            for (std::size_t j = i+1; j < rows.size(); ++j)
                for (std::size_t k = j+1; k < rows.size(); ++k)
                    if (determines_target({rows[i],rows[j],rows[k]},target))
                        return {WitnessKind::three,3};

        auto witness = rows;
        for (std::size_t i = witness.size(); i > 0; --i) {
            auto smaller = witness;
            smaller.erase(smaller.begin()+i-1);
            if (determines_target(smaller,target)) witness = std::move(smaller);
        }
        assert(witness.size() >= 4 && determines_target(witness,target));
        return {WitnessKind::longer,witness.size()};
    }

    void audit_witness(WitnessCounts& counts, const std::set<ScalarRow>& transcript,
            const ScalarRow& seed, int target) const {
        const std::vector<ScalarRow> rows(transcript.begin(),transcript.end());
        const auto [kind, size] = shortest_checked_witness(rows,target);
        auto secondary = rows;
        const auto first = std::lower_bound(secondary.begin(),secondary.end(),seed);
        assert(first != secondary.end() && *first == seed);
        secondary.erase(first);
        ++counts.kinds[static_cast<std::size_t>(kind)];
        counts.seed_needed += !determines_target(secondary,target);
        counts.max_witness = std::max(counts.max_witness,size);
    }

    void report_witness(std::size_t arm, int replicate, const WitnessCounts& counts,
            U recoveries) const {
        assert(std::accumulate(counts.kinds.begin(),counts.kinds.end(),U{0}) == recoveries);
        std::cout << curve_.f.p << ' ' << curve_.a4[0] << ' ' << r_
                  << ' ' << arm << ' ' << replicate << ' ' << recoveries;
        for (const U count : counts.kinds) std::cout << ' ' << count;
        std::cout << ' ' << counts.seed_needed << ' ' << counts.max_witness << '\n';
    }

    ScalarRow encode(const std::array<Point,3>& points) const {
        ScalarRow row{indices_.at(points[0]),indices_.at(points[1]),indices_.at(points[2])};
        std::sort(row.begin(),row.end());
        return row;
    }

    std::optional<ScalarRow> complete(const Pool& pool, int first, int target) const {
        const int last = mod(target-pool.anchor-first,r_);
        if (repeat_pattern(pool.anchor,first,last) != pool.repeats) return std::nullopt;
        if (pool.known >= 0 && int(known_[first])+int(known_[last]) != pool.known) return std::nullopt;
        ScalarRow row{pool.anchor,first,last};
        std::sort(row.begin(),row.end());
        return row;
    }

    Pool make_pool(const RankRowShape& shape, int target, bool conditioned) const {
        const int anchor = indices_.at(shape.anchor);
        const int known = conditioned ? shape.known_residuals : -1;
        Pool pool{anchor,known,shape.repeats,shape.repeats == 0 && known <= 0,{}};
        if (pool.broad) return pool;
        auto add = [&](int first) {
            if (const auto row = complete(pool,first,target)) pool.explicit_rows.push_back(*row);
        };
        if (shape.repeats & 1) {
            add(mod(1LL*(target-anchor)*((r_+1)/2),r_));
        } else if (shape.repeats & 2) {
            add(anchor);
        } else {
            for (const int first : known_indexes_) add(first);
        }
        auto& choices = pool.explicit_rows;
        std::sort(choices.begin(),choices.end());
        choices.erase(std::unique(choices.begin(),choices.end()),choices.end());
        assert(!choices.empty());
        return pool;
    }

    std::size_t capacity(const Pool& pool) const {
        return pool.broad ? r_ : pool.explicit_rows.size();
    }

    std::optional<std::set<ScalarRow>> draw_transcript(const ScalarRow& seed,
            const std::vector<Pool>& pools, int target) {
        std::set<ScalarRow> used{seed};
        std::uniform_int_distribution<int> residue(0,r_-1);
        for (const Pool& pool : pools) {
            if (pool.broad) {
                bool placed = false;
                for (int attempt = 0; attempt < r_; ++attempt) {
                    const auto row = complete(pool,residue(rng_),target);
                    if (row && used.insert(*row).second) {
                        placed = true;
                        break;
                    }
                }
                if (!placed) return std::nullopt;
            } else {
                std::vector<ScalarRow> choices;
                for (const auto& row : pool.explicit_rows)
                    if (!used.count(row)) choices.push_back(row);
                if (choices.empty()) return std::nullopt;
                std::uniform_int_distribution<std::size_t> select(0,choices.size()-1);
                used.insert(choices[select(rng_)]);
            }
        }
        return used;
    }

    const Curve& curve_;
    const Anchors& anchors_;
    int r_;
    RankReplay replay_;
    std::vector<bool> known_;
    std::mt19937_64 rng_;
    std::vector<int> known_indexes_;
    std::vector<Point> subgroup_;
    std::map<Point,int> indices_;
    std::array<Surface,2> surface_{};
    std::array<std::array<Null,2>,2> null_{};
    std::array<WitnessCounts,2> surface_witnesses_{};
    std::array<std::array<WitnessCounts,trials>,2> null_witnesses_{};
};

void replay_recursive(const Curve& curve, const Point& G, const Point& T,
        int u, int r, int h, std::mt19937_64& rng, RankReplay replay = RankReplay::surface_only) {
    const bool compare_null = replay == RankReplay::matched_null || replay == RankReplay::witnesses;
    const Field& f = curve.f;
    const Point O;
    int limit = 0, anchor_scalar = 1;
    while ((1LL << limit) < r) ++limit;
    while (1LL*anchor_scalar*anchor_scalar < r) ++anchor_scalar;
    Work setup, common, baseline_work;
    const Point projected_G = setup.scale(curve,G,h);
    Anchors anchors{{O,0}};
    auto remember_anchor = [&](const Point& projected, int scalar) {
        const auto [it,inserted] = anchors.emplace(projected,scalar);
        assert(inserted || it->second == scalar);
        anchors.emplace(curve.neg(projected),mod(-scalar,r));
    };

    std::vector<Point> shifts{O};
    Point projected_shift;
    for (int j = 1; j <= limit; ++j) {
        shifts.push_back(setup.add(curve,shifts.back(),G));
        projected_shift = setup.add(curve,projected_shift,projected_G);
        remember_anchor(projected_shift,j);
    }
    const Point spread = setup.scale(curve,G,anchor_scalar);
    const Point projected_spread = setup.scale(curve,spread,h);
    remember_anchor(projected_spread,anchor_scalar);
    const std::vector<Lift> lifts{{O,O},{T,O},{G,projected_G},
        {setup.add(curve,G,T),projected_G},{spread,projected_spread},
        {setup.add(curve,spread,T),projected_spread}};

    std::optional<MatchedRankNull> rank_null;
    if (compare_null) rank_null.emplace(curve,anchors,projected_G,r,replay);
    std::optional<RecenteredAudit> correction_audit;
    if (replay == RankReplay::correction_audit) correction_audit.emplace(curve,anchors,r);
    std::optional<PointBankClosure> bank_closure;
    const bool growing = replay == RankReplay::bank_growth;
    if (replay == RankReplay::bank_closure || growing)
        bank_closure.emplace(curve,anchors,projected_G,projected_spread,r,!growing);
    std::optional<GrowingBankClosure> growth;
    if (growing) growth.emplace(*bank_closure,limit);

    Point A;
    U draws = 0;
    std::uniform_int_distribution<U> sample(1,f.q-1);
    do {
        ++draws;
        A = ulmer(f,u,f.p*f.p+1,f.pow(f.idx(sample(rng)),f.p*f.p-1));
    } while (!(curve.fr(curve.fr(A)) == setup.add(curve,A,T)));
    auto center_at = [&](const Point& offset, Work& work) {
        const Point X = curve.neg(work.add(curve,A,offset));
        return pencil_center(f,X,work.add(curve,X,T));
    };

    using Rows = std::map<std::array<Point,3>,Point>;
    auto check_rank = [&](const Rows& rows, bool recentered) {
        SignedRelations relations(curve,anchors,r);
        for (const auto& [points,correction] : rows) {
            if (recentered) relations.add_recentered(points,correction);
            else relations.add(points);
        }
        const auto result = relations.solve_by_elimination();
        if (recentered) {
            assert(relations.solve_by_elimination(true) == result);
        } else {
            int largest = 0;
            assert(relations.solve(largest) == result);
        }
        return result;
    };
    struct Totals {
        U centers = 0, fallbacks = 0, lines = 0, rows = 0, fresh = 0, solves = 0, added_solves = 0;
        U additions = 0, roots = 0, affordable = 0, within_budget = 0;
        int max_depth = 0;
    };
    std::array<std::array<Totals,2>,3> totals;
    const BabyGiant baseline(curve,G,r);
    const int inverse_three = inverse(3,r);
    U targets = 0, seeded = 0, seed_solves = 0;
    Point multiple;
    for (int k = 1; k < r; ++k) {
        multiple = curve.add(multiple,G);
        if (bank_closure && !bank_closure->selected(k)) continue;
        const int expected = mod(3LL*k,r);
        const Point Q = curve.mul(multiple,3);
        const Point projected_Q = curve.mul(Q,h);
        if (anchors.count(projected_Q)) continue;
        ++targets;
        const U baseline_before = baseline_work.additions;
        assert(baseline.solve(Q,baseline_work) == expected);
        const U budget = baseline.additions()+baseline_work.additions-baseline_before;
        const U common_before = common.additions;

        const Point P = common.scale(curve,Q,inverse_three);
        assert(P == multiple);
        const Point S = curve.neg(P);
        const auto first_center = center_at(P,common);
        const Projective coords{f.of(first_center[0]),f.of(first_center[1]),f.of(first_center[2])};
        const Line first_line = rational_projective(f,cross(f,coords,coordinates(f,S)));
        const auto residual = other_intersections(curve,first_line,S,common);
        if (!residual) continue;
        ++seeded;

        const std::array<Point,2> seed_factors{common.add(curve,P,(*residual)[0]),
            common.add(curve,P,(*residual)[1])};
        std::array<Point,3> seed{O,common.scale(curve,seed_factors[0],h),
            common.scale(curve,seed_factors[1],h)};
        const Point completion_target = bank_closure ? common.add(curve,seed[1],seed[2]) : projected_Q;
        assert((bank_closure ? completion_target : curve.add(seed[1],seed[2])) == projected_Q);
        const std::set<Point> seed_columns{std::min(seed[1],curve.neg(seed[1])),
            std::min(seed[2],curve.neg(seed[2]))};
        std::sort(seed.begin(),seed.end());
        const auto seed_answer = check_rank({{seed,O}},false);
        assert(!seed_answer || *seed_answer == expected);
        seed_solves += seed_answer.has_value();
        const U seed_cost = setup.additions+common.additions-common_before;

        const std::size_t arm_count = compare_null ? 2 : totals.size();
        for (std::size_t arm = correction_audit || bank_closure ? 2 : 0; arm < arm_count; ++arm) {
            const bool recentered = arm == 2;
            CandidateStats stats;
            Rows rows{{seed,O}};
            std::optional<GrowingBankClosure::Target> growth_test;
            if (growth) {
                growth_test.emplace(*bank_closure,completion_target,expected,seed);
                growth->observe(*growth_test,0,rows,seed_cost,seed_answer.has_value());
            }
            TargetEvents events;
            events.columns = seed_columns;
            std::map<std::array<Point,3>,RankRowShape> shapes;
            events.rank_shapes = compare_null ? &shapes : nullptr;
            std::vector<std::pair<Point,int>> frontier;
            std::set<Point> used{O};
            std::set<std::pair<Point,Line>> centers;
            U fallbacks = 0, affordable = 0;
            auto budget_answer = seed_cost <= budget ? seed_answer : std::nullopt;
            int max_depth = 0;
            auto append_children = [&](std::vector<Point> children, int depth) {
                std::sort(children.begin(),children.end(),[](const Point& a, const Point& b) {
                    return b < a;
                });
                children.erase(std::unique(children.begin(),children.end()),children.end());
                for (const auto& child : children)
                    if (!used.count(child)) frontier.emplace_back(child,depth);
            };
            if (arm != 0) append_children({seed_factors[0],seed_factors[1]},1);

            for (int j = 1; j <= limit; ++j) {
                Point U = shifts[j];
                int depth = 0;
                if (arm != 0) {
                    while (!frontier.empty() && used.count(frontier.back().first)) frontier.pop_back();
                    if (frontier.empty()) {
                        ++fallbacks;
                    } else {
                        U = frontier.back().first;
                        depth = frontier.back().second;
                        frontier.pop_back();
                    }
                    used.insert(U);
                    max_depth = std::max(max_depth,depth);
                }

                const Point center_offset = stats.work.add(curve,P,U);
                const Point translation = recentered ? center_offset : P;
                const Line center = center_at(center_offset,stats.work);
                if (centers.emplace(translation,center).second) {
                    std::set<std::array<Point,3>> next_rows;
                    std::vector<Point> children;
                    events.combined_rows = &next_rows;
                    events.raw_factors = arm == 0 ? nullptr : &children;
                    select_relations(curve,center,translation,lifts,anchors,r,h,0,stats,std::nullopt,&events);
                    events.combined_rows = nullptr;
                    events.raw_factors = nullptr;
                    if (!next_rows.empty()) {
                        const Point correction = recentered ? stats.work.scale(curve,U,h) : O;
                        for (const auto& row : next_rows) {
                            const Point sum = curve.add(curve.add(row[0],row[1]),row[2]);
                            assert(sum == curve.add(projected_Q,curve.mul(correction,3)));
                            const auto [it,inserted] = rows.emplace(row,correction);
                            assert(inserted || it->second == correction);
                        }
                    }
                    if (arm != 0) append_children(std::move(children),depth+1);
                }

                if (seed_cost+stats.work.additions <= budget) {
                    ++affordable;
                    budget_answer = check_rank(rows,recentered);
                    assert(!budget_answer || *budget_answer == expected);
                }
                if (growth_test) {
                    const auto current = check_rank(rows,true);
                    growth->observe(*growth_test,j,rows,seed_cost+stats.work.additions,current.has_value());
                    if (j == limit) growth->finish(*growth_test,budget);
                }
                if (j == 2 || j == limit) {
                    auto& total = totals[arm][j == 2 ? 0 : 1];
                    const auto result = check_rank(rows,recentered);
                    assert(!seed_answer || result);
                    assert(!result || (*result == expected && curve.mul(G,*result) == Q));
                    if (correction_audit && j == limit) correction_audit->observe(rows,result);
                    if (bank_closure && !growth && j == 2)
                        bank_closure->observe_two_centers(completion_target,expected,rows,result.has_value(),
                            seed_cost+stats.work.additions,budget);
                    if (bank_closure && !growth && j == limit)
                        bank_closure->observe(completion_target,expected,seed,rows,seed_answer.has_value(),
                            result.has_value(),seed_cost,seed_cost+stats.work.additions,budget);
                    if (rank_null && j == limit) {
                        assert(rows.size() == 1+shapes.size()-shapes.count(seed));
                        rank_null->observe(arm,seed,shapes,projected_Q,expected,result.has_value());
                    }
                    total.solves += result.has_value();
                    total.added_solves += result.has_value() && !seed_answer;
                    total.centers += centers.size();
                    total.fallbacks += fallbacks;
                    total.lines += stats.lines;
                    total.rows += rows.size()-1;
                    total.fresh += std::count_if(events.columns.begin(),events.columns.end(),
                        [&](const Point& point) { return !seed_columns.count(point) && !anchors.count(point); });
                    total.additions += stats.work.additions;
                    total.roots += stats.work.square_roots;
                    total.affordable += affordable;
                    total.within_budget += budget_answer.has_value();
                    total.max_depth = std::max(total.max_depth,max_depth);
                }
            }
        }
    }

    if (correction_audit) {
        correction_audit->report(h,targets,seeded,seed_solves,totals[2][1].within_budget);
        return;
    }
    if (growth) {
        growth->report(h,targets,seeded);
        return;
    }
    if (bank_closure) {
        bank_closure->report(h,targets,seeded);
        return;
    }
    if (rank_null) {
        rank_null->report(h,targets,seeded,seed_solves);
        return;
    }
    for (std::size_t arm = 0; arm < totals.size(); ++arm) {
        for (int checkpoint = 0; checkpoint < 2; ++checkpoint) {
            const auto& t = totals[arm][checkpoint];
            std::cout << f.p << ' ' << curve.a4[0] << ' ' << r << ' ' << h << ' ' << arm
                      << ' ' << (checkpoint == 0 ? 2 : limit) << ' ' << targets << ' ' << seeded
                      << ' ' << seed_solves << ' ' << draws << ' ' << setup.additions
                      << ' ' << common.additions << ' ' << common.square_roots
                      << ' ' << baseline.additions() << ' ' << baseline_work.additions
                      << ' ' << t.centers << ' ' << t.fallbacks << ' ' << t.max_depth
                      << ' ' << t.lines << ' ' << t.rows << ' ' << t.fresh
                      << ' ' << t.solves << ' ' << t.added_solves << ' ' << t.additions
                      << ' ' << t.roots << ' ' << t.affordable << ' ' << t.within_budget << '\n';
        }
    }
}

int inverse_unit(int value, int modulus) {
    int left = modulus, right = value%modulus;
    std::int64_t a = 0, b = 1;
    while (right != 0) {
        const int quotient = left/right, remainder = left%right;
        const std::int64_t next = a-quotient*b;
        left = right;
        right = remainder;
        a = b;
        b = next;
    }
    assert(left == 1);
    return mod(a,modulus);
}

void replay_kummer_lifts(const Curve& curve, const Point& G, const Point& T,
        int u, int r, int h, std::mt19937_64& rng) {
    const Field& f = curve.f;
    const Point O;
    const int e = inverse_unit(r,f.p-1);
    int control = e;
    do {
        control = (control+2)%(f.p-1);
    } while (control == e || control == f.p-1-e || control <= 1
        || control == f.p-2 || std::gcd(control,f.p-1) != 1);
    const std::array<int,2> exponents{e,control};
    const int inverse_u = f.pow(f.of(u),f.p-2)[0];
    auto factor_x = [&](int x, int exponent) {
        const F normalized = f.of(f.m(1LL*x*inverse_u));
        return f.m(1LL*u*f.pow(normalized,exponent)[0]);
    };
    const int t = curve.a4[0];
    const int branch_overlap = 2+2*(f.pow(f.of(u),r-1) == f.of(1) || f.pow(f.of(u),r+1) == f.of(1));
    const int composite_genus = 2*r+3-branch_overlap;
    int direct_degree_floor = 1;
    while (2LL*direct_degree_floor*direct_degree_floor+3 < r) ++direct_degree_floor;

    Work setup, shared, baseline_work;
    const Point projected_G = setup.scale(curve,G,h);
    const Anchors anchors{{O,0},{projected_G,1},{curve.neg(projected_G),r-1}};
    const std::vector<Lift> lifts{{O,O},{T,O},{G,projected_G},{setup.add(curve,G,T),projected_G}};
    std::uniform_int_distribution<U> sample(1,f.q-1);
    Point A;
    U draws = 0;
    do {
        ++draws;
        A = ulmer(f,u,f.p*f.p+1,f.pow(f.idx(sample(rng)),f.p*f.p-1));
    } while (!(curve.fr(curve.fr(A)) == setup.add(curve,A,T)));
    struct Arm {
        CandidateStats work;
        U admitted = 0, centers = 0, rows = 0, recovered = 0, shared_recovered = 0;
        U budget_centers = 0, budget_recovered = 0, selector_multiplications = 0;
    };
    std::array<Arm,2> arms;
    const int inverse_three = inverse(3,r);
    const BabyGiant baseline(curve,G,r);
    U targets = 0, both = 0;
    Point multiple;
    for (int k = 1; k < r; ++k) {
        multiple = curve.add(multiple,G);
        const int expected = mod(3LL*k,r);
        if (expected == 1 || expected == r-1) continue;
        ++targets;
        const Point Q = curve.mul(multiple,3);
        const U baseline_before = baseline_work.additions, shared_before = shared.additions;
        assert(baseline.solve(Q,baseline_work) == expected);
        const U allowance = baseline.additions()+baseline_work.additions-baseline_before;
        const Point P = shared.scale(curve,Q,inverse_three);
        assert(P == multiple && P.x != f.of(0));
        const Point shifted_P = curve.add(P,T);
        std::array<bool,2> admitted{}, recovered{};
        for (std::size_t i = 0; i < arms.size(); ++i) {
            auto& arm = arms[i];
            const U before = arm.work.work.additions;
            counters.reset();
            counters.on = true;
            const int x = factor_x(P.x[0],exponents[i]);
            const auto y = prime_root(f,ordinate_square(curve,x),arm.work.work);
            counters.on = false;
            arm.selector_multiplications += counters.field_mul;
            if (i == 0) {
                assert(f.pow(f.of(f.m(1LL*x*inverse_u)),r) == f.of(f.m(1LL*P.x[0]*inverse_u)));
            }
            const int reflected_x = factor_x(shifted_P.x[0],exponents[i]);
            assert(f.m(1LL*x*reflected_x) == t);
            if (!y) continue;
            ++arm.admitted;
            admitted[i] = true;
            const Point W{f.of(x),f.of(*y),false};
            assert(curve.on(W));
            std::set<Line> centers;
            std::set<std::array<Point,3>> rows;
            TargetEvents events;
            events.combined_rows = &rows;
            bool in_budget = false;
            auto solve = [&]() {
                SignedRelations relations(curve,anchors,r);
                for (const auto& row : rows) relations.add(row);
                int largest = 0;
                const auto answer = relations.solve(largest);
                assert(relations.solve_by_elimination() == answer);
                assert(!answer || (*answer == expected && curve.mul(G,*answer) == Q));
                return answer.has_value();
            };
            for (const Point& point : {W,curve.neg(W)}) {
                const Point X = curve.neg(arm.work.work.add(curve,A,point));
                const Line center = pencil_center(f,X,arm.work.work.add(curve,X,T));
                const Point reflected = curve.add(point,T);
                const Point conjugate_offset = curve.neg(curve.add(A,reflected));
                assert(reflected.x == f.of(reflected_x) && curve.on(reflected));
                assert(center == pencil_center(f,conjugate_offset,curve.add(conjugate_offset,T)));
                if (!centers.insert(center).second) continue;
                ++arm.centers;
                select_relations(curve,center,P,lifts,anchors,r,h,0,arm.work,std::nullopt,&events);
                if (setup.additions+shared.additions-shared_before+arm.work.work.additions-before <= allowance) {
                    ++arm.budget_centers;
                    in_budget = solve();
                }
            }
            arm.rows += rows.size();
            recovered[i] = solve();
            arm.recovered += recovered[i];
            arm.budget_recovered += in_budget;
        }
        if (admitted[0] && admitted[1]) {
            ++both;
            for (std::size_t i = 0; i < arms.size(); ++i) arms[i].shared_recovered += recovered[i];
        }
    }

    for (std::size_t i = 0; i < arms.size(); ++i) {
        const auto& arm = arms[i];
        std::cout << f.p << ' ' << t << ' ' << r << ' ' << h << ' ' << i << ' ' << exponents[i]
                  << ' ' << targets << ' ' << arm.admitted << ' ' << both << ' ' << draws
                  << ' ' << setup.additions << ' ' << shared.additions << ' ' << baseline.additions()
                  << ' ' << baseline_work.additions << ' ' << arm.centers << ' ' << arm.work.lines
                  << ' ' << arm.rows << ' ' << arm.recovered << ' ' << arm.shared_recovered
                  << ' ' << arm.budget_centers << ' ' << arm.budget_recovered << ' ' << arm.work.work.additions
                  << ' ' << arm.selector_multiplications << ' ' << arm.work.work.square_roots
                  << ' ' << direct_degree_floor << ' ' << composite_genus << '\n';
    }
}

int main(int argc, char** argv) {
    const bool split_schedule = argc == 2 && std::string(argv[1]) == "split-schedule";
    const bool adaptive_calibration = argc == 2 && std::string(argv[1]) == "adaptive-calibration";
    const bool forced_joins = argc == 2 && std::string(argv[1]) == "forced-joins";
    const bool branch_conditioned = argc == 2 && std::string(argv[1]) == "branch-conditioned";
    const bool rank_null = argc == 2 && std::string(argv[1]) == "embedding-rank-null";
    const bool rank_witnesses = argc == 2 && std::string(argv[1]) == "embedding-rank-witnesses";
    const bool embedding_audit = argc == 2 && std::string(argv[1]) == "embedding-recentered-audit";
    const bool recentered_audit = embedding_audit || (argc == 2 && std::string(argv[1]) == "recentered-audit");
    const bool embedding_closure = argc == 2 && std::string(argv[1]) == "embedding-bank-closure";
    const bool bank_closure = embedding_closure || (argc == 2 && std::string(argv[1]) == "bank-closure");
    const bool embedding_growth = argc == 2 && std::string(argv[1]) == "embedding-bank-growth";
    const bool bank_growth = embedding_growth || (argc == 2 && std::string(argv[1]) == "bank-growth");
    if (argc == 2 && std::string(argv[1]) == "seed-support-orders") {
        int order;
        while (std::cin >> order) SeedCostReplay::support_orders(order);
        return 0;
    }
    const bool support = argc == 2 && std::string(argv[1]) == "seed-support";
    const bool trace_split = argc == 2 && std::string(argv[1]) == "embedding-trace-split";
    const bool intervals = argc == 2 && std::string(argv[1]) == "embedding-intervals";
    const bool small_section = argc == 2 && std::string(argv[1]) == "joint-section";
    const bool matched_section = argc == 2 && std::string(argv[1]) == "embedding-joint-section";
    const bool joint_control = small_section || (argc == 2 && std::string(argv[1]) == "joint-centers");
    const bool joint_digits = matched_section || (argc == 2 && std::string(argv[1]) == "embedding-joint-centers");
    const bool count_control = argc == 2 && std::string(argv[1]) == "center-count";
    const bool holdout = argc == 2 && std::string(argv[1]) == "embedding-center-holdout";
    const bool count_digits = joint_digits || holdout || (argc == 2 && std::string(argv[1]) == "embedding-center-count");
    const bool prescribed = argc == 2 && std::string(argv[1]) == "embedding-prescribed-splits";
    const bool embedding_support = argc == 2 && std::string(argv[1]) == "embedding-seed-support";
    const bool active_center = argc == 2 && std::string(argv[1]) == "embedding-active-center";
    const bool quotient_center = argc == 2 && std::string(argv[1]) == "embedding-quotient-center";
    const bool fixed_center = argc == 2 && std::string(argv[1]) == "embedding-fixed-center";
    const bool fixed_quotient = argc == 2 && std::string(argv[1]) == "embedding-fixed-quotient";
    const bool paired = argc == 2 && std::string(argv[1]) == "embedding-paired-rank";
    const bool seed_cost = paired || active_center || quotient_center || fixed_center || fixed_quotient
        || (argc == 2 && std::string(argv[1]) == "embedding-seed-cost");
    const bool embedding_recursive = trace_split || intervals || count_digits || prescribed || embedding_support || rank_null || rank_witnesses || embedding_audit || embedding_closure || embedding_growth || seed_cost
        || (argc == 2 && std::string(argv[1]) == "embedding-recursive");
    const bool recursive = embedding_recursive || recentered_audit || bank_closure || bank_growth
        || (argc == 2 && std::string(argv[1]) == "recursive");
    const bool kummer_lifts = argc == 2 && std::string(argv[1]) == "kummer-lifts";
    const bool shared_covers = argc == 2 && std::string(argv[1]) == "shared-covers";
    const bool collision_profile = argc == 2 && std::string(argv[1]) == "collision-profile";
    const bool select_overlaps = collision_profile || (argc == 2 && std::string(argv[1]) == "overlap-rank");
    if (argc != 1 && !joint_control && !count_control && !support && !select_overlaps && !shared_covers && !split_schedule && !adaptive_calibration && !forced_joins && !branch_conditioned && !recursive && !kummer_lifts) {
        std::cerr << "usage: cofactor_pencil [overlap-rank|collision-profile|shared-covers|split-schedule|adaptive-calibration|forced-joins|branch-conditioned|recursive|embedding-recursive|embedding-rank-null|embedding-rank-witnesses|recentered-audit|embedding-recentered-audit|bank-closure|embedding-bank-closure|bank-growth|embedding-bank-growth|embedding-seed-cost|embedding-active-center|embedding-quotient-center|embedding-fixed-center|embedding-fixed-quotient|seed-support|embedding-seed-support|seed-support-orders|embedding-paired-rank|embedding-prescribed-splits|center-count|embedding-center-count|embedding-center-holdout|joint-centers|embedding-joint-centers|joint-section|embedding-joint-section|embedding-intervals|embedding-trace-split|kummer-lifts]\n";
        return 2;
    }
    std::mt19937_64 setup_rng(20261212), marking_rng(20261208),
        target_rng(20261213), control_rng(20261214), spread_rng(20261215), overlap_rng(20261220);
    std::mt19937_64 join_centers(20261222);
    int p,u,t,r,n,gx,gy;
    while (std::cin >> p >> u >> t >> r >> n >> gx >> gy) {
        const Field f = make_field(p);
        const Curve curve{f,f.of(1+t),f.of(t)};
        const Point G{f.of(gx),f.of(gy),false}, T{f.of(0),f.of(0),false}, O;
        const int h = n/r, d = p*p+1;
        assert(n % r == 0 && std::gcd(h,r) == 1 && (embedding_recursive || d % r == 0) && t == u*u%p);
        assert(curve.on(G) && curve.mul(G,r) == O);
        if (joint_control) {
            if (r <= 113) SeedCostReplay::joint_control(curve,G,T,u,r,n,small_section);
            continue;
        }
        if (count_control) {
            if (r <= 113) ActiveCenterCount::exhaustive(curve,G,r,n);
            continue;
        }
        if (support) {
            if (r <= 113) SeedCostReplay::support(curve,G,T,u,r,h,nullptr);
            continue;
        }
        if (embedding_recursive) {
            int degree, pair, arm;
            if (!(std::cin >> degree >> pair >> arm)) return 2;
            int power = p%r, actual_degree = 1;
            while (power != 1 && actual_degree < r) {
                power = 1LL*power*p%r;
                ++actual_degree;
            }
            assert(power == 1 && actual_degree == degree && h == 8);
            assert((arm == 0 && degree == 4) || (arm == 1 && degree >= 64));
            std::mt19937_64 paired_marking(20261208+pair);
            if (trace_split) {
                SeedCostReplay::trace_split(curve,G,T,u,r,h);
                continue;
            }
            if (intervals) {
                SeedCostReplay::interval_counts(curve,G,u,r,h);
                continue;
            }
            if (count_digits) {
                SeedCostReplay::center_counts(curve,G,u,r,h,holdout,joint_digits,matched_section);
                continue;
            }
            if (prescribed) {
                SeedCostReplay::prescribed(curve,G,T,u,r,h,paired_marking);
                continue;
            }
            if (embedding_support) {
                SeedCostReplay::support(curve,G,T,u,r,h,&paired_marking);
                continue;
            }
            if (seed_cost) {
                SeedCenter center_method = SeedCenter::quartic;
                if (active_center) center_method = SeedCenter::subfield;
                if (quotient_center) center_method = SeedCenter::quotient;
                if (fixed_center) center_method = SeedCenter::fixed_subfield;
                if (fixed_quotient) center_method = SeedCenter::fixed_quotient;
                if (paired) center_method = SeedCenter::paired;
                SeedCostReplay::replay(curve,G,T,u,r,h,paired_marking,center_method);
                continue;
            }
            RankReplay replay = RankReplay::surface_only;
            if (embedding_growth) replay = RankReplay::bank_growth;
            if (embedding_closure) replay = RankReplay::bank_closure;
            if (embedding_audit) replay = RankReplay::correction_audit;
            if (rank_witnesses) replay = RankReplay::witnesses;
            if (rank_null) replay = RankReplay::matched_null;
            replay_recursive(curve,G,T,u,r,h,paired_marking,replay);
            continue;
        }
        if (kummer_lifts) {
            replay_kummer_lifts(curve,G,T,u,r,h,marking_rng);
            continue;
        }
        if (recursive) {
            RankReplay replay = RankReplay::surface_only;
            if (bank_growth) replay = RankReplay::bank_growth;
            if (bank_closure) replay = RankReplay::bank_closure;
            if (recentered_audit) replay = RankReplay::correction_audit;
            replay_recursive(curve,G,T,u,r,h,marking_rng,replay);
            continue;
        }
        if (branch_conditioned) {
            replay_branch_conditioned(curve,G,T,u,r,h,marking_rng);
            continue;
        }
        if (forced_joins) {
            replay_forced_joins(curve,G,T,u,r,h,marking_rng,target_rng,join_centers);
            continue;
        }
        if (adaptive_calibration) {
            replay_adaptive_calibration(curve,G,T,u,r,h,marking_rng);
            continue;
        }
        if (split_schedule) {
            replay_split_schedule(curve,G,r,h);
            continue;
        }
        Work setup;
        U proposals = 0, kernel_draws = 0, calibration_draws = 0;
        std::set<Point> kernel{O};
        while (int(kernel.size()) < h) {
            ++kernel_draws;
            const Point point = sample_prime_point(curve,setup_rng,setup,proposals);
            const Point member = setup.scale(curve,point,r);
            assert(curve.mul(member,h) == O);
            kernel.insert(member);
        }
        if (shared_covers) {
            replay_shared_covers(curve,G,kernel,u,r,h,marking_rng);
            continue;
        }
        Point calibration;
        std::optional<Line> fixed_center, fixed_control;
        Point fixed_evaluation, W;
        U overlap_proposals=0;
        if (select_overlaps) {
            W=order_four(curve,kernel);
            assert(!W.infinity);
            while (!fixed_center && calibration_draws<64) {
                ++calibration_draws;
                const Point R=sample_prime_point(curve,overlap_rng,setup,overlap_proposals);
                const auto center=overlap_center(curve,R,W);
                if (!center) continue;
                const auto X=invert_active_center(curve,*center);
                if (!X) continue;
                const auto discriminant=residual_branch_form(curve,*center);
                if (collision_profile) {
                    const auto certificate=certify_lift_branches(curve,discriminant,kernel);
                    if (!certificate.complete || certificate.singleton_points==0) continue;
                }
                fixed_center=*center;
                fixed_evaluation=*X;
                fixed_control=random_external_center(curve,*center,control_rng);
                assert(discriminant.at(f,curve.neg(curve.mul(R,2)))==0);
                assert(discriminant.at(f,curve.neg(curve.mul(curve.add(R,W),2)))==0);
            }
            assert(fixed_center && fixed_control);
        } else {
            std::uniform_int_distribution<U> marking(1,f.q-1);
            do {
                ++calibration_draws;
                calibration = ulmer(f,u,d,f.pow(f.idx(marking(marking_rng)),p*p-1));
            } while (!(curve.fr(curve.fr(calibration)) == setup.add(curve,calibration,T)));
        }
        if (collision_profile) {
            replay_fixed_collision(curve,G,W,*fixed_center,fixed_evaluation,r,h);
            continue;
        }

        int max_anchor = 1, short_anchor = 1;
        while ((max_anchor+1)*(max_anchor+1) <= r) ++max_anchor;
        while (1LL*(short_anchor+1)*(short_anchor+1)*(short_anchor+1)*(short_anchor+1) <= r) ++short_anchor;
        const int inverse_three = inverse(3,r);
        std::vector<int> consecutive(max_anchor+1);
        std::iota(consecutive.begin(),consecutive.end(),0);
        std::vector<int> spread{0};
        std::set<int> excluded(consecutive.begin(),consecutive.end());
        if (r >= 1000) {
            std::set<int> used_anchors{0};
            std::uniform_int_distribution<int> anchor_scalar(1,(r-1)/2);
            while (int(spread.size()) <= max_anchor) {
                const int k = anchor_scalar(spread_rng);
                if (!used_anchors.insert(k).second) continue;
                spread.push_back(k);
                excluded.insert(k);
            }
        }
        const int target_count = std::min(24,r+1-2*int(excluded.size()));
        std::uniform_int_distribution<int> scalar(1,r-1);
        std::set<int> used;
        std::vector<std::pair<int,Point>> targets;
        while (int(targets.size()) < target_count) {
            const int k = scalar(target_rng);
            if (excluded.count(std::min(k,r-k))) continue;
            if (used.insert(k).second) targets.emplace_back(k,curve.mul(G,k));
        }
        const BabyGiant reference(curve,G,r);
        Work baseline;
        for (const auto& [expected,Q] : targets) {
            const int found = reference.solve(Q,baseline);
            assert(found == expected);
        }

        for (int spread_mode = 0; spread_mode <= (r >= 1000); ++spread_mode) {
            const auto& anchor_sequence = spread_mode != 0 ? spread : consecutive;
            for (int limit : {short_anchor,max_anchor}) {
                CandidateStats surface, ordinary;
                Work anchor_setup;
                Anchors anchors;
                std::vector<Lift> lifts;
                const Point projected_generator = anchor_setup.scale(curve,G,h);
                Point anchor, projected;
                std::vector<int> chosen(anchor_sequence.begin(),anchor_sequence.begin() + limit + 1);
                std::sort(chosen.begin(),chosen.end());
                int previous = 0;
                for (int k : chosen) {
                    const int gap = k - previous;
                    if (gap == 1) {
                        anchor = anchor_setup.add(curve,anchor,G);
                        projected = anchor_setup.add(curve,projected,projected_generator);
                    } else if (gap > 1) {
                        const Point increment = anchor_setup.scale(curve,G,gap);
                        anchor = anchor_setup.add(curve,anchor,increment);
                        projected = anchor_setup.scale(curve,anchor,h);
                    }
                    previous = k;
                    anchors.emplace(projected,k);
                    anchors.emplace(curve.neg(projected),mod(-k,r));
                    for (const Point& member : kernel) {
                        lifts.push_back({anchor_setup.add(curve,anchor,member),projected});
                    }
                }
                for (const auto& [expected,Q] : targets) {
                    const Point translation = surface.work.scale(curve,Q,inverse_three);
                    ordinary.work.scale(curve,Q,inverse_three);
                    assert(curve.mul(translation,3) == Q);
                    const Point X = fixed_center ? fixed_evaluation
                        : curve.neg(surface.work.add(curve,calibration,translation));
                    const Line center = fixed_center ? *fixed_center : pencil_center(f,X,surface.work.add(curve,X,T));
                    const Line control = fixed_control ? *fixed_control : random_external_center(curve,center,control_rng);
                    const int radius = spread_mode ? 0 : limit;
                    const auto first = select_relations(curve,center,translation,lifts,anchors,r,h,radius,surface,X);
                    const auto second = select_relations(curve,control,translation,lifts,anchors,r,h,radius,ordinary,std::nullopt);
                    if (first) assert(*first == expected && curve.mul(G,*first) == Q);
                    if (second) assert(*second == expected && curve.mul(G,*second) == Q);
                }
                std::cout << p << ' ' << t << ' ' << r << ' ' << h << ' ' << spread_mode << ' ' << limit << ' ' << target_count
                          << ' ' << kernel_draws << ' ' << proposals << ' ' << calibration_draws
                          << ' ' << setup.additions << ' ' << setup.square_roots << ' ' << anchor_setup.additions;
                report(surface);
                report(ordinary);
                std::cout << ' ' << reference.additions() << ' ' << baseline.additions;
                if (select_overlaps) std::cout << ' ' << overlap_proposals;
                std::cout << '\n';
            }
        }
    }
}
