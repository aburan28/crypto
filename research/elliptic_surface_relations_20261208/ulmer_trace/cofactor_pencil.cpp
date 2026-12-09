#include "pencil_overlap.hpp"

#include <algorithm>
#include <iostream>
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
    if (f.pow(a,(f.p-1)/2) != one) return std::nullopt;
    const F root = square_root(f,a,f.of(f.ns),f.p);
    assert(root == f.of(root[0]));
    return root[0];
}

int ordinate_square(const Curve& curve, int x) {
    const Field& f = curve.f;
    return f.m(1LL*f.m(1LL*x*(x+1))*(x+curve.a4[0]));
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
        const int x = f.m(-1LL*a*f.pow(f.of(b),f.p-2)[0]);
        const auto y = prime_root(f,ordinate_square(curve,x),work);
        if (!y) return std::nullopt;
        return std::array<Point,2>{Point{f.of(x),f.of(*y),false},Point{f.of(x),f.of(-*y),false}};
    }
    assert(!known.infinity);
    const int inv = f.pow(f.of(c),f.p-2)[0];
    const int slope = f.m(-1LL*b*inv), intercept = f.m(-1LL*a*inv);
    const int linear = f.m(curve.a2[0] - 1LL*slope*slope + known.x[0]);
    const int constant = f.m(curve.a4[0] - 2LL*slope*intercept + 1LL*known.x[0]*linear);
    assert(f.m(1LL*known.x[0]*constant - 1LL*intercept*intercept) == 0);
    const auto root = prime_root(f,f.m(1LL*linear*linear-4LL*constant),work);
    if (!root) return std::nullopt;
    std::array<Point,2> factors;
    for (int i = 0; i < 2; ++i) {
        const int x = f.m(1LL*(-linear + (i == 0 ? *root : -*root))*((f.p+1)/2));
        factors[i] = {f.of(x),f.of(f.m(1LL*slope*x+intercept)),false};
        assert(curve.on(factors[i]));
    }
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
        Row row;
        std::map<int,int> unknown;
        for (auto point : points) {
            const auto known = anchors_.find(point);
            if (known != anchors_.end()) {
                row.known += known->second;
                continue;
            }
            const Point opposite = curve_.neg(point);
            const int sign = opposite < point ? -1 : 1;
            if (sign < 0) point = opposite;
            const int column = labels_.emplace(point,labels_.size()).first->second;
            unknown[column] += sign;
        }
        for (const auto& [column, coefficient] : unknown) {
            if (coefficient != 0) row.terms.push_back({column,coefficient});
        }
        assert(row.terms.size() <= 2);
        rows_.push_back(std::move(row));
    }

    std::optional<int> solve(int& largest_component) const {
        std::vector<std::vector<int>> incident_rows(labels_.size());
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
        std::vector<std::optional<Expression>> expressions(labels_.size());
        for (int root = 0; root < int(labels_.size()); ++root) {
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

    std::optional<int> solve_by_elimination() const {
        using SparseRow = std::pair<std::map<int,int>,int>;
        const int target = labels_.size();
        std::vector<SparseRow> basis(target + 1);
        for (const auto& row : rows_) {
            std::map<int,int> coefficients{{target,order_-1}};
            for (const auto& term : row.terms) coefficients.emplace(term.variable,mod(term.sign,order_));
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

    bool has_anchored_row() const {
        return std::any_of(rows_.begin(),rows_.end(),[](const Row& row){return row.terms.empty();});
    }

private:
    const Curve& curve_;
    const std::map<Point,int>& anchors_;
    int order_;
    std::map<Point,int> labels_;
    std::vector<Row> rows_;
};

struct CandidateStats {
    U lines = 0, split = 0, rows = 0, recoveries = 0, coupled = 0;
    int largest_component = 0;
    Work work;
};

using Anchors = std::map<Point,int>;
struct Lift { Point point, anchor; };
struct TargetEvents {
    bool branch = false, anchor = false, repeated = false;
    std::set<Point> columns;
    std::set<std::array<Point,3>>* combined_rows = nullptr;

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
            row[i+1] = stats.work.add(curve,stats.work.scale(curve,(*factors)[i],h),projected_translation);
            if (events) {
                const Point opposite=curve.neg(row[i+1]);
                events->anchor |= anchors.count(row[i+1]) || anchors.count(opposite);
                events->repeated |= !events->columns.insert(std::min(opposite,row[i+1])).second;
            }
        }
        assert(curve.add(curve.add(row[0],row[1]),row[2]) == target);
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

int main(int argc, char** argv) {
    const bool split_schedule = argc == 2 && std::string(argv[1]) == "split-schedule";
    const bool adaptive_calibration = argc == 2 && std::string(argv[1]) == "adaptive-calibration";
    const bool forced_joins = argc == 2 && std::string(argv[1]) == "forced-joins";
    const bool shared_covers = argc == 2 && std::string(argv[1]) == "shared-covers";
    const bool collision_profile = argc == 2 && std::string(argv[1]) == "collision-profile";
    const bool select_overlaps = collision_profile || (argc == 2 && std::string(argv[1]) == "overlap-rank");
    if (argc != 1 && !select_overlaps && !shared_covers && !split_schedule && !adaptive_calibration && !forced_joins) {
        std::cerr << "usage: cofactor_pencil [overlap-rank|collision-profile|shared-covers|split-schedule|adaptive-calibration|forced-joins]\n";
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
        assert(n % r == 0 && std::gcd(h,r) == 1 && d % r == 0 && t == u*u%p);
        assert(curve.on(G) && curve.mul(G,r) == O);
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
