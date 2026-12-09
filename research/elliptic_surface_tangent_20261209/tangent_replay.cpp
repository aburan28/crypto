#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <tuple>
#include <vector>

struct Dual {
    int value = 0, first = 0;
    bool operator==(const Dual& other) const {
        return value == other.value && first == other.first;
    }
};

struct Work {
    std::uint64_t additions = 0, inversions = 0;
};

struct Field {
    int p;
    bool mixed = false;

    int mod(std::int64_t n) const {
        n %= p;
        return static_cast<int>(n < 0 ? n + p : n);
    }

    Dual scalar(int n) const { return normalize(n,0); }
    Dual add(Dual x, Dual y) const { return normalize(x.value+y.value,x.first+y.first); }
    Dual sub(Dual x, Dual y) const { return normalize(x.value-y.value,x.first-y.first); }

    Dual mul(Dual x, Dual y) const {
        return normalize(1LL*x.value*y.value,1LL*x.value*y.first + 1LL*x.first*y.value);
    }

    int inverse(int value, Work& work) const {
        assert(value != 0);
        ++work.inversions;
        int answer=1;
        for (int exponent=p-2; exponent != 0; exponent/=2) {
            if (exponent % 2 != 0) answer=mod(1LL*answer*value);
            value=mod(1LL*value*value);
        }
        return answer;
    }

    Dual divide(Dual x, Dual y, Work& work) const {
        const int v = inverse(y.value,work);
        const int extra = normalize(1LL*v*y.value,1LL*v*y.first).first;
        return mul(x,{v,mod(-1LL*v*extra)});
    }

private:
    Dual normalize(std::int64_t value, std::int64_t first) const {
        const int residue = mod(value);
        if (mixed) first += (value-residue)/p;
        return {residue,mod(first)};
    }
};

struct Point {
    Dual x, y;
    bool infinity = true;
    bool operator==(const Point& other) const {
        return infinity == other.infinity && (infinity || (x == other.x && y == other.y));
    }
    bool operator<(const Point& other) const {
        return std::tie(infinity,x.value,y.value,x.first,y.first) <
               std::tie(other.infinity,other.x.value,other.y.value,other.x.first,other.y.first);
    }
};

struct Curve {
    Field field;
    Dual a,b;

    Point neg(Point P) const {
        P.y = field.sub({},P.y);
        return P;
    }

    bool on(const Point& P) const {
        const Field& f=field;
        return P.infinity || f.mul(P.y,P.y) ==
            f.add(f.mul(P.x,f.add(f.mul(P.x,P.x),a)),b);
    }

    Point add(const Point& P,const Point& Q,Work& work) const {
        ++work.additions;
        const Field& f=field;
        if (P.infinity) return Q;
        if (Q.infinity) return P;
        Dual rise,run;
        if (P.x.value == Q.x.value) {
            if (f.mod(P.y.value+Q.y.value) == 0) {
                assert(P == neg(Q));
                return {};
            }
            assert(P == Q);
            rise = f.add(f.mul(f.scalar(3),f.mul(P.x,P.x)),a);
            run = f.mul(f.scalar(2),P.y);
        } else {
            rise = f.sub(Q.y,P.y);
            run = f.sub(Q.x,P.x);
        }
        const Dual slope=f.divide(rise,run,work);
        const Dual x=f.sub(f.sub(f.mul(slope,slope),P.x),Q.x);
        return {x,f.sub(f.mul(slope,f.sub(P.x,x)),P.y),false};
    }

    Point scale(const Point& P, int scalar,Work& work) const {
        Point result, current=P;
        for (int i=scalar; i!=0; i/=2) {
            if (i%2 != 0) result=add(result,current,work);
            if (i>1) current=add(current,current,work);
        }
        return result;
    }
};

int readout(const Curve& deformation,const Point& reduced,int order,
            bool shifted_lift, bool alternate_split, Work& work) {
    if (reduced.infinity) return 0;
    const Field& f = deformation.field;
    Point lift = reduced;
    lift.x.first = shifted_lift ? f.mod(2*lift.y.value) : 0;
    const Dual rhs=f.add(f.mul(lift.x,f.add(f.mul(lift.x,lift.x),deformation.a)),deformation.b);
    const Dual square=f.mul(lift.y,lift.y);
    assert(rhs.value==square.value);
    lift.y.first=f.mod(1LL*(rhs.first-square.first)*f.inverse(f.mod(2*lift.y.value),work));
    assert(deformation.on(lift));
    const int split=alternate_split ? order/3 : (order-1)/2;
    const Point left=deformation.scale(lift,split,work);
    const Point right=alternate_split ? deformation.scale(lift,order-split,work)
                                     : deformation.add(left,lift,work);
    assert(!left.infinity && !right.infinity && left.x.value==right.x.value);
    assert(f.mod(left.y.value+right.y.value)==0 && left.y.value!=0);
    // Near infinity the parameter -X/Y for conjugate reductions is
    // (x_right-x_left)/(y_right-y_left) modulo epsilon squared.
    return f.mod(1LL*(right.x.first-left.x.first)*f.inverse(f.mod(right.y.value-left.y.value),work));
}

class BabyGiant {
public:
    BabyGiant(const Curve& curve,const Point& generator,int order) : curve_(curve), order_(order) {
        while (step_*step_<order_) ++step_;
        Point current;
        for (int i=0; i<step_; ++i) {
            table_.emplace(current,i);
            current=curve_.add(current,generator,setup);
        }
        giant_=curve_.neg(current);
    }

    int grade(const Point& target,Work& work) const {
        Point current=target;
        for (int i=0; i*step_<order_; ++i) {
            const auto found=table_.find(current);
            if (found!=table_.end()) return (i*step_+found->second)%order_;
            current=curve_.add(current,giant_,work);
        }
        assert(false);
        return 0;
    }

    Work setup;

private:
    const Curve& curve_;
    int order_,step_=1;
    std::map<Point,int> table_;
    Point giant_;
};

int main() {
    std::mt19937_64 rng(20261219);
    int p,a,b,order,x,y,mode;
    while (std::cin>>p>>a>>b>>order>>x>>y>>mode) {
        assert(p>=7 && p<=100019 && order>=7 && (mode==2 || order==p));
        const Field f{p};
        const Curve constant{f,f.scalar(a),f.scalar(b)}, a_direction{f,{a,1},f.scalar(b)},
            b_direction{f,f.scalar(a),{b,1}}, scaling{f,{a,f.mod(4*a)},{b,f.mod(6*b)}};
        const Point G{f.scalar(x),f.scalar(y),false}, O;
        Work grading;
        assert(constant.on(G) && constant.scale(G,order,grading)==O);
        if (mode!=2) assert(1LL*(p-1)*(p-1)>4LL*p); // Hasse upper bound is below 2p.

        std::set<int> targets;
        if (p<=251) {
            for (int k=1; k<order; ++k) targets.insert(k);
        } else {
            std::uniform_int_distribution<int> sample(1,order-1);
            while (targets.size()<24) targets.insert(sample(rng));
        }

        Work setup,queries,reference;
        if (mode==2) {
            assert(order!=p);
            for (int k:targets) {
                const Point Q=constant.scale(G,k,grading);
                const int first=readout(a_direction,Q,order,false,false,grading);
                const int shifted=readout(a_direction,Q,order,true,false,grading);
                assert(f.mod(shifted-first)==f.mod(order));
            }
            std::cout<<p<<' '<<a<<' '<<b<<' '<<order<<' '<<mode<<' '<<targets.size()
                     <<" 0 0 0 0 0 0 0 0 0 0 0 0 -1\n";
            continue;
        }
        const Curve& direction = mode==1 ? a_direction : b_direction;
        const int calibration=readout(direction,G,order,false,false,setup);
        assert(calibration!=0);
        const int calibration_inverse=f.inverse(calibration,setup);
        const BabyGiant baseline(constant,G,order);
        const bool check_mixed = mode==0 && p<=251;
        auto mixed_readout = [&](const Point& P,int jet) {
            const Curve mixed{Field{p,true},{a,0},{b,jet}};
            return readout(mixed,P,order,false,false,grading);
        };
        int mixed_checks=0, zero_jet=-1;
        if (check_mixed) {
            const int value=mixed_readout(G,0);
            zero_jet=f.mod(-1LL*value*calibration_inverse);
            if (p<=11) for (int jet=0; jet<p; ++jet) {
                assert((mixed_readout(G,jet)==0)==(jet==zero_jet));
            }
        }
        int directions=0, zero_directions=0;
        if (p<=11) {
            const int first=readout(a_direction,G,order,false,false,grading);
            const int second=readout(b_direction,G,order,false,false,grading);
            for (int u=0; u<p; ++u) for (int v=0; v<p; ++v) {
                const Curve tangent{f,{a,u},{b,v}};
                const int value=readout(tangent,G,order,false,false,grading);
                assert(value==f.mod(1LL*u*first+1LL*v*second));
                assert((value==0)==(f.mod(4LL*a*v-6LL*b*u)==0));
                ++directions;
                zero_directions+=value==0;
            }
            assert(zero_directions==p);
        }
        int recovered=0;
        for (int k:targets) {
            const Point Q=constant.scale(G,k,grading);
            const int value=readout(direction,Q,order,false,false,queries);
            const int found=f.mod(1LL*value*calibration_inverse);
            assert(found==k && constant.scale(G,found,grading)==Q);
            assert(readout(direction,Q,order,true,false,grading)==value);
            assert(readout(direction,Q,order,false,true,grading)==value);
            assert(readout(scaling,Q,order,false,false,grading)==0);
            const int u=readout(a_direction,Q,order,false,false,grading);
            const int v=readout(b_direction,Q,order,false,false,grading);
            assert(f.mod(4LL*a*u+6LL*b*v)==0);
            assert((mode==1 ? u : v)==value);
            if (mode==1) assert(a==0 && v==0);
            assert(baseline.grade(Q,reference)==found);
            if (check_mixed) {
                const int base=mixed_readout(Q,0);
                assert(f.mod(mixed_readout(Q,1)-base)==value);
                assert(f.mod(base+1LL*zero_jet*value)==0 && mixed_readout(Q,zero_jet)==0);
                ++mixed_checks;
            }
            ++recovered;
        }
        std::cout<<p<<' '<<a<<' '<<b<<' '<<order<<' '<<mode<<' '<<targets.size()<<' '
                 <<recovered<<' '<<setup.additions<<' '<<setup.inversions<<' '
                 <<queries.additions<<' '<<queries.inversions<<' '
                 <<baseline.setup.additions<<' '<<baseline.setup.inversions<<' '
                 <<reference.additions<<' '<<reference.inversions<<' '
                 <<directions<<' '<<zero_directions<<' '<<mixed_checks<<' '<<zero_jet<<'\n';
    }
}
