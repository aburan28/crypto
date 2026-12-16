// Transfer the changed *mean* residual allowance into the three upper
// moment problems from #8400. This file performs no point operations.
#include <gmpxx.h>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <source_location>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Z = mpz_class;
using Q = mpq_class;
using Row = std::vector<std::string>;
using Table = std::map<std::string,Q>;
constexpr int h = 420;
using Grid = std::array<Q,h+1>;

static void check(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok) throw std::logic_error("price check at line "+std::to_string(at.line()));
}

static Row fields(const std::string& s) {
    std::istringstream in(s);
    Row row;
    for (std::string f; std::getline(in,f,',');) row.push_back(f);
    return row;
}

static Table previous() {
    std::ifstream in("../p61_interval_moments_20261215/ratios.csv");
    std::string line;
    check(std::getline(in,line) && line == "metric,value");
    Table t;
    while (std::getline(in,line)) {
        Row row=fields(line);
        check(row.size()==2);
        Q q(row[1],10);
        check(q.get_den()>0);
        q.canonicalize();
        check(t.emplace(row[0],q).second);
    }
    check(t.size()==119);
    return t;
}

static Z power(Z x, unsigned n) {
    Z y;
    mpz_pow_ui(y.get_mpz_t(),x.get_mpz_t(),n);
    return y;
}

static Q weight(int f) {
    if (f<=8) return 0;
    Z j=1;
    for (int t : {0,2,4,5,6,7,8}) j *= f-t;
    return Q(2*j*j)/(f+4);
}

static int choose(int n, int k) {
    if (k<0 || k>n) return 0;
    int p=1;
    for (int i=1;i<=k;++i) p=p*(n-i+1)/i;
    return p;
}

// For each vector, A counts all orders and K those with distinct first
// labels. Track sums of A^2, AK and K^2, first over vectors, then axes.
// Adding j copies of one new signed label sends (A,K) to (uA,vA+wK).
static std::array<Z,h+1> matchings() {
    struct Gram { Z aa, ak, kk; };
    std::array<Gram,8> vectors{};
    std::array<Z,h+1> answer{};
    vectors[0].aa=1;
    for (int q=1; q<=h; ++q) {
        for (int n=7; n>=1; --n) {
            for (int j=1;j<=n;++j) {
                const int u=choose(n,j);
                const int v=n<2 ? 0 : 2*choose(n-2,j-1);
                const int w=n<2 ? 0 : choose(n-2,j);
                const auto& a=vectors[n-j];
                auto& b=vectors[n];
                b.aa += 2*u*u*a.aa;
                b.ak += 2*u*(v*a.aa+w*a.ak);
                b.kk += 2*(v*v*a.aa+2*v*w*a.ak+w*w*a.kk);
            }
        }
        answer[q]=vectors[7].kk;
        check(answer[q] <= vectors[7].aa && vectors[7].aa <= 5040*power(2*q,7));
    }
    return answer;
}

static Table counts(const std::array<Z,h+1>& match) {
    std::ifstream in("fibers.csv");
    std::string line;
    check(std::getline(in,line) && line=="h,m,F,G,C,B,E,raw,inf,zero,tangent,remaining");
    Row names=fields(line);
    Table t;
    int matched=0;
    while (std::getline(in,line)) {
        Row row=fields(line);
        check(row.size()==names.size());
        if (row[1]!="7") continue;
        const auto q=std::stoul(row[0]);
        check(match.at(q)==Z(row[4]));
        ++matched;
        if (q==h) {
            for (size_t i=0;i<row.size();++i) check(t.emplace(names[i],Q(row[i],10)).second);
        }
    }
    check(matched==4 && t.size()==names.size());
    check(t.at("raw")==t.at("F")*t.at("G"));
    check(2*t.at("inf")==t.at("F")*t.at("F")-t.at("C"));
    check(t.at("zero")==t.at("B")-t.at("C"));
    check(t.at("tangent")==t.at("E")-t.at("C"));
    check(t.at("remaining")==t.at("raw")-t.at("inf")-t.at("zero")-t.at("tangent"));
    return t;
}

static Z ceiling(const Q& x) {
    Z z;
    mpz_cdiv_q(z.get_mpz_t(),x.get_num_mpz_t(),x.get_den_mpz_t());
    return z;
}

// The three contacts are fixed in advance by the old acceptance certificate.
// Check the dual polynomial by divided differences on all 421 arguments.
static Q certificate(const std::string& stage, const std::string& objective, const Q& residual,
                     const Grid& numerator, const Grid& g, const Table& old) {
    constexpr std::array<int,3> x{-16,26,28};
    Q mass=0, mean=0, second=0, top=0, bottom=0;
    for (int a : x) {
        int f=h+a;
        const Q& p=old.at("accept_mass_f"+std::to_string(f));
        check(p>0);
        mass+=p; mean+=a*p; second+=a*a*p;
        top+=p*numerator[f/2]; bottom+=p*g[f/2];
    }
    check(mass==1 && mean==old.at("m") && second==old.at("V"));
    check(bottom>0 && bottom==old.at("acceptance_lower"));
    const Q bound=top/bottom;
    auto delta = [&](int a) -> Q {
        int i=(h+a)/2;
        return numerator[i]-bound*g[i];
    };
    const Q L=(delta(26)-delta(-16))/42, U=(delta(28)-delta(26))/2;
    const Q c=(U-L)/44, b=L-10*c, a=delta(-16)+16*b-256*c;
    check(c>0 && b<0 && a+b*mean+c*second==0);
    Q minGap=0;
    int equality=0, nearest=0;
    for (int i=0;i<=h;++i) {
        int d=2*i-h;
        Q gap=a+b*d+c*d*d-delta(d);
        if (d==-16 || d==26 || d==28) {
            check(gap==0);
            ++equality;
        } else {
            check(gap>0);
            if (minGap==0 || gap<minGap) {
                minGap=gap;
                nearest=2*i;
            }
        }
    }
    check(equality==3 && minGap>0);
    std::cout << stage << ',' << objective << ',' << residual << ',' << bound << ','
              << ceiling(bound) << ',' << a << ',' << b << ',' << c << ','
              << nearest << ',' << minGap << '\n';
    return bound;
}

int main() {
    const Table old=previous();
    const auto match=matchings();
    const Table t=counts(match);
    const Q p=old.at("p"), r=old.at("r"), tau=old.at("retry"), eta=old.at("affine");
    const Q W=weight(h);
    check(p==power(2,61)-1 && r==Z("2305843010027268529") && W==old.at("W_h"));
    check(eta*r==r-1 && tau*eta==1 && old.at("h")==h);
    const Q original=14*power(2,13)*power(h,14);
    check(2*original/(p-1)==old.at("R"));
    Q lastDraw=0, lastCall=0;
    std::cout << "stage,objective,mean_residual,upper,ceil,a,b,c,min_gap_at_f,min_gap\n";
    auto run = [&](const std::string& stage, const Q& degree, bool exactMatch) {
        const Q residual=2*degree/(p-1);
        Grid g, draws, calls, misses;
        for (int i=0;i<=h;++i) {
            const int f=2*i;
            const Q full=weight(f), clipped=weight(f<h ? f : h);
            const Q ratio = f<=8 ? Q(0) : Q(clipped/full);
            check(0<=ratio && ratio<=1);
            g[i]=clipped/W;
            const Z pairs=exactMatch ? match[i] : Z(5040*power(f,7));
            // R is a mean allowance after averaging. Its placement in
            // each numerator is algebraic, not a per-model collision bound.
            draws[i]=tau*r*(pairs*ratio+residual)/W;
            const Q hits=tau*(i+2)*g[i];
            misses[i]=draws[i]-hits;
            calls[i]=eta*draws[i]+70*hits;
        }
        const Q d=certificate(stage,"draws",residual,draws,g,old);
        const Q m=certificate(stage,"misses",residual,misses,g,old);
        const Q u=certificate(stage,"prefix",residual,calls,g,old);
        check(m<d && d<u);
        if (stage=="previous") {
            check(d==old.at("draws_all_upper") && u==old.at("prefix_joint_all_upper"));
        } else {
            check(d<lastDraw && u<lastCall);
        }
        lastDraw=d; lastCall=u;
    };
    run("previous",original,false);
    Q degree=t.at("raw");
    run("folded",degree,false);
    degree-=t.at("inf");
    run("infinity",degree,false);
    degree-=t.at("zero");
    run("zero",degree,false);
    degree-=t.at("tangent");
    check(degree==t.at("remaining"));
    run("tangent",degree,false);
    run("matching",degree,true);
    check(lastCall>old.at("prefix_signed_all_lower"));
    std::cout.flush();
    check(std::cout.good());
}
