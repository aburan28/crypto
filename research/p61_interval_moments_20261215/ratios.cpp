// Six exact moment problems on f = 0, 2, ..., 840. No input files.
// Sharpness concerns probability laws on this lattice, without restrictions
// on their atom denominators or on their realization by geometric models.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <iostream>
#include <source_location>
#include <stdexcept>
#include <string>

using Z = mpz_class;
using Q = mpq_class;
constexpr int h = 420;
const Z p = (Z(1) << 61) - 1, r("2305843010027268529");

static void check(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok) throw std::logic_error("failed check at line " + std::to_string(at.line()));
}

static Z power(const Z& x, unsigned long n) {
    Z a;
    mpz_pow_ui(a.get_mpz_t(), x.get_mpz_t(), n);
    return a;
}

static Z root(const Z& x) {
    Z a;
    mpz_sqrt(a.get_mpz_t(), x.get_mpz_t());
    check(a*a <= x && x < (a+1)*(a+1));
    return a;
}

static int chi(const Z& x) {
    return mpz_legendre(x.get_mpz_t(), p.get_mpz_t());
}

static void emit(const std::string& key, const Q& q) {
    std::cout << key << ',' << q << '\n';
}

static void bound(const std::string& key, const Q& q, bool upper) {
    Z rounded;
    if (upper) mpz_cdiv_q(rounded.get_mpz_t(), q.get_num_mpz_t(), q.get_den_mpz_t());
    else mpz_fdiv_q(rounded.get_mpz_t(), q.get_num_mpz_t(), q.get_den_mpz_t());
    emit(key, q);
    emit(key + (upper ? "_ceil" : "_floor"), rounded);
}

// The lift at zero contributes one column. Blocks require one extra row.
static Q weight(int f) {
    if (f <= 8) return 0;
    Z j = 1;
    for (int t : {0, 2, 4, 5, 6, 7, 8}) j *= f-t;
    return Q(2*j*j)/(f+4);
}

struct Terms {
    Q top, bottom;
};

// Certify the maximum of E[top] / E[bottom]. Positivity of E[bottom]
// is supplied by the acceptance certificate when the denominator is g.
// The interpolant majorizes top - lambda*bottom, with zero extremal mean.
template<class Function>
static Q certify(const std::string& name, const std::array<int,3>& x,
                 const Q& mu, const Q& V, bool upperMean, Function terms) {
    std::array<Q,3> mass;
    Q sum = 0, first = 0, second = 0, top = 0, bottom = 0;
    emit(name + "_mean", mu);
    for (int i = 0; i < 3; ++i) {
        int a = x[i], b = x[(i+1)%3], c = x[(i+2)%3];
        check(-h <= a && a <= h && a%2 == 0 && a != b && a != c);
        mass[i] = (V - mu*(b+c) + b*c) / ((a-b)*(a-c));
        check(mass[i] > 0);
        emit(name + "_mass_f" + std::to_string(h+a), mass[i]);
        sum += mass[i];
        first += mass[i]*a;
        second += mass[i]*a*a;
        auto pair = terms(a);
        top += mass[i]*pair.top;
        bottom += mass[i]*pair.bottom;
    }
    check(sum == 1 && first == mu && second == V && bottom > 0);
    const Q lambda = top / bottom;
    auto residual = [&](int t) -> Q {
        auto pair = terms(t);
        return pair.top - lambda*pair.bottom;
    };
    Q constant = 0, linear = 0, square = 0;
    for (int i = 0; i < 3; ++i) {
        int a = x[i], b = x[(i+1)%3], c = x[(i+2)%3];
        Q scale = residual(a) / ((a-b)*(a-c));
        constant += scale*b*c;
        linear -= scale*(b+c);
        square += scale;
    }
    check((upperMean ? linear > 0 : linear < 0) && square > 0);
    check(constant + linear*mu + square*V == 0);
    int checked = 0, contacts = 0, nearest = 0;
    Q minimum = 0;
    for (int t = -h; t <= h; t += 2) {
        Q gap = constant + linear*t + square*t*t - residual(t);
        bool tight = std::find(x.begin(), x.end(), t) != x.end();
        check(tight ? gap == 0 : gap > 0);
        ++checked;
        contacts += tight;
        if (!tight && (minimum == 0 || gap < minimum)) {
            minimum = gap;
            nearest = h+t;
        }
    }
    check(checked == 421 && contacts == 3 && minimum > 0);
    emit(name + "_lambda", lambda);
    emit(name + "_constant", constant);
    emit(name + "_linear", linear);
    emit(name + "_square", square);
    emit(name + "_values_checked", checked);
    emit(name + "_min_strict_gap", minimum);
    emit(name + "_min_strict_gap_f", nearest);
    return lambda;
}

int main() {
    check(power(h,7) <= p && p < power(h+1,7));
    const Z B("54aa66b458b77ec",16);
    const int chiB = chi(B);
    check(chiB == 1 && r-p-1 == 813574577);
    int L = 0;
    for (int t = 1; t <= h; ++t) L += chi(t);
    const Z c = root(p)+1, hasse = root(4*p);
    check((c-1)*(c-1) < p && hasse == 3037000499UL);
    const Q e = Q(h*(5*c+1))/(p-1);
    const Q V = h + Q(h*(h-1)*(11*c+5))/(p-1);
    const Q R = Q(14*power(4,7)*power(h,14))/(p-1);
    const Z center = h*(r-p-1-chiB)-L, radius = hasse*abs(Z(L));
    const Q m = Q(center-radius)/(p-1), M = Q(center+radius)/(p-1);
    check(-e <= m && m <= M && M <= e);
    std::cout << "metric,value\n";
    emit("p",p); emit("r",r); emit("h",h);
    emit("chi_B",chiB); emit("L",L); emit("ceil_sqrt_p",c); emit("hasse",hasse);
    emit("e",e); emit("V",V); emit("R",R); emit("m",m); emit("M",M);
    const Q W = weight(h);
    const Z scale = 5040*power(h,7);
    emit("W_h",W); emit("energy_scale",scale);
    auto g = [&](int x) -> Q { return weight(std::min(h+x,h))/W; };
    for (int x = -h; x <= h; x += 2) {
        const Q v = g(x);
        check(0 <= v && v <= 1 && x*v >= x);
    }
    // Negating g converts the acceptance minimum into a maximum.
    const Q alpha = -certify("accept", {-16,26,28}, m,V,false,
        [&](int x) { return Terms{-g(x),1}; });
    check(alpha > 0 && alpha <= 1);
    const Q shift = certify("rows", {-32,-30,14}, M,V,true,
        [&](int x) { return Terms{x*g(x),g(x)}; });
    auto energy = [&](int x) {
        int f = h+x;
        Q G = 0;
        if (f > 8) G = power(f,7)*weight(std::min(f,h))/weight(f);
        return Terms{(5040*G+R)/scale,g(x)};
    };
    const Q ratio = certify("energy", {-16,26,28}, m,V,false, energy);

    // Conditional mean row count is 212 + E[xg]/(2 E[g]).
    // Since xg >= x, the ratio is at least m if m >= 0, else m/alpha.
    const Q rowsLo = 212 + (m >= 0 ? m : Q(m/alpha))/2;
    const Q rowsHi = 212 + shift/2, columns = rowsHi-1;
    check(7 <= rowsLo && rowsLo <= rowsHi && columns < 215);
    const Q retry = Q(r)/(r-1), affine = Q(r-1)/r;
    const Q perBlock = r*scale*ratio/W;
    // Jensen at the exact mean-column bound. Cancel 2b+2 from
    // r(b+1)/binom(2b+6,7) to leave six decreasing reciprocal factors.
    Q jensen = 2520*r;
    for (int i : {0,1,3,4,5,6}) jensen /= 2*columns+i;
    const Q drawLo = retry*jensen, drawHi = retry*perBlock;
    const Q hitLo = retry*rowsLo, hitHi = retry*rowsHi;
    check(drawLo > hitHi && drawLo <= drawHi);
    emit("acceptance_lower",alpha);
    bound("setup_trials_upper",1/alpha,true);
    bound("lift_tests_upper",1+h/alpha,true);
    bound("mean_columns_upper",columns,true);
    emit("mean_rows_lower",rowsLo); emit("mean_rows_upper",rowsHi);
    emit("retry",retry); emit("affine",affine);
    emit("draws_one_block_lower",jensen); emit("draws_one_block_upper",perBlock);
    bound("rows_all_lower",hitLo,false); bound("rows_all_upper",hitHi,true);
    bound("draws_all_lower",drawLo,false); bound("draws_all_upper",drawHi,true);
    bound("misses_all_lower",drawLo-hitHi,false); bound("misses_all_upper",drawHi-hitLo,true);
    bound("prefix_all_lower",affine*drawLo+70*hitLo,false);
    bound("prefix_all_upper",affine*drawHi+70*hitHi,true);

    // Couple both prefix charges to the same signed lift count f. The
    // lower objective uses the multiset bound before applying Jensen.
    const Q low = certify("prefix_neg", {-44,-42,10}, M,V,true, [&](int x) {
        int f = h+x, n = f/2+2;
        Q draws = 2520*r;
        for (int i : {0,1,3,4,5,6}) draws /= f+2+i;
        return Terms{-g(x)*(affine*draws+70*n),g(x)};
    });
    const Q high = certify("prefix_pos", {-16,26,28}, m,V,false, [&](int x) {
        int n = (h+x)/2+2;
        auto e = energy(x);
        return Terms{affine*r*scale*e.top/W+70*n*e.bottom,e.bottom};
    });
    const Q jointLo = -retry*low, jointHi = retry*high;
    check(affine*drawLo+70*hitLo < jointLo && jointLo < jointHi);
    check(jointHi < affine*drawHi+70*hitHi);
    bound("prefix_joint_all_lower",jointLo,false);
    bound("prefix_joint_all_upper",jointHi,true);
    // A target hit determines some net signed vector. Its l1 norm is
    // odd and at most seven, even after opposite signs cancel.
    auto choose = [](int n, int k) -> Z {
        Z ans;
        mpz_bin_uiui(ans.get_mpz_t(), n, k);
        return ans;
    };
    auto vectors = [&](int b) -> Z {
        Z total = 0;
        for (int j : {1,3,5,7})
            for (int i = 1; i <= j; ++i)
                total += (1 << i)*choose(b,i)*choose(j-1,i-1);
        return total;
    };
    check(vectors(202) == Z("348768274955584"));
    const Q neg = certify("signed_neg", {-44,-42,10}, M,V,true, [&](int x) {
        int b = (h+x)/2+1;
        Z options = vectors(b);
        check(options > 0 && options <= choose(2*b+6,7));
        Q minDraws = Q(r)*(b+1)/options;
        return Terms{-g(x)*(affine*minDraws+70*(b+1)),g(x)};
    });
    check(-retry*neg > jointLo && -retry*neg <= jointHi);
    const Q signedLo = -retry*neg;
    const Q drawFloor = (signedLo-70*hitHi)/affine;
    check(drawFloor > drawLo && drawFloor < drawHi);
    bound("prefix_signed_all_lower",signedLo,false);
    bound("draws_signed_all_lower",drawFloor,false);
    bound("misses_signed_all_lower",drawFloor-hitHi,false);
    std::cout.flush();
    check(std::cout.good());
}
