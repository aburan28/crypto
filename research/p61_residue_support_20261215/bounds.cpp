// Exact rational application of the proposed six-sum energy inequality.
// Computes bounds over accepted models, with no target sampling.
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <stdexcept>

namespace {
using Z = mpz_class;
using Q = mpq_class;
const Z p("2305843009213693951"), r("2305843010027268529");

void require(bool b) {
    if (!b) throw std::logic_error("failed bound check");
}
Z power(unsigned b, unsigned k) {
    Z result;
    mpz_ui_pow_ui(result.get_mpz_t(), b, k);
    return result;
}
Z ceilq(Q x) {
    x.canonicalize();
    Z n;
    mpz_cdiv_q(n.get_mpz_t(), x.get_num().get_mpz_t(), x.get_den().get_mpz_t());
    return n;
}

Z mixed_lower(int f) {
    // S(6,i)-S(5,i), with the one-class term zero. Subtract f pure words.
    Z x = -f;
    Z factor = f;
    int j = 1;
    for (int c : {16, 65, 55, 14, 1}) {
        factor *= f - 2*j++;
        x += c * factor;
    }
    // Independent occupancy recurrence. Each next position repeats a
    // previously chosen sign or introduces a previously unused abscissa.
    std::array<Z,7> a{1};
    Z y = -f;
    for (int k=1; k<=6; ++k) {
        for (int i=k; i>0; --i)
            a[i] = i*a[i] + (f-2*(i-1))*a[i-1];
        a[0] = 0;
        if (k==5) for (auto& z : a) y -= z;
        if (k==6) for (auto& z : a) y += z;
    }
    require(x==y && x>0);
    return x;
}

struct Family {
    const char* name;
    int h;
    bool shift;
};
void bound(const Family &family, int d) {
    auto [name,h,shift] = family;
    Z c;
    mpz_sqrt(c.get_mpz_t(),p.get_mpz_t());
    ++c;
    require((c-1)*(c-1)<p && p<c*c && power(4*d,7)<r);
    const Q moving = Q((shift?1:2)*6*power(4,6)*power(h,12)) / (shift ? p : Z(p-1));
    const Q mean = h==420 ? Q(1)-13*Q(5*c+1)/(p-1) : Q(1);
    const Z off = (16*d+4)*c + 16*d;
    Q worst = 0;
    int at=0, valid=0;
    Z limit_at=0, largest=0;
    for (int f=0; f<=2*h; f+=2) {
        const Q weight = 1+Q(13*(f-h))/h;
        if (weight<=0) continue;
        ++valid;
        Z choose;
        mpz_bin_uiui(choose.get_mpz_t(),f,4);
        const Z limit = f*(2*d+1) + ceilq(Q(r)/choose) + off;
        if (limit>largest) largest=limit;
        const Z j = mixed_lower(f);
        require(j>720*limit);
        const Q ratio = weight*limit / (j*(j-720*limit));
        if (ratio>worst) {
            worst=ratio;
            at=f;
            limit_at=limit;
        }
    }
    require(at>0 && mean>0);
    const Q prob = moving*worst/mean;
    const Z ppm = ceilq(1000000*prob);
    require(prob>0 && prob<1);
    std::cout << name << ',' << h << ',' << d << ',' << valid << ',' << off << ','
              << largest << ',' << at << ',' << limit_at << ',' << prob << ','
              << ppm << ',' << (1000000-ppm) << '\n';
}
}

int main() {
    std::cout << "model,h,max_degree,eligible_sizes,off_diagonal,max_six_threshold,"
                 "worst_f,threshold_at_worst,failure_bound,failure_ppm_up,success_ppm_down\n";
    for (const Family& a : std::array<Family,3>{{
            {"interval_scaled",420,false},{"dickson_scaled",1024,false},
            {"dickson_shifted",1024,true}}}) {
        for (int d : {2,8,32,64,100}) bound(a,d);
    }
}
