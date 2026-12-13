// FLINT kernel for the six matrix traces in REPORT.pdf, page 3.
// Coefficients are lifted as signed integers. The raw rows depend on that lift.
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/ulong_extras.h>

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>

using Word = std::uint64_t;
constexpr int p = 1021;
constexpr Word modulus = Word(p) * p * p * p * p * p;
static_assert(sizeof(mp_limb_t) == 8);

Word multiply(Word a, Word b) {
    return (static_cast<__uint128_t>(a) * b) % modulus;
}

struct Poly {
    nmod_poly_t data;
    Poly() { nmod_poly_init(data, modulus); }
    Poly(std::initializer_list<std::int64_t> coefficients) : Poly() {
        int i = 0;
        for (auto c : coefficients)
            nmod_poly_set_coeff_ui(data, i++, c < 0 ? modulus + c : c);
    }
    Poly(Poly &&other) noexcept : Poly() { nmod_poly_swap(data, other.data); }
    ~Poly() { nmod_poly_clear(data); }
};

Poly operator*(const Poly &a, const Poly &b) {
    Poly result;
    nmod_poly_mul(result.data, a.data, b.data);
    return result;
}

struct Powers {
    Poly base;
    std::map<int, Poly> cache;
    explicit Powers(Poly f) : base(std::move(f)) {}
    const Poly &operator()(int exponent) {
        auto [it, inserted] = cache.try_emplace(exponent);
        if (inserted)
            nmod_poly_pow(it->second.data, base.data, exponent);
        return it->second;
    }
};

// Track the p-adic valuation separately. Only the unit parts are inverted.
struct Slices {
    int k;
    Powers a{Poly{280,-256,-63,147,-387}};
    Powers b{Poly{-70,46,141,-31,29,418,-501}};
    Powers d{Poly{-319*96*24,319*120,-319}};
    std::vector<int> valuation;
    std::vector<Word> inverse;
    Word factorial = 1;

    explicit Slices(int exponent) : k(exponent), valuation(k+1), inverse(k+1,1) {
        for (int i = 1; i <= k; ++i) {
            int unit = i;
            valuation[i] = valuation[i-1];
            while (unit % p == 0) {
                unit /= p;
                ++valuation[i];
            }
            factorial = multiply(factorial, unit);
            inverse[i] = n_invmod(factorial, modulus);
        }
    }

    // Coefficient of x^degree in D^k (x^3 + ax + b)^k. The i-th summand
    // chooses i cubic factors, degree-3i linear factors and the rest constant.
    Poly slice(int degree) {
        if (degree < 0 || degree > 3*k) return {};
        int low = std::max(0, (degree-k+1)/2);
        int high = degree/3;
        if (high < low) return {};
        int count = high-low+1;
        std::vector<Poly> level(count);
        for (int i = low; i <= high; ++i) {
            int j = degree-3*i;
            int h = k-i-j;
            int v = valuation[k]-valuation[i]-valuation[j]-valuation[h];
            Word c = multiply(multiply(factorial,inverse[i]),multiply(inverse[j],inverse[h]));
            for (int step = 0; step < v; ++step) c = multiply(c,p);
            nmod_poly_set_coeff_ui(level[i-low].data, 0, c);
        }
        // Combine neighboring runs by restoring their missing powers of a^3 and b^2.
        for (int width = 1; width < count; width *= 2) {
            for (int i = 0; i+width < count; i += 2*width) {
                int right = std::min(width,count-i-width);
                Poly left_part = level[i] * a(3*right);
                Poly right_part = level[i+width] * b(2*width);
                nmod_poly_add(level[i].data, left_part.data, right_part.data);
            }
        }
        return level[0] * a(degree-3*high) * b(k-degree+2*low) * d(k);
    }
};

void traces(int r) {
    Slices slices((p-1)*r/2);
    std::vector<int> offset{0};
    int last = 3*r/2;
    for (int i = 0; i <= last; ++i)
        offset.push_back(offset.back()+4*r-2*i+1);
    int size = offset.back();
    nmod_mat_t matrix, current, next;
    nmod_mat_init(matrix,size,size,modulus);
    nmod_mat_init(next,size,size,modulus);
    for (int i = 0; i <= last; ++i) {
        for (int h = 0; h <= last; ++h) {
            Poly f = slices.slice(p*i-h);
            for (int t = 0; t <= 4*r-2*i; ++t) {
                for (int u = 0; u <= 4*r-2*h && u <= p*t; ++u) {
                    nmod_mat_entry(matrix,offset[i]+t,offset[h]+u) =
                        nmod_poly_get_coeff_ui(f.data,p*t-u);
                }
            }
        }
    }
    nmod_mat_init_set(current,matrix);
    Word q = 1;
    for (int n = 1; n <= 6; ++n) {
        q *= p;
        Word sum = 0;
        for (int i = 0; i <= last; ++i) {
            for (int j = 0; j <= 4*r-2*i; ++j) {
                int index = offset[i]+j;
                Word weight = multiply(q-1+(i==0), q-1+(j==0)+(j==4*r-2*i));
                sum = (sum+multiply(weight,nmod_mat_entry(current,index,index)))%modulus;
            }
        }
        std::cout << sum << (n == 6 ? '\n' : ' ');
        if (n < 6) {
            nmod_mat_mul(next,current,matrix);
            nmod_mat_swap(next,current);
        }
    }
    nmod_mat_clear(current);
    nmod_mat_clear(next);
    nmod_mat_clear(matrix);
}

int main() {
    for (int r = 1; r <= 11; r += 2) traces(r);
    flint_cleanup();
}
