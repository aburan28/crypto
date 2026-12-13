// Weighted character traces for p <= 8191, precision p^6. See REPORT.
#include <gmp.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <string>
#include <vector>

using Word = __uint128_t;
using Poly = std::vector<Word>;
using Limbs = std::vector<mp_limb_t>;
static_assert(GMP_NUMB_BITS == 64);
static int p;
static Word modulus;

static void print_word(Word x) {
    if (x >= 10) print_word(x/10);
    std::cout << int(x%10);
}

// Modular products on individual coefficients. 2*78 bits need two steps.
static Word mul(Word x, Word y) {
    constexpr Word mask = (Word(1)<<40)-1;
    return ((((y>>40)*x%modulus)<<40)+(y&mask)*x)%modulus;
}

static Word inverse(Word x) {
    __int128_t a = x, b = modulus, u = 1, v = 0;
    while (b) {
        auto quotient = a/b;
        a -= quotient*b;
        u -= quotient*v;
        std::swap(a,b);
        std::swap(u,v);
    }
    assert(a==1);
    return u<0 ? modulus+u : u;
}

// Kronecker substitution. At most 8*45045+1 products of <2^78 per
// coefficient require <175 bits, so adjacent 192-bit slots cannot overlap.
static Limbs pack(const Poly &a) {
    Limbs digits(3*a.size());
    for (size_t i=0; i<a.size(); ++i) {
        digits[3*i] = a[i];
        digits[3*i+1] = a[i]>>64;
    }
    return digits;
}

static Poly product(const Poly &a, const Poly &b) {
    if (a.size()<b.size()) return product(b,a);
    Poly result(a.size()+b.size()-1);
    assert(result.size()<=360361);
    if (b.size()<=4) {
        for (size_t j=0; j<b.size(); ++j)
            for (size_t i=0; i<a.size(); ++i)
                result[i+j] = (result[i+j]+mul(a[i],b[j]))%modulus;
        return result;
    }
    auto x = pack(a), y = pack(b);
    Limbs z(x.size()+y.size());
    mpn_mul(z.data(),x.data(),x.size(),y.data(),y.size());
    for (size_t i=0; i<result.size(); ++i) {
        Word top = (Word(z[3*i+2])<<32) | (z[3*i+1]>>32);
        Word mid = ((top%modulus)<<48) | ((z[3*i+1]&0xffffffffUL)<<16) | (z[3*i]>>48);
        result[i] = (((mid%modulus)<<48) | (z[3*i]&0xffffffffffffUL))%modulus;
    }
    return result;
}

struct Powers {
    std::map<int,Poly> cache;
    explicit Powers(int length) {
        cache[0]={1};
        Poly coefficients(length);
        for (auto &c:coefficients) {
            long value;
            if (!(std::cin>>value)) throw std::runtime_error("incomplete model");
            c = value<0 ? modulus+value : value;
            assert(c<modulus);
        }
        cache[1]=std::move(coefficients);
    }
    const Poly &operator()(int n) {
        auto [it,inserted]=cache.try_emplace(n);
        if (inserted) it->second = product((*this)(n/2),(*this)(n-n/2));
        return it->second;
    }
};

struct Slices {
    int k;
    Powers a{5}, b{7}, d{3};
    std::vector<int> valuation;
    std::vector<Word> inv;
    Word factorial=1;
    explicit Slices(int exponent) : k(exponent), valuation(k+1), inv(k+1,1) {
        for (int i=1; i<=k; ++i) {
            int unit=i;
            valuation[i]=valuation[i-1];
            while (unit%p==0) {unit/=p; ++valuation[i];}
            factorial=mul(factorial,unit);
            inv[i]=inverse(factorial);
        }
    }
    Poly slice(int degree) {
        if (degree<0 || degree>3*k) return {};
        int low=std::max(0,(degree-k+1)/2), high=degree/3;
        if (high<low) return {};
        int count=high-low+1;
        std::vector<Poly> level(count);
        for (int i=low; i<=high; ++i) {
            int j=degree-3*i, h=k-i-j;
            int v=valuation[k]-valuation[i]-valuation[j]-valuation[h];
            Word c=mul(mul(factorial,inv[i]),mul(inv[j],inv[h]));
            for (int step=0; step<v; ++step) c=c*p%modulus;
            level[i-low]={c};
        }
        for (int width=1; width<count; width*=2) {
            for (int i=0; i+width<count; i+=2*width) {
                int right=std::min(width,count-i-width);
                auto left_part=product(level[i],a(3*right));
                auto right_part=product(level[i+width],b(2*width));
                assert(left_part.size()==right_part.size());
                for (size_t j=0; j<left_part.size(); ++j)
                    left_part[j]=(left_part[j]+right_part[j])%modulus;
                level[i]=std::move(left_part);
            }
        }
        auto factor=product(a(degree-3*high),b(k-degree+2*low));
        return product(product(level[0],factor),d(k));
    }
};

int main(int argc,char **argv) {
    if (argc!=2 || !(std::cin>>p) || p<5 || p>8191) return 2;
    int r=std::stoi(argv[1]);
    if (r<1 || r>11 || r%2==0) return 2;
    modulus=1;
    for (int i=0;i<6;++i) modulus*=p;
    Slices slices((p-1)*r/2);
    std::vector<int> offset{0};
    int last=3*r/2;
    for (int i=0;i<=last;++i) offset.push_back(offset.back()+4*r-2*i+1);
    int size=offset.back();
    fmpz_mat_t matrix,current,next;
    fmpz_t m;
    fmpz_init(m);
    fmpz_set_uiui(m,modulus>>64,modulus);
    fmpz_mat_init(matrix,size,size);
    fmpz_mat_init(next,size,size);
    for (int i=0;i<=last;++i) {
        for (int h=0;h<=last;++h) {
            Poly f=slices.slice(p*i-h);
            for (int t=0;t<=4*r-2*i;++t)
                for (int u=0;u<=4*r-2*h && u<=p*t;++u) {
                    auto degree=size_t(p*t-u);
                    if (degree>=f.size()) continue;
                    Word c=f[degree];
                    fmpz_set_uiui(fmpz_mat_entry(matrix,offset[i]+t,offset[h]+u),c>>64,c);
                }
        }
    }
    fmpz_mat_init_set(current,matrix);
    Word q=1;
    for (int n=1;n<=6;++n) {
        q*=p;
        Word sum=0;
        for (int i=0;i<=last;++i) {
            for (int j=0;j<=4*r-2*i;++j) {
                int idx=offset[i]+j;
                Word weight=mul(q-1+(i==0),q-1+(j==0)+(j==4*r-2*i));
                mp_limb_t high,low;
                fmpz_get_uiui(&high,&low,fmpz_mat_entry(current,idx,idx));
                sum=(sum+mul(weight,(Word(high)<<64)|low))%modulus;
            }
        }
        print_word(sum);
        std::cout<<(n==6?'\n':' ');
        if (n<6) {
            fmpz_mat_mul(next,current,matrix);
            fmpz_mat_scalar_mod_fmpz(current,next,m);
        }
    }
    fmpz_mat_clear(current);
    fmpz_mat_clear(next);
    fmpz_mat_clear(matrix);
    fmpz_clear(m);
    flint_cleanup();
}
