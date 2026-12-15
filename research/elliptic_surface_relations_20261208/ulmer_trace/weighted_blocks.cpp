#include "pencil_polynomial.hpp"

#include <gmp.h>

#include <algorithm>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

struct PackedWork {
    U products = 0, input_limbs = 0;
};

PackedWork packed_work;

Polynomial packed_product(const Field& f, const Polynomial& a, const Polynomial& b) {
    if (a.empty() || b.empty()) return {};
    static_assert(GMP_NUMB_BITS == 64);
    const U largest = f.p - 1;
    // One limb per coefficient is exact when convolution cannot carry.
    assert(std::min(a.size(),b.size()) <= std::numeric_limits<U>::max() / largest / largest);
    std::vector<mp_limb_t> left(a.begin(),a.end()), right(b.begin(),b.end());
    if (left.size() < right.size()) left.swap(right);
    std::vector<mp_limb_t> out(left.size()+right.size());
    mpn_mul(out.data(),left.data(),left.size(),right.data(),right.size());
    ++packed_work.products;
    packed_work.input_limbs += left.size()+right.size();
    assert(out.back() == 0);
    Polynomial result(out.size()-1);
    for (std::size_t i = 0; i < result.size(); ++i) result[i] = out[i] % f.p;
    trim(result);
    return result;
}

Polynomial truncate(Polynomial value, std::size_t precision) {
    if (value.size() > precision) value.resize(precision);
    trim(value);
    return value;
}

Polynomial reverse_prefix(const Polynomial& value, std::size_t precision) {
    return {value.rbegin(),value.rbegin()+std::min(precision,value.size())};
}

Polynomial monic_remainder(const Field& f, const Polynomial& value, const Polynomial& divisor) {
    assert(!divisor.empty() && divisor.back() == 1);
    if (value.size() < divisor.size()) return value;
    if (divisor.size() == 1) return {};
    const std::size_t terms = value.size()-divisor.size()+1;
    const auto reversed = reverse_prefix(divisor,terms);
    Polynomial inverse{1};
    for (std::size_t precision = 1; precision < terms;) {
        precision = std::min(2*precision,terms);
        const auto residual = combine(f,{2},truncate(packed_product(f,
            truncate(reversed,precision),inverse),precision),-1);
        inverse = truncate(packed_product(f,inverse,residual),precision);
    }
    auto quotient = truncate(packed_product(f,reverse_prefix(value,terms),inverse),terms);
    quotient.resize(terms);
    std::reverse(quotient.begin(),quotient.end());
    auto difference = combine(f,value,packed_product(f,quotient,divisor),-1);
    assert(difference.size() < divisor.size());
    return difference;
}

Polynomial conjugate_polynomial(const Field& f, F x) {
    std::vector<F> coefficients{f.of(1)};
    for (int i = 0; i < 4; ++i) {
        coefficients.push_back(f.of(0));
        for (std::size_t j = coefficients.size()-1; j > 0; --j)
            coefficients[j] = f.sub(coefficients[j-1],f.mul(x,coefficients[j]));
        coefficients[0] = f.neg(f.mul(x,coefficients[0]));
        if (i != 3) x = f.pow(x,f.p);
    }
    Polynomial result;
    for (const auto& coefficient : coefficients) {
        assert(f.of(coefficient[0]) == coefficient);
        result.push_back(coefficient[0]);
    }
    return result;
}

class EvaluationTree {
public:
    EvaluationTree(const Field& f, const std::vector<Point>& points) : f_(f), points_(points) {
        while (leaves_ < points_.size()) leaves_ *= 2;
        tree_.resize(2*leaves_,{1});
        for (std::size_t i = 0; i < points_.size(); ++i)
            tree_[leaves_+i] = conjugate_polynomial(f_,points_[i].x);
        for (std::size_t i = leaves_-1; i > 0; --i)
            tree_[i] = packed_product(f_,tree_[2*i],tree_[2*i+1]);
    }

    std::vector<F> values(const Polynomial& polynomial) const {
        std::vector<F> output(points_.size());
        evaluate_node(1,polynomial,output);
        return output;
    }

private:
    void evaluate_node(std::size_t node, const Polynomial& polynomial, std::vector<F>& output) const {
        if (tree_[node].size() == 1) return;
        const auto remainder = monic_remainder(f_,polynomial,tree_[node]);
        if (node >= leaves_) {
            const std::size_t index = node-leaves_;
            F value = f_.of(0);
            for (auto it = remainder.rbegin(); it != remainder.rend(); ++it)
                value = f_.add(f_.mul(value,points_[index].x),f_.of(*it));
            output[index] = value;
            return;
        }
        evaluate_node(2*node,remainder,output);
        evaluate_node(2*node+1,remainder,output);
    }

    const Field& f_;
    const std::vector<Point>& points_;
    std::size_t leaves_ = 1;
    std::vector<Polynomial> tree_;
};

struct Product {
    Polynomial even{1}, odd, denominator{1};
};

Product combine_products(const Field& f, const Polynomial& cubic, const Product& a, const Product& b) {
    const auto both_odd = packed_product(f,a.odd,b.odd);
    return {
        combine(f,packed_product(f,a.even,b.even),packed_product(f,cubic,both_odd)),
        combine(f,packed_product(f,a.even,b.odd),packed_product(f,a.odd,b.even)),
        packed_product(f,a.denominator,b.denominator)
    };
}

Product product_tree(const Field& f, const Polynomial& cubic, const std::vector<Product>& factors,
        const std::vector<int>& indices, std::size_t lo, std::size_t hi) {
    if (hi == lo) return {};
    if (hi == lo+1) return factors[indices[lo]];
    const auto mid = lo+(hi-lo)/2;
    return combine_products(f,cubic,product_tree(f,cubic,factors,indices,lo,mid),
        product_tree(f,cubic,factors,indices,mid,hi));
}

class WeightedBlocks {
public:
    WeightedBlocks(const Curve& curve, const Point& generator, int order)
        : curve_(curve), generator_(generator), order_(order) {
        while (1LL*width_*width_ < order_) ++width_;
        const auto& f = curve_.f;
        const int a2 = curve_.a2[0], a4 = curve_.a4[0];
        const Polynomial cubic{0,a4,a2,1};
        std::vector<Product> factors{{{0,1},{},{1}}};
        Point multiple = generator;
        for (int i = 1; i < width_; ++i) {
            const int x = multiple.x[0], y = multiple.y[0];
            factors.push_back({{f.m(1LL*a4*x),f.m(1LL*x*x+a4+2LL*a2*x),x},
                {f.m(-2LL*y)},{f.m(-x),1}});
            multiple = curve_.add(multiple,generator_);
        }
        step_ = multiple;
        std::vector<int> indices(width_);
        std::iota(indices.begin(),indices.end(),0);
        full_ = product_tree(f,cubic,factors,indices,0,indices.size());
        for (int bit = 1; bit < width_; bit *= 2) {
            indices.clear();
            for (int i = 1; i < width_; ++i)
                if (i & bit) indices.push_back(i);
            digits_.push_back(product_tree(f,cubic,factors,indices,0,indices.size()));
        }
    }

    F evaluate(const Point& start) const {
        const auto& f = curve_.f;
        std::vector<Point> giant_points;
        Point point = start;
        for (int i = 0; i < order_/width_; ++i) {
            giant_points.push_back(point);
            point = curve_.add(point,step_);
        }
        const EvaluationTree tree(f,giant_points);
        F numerator = f.of(1), denominator = f.of(1);
        auto accumulate = [&](const Product& product, int bit) {
            const auto even = tree.values(product.even);
            const auto odd = tree.values(product.odd);
            const auto den = tree.values(product.denominator);
            for (std::size_t j = 0; j < giant_points.size(); ++j) {
                const U exponent = bit == 0 ? j*width_ : bit;
                if (exponent == 0) continue;
                const F value = f.add(even[j],f.mul(giant_points[j].y,odd[j]));
                assert(den[j] != f.of(0));
                numerator = f.mul(numerator,f.pow(value,exponent));
                denominator = f.mul(denominator,f.pow(den[j],2*exponent));
            }
        };
        accumulate(full_,0);
        for (std::size_t bit = 0; bit < digits_.size(); ++bit)
            accumulate(digits_[bit],1 << bit);
        for (int j = order_/width_*width_; j < order_; ++j) {
            numerator = f.mul(numerator,f.pow(point.x,j));
            if (j+1 < order_) point = curve_.add(point,generator_);
        }
        return f.mul(numerator,f.inv(denominator));
    }

    int width() const { return width_; }

private:
    const Curve& curve_;
    Point generator_, step_;
    int order_, width_ = 1;
    Product full_;
    std::vector<Product> digits_;
};

F direct_weighted(const Curve& curve, const Point& start, const Point& generator, int order) {
    const auto& f = curve.f;
    const Point step = curve.neg(generator);
    Point point = curve.add(start,step);
    F suffix = f.of(1), product = f.of(1);
    for (int j = order-1; j > 0; --j) {
        suffix = f.mul(suffix,point.x);
        product = f.mul(product,suffix);
        if (j > 1) point = curve.add(point,step);
    }
    return product;
}

int main() {
    std::mt19937_64 rng(20261208);
    int p,u,t,r,n,gx,gy, fibers = 0, nontrivial = 0;
    while (std::cin >> p >> u >> t >> r >> n >> gx >> gy) {
        const Field f = make_field(p);
        const Curve curve{f,f.of(1+t),f.of(t)};
        const Point G{f.of(gx),f.of(gy),false}, T{f.of(0),f.of(0),false};
        const int d = p*p+1;
        assert(n%r == 0 && d%r == 0 && t == u*u%p && !G.infinity);
        assert(curve.on(G) && curve.mul(G,r).infinity);
        Point A;
        int draws = 0;
        std::uniform_int_distribution<U> sample(1,f.q-1);
        do {
            ++draws;
            A = ulmer(f,u,d,f.pow(f.idx(sample(rng)),p*p-1));
        } while (!(curve.fr(curve.fr(A)) == curve.add(A,T)));

        counters.reset();
        counters.on = true;
        packed_work = {};
        const WeightedBlocks blocked(curve,G,r);
        const auto setup = counters;
        const auto setup_packed = packed_work;
        counters.on = false;

        std::array<F,3> values;
        const std::array<int,3> shifts{0,1,r/2};
        for (std::size_t i = 0; i < shifts.size(); ++i) {
            const Point X = curve.add(A,curve.mul(G,shifts[i]));
            counters.reset();
            counters.on = true;
            const F direct = direct_weighted(curve,X,G,r);
            const auto direct_work = counters;
            counters.reset();
            packed_work = {};
            values[i] = blocked.evaluate(X);
            const auto block_work = counters;
            counters.on = false;
            assert(values[i] == direct);

            std::cout << p << ' ' << t << ' ' << r << ' ' << blocked.width() << ' ' << shifts[i]
                      << ' ' << draws << ' ' << setup.group_add << ' ' << setup.field_mul
                      << ' ' << setup_packed.products << ' ' << setup_packed.input_limbs
                      << ' ' << direct_work.group_add << ' ' << direct_work.field_mul
                      << ' ' << block_work.group_add << ' ' << block_work.field_mul
                      << ' ' << packed_work.products << ' ' << packed_work.input_limbs;
            for (int coefficient : values[i]) std::cout << ' ' << coefficient;
            std::cout << '\n';
        }
        const F inv_start = f.inv(values[0]);
        const F multiplier = f.pow(f.mul(values[1],inv_start),d/r);
        assert(f.pow(multiplier,r) == f.of(1));
        ++fibers;
        nontrivial += multiplier != f.of(1);
        assert(f.pow(f.mul(values[2],inv_start),d/r) == f.pow(multiplier,shifts[2]));
    }
    std::cerr << fibers << " fibers, " << nontrivial << " nonidentity generator multipliers\n";
}
