#pragma once

#include "ulmer_arithmetic.hpp"

#include <algorithm>
#include <optional>
#include <utility>
#include <vector>

using Polynomial = std::vector<int>;

inline void trim(Polynomial& values) {
    while (!values.empty() && values.back() == 0) values.pop_back();
}

inline int evaluate(const Field& f, const Polynomial& values, int x) {
    int result = 0;
    for (auto i = values.rbegin(); i != values.rend(); ++i) result = f.m(1LL*result*x+*i);
    return result;
}

inline Polynomial derivative(const Field& f, const Polynomial& values) {
    Polynomial result;
    for (int i = 1; i < int(values.size()); ++i) result.push_back(f.m(1LL*i*values[i]));
    trim(result);
    return result;
}

inline Polynomial combine(const Field& f, Polynomial a, const Polynomial& b, int scale = 1) {
    a.resize(std::max(a.size(),b.size()));
    for (int i = 0; i < int(b.size()); ++i) a[i] = f.m(a[i]+1LL*scale*b[i]);
    trim(a);
    return a;
}

inline Polynomial multiply(const Field& f, const Polynomial& a, const Polynomial& b) {
    if (a.empty() || b.empty()) return {};
    Polynomial result(a.size()+b.size()-1);
    for (int i = 0; i < int(a.size()); ++i)
        for (int j = 0; j < int(b.size()); ++j) result[i+j] = f.m(result[i+j]+1LL*a[i]*b[j]);
    trim(result);
    return result;
}

inline std::pair<Polynomial,Polynomial> divide_polynomial(
        const Field& f, Polynomial a, const Polynomial& b) {
    assert(!b.empty());
    Polynomial quotient(a.size() >= b.size() ? a.size()-b.size()+1 : 0);
    const int inverse = f.pow(f.of(b.back()),f.p-2)[0];
    while (a.size() >= b.size()) {
        const int shift = a.size()-b.size(), scale = f.m(1LL*a.back()*inverse);
        quotient[shift] = scale;
        for (int i = 0; i < int(b.size()); ++i) a[i+shift] = f.m(a[i+shift]-1LL*scale*b[i]);
        trim(a);
    }
    return {std::move(quotient),std::move(a)};
}

inline Polynomial gcd_polynomial(const Field& f, Polynomial a, Polynomial b) {
    while (!b.empty()) {
        auto remainder = divide_polynomial(f,a,b).second;
        a = std::move(b);
        b = std::move(remainder);
    }
    return a;
}

inline int gcd_degree(const Field& f, const Polynomial& a, const Polynomial& b) {
    return static_cast<int>(gcd_polynomial(f,a,b).size())-1;
}

inline Polynomial interpolate(const Field& f, const std::array<int,7>& samples) {
    Polynomial result(7), basis{1};
    for (int i = 0; i < int(samples.size()); ++i) {
        const int inverse = f.pow(f.of(evaluate(f,basis,i)),f.p-2)[0];
        const int factor = f.m(1LL*(samples[i]-evaluate(f,result,i))*inverse);
        for (int j = 0; j < int(basis.size()); ++j) result[j] = f.m(result[j]+1LL*factor*basis[j]);
        basis.push_back(0);
        for (int j = int(basis.size())-1; j > 0; --j) basis[j] = f.m(basis[j-1]-1LL*i*basis[j]);
        basis[0] = f.m(-1LL*i*basis[0]);
    }
    trim(result);
    return result;
}

class QuotientRing {
public:
    QuotientRing(const Field& field, Polynomial modulus)
        : field_(field), modulus_(std::move(modulus)) {}

    Polynomial add(const Polynomial& a, const Polynomial& b) const { return combine(field_,a,b); }
    Polynomial sub(const Polynomial& a, const Polynomial& b) const { return combine(field_,a,b,-1); }

    Polynomial scale(const Polynomial& a, int value) const {
        return combine(field_,{},a,value);
    }

    Polynomial mul(const Polynomial& a, const Polynomial& b) const {
        return reduce(multiply(field_,a,b));
    }

    Polynomial eval(const Polynomial& coefficient, const Polynomial& at) const {
        Polynomial result;
        for (auto i=coefficient.rbegin(); i!=coefficient.rend(); ++i) {
            result = add(mul(result,at),{*i});
        }
        return result;
    }

    std::optional<Polynomial> inverse(Polynomial a) const {
        Polynomial dividend=modulus_, previous, current{1};
        while (!a.empty()) {
            auto [quotient,remainder] = divide_polynomial(field_,dividend,a);
            Polynomial next = sub(previous,mul(quotient,current));
            dividend=std::move(a);
            a=std::move(remainder);
            previous=std::move(current);
            current=std::move(next);
        }
        if (dividend.size() != 1) return std::nullopt;
        return scale(previous,field_.pow(field_.of(dividend[0]),field_.p-2)[0]);
    }

private:
    Polynomial reduce(Polynomial value) const {
        if (value.size() < modulus_.size()) return value;
        return divide_polynomial(field_,std::move(value),modulus_).second;
    }

    const Field& field_;
    Polynomial modulus_;
};
