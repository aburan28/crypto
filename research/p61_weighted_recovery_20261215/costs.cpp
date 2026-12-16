// Reuse the pinned parent definitions through bound() via replay.sh.
// This file operates only on rational bounds for the public fixture.
#include "parent.hpp"
#include <string>
struct Cost {
    int width;
    Q ordinary, weighted, paid_bits, seed_bits, candidates;
    Q calls() const { return ordinary+weighted; }
};
Cost charge(const Result& b, int t) {
    const int s=b.bits;
    const Q rows=b.rows, draws=b.draws;
    check(draws==b.misses+rows && b.total==draws+s*rows);
    if (t==0) {
        const Q out=(s+1)*draws+(s*(s+1)/2)*rows;
        return {s+1,b.total,0,out,0,rows};
    }
    const int randomness=2*s-1;
    if (t<0) {
        const Q trials=Q(9,2)*rows;
        return {s+1,draws,trials,(draws+trials)*(s+1),trials*randomness,rows};
    }
    const Q trials=rows/(1-power(Q(2,3),t));
    const int d=s+s*(s+1)/2;
    Z max_sum=1;
    for (int j=1; j<=s; ++j) {
        const int offset=1+j*(j-1)/2;
        max_sum += Z(1)<<(offset+2*j-2);
    }
    check(mpz_sizeinbase(max_sum.get_mpz_t(),2)==size_t(d));
    const Q charged=b.misses+trials;
    return {t*d,0,charged,t*d*charged,t*randomness*charged,3*rows};
}

void output(const char* label, const Result& b, int t) {
    const Cost c=charge(b,t);
    const std::string rule=t==0 ? "prefix" : (t<0 ? "narrow" : "wide"+std::to_string(t));
    std::cout << label << ',' << rule << ',' << b.h << ',' << b.bits << ','
              << up(b.tests) << ',' << up(b.rows) << ',' << up(b.misses) << ','
              << up(b.draws) << ',' << up(c.ordinary) << ',' << up(c.weighted)
              << ',' << up(c.calls()) << ',' << c.width << ',' << up(c.paid_bits)
              << ',' << up(c.seed_bits) << ',' << up(c.candidates) << '\n';
}

int main() {
    constexpr std::array<int,6> choices={0,-1,1,2,4,8};
    std::array<Result,6> by_calls, by_bits;
    Result least=bound(420,false);
    by_calls.fill(least);
    by_bits.fill(least);
    for (int h=421; h<=4096; ++h) {
        Result b=bound(h,false);
        if (b.draws<least.draws) least=b;
        for (size_t i=0; i<choices.size(); ++i) {
            const int t=choices[i];
            Cost c=charge(b,t);
            if (c.calls()<charge(by_calls[i],t).calls()) by_calls[i]=b;
            if (c.paid_bits<charge(by_bits[i],t).paid_bits) by_bits[i]=b;
        }
    }
    check(least.h==1852 && up(least.draws)==1087);
    check(by_calls[0].h==1003 && up(by_calls[0].total)==46105);
    std::cout << "case,rule,h,s,label_tests,rows,misses,draws,ordinary,weighted,"
              << "total_calls,max_answer_bits,output_bits,hash_random_bits,verification_attempts\n";
    for (size_t i=0; i<choices.size(); ++i) {
        output("min_calls",by_calls[i],choices[i]);
        output("min_output",by_bits[i],choices[i]);
        output("same_draws",least,choices[i]);
        output("same_prefix",by_calls[0],choices[i]);
    }
}
