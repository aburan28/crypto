// Exact arithmetic for the frozen null test and deterministic implications.
#include <gmpxx.h>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using Z=mpz_class;
using Q=mpq_class;

Z powz(const Z &x,unsigned n){
    Z y;
    mpz_pow_ui(y.get_mpz_t(),x.get_mpz_t(),n);
    return y;
}
Z up(Q q){
    q.canonicalize();
    assert(q>=0);
    return (q.get_num()+q.get_den()-1)/q.get_den();
}
Z root(const Z &x){
    Z y=sqrt(x);
    if(y*y!=x) ++y;
    assert((y-1)*(y-1)<x && x<=y*y);
    return y;
}
Z choose(unsigned n,unsigned k){
    Z y;
    mpz_bin_uiui(y.get_mpz_t(),n,k);
    return y;
}
// Weighted partitions without singletons, by the block of position 1.
Z moment(unsigned k,const Z &mu){
    std::vector<Z> m(k+1);
    m[0]=1;
    for(unsigned j=2;j<=k;j++)
        for(unsigned i=0;i+1<j;i++)
            m[j]+=mu*choose(j-1,i)*m[i];
    // Cross-check by inserting one new element, either in an existing
    // block or in a new pair with one of the previous elements.
    std::vector<std::vector<Z>> a(k+1,std::vector<Z>(k+1));
    a[0][0]=1;
    for(unsigned n=2;n<=k;n++){
        Z total=0;
        for(unsigned h=1;h<=n/2;h++){
            a[n][h]=h*a[n-1][h]+(n-1)*a[n-2][h-1];
            total+=a[n][h]*powz(mu,h);
        }
        assert(total==m[n]);
    }
    return m[k];
}
void out(const char* key,const Z& value){std::cout<<key<<","<<value<<"\n";}
int main(){
    std::cout<<"quantity,value\n";
    const Z L=1500000000000UL,n=1UL<<25;
    const Z mu=97*n*n/(100*L),gap=15*n/1000-512;
    assert(mu>410 && gap>0);
    Q a=Q(moment(24,n))/powz(gap,24);
    Q b=Q(moment(64,mu))/powz(mu-410,64);
    Q risk=a+b;
    unsigned bits=0;
    while(risk*powz(2,bits+1)<1) ++bits;
    out("sample_count_each",n);out("null_x_max",L);
    out("mass_gap_floor",gap);out("overlap_mean_floor",mu);
    out("mass_tail_up_e40",up(a*powz(10,40)));
    out("probe_tail_up_e40",up(b*powz(10,40)));
    out("combined_up_e40",up(risk*powz(10,40)));
    out("risk_strictly_below_two_to_minus",bits);
    const Z p=powz(2,61)-1,r("2305843010027268529"),f=472393;
    const Z c=root(p),pairs=f*(f-4096)/2;
    const Z centers=2*L+1-9*f;
    out("sqrt_p_ceil",c);out("pair_floor",pairs);out("good_centers_floor",centers);
    // The sum of the three odd-locus sizes is at most 16.
    // Average over four labels drawn independently with replacement.
    const Z mass=81*36+27*(64+6)*c+up(Q(81)*r/pairs);
    assert(mass<centers);
    const Z cross=root(centers*mass);
    const Z forced=pairs*(centers-cross)/(4*f*(f-1));
    out("second_moment_ceiling",mass);out("sqrt_product_ceil",cross);
    out("legal_per_ordinary_pattern_floor",forced);
    const Z k=3935048030UL, probes=81134864;
    const Z budget=2*k+1;
    assert(forced>budget);
    const Z bypass=4*budget+12;
    out("one_unsigned_lookup_with_identity",budget);out("maximum_bypass",bypass);
    const Z H("162661510119210228"),D=r-1;
    const Z old=487*(D-H)*probes/H;
    assert(old==Z("520607746020"));
    out("compact_baseline_miss_floor",old);
    out("compact_remaining_miss_floor",487*(D-H-bypass)*probes/H);
    out("bypass_share_of_misses_ppb_ceil",up(Q(bypass)*1000000000/(D-H)));
    out("fraction_of_misses_ppb_signs_only_ceil",up(Q(12)*1000000000/(D-H)));
}
