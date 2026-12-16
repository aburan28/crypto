#pragma once
#include <gmpxx.h>
#include <algorithm>
#include <map>
#include <stdexcept>
#include <vector>

namespace limits {
using Z=mpz_class;
using V=std::vector<int>;
using Hist=std::map<int,Z>;
using Tables=std::map<int,Hist>;

inline Z power(Z a,int n) {
    Z v;
    mpz_pow_ui(v.get_mpz_t(),a.get_mpz_t(),n);
    return v;
}
inline Z fall(Z a,int n) {
    Z v=1;
    for(int i=0;i<n;i++) v*=a-i;
    return v;
}
inline Z choose(int n,int r) {
    Z v;
    mpz_bin_uiui(v.get_mpz_t(),n,r);
    return v;
}
inline Z planes(int k,int type) {
    if(type<3) return choose(k,3)*choose(3,type)*choose(k-3,3-type);
    int a=type/100,b=type/10%10,c=type%10,m=(a+b+c)/2;
    int sym=a==c ? 6 : (a==b || b==c ? 2 : 1);
    return choose(k,m)*choose(m,a)*choose(a,m-b)/sym;
}

// Nonnegative histograms of n draws, with f labeled colors and a remainder.
template<class F> void draws(int n,int f,Z h,F emit) {
    if(h<f || n<0) return;
    V x(f);
    auto loop=[&](auto& self,int i,int left,Z ways)->void {
        if(i==f) {
            if(left==0 || h>f) emit(x,Z(ways*power(h-f,left)));
            return;
        }
        for(int a=0;a<=left;a++) {
            x[i]=a;
            self(self,i+1,left-a,ways*choose(left,a));
        }
    };
    loop(loop,0,n,1);
}

// Restricted growth strings for labeled positions. -1 is outside, 0 is zero,
// positive indices are distinct eligible nonzero colors in order of appearance.
template<class F> void patterns(int n,int fixed,V counts,F emit) {
    if(!n) { emit(counts); return; }
    if(fixed<0) {
        V next=counts;
        next[0]++;
        patterns(n-1,fixed,next,emit);
    }
    for(int i=1;i<=int(counts.size());i++) {
        V next=counts;
        if(i==int(counts.size())) next.push_back(0);
        next[i]++;
        patterns(n-1,fixed,next,emit);
    }
}

struct Group {
    Z h,B,C,D; // order, 2-torsion, 3-torsion, 2-torsion in 2H

    // Count assignments satisfying the sum, including the sum over S.
    Z assignments(bool zero,const V& a,int free) const {
        int d=int(a.size())-2, odd=0, total=0;
        Z pool=zero ? B-1 : B;
        if(d>pool) return 0;
        for(int i=2;i<d+2;i++) { odd+=a[i]%2; total+=a[i]; }
        Z sums=zero ? Z(1) : Z(h/B-1);
        if(free) return sums*fall(pool,d)*power(h,free-1);
        if(!zero && total<4) {
            if(total==1) return C-1;
            if(total==2 && d==2) return (D-1)*B;
            return 0; // total >= 1 since a match is required
        }
        if(!odd) return sums*fall(pool,d);
        if(odd<=2) return 0;
        if(odd==3) return (B-1)*(B-2)*fall(Z(B-4),d-3);
        if(zero) return (B-1)*(B-2)*(B-4);
        return sums*fall(B,3);
    }

    void blocks(int k,int l,Hist& out) const {
        if(k<4+l) return;
        for(bool zero:{true,false}) {
            patterns(l,-1,{0,0},[&](const V& a) {
                int d=int(a.size())-2;
                if(!d && (!zero || !a[1])) return;
                if(zero && a[1]==l) return;
                if(l==4 && d==1 && a[2]==4) return;
                Z weight=0;
                for(int i=0;i<=a[0];i++)
                    patterns(i,0,a,[&](const V& b) {
                        Z term=choose(a[0],i)*assignments(zero,b,a[0]-i);
                        if(i%2) weight-=term;
                        else weight+=term;
                    });
                if(weight<0) throw std::logic_error("negative pattern count");
                if(!weight) return;
                draws(k-4-l,d+1,h,[&](const V& x,Z ways) {
                    int matches=zero ? a[1] : 0;
                    for(int i=1;i<=d;i++)
                        if(a[i+1]+x[i]==4+a[1]+x[0]) matches+=a[i+1];
                    if(matches) out[(zero && l==3 ? 3 : 4)*matches]+=2*weight*ways;
                });
            });
        }
    }

    static bool valid_rank(Z order,Z torsion,int prime) {
        if(torsion<1 || order%torsion!=0) return false;
        if(order%prime!=0) return torsion==1;
        if(torsion==1) return false;
        while(torsion%prime==0) torsion/=prime;
        return torsion==1;
    }

    Tables calculate(int k,int p) const {
        if(k<6 || (p!=2 && p!=3) || h<1 || !valid_rank(h,B,2) ||
           !valid_rank(h,C,3) || D>B || !valid_rank(h/B,D,2))
            throw std::invalid_argument("expected k >= 6, p in {2,3}, valid h B C D");
        Tables out;
        if(h==1) return out;
        for(int order:{2,3,0}) {
            Z count=h-B-C+1;
            if(order==2) count=B-1;
            if(order==3) count=C-1;
            if(!count) continue;
            if(p==3) {
                for(int t=0;t<=2;t++) {
                    if(t==2 && order!=2) continue;
                    int s=3-t;
                    for(int a=0;a<=s;a++) for(int b=0;b<=s-a && b<3;b++) {
                        int u=s-a-b;
                        Z tuples=0;
                        for(int i=0;i<=u;i++) for(int j=0;j<=i;j++) {
                            int delta=3-b-j;
                            Z term=choose(u,i)*choose(i,j);
                            if(i<u) term*=power(h,u-i-1);
                            else if(delta && (!order || delta%order)) term=0;
                            if(i%2) tuples-=term;
                            else tuples+=term;
                        }
                        tuples*=count*choose(s,a)*choose(s-a,b);
                        if(tuples) draws(k-3-s,2,h,[&](const V& x,Z ways) {
                            if(3+a+x[0]==b+x[1]) out[t][1]+=tuples*ways;
                        });
                    }
                }
                continue;
            }
            // 244, monochrome core. Colors 0,t and (when needed) -t.
            draws(k-5,order ? 2 : 3,h,[&](const V& x,Z ways) {
                int n=4+(order==2)+x[0], d=x[1];
                int gaps=3*d*(n==d);
                if(!order && d==n+x[2]) gaps+=d;
                if(gaps) out[244][gaps]+=2*count*ways;
            });
            if(order!=2) draws(k-5,3,h,[&](const V& x,Z ways) {
                if(1+x[2]==4+x[0]+x[1]) out[244][1]+=6*count*ways;
            });
            // 246. Endpoint colors u,2s-u cannot equal s.
            for(int z=0;z<=2;z++) {
                Z choices=0;
                if(order==2) choices=z==2 ? Z(1) : z==0 ? Z(h-2) : Z(0);
                else choices=z==1 ? Z(2) : z==0 ? Z(h-3) : Z(0);
                if(choices) draws(k-6,2,h,[&](const V& x,Z ways) {
                    if(4+z+x[0]==x[1]) out[246][4*x[1]]+=count*choices*ways;
                });
            }
        }
        if(p==2) {
            if(B>1) draws(k-6,2,h,[&](const V& x,Z ways) {
                if(x[1]==2+x[0]) out[444][8]+=3*(B-1)*ways;
            });
            blocks(k,3,out[446]);
            blocks(k,4,out[448]);
        }
        return out;
    }
};
inline Hist combine(int k,const Tables& tables) {
    Hist result;
    for(auto& [type,bins]:tables)
        for(auto& [j,w]:bins) result[j]+=planes(k,type)*w;
    return result;
}
inline Z denominator(int k,Z h) { return fall(k,k)*power(h,k-3); }
}
