// Cyclic toy groups only. A legal extension of a nonempty word avoids
// adding either sign of its running sum. Every count is saturated at two.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace {
using Vec = std::vector<int>;
using Count = std::uint64_t;
void check(bool ok) {
    if (!ok) throw std::logic_error("support identity mismatch");
}
struct Stats {
    Count bases=0, cases=0, reachable=0, pure=0, splits=0, tested=0;
};
void step(const Vec& in, const Vec& a, int r, Vec& out, bool chord) {
    for (int s=0; s<r; ++s) if (in[s]) {
        for (int x:a) {
            if (chord && (s==0 || s==x || s+x==r)) continue;
            int y=(s+x)%r;
            out[y]=std::min(2,out[y]+in[s]);
        }
    }
}
void fixture(int r,const Vec& a,Stats& total) {
    ++total.bases;
    std::array<Vec,13> words;
    words[0]=Vec(r);
    words[0][0]=1;
    Vec legal(r);
    for (int x:a) legal[x]=1;
    for (int k=1; k<=12; ++k) {
        words[k]=Vec(r);
        step(words[k-1],a,r,words[k],false);
        if (k==1) continue;
        Vec next(r);
        step(legal,a,r,next,true);
        legal.swap(next);
        check(!legal[0]);
        for (int y=1; y<r; ++y) {
            bool ok=legal[y]>0;
            check(ok==(words[k][y]==2));
            ++total.cases;
            total.reachable+=ok;
            total.pure+=words[k][y]==1;
            for (int j=1; j<k; ++j) {
                int overlaps=0;
                bool unbalanced=false;
                for (int u=0; u<r; ++u) {
                    int v=(y-u+r)%r;
                    if (words[j][u] && words[k-j][v]) {
                        ++overlaps;
                        unbalanced |= ((k-j)*u-j*v)%r!=0;
                    }
                }
                check(ok==(overlaps>=2));
                ++total.splits;
                if (k%r) {
                    check(ok==unbalanced);
                    ++total.tested;
                }
            }
        }
    }
}
void boundary_tests() {
    // Composite group, two different pure triples make the same nonzero sum.
    // No chord triple reaches that sum.
    const Vec a{1,14,6,9};
    Vec all(15), legal(15);
    all[0]=1;
    for (int x:a) legal[x]=1;
    for (int k=1; k<=3; ++k) {
        Vec next(15), moves(15);
        step(all,a,15,next,false);
        all.swap(next);
        if (k>1) {
            step(legal,a,15,moves,true);
            legal.swap(moves);
        }
    }
    check(all[3]==2 && !legal[3]);

    // Legal prefix in F_101, but two unrestricted suffixes both fail.
    const Vec b{1,100,2,99,8,93,32,69};
    int s=100;
    for (int x:Vec{8,93,8,93}) {
        check(s && s!=x && s+x!=101);
        s=(s+x)%101;
    }
    check(s==100);
    int completions=0, valid=0;
    for (int x:b) for(int y:b) {
        int t=(s+x)%101;
        if ((t+y)%101==2) {
            ++completions;
            valid+=s!=x && t!=0 && t!=y;
        }
    }
    check(completions==2 && !valid);
    // Two leaves are insufficient, and R=0 must be excluded.
    Vec two{1,10}, pairs(11), initial(11);
    initial[1]=initial[10]=1;
    step(initial,two,11,pairs,false);
    check(pairs[0]==2);
    Vec triples(11), legal_pair(11);
    step(pairs,two,11,triples,false);
    step(initial,two,11,legal_pair,true);
    check(triples[1]==2 && std::accumulate(legal_pair.begin(),legal_pair.end(),0)==0);
}
} // namespace

int main() {
    boundary_tests();
    std::cout << "order,bases,nonzero_cases,chord_hits,pure_only,all_splits,unequal_multiples_tests\n";
    Count exceptions=0;
    for (int r:{5,7,11,13,17,19}) {
        Stats t;
        int b=(r-1)/2;
        for (unsigned mask=0; mask<(1U<<b); ++mask) {
            if (std::popcount(mask)<2) continue;
            Vec a;
            for (int i=0; i<b; ++i) if ((mask>>i)&1) {
                a.push_back(i+1);
                a.push_back(r-i-1);
            }
            fixture(r,a,t);
        }
        check(t.bases==(1U<<b)-1-b && t.cases==11*(r-1)*t.bases);
        check(t.splits==6*t.cases);
        exceptions+=t.pure;
        std::cout << r << ',' << t.bases << ',' << t.cases << ',' << t.reachable << ','
                  << t.pure << ',' << t.splits << ',' << t.tested << '\n';
    }
    check(exceptions>0);
}
