// replay.sh prepends the field and torus routines from face.cpp up to triples().
// Independently check the overlaps and Fourier support by cyclic transforms.
#include <map>
#include <set>
void overlaps(std::string_view name, const List& v) {
    std::map<U,unsigned> d, r;
    for (U a : v) {
        U inv = power(a,p-2);
        for (U b : v) {
            if (a == b) continue;
            ++d[sub(a,b)];
            ++r[mul(inv,b)];
        }
    }
    for (auto const& [key, count] : d) {
        check(key != 0 && (count == 1 || count == 2));
        if (count == 2) {
            check(d.at(p-key) == count);
        }
    }
    const unsigned neg = r.at(p-1);
    r.erase(p-1);
    unsigned singles = 0;
    for (auto const& [key,count] : r) {
        check(key != 1 && (count == 1 || count == 2));
        singles += count == 1;
    }
    std::cout << name << ",overlaps," << d.size() << ',' << r.size() << ',' << neg << ',' << singles << '\n';
}
int main() {
    const List t=roots();
    List l;
    for (U v:t) if (lifts(v)) l.push_back(v);
    std::cout << "table,check,first,second,third,fourth\n";
    overlaps("all",t);
    overlaps("lifting",l);
    const Pair g=power(generator(),(p+1)/4096);
    std::array<Pair,4096> powers;
    powers[0]={1,0};
    for (unsigned k=1;k<4096;++k) powers[k]=times(powers[k-1],g);
    check(times(g,powers.back())==Pair{1,0});
    check(powers[2048]==Pair{p-1,0});
    const std::array<std::string_view,4> label={"root","rhs","mask","masked"};
    std::array<std::array<U,2048>,4> data;
    unsigned plus=0,minus=0;
    for (unsigned j=0;j<2048;++j) {
        const auto a=powers[2*j+1].x;
        const U x=add(a,a);
        const U rhs=add(mul(x,sub(mul(x,x),3)),0x54aa66b458b77ec);
        const U w=power(rhs,(p-1)/2)==1;
        data[0][j]=x;
        data[1][j]=rhs;
        data[2][j]=w;
        data[3][j]=x*w;
        if (j<1024 && w) {
            const auto half=powers[512*(2*j+1)%4096].x;
            if (half==powers[512].x) ++plus;
            else {check(half==p-powers[512].x); ++minus;}
        }
    }
    std::cout << "mask,halves," << plus << ',' << minus << ",0,0\n";
    for (unsigned tno=0;tno<4;++tno) {
        std::set<unsigned> support;
        for (unsigned k=0;k<2048;++k) {
            Pair sum{0,0};
            for (unsigned j=0;j<2048;++j) {
                const Pair y=powers[2*((j*k)%2048)];
                sum.x=add(sum.x,mul(y.x,data[tno][j]));
                sum.y=add(sum.y,mul(y.y,data[tno][j]));
            }
            if (sum!=Pair{0,0}) support.insert(k);
        }
        for (auto k:support) check(support.contains((2048-k)%2048));
        unsigned missing=0;
        for (unsigned k=1;k<1024;++k) if (!support.contains(k)) missing=k;
        std::cout << label[tno] << ",cyclic," << support.size() << ',' << support.count(0)
                  << ',' << support.count(1024) << ',' << missing << '\n';
    }
}
