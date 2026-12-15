// Extend the archived typed JSON / GMP backend. Input is the hash-bound
// #8056 output directory. This checker never calls the producer's rank code.
#include "typed_json.hpp"
#include <gmpxx.h>
#include <openssl/ec.h>
#include <openssl/obj_mac.h>
#include <algorithm>
#include <iostream>
#include <memory>
#include <set>
#include <utility>

using Row = std::map<int, mpq_class>;
using Rows = std::vector<Row>;
const mpz_class p("6277101735386680763835789423207666416083908700390324961279");
const mpz_class r("6277101735386680763835789423176059013767194773182842284081");

void add(Row& row, int i, mpq_class n) {
    require(i >= 0, "missing column");
    if ((row[i] += n) == 0) row.erase(i);
}
void axpy(Row& a, const Row& b, mpq_class n) {
    for (const auto& [i,v] : b) add(a,i,v*n);
}
Row decode(const Json& j) {
    Row x;
    for (const auto& entry : j.arr) {
        mpz_class v(entry.arr.at(1).scalar);
        if (v>r/2) v-=r;
        require(abs(v)<=8 && v!=0, "nonlocal lift");
        add(x,entry.arr.at(0).integer(),v);
    }
    require(x.size()==j.arr.size(),"noncanonical sparse input");
    return x;
}
void show(const Row& row) {
    for (const auto& [i,n] : row) std::cout << ' ' << i << '=' << n;
    std::cout << '\n';
}

// Recompute the label, including orientation, using the actual coordinates.
struct Points {
    using Point = std::unique_ptr<EC_POINT,decltype(&EC_POINT_free)>;
    std::unique_ptr<EC_GROUP,decltype(&EC_GROUP_free)> group{
        EC_GROUP_new_by_curve_name(NID_X9_62_prime192v1),EC_GROUP_free};
    std::vector<Point> points;
    std::map<mpz_class,int> by_x;
    Point fresh() const {
        Point q(EC_POINT_new(group.get()),EC_POINT_free);
        require(bool(q),"point allocation");
        return q;
    }
    std::pair<int,int> label(const Json& j) {
        require(j.at("infinity").scalar=="false","unexpected infinity");
        mpz_class x(j.at("x").scalar), y(j.at("y").scalar);
        require(x>=0 && x<p && y>0 && y<p,"noncanonical field coordinates");
        int sign=1;
        if (2*y>p) {y=p-y; sign=-1;}
        auto bn=[](const mpz_class& z) {
            BIGNUM* ptr=nullptr;
            require(BN_dec2bn(&ptr,z.get_str().c_str())>0,"coordinate");
            return std::unique_ptr<BIGNUM,decltype(&BN_free)>(ptr,BN_free);
        };
        auto q=fresh();
        require(EC_POINT_set_affine_coordinates(group.get(),q.get(),bn(x).get(),
                bn(y).get(),nullptr)==1,"off-curve trace");
        auto [it,inserted]=by_x.emplace(x,static_cast<int>(points.size()));
        if (inserted) points.push_back(std::move(q));
        else require(EC_POINT_cmp(group.get(),q.get(),points.at(it->second).get(),nullptr)==0,
                     "orientation mismatch");
        return {it->second,sign};
    }
    bool zero(const Row& row) const {
        auto s=fresh();
        require(EC_POINT_set_to_infinity(group.get(),s.get())==1,"identity");
        for (const auto& [i,n] : row) {
            require(n.get_den()==1 && abs(n)<=16,"invalid coefficient");
            auto q=fresh();
            require(EC_POINT_copy(q.get(),points.at(i).get())==1,"point copy");
            if (n<0) require(EC_POINT_invert(group.get(),q.get(),nullptr)==1,"negation");
            for (int j=0;j<abs(n);++j)
                require(EC_POINT_add(group.get(),s.get(),s.get(),q.get(),nullptr)==1,"addition");
        }
        return EC_POINT_is_at_infinity(group.get(),s.get())==1;
    }
};

// A row with a private unit outside all earlier layers gives a diagonal
// minor. Later layers may reuse its columns.
void certify(const std::string& name, const Rows& rows, std::set<int>& earlier) {
    std::map<int,int> counts;
    for (const auto& row : rows) for (const auto& x : row) ++counts[x.first];
    std::cout << name << " pivots";
    for (const auto& row : rows) {
        auto witness=std::find_if(row.begin(),row.end(),[&](const auto& x) {
            return !earlier.count(x.first) && counts[x.first]==1 && abs(x.second)==1;
        });
        require(witness!=row.end(),name+" private unit");
        std::cout << ' ' << witness->first << '=' << witness->second;
    }
    std::cout << '\n';
    for (const auto& x : counts) earlier.insert(x.first);
}

struct Elimination {
    std::map<int,std::pair<Row,Row>> basis;
    Rows dependencies;
    mpq_class minor=1;
    explicit Elimination(const Rows& rows) {
        for (int i=0;i<int(rows.size());++i) {
            Row v=rows.at(i),w{{i,1}};
            while (!v.empty()) {
                auto [j,c]=*v.begin();
                auto b=basis.find(j);
                if (b==basis.end()) {
                    minor*=c;
                    for (auto& x:v) x.second/=c;
                    for (auto& x:w) x.second/=c;
                    basis.emplace(j,std::make_pair(v,w));
                    break;
                }
                axpy(v,b->second.first,-c);
                axpy(w,b->second.second,-c);
            }
            if (v.empty()) dependencies.push_back(w);
        }
    }
};
Row combine(const Row& w, const Rows& rows) {
    Row y;
    for (const auto& [j,n] : w) axpy(y,rows.at(j),n);
    return y;
}

int main() try {
    const auto accepted=read_json("accepted.json"), first=read_json("first.json");
    const int target=first.at("target_id").integer(), generator=first.at("generator_id").integer();
    Points points;
    int next=0;
    for (const auto& col : first.at("columns").arr)
        require(points.label(col)==std::make_pair(next++,1),"canonical first labels");
    auto target_label=points.label(first.at("fixed_trace"));
    require(target_label.first==target,"fixed trace");
    auto image=[&](int i) {return points.label(accepted.at("images").arr.at(i).at("point"));};
    Row ref;
    for (const auto& j:first.at("reference").arr) {
        auto [i,s]=image(j.integer());
        add(ref,i,s);
    }
    std::set<int> used{target,generator};
    Rows old;
    for (const auto& v:accepted.at("rows").arr) {
        old.push_back(decode(v));
        require(points.zero(old.back()),"old sum");
    }
    require(old.size()==428,"old count");
    certify("old",old,used);
    std::map<int,int> signs{target_label};
    Rows one;
    int identity_anchors=0;
    for (const auto& arm:first.at("arms").arr) for (const auto& v:arm.at("candidates").arr) {
        Row row;
        axpy(row,ref,-2);
        add(row,target,target_label.second);
        for (const auto& j:v.at("anchors").arr) {
            const auto& im=accepted.at("images").arr.at(j.integer());
            if (im.at("point").at("infinity").scalar=="true") {
                require(j.integer()==0 && im.at("projected_index").integer()==-1 &&
                        im.at("sign").integer()==0,"invalid identity anchor");
                ++identity_anchors;
                continue;
            }
            auto [i,s]=image(j.integer());
            require(im.at("projected_index").integer()==i && im.at("sign").integer()==s,
                    "anchor label");
            add(row,i,s);
        }
        for (const auto& q:v.at("residuals").arr) {
            auto [i,s]=points.label(q.at("trace"));
            require(i==q.at("id").integer() && s==q.at("sign").integer(),"first sign");
            require(signs.emplace(i,s).first->second==s,"ambiguous promoted orientation");
            add(row,i,s);
        }
        require(row==decode(v.at("row")) && points.zero(row),"first signed lift");
        one.push_back(row);
    }
    require(one.size()==1024 && identity_anchors==1,"first count or identity anchor");
    std::cout<<"identity anchors "<<identity_anchors<<'\n';
    certify("first",one,used);

    // Allocate the line trace labels in the archived enumeration before
    // assigning any new second-pass labels. Compare every stored product.
    auto data=read_json("rows.out");
    std::map<std::string,int> names;
    std::set<std::pair<int,int>> edges;
    Rows lines,incidence,products;
    int panels=0;
    for (const auto& test:data.at("results").arr) {
        ++panels;
        std::vector<int> ids;
        for (const auto& line:test.at("lines").arr) {
            std::string key;
            for (const auto& x:line.at("line").arr) key+=x.scalar+",";
            auto [it,fresh]=names.emplace(key,int(names.size()));
            ids.push_back(it->second);
            Row row;
            axpy(row,ref,-1);
            for (const auto& q:line.at("traces").arr) {
                auto [i,s]=points.label(q);
                add(row,i,s);
            }
            require(row==decode(line.at("row")) && points.zero(row),"line sign or sum");
            if (fresh) lines.push_back(row);
            else require(lines.at(it->second)==row,"inconsistent component");
        }
        for (bool cycle:{true,false}) {
            const auto& design=data.at(cycle?"cycle":"triangles").arr;
            const auto& stored=test.at(cycle?"cycleResult":"control").at("rows").arr;
            Rows local;
            for (size_t k=0;k<design.size();++k) {
                const auto& pair=design[k].arr;
                int i=ids.at(pair.at(0).integer()),j=ids.at(pair.at(1).integer());
                require(i!=j,"loop");
                Row row=lines.at(i);
                axpy(row,lines.at(j),1);
                require(row==decode(stored.at(k)) && points.zero(row),"product mismatch");
                Row e{{i,1},{j,1}};
                local.push_back(e);
                if (edges.insert(std::minmax(i,j)).second) {
                    products.push_back(row);
                    incidence.push_back(e);
                }
            }
            auto check=Elimination(local);
            require(local.size()==6 && check.basis.size()==(cycle?5:6) &&
                    abs(check.minor)==(cycle?1:4),"matched control");
        }
    }
    require(panels==20 && lines.size()==80 && products.size()==120,"component counts");

    Rows two;
    for (int start:{0,256,512,768}) {
        std::ifstream file("verified-"+std::to_string(start)+".jsonl");
        std::string text;
        int count=0;
        while (std::getline(file,text)) {
            Parser parser{text};
            auto v=parser.value();
            parser.ws();
            require(parser.p==text.size() && v.at("status").scalar=="admitted","shard");
            Row row;
            axpy(row,ref,-2);
            for (const auto& j:v.at("anchors").arr) add(row,j.integer(),signs.at(j.integer()));
            for (const auto& q:v.at("residuals").arr) {
                auto [i,s]=points.label(q.at("trace"));
                add(row,i,s);
            }
            require(points.zero(row),"second sum");
            two.push_back(row);
            ++count;
        }
        require(count==256,"second shard count");
    }
    certify("second",two,used);
    certify("lines",lines,used);
    auto result=Elimination(incidence);
    require(result.basis.size()==80 && result.dependencies.size()==40,"incidence dimensions");
    require(abs(result.minor)==1024,"ten odd-cycle factors");
    std::cout<<"rank 80 minor "<<result.minor<<"\n";
    for (size_t i=0;i<incidence.size();++i) {
        std::cout<<"edge "<<i;
        show(incidence[i]);
    }
    for (const auto& w:result.dependencies) {
        for (const auto& x:w) require(x.second.get_den()==1,"integral basis");
        require(combine(w,incidence).empty() && combine(w,products).empty(),"signed kernel");
        auto damaged=products;
        add(damaged.at(w.begin()->first),target,1);
        require(!combine(w,damaged).empty() && !points.zero(damaged.at(w.begin()->first)),
                "fixed trace corruption missed");
        std::cout<<"kernel";
        show(w);
    }
    std::cout<<"pooled 2596 rank 2556 nullity 40 controls 40\n";
} catch (const std::exception& e) {
    std::cerr<<"REJECT "<<e.what()<<'\n';
    return 1;
}
