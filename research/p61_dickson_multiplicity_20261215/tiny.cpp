// Fixed cyclic groups. A net keeps the signs of all coordinates, including
// the global sign. The two enumerations share no prefix legality routine.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>

using Net=std::array<int,4>;
using Counts=std::map<Net,int>;
const Net zero{};

void check(bool ok) {
    if(!ok) throw std::logic_error("word multiplicity invariant");
}

// Formal lattice recurrence, retaining every admissible prefix count.
std::array<Counts,8> lattice(int b) {
    std::array<Counts,8> dp;
    dp[0][zero]=1;
    for(int k=1;k<=7;++k) for(const auto& [v,n]:dp[k-1]) {
        for(int i=0;i<b;++i) {
            Net unit=zero;
            unit[i]=1;
            if(v==unit) continue;
            unit[i]=-1;
            if(v==unit) continue;
            for(int sign:{-1,1}) {
                Net w=v;
                w[i]+=sign;
                dp[k][w]+=n;
            }
        }
    }
    return dp;
}

int count(const Counts& table,const Net& v) {
    auto it=table.find(v);
    return it==table.end()?0:it->second;
}

struct Bin { int raw=0,legal=0; };
struct Trial {
    int r;
    std::vector<int> labels;
    std::map<Net,Bin> bins;
    int shortest=8; // capped at eight
    int eval(const Net& v) const {
        int n=std::inner_product(labels.begin(),labels.end(),v.begin(),0);
        return (n%r+r)%r;
    }

    // Visit even the children of invalid prefixes. This also tests all
    // relations through length seven independently of the ball calculation.
    void visit(Net& v,int k,int sum,bool legal) {
        if(!sum && v!=zero) shortest=std::min(shortest,k);
        if(k==7) {
            auto& bin=bins[v];
            ++bin.raw;
            bin.legal+=legal;
            return;
        }
        for(size_t i=0;i<labels.size();++i) for(int sign:{-1,1}) {
            const int a=(r+sign*labels[i])%r;
            const bool ok=k==0 || (a!=sum && a+sum!=r);
            v[i]+=sign;
            visit(v,k+1,(sum+a)%r,legal && ok);
            v[i]-=sign;
        }
    }
};

void run(const char* name,int r,const std::vector<int>& labels,int expected_min) {
    const int b=labels.size();
    check(2<=b && b<=4 && r>14);
    for(int i=2;i*i<=r;++i) check(r%i!=0);
    check(labels.front()>0 && 2*labels.back()<r);
    for(int i=1;i<b;++i) check(labels[i-1]<labels[i]);
    Trial trial{r,labels,{}};
    std::set<Net> ball{zero};
    for(int step=0;step<3;++step) {
        auto next=ball;
        for(const Net& v:ball) for(int i=0;i<b;++i) for(int sign:{-1,1}) {
            Net w=v;
            w[i]+=sign;
            next.insert(w);
        }
        ball.swap(next);
    }
    std::set<int> image;
    for(const auto& v:ball) image.insert(trial.eval(v));
    const bool injective=image.size()==ball.size();
    Net start{};
    trial.visit(start,0,0,true);
    check(start==zero && trial.shortest==expected_min && injective==(trial.shortest>6));

    const auto dp=lattice(b);
    std::vector<Bin> residues(r);
    int words=0,legal=0,formal=0,zeros=0,doubled=0,absent=0;
    int wrong=0,uncorrected=0,mixed_misses=0;
    for(const auto& [v,bin]:trial.bins) {
        const int sum=trial.eval(v);
        const int f=count(dp[7],v);
        int predicted=f;
        if(sum==0) {
            zeros+=f;
            predicted=0;
        } else {
            for(int i=0;i<b;++i) for(int sign:{-1,1}) {
                if((r+2*sign*labels[i])%r!=sum) continue;
                Net prefix=v;
                prefix[i]-=sign;
                const int loss=count(dp[6],prefix);
                predicted-=loss;
                doubled+=loss;
                if(v[i]==0) absent+=loss;
            }
        }
        check(0<=bin.legal && bin.legal<=predicted && predicted<=f && f<=bin.raw);
        wrong+=predicted!=bin.legal;
        uncorrected+=sum!=0 && f!=bin.legal;
        mixed_misses+=sum!=0 && bin.raw>1 && bin.legal==0;
        residues[sum].raw+=bin.raw;
        residues[sum].legal+=bin.legal;
        words+=bin.raw;
        legal+=bin.legal;
        formal+=f;
    }
    int expected_words=1;
    for(int j=0;j<7;++j) expected_words*=2*b;
    check(words==expected_words && residues[0].legal==0);
    // Flipping the last sign preserves formal legality. It exchanges
    // the two final-step losses, even in the short-relation controls.
    check(zeros==doubled);
    check(injective==(wrong==0)); // the selected short-relation controls must fail
    if(injective) check(formal-zeros-doubled==legal);
    if(labels[0]==2 && labels[1]==5 && injective) {
        // Five 2s sum to twice 5. The final 5 cancels a preceding -5.
        const Net v{5,0,0,0},prefix{5,-1,0,0};
        check(count(dp[6],prefix)==2 && absent>=4);
        check(count(dp[7],v)-trial.bins.at(v).legal==2);
        check(zeros>0 && uncorrected>0);
    }
    if(b==3 && labels[2]==18) {
        const Net v{4,2,1,0}; // four 1s and two 7s already total 18
        check(count(dp[7],v)>trial.bins.at(v).legal && doubled>absent);
    }
    if(r==61) {
        const auto& trapped=trial.bins.at({6,-1,0,0});
        check(trapped.raw==7 && trapped.legal==0 && residues[2].legal>0);
    }
    int support=0,least=words,most=0;
    for(int t=1;t<r;++t) {
        const auto& bin=residues[t];
        check((bin.raw>=2)==(bin.legal>0));
        if(bin.legal>0) {
            ++support;
            least=std::min(least,bin.legal);
            most=std::max(most,bin.legal);
        }
    }
    // All supported residues have the same raw count capped at two.
    check(least>=2 && least<most);
    std::cout<<name<<','<<r<<','<<b<<','<<ball.size()<<','<<image.size()<<','
             <<trial.shortest<<','<<words<<','<<trial.bins.size()<<','<<formal<<','
             <<zeros<<','<<doubled<<','<<absent<<','<<legal<<','<<uncorrected<<','
             <<wrong<<','<<mixed_misses<<','<<support<<','<<least<<','<<most<<'\n';
}

int main() {
    std::cout<<"case,r,labels,ball,images,min_norm_capped8,words,vectors,formal_legal,"
                "zero_loss,double_loss,absent_letter_loss,legal,wrong_without_double,"
                "wrong_vectors,mixed_vector_misses,supported_residues,min_positive,max_legal\n";
    run("cancel",53,{2,5},7);
    run("visible",127,{1,7,18},7);
    run("separated",401,{1,7,49},8);
    run("four",2017,{2,5,37,257},7);
    run("short3",53,{1,2},3);
    run("short5",61,{1,4},5);
    run("short6",127,{1,7,35},6);
    run("four_short6",2017,{2,5,37,185},6);
}
