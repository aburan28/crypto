// One rectangle. Reuse the field coefficients, never the accumulated cuts.
#define main integral_program
#include "integral.cpp"
#undef main

using Predicate=std::function<bool(int,int,int)>;
struct Grid { Predicate x,y,u,v; };

// a,d horizontal, b,c vertical. Optionally reconnect the diagonal ends
// along the two rows, which is the single message (s,i,sigma)=(0,0,{}).
int direct(const Grid& g,int q,bool reroute) {
    int n=0;
    for(int a=0;a<q;++a) for(int b=0;b<q;++b)
    for(int c=0;c<q;++c) for(int d=0;d<q;++d)
    for(int x=0;x<q;++x) for(int y=0;y<q;++y)
        n+=g.x(a,b,x) && g.y(a,c,reroute?x:y) && g.u(d,b,y) && g.v(d,c,reroute?y:x);
    return n;
}

struct Message {
    bool column,remove;
    std::vector<Z> left,right;
};

std::vector<Message> messages(int h,int q) {
    auto basis=partitions(h);
    check(static_cast<int>(basis.size())>=q);
    basis.resize(q);
    Fields f(h);
    int max_g=0;
    const auto a=dual(basis,f,max_g);
    std::vector<std::vector<Part>> by_weight;
    for(int j=0;j<=4*h;++j) by_weight.push_back(partitions(j));
    std::vector<Message> result;
    for(int s=-2*h;s<=2*h;++s) {
        // Choose once for the entire coefficient, with row breaking ties.
        auto size=[&](int start) {
            size_t n=0;
            for(int t=start;t<=start+2*h;++t) if(t>=0) n+=by_weight[t].size();
            return n;
        };
        const bool col=size(-s)<size(s);
        const auto before=result.size();
        for(int i=0;i<=2*h;++i) {
            const int t=col?2*h-s-i:s+i;
            if(t<0) continue;
            for(const auto& sigma:by_weight[t]) {
                Message m{col,s==0 && i==0 && sigma.empty(),{},{}};
                for(int j=0;j<q;++j) for(const Part& input:basis) {
                    // Left indices (x,y) or (x,u). Right (v,u) or (v,y).
                    const Part& src=col?sigma:input;
                    const Part& dst=col?input:sigma;
                    Z left=0;
                    for(const auto& [p,c]:a[j]) if(c!=0)
                        left+=c*bin(wt(p)+h,i)*value(f.field(p,src,2*h),dst);
                    if(i%2) left=-left;
                    m.left.push_back(left);
                    m.right.push_back(value(f.field(basis[j],dst,2*h),src));
                }
                result.push_back(std::move(m));
            }
        }
        check(result.size()-before==std::min(size(s),size(-s)));
    }
    return result;
}

Z reduce(const Z& x,int mod) {
    return mod?Z(mpz_fdiv_ui(x.get_mpz_t(),mod)):x;
}

// For each message fix both shared straight edges l,r. Sum each line
// independently over its internal straight edge j and two diagonal ends.
Z contract(const Grid& g,int q,const Message& m,int mod) {
    Z total=0;
    for(int l=0;l<q;++l) for(int r=0;r<q;++r) {
        Z left=0,right=0;
        for(int j=0;j<q;++j) for(int x=0;x<q;++x) for(int y=0;y<q;++y) {
            const bool use_l=m.column ? g.x(l,j,x) && g.u(r,j,y)
                                      : g.x(j,l,x) && g.y(j,r,y);
            const bool use_r=m.column ? g.v(r,j,x) && g.y(l,j,y)
                                      : g.v(j,r,x) && g.u(j,l,y);
            if(use_l) left=reduce(left+m.left[x*q+y],mod);
            if(use_r) right=reduce(right+m.right[x*q+y],mod);
        }
        total=reduce(total+left*right,mod);
    }
    return total;
}

void run(int bits,int h) {
    const int q=1<<bits;
    const auto msg=messages(h,q);
    const auto cols=std::count_if(msg.begin(),msg.end(),[](const Message& m){return m.column;});
    check(cols>0 && static_cast<size_t>(cols)<msg.size());
    check(std::count_if(msg.begin(),msg.end(),[](const Message& m){return m.remove;})==1);
    auto test_grid=[&](const char* name,const Grid& g,int expected,int deleted) {
        const int n=direct(g,q,false),other=direct(g,q,true);
        if(expected<0) check(0<n && n<q*q*q*q*q*q && n!=other);
        else check(n==expected);
        Z full,missing;
        int neg=0;
        std::cout<<bits<<','<<h<<','<<name<<','<<msg.size()-cols<<','<<cols<<','<<n;
        for(int mod:{0,2,4,257}) {
            Z total=0,partial=0;
            for(const auto& m:msg) {
                const Z term=contract(g,q,m,mod);
                if(!mod && term<0) ++neg;
                total=reduce(total+term,mod);
                if(!m.remove) partial=reduce(partial+term,mod);
            }
            check(total==reduce(n,mod));
            check(partial==reduce(n-other,mod));
            if(!mod) {
                full=total;
                missing=partial;
                if(expected>=0) check(missing==deleted);
            } else check(partial==reduce(missing,mod));
            std::cout<<','<<total;
        }
        if(expected==0 && deleted==-1) check(neg>0 && reduce(missing,2)!=reduce(full,2));
        std::cout<<','<<neg<<','<<other<<','<<missing<<','<<reduce(missing,2)<<'\n';
    };
    auto any=[](int,int,int){return true;};
    auto pin=[](int h0,int v0,int e0) {
        return [=](int a,int b,int x){return a==h0 && b==v0 && x==e0;};
    };
    const int r=q-1;
    test_grid("open",{any,any,any,any},q*q*q*q*q*q,0);
    test_grid("mixed",{
        [](int a,int b,int x){return x<=(a^b);},
        [=](int a,int c,int y){return y!=(a+c+1)%q;},
        [](int d,int b,int u){return u>=(d^b);},
        [](int d,int c,int v){return v+d+c>0 && (v+d+c)%2==0;}
    },-1,0);
    test_grid("equal",{pin(0,r,r),pin(0,0,r),pin(r,r,r),pin(r,0,r)},1,0);
    test_grid("split",{pin(0,r,0),pin(0,0,r),pin(r,r,r),pin(r,0,0)},1,1);
    test_grid("miss",{pin(0,r,0),pin(0,0,0),pin(r,r,r),pin(r,0,r)},0,-1);
    test_grid("straight_conflict",{pin(0,r,0),pin(r,0,r),any,any},0,0);
}

int main() {
    std::cout<<"bits,h,case,row_messages,column_messages,direct,factored,mod2,mod4,mod257,"
                "negative_messages,rerouted,deleted_exact,deleted_mod2\n";
    run(1,2);
    run(2,4);
}
