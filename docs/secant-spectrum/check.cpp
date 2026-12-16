#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using V=array<long long,4>;
using Space=vector<V>;
int rankOf(Space a){
    int r=0;
    for(int i=0;i<4;++i){
        int h=r;
        while(h<int(a.size()) && !a[h][i]) ++h;
        if(h==int(a.size())) continue;
        swap(a[r],a[h]);
        for(int j=r+1;j<int(a.size());++j){
            long long d=a[j][i];
            for(int l=i;l<4;++l) a[j][l]=a[j][l]*a[r][i]-a[r][l]*d;
        }
        ++r;
    }
    return r;
}
Space join(Space a,const Space &b){a.insert(a.end(),b.begin(),b.end());return a;}
bool inside(const Space &x,const Space &y){return rankOf(join(x,y))==int(y.size());}
int meet(const Space &x,const Space &y){return int(x.size()+y.size())-rankOf(join(x,y));}
#include <cmath>
#include <complex>
#include <iomanip>
using C=complex<long double>;
long double sq(long double x){return x*x;}
int main(){
    Space pts;
    for(int i=1;i<16;++i) pts.push_back({i&1,(i>>1)&1,(i>>2)&1,(i>>3)&1});
    vector<Space> lines;
    for(auto x:pts) for(auto y:pts) if(x<y){
        Space l{x,y};
        if(none_of(lines.begin(),lines.end(),[&](auto &a){return inside(l,a);})) lines.push_back(l);
    }
    cout<<fixed<<setprecision(8)<<"N events listed mean ordered_energy symmetric_energy\n";
    for(int n:{17,31,61,101}){
        int q=n-1;
        vector<int> log(n,-1),power(q);
        for(int g=2;g<n;++g){
            int a=1;
            for(int i=0;i<q;++i){power[i]=a;log[a]=i;a=(a*g)%n;}
            if(count(power.begin(),power.end(),1)==1) break;
        }
        auto chi=[&](int j,int s)->C{
            if(!s) return {};
            return polar(1.L,2*acos(-1.L)*((j*log[s])%q)/q);
        };
        vector<Space> U;
        for(int i=0;i<n;++i){
            if(i%3==0) U.push_back(lines[(i*i+7*i+8)%lines.size()]);
            else U.push_back({pts[(i*i+3*i+1)%pts.size()]});
        }
        vector<long double> F(n),coeff(q);
        int listed=0,events=0;
        for(int x=0;x<n;x+=3){
            auto &A=U[x];
            vector<int> valid(n),proj(n),orig(n);
            for(int s=1;s<n;++s){
                auto &Y=U[(x+s)%n];
                if(Y.size()!=1 || inside(Y,A)) continue;
                valid[s]=1;proj[s]=orig[s]=s;
                for(int a=1;a<s;++a) if(valid[a]){
                    auto &Z=U[(x+a)%n];
                    if(Y==Z) orig[s]=min(orig[s],a);
                    if(rankOf(join(join(A,Y),Z))==3) proj[s]=min(proj[s],a);
                }
            }
            for(int r=1;r<n;++r) for(int s=1;s<n;++s){
                int a=(r*s)%n;
                if(!valid[s] || !valid[a]) continue;
                auto &Y=U[(x+s)%n],&Z=U[(x+a)%n];
                bool hit=Y!=Z && meet(A,join(Y,Z))==1;
                assert(int(hit)==(proj[s]==proj[a])-(orig[s]==orig[a]));
                if(hit){
                    F[r]+=1.L/(n*q);
                    ++events;listed+=inside({A[0]},join(Y,Z));
                }
            }
            for(int j=0;j<q;++j){
                vector<C> p(n),o(n);
                for(int s=1;s<n;++s) if(valid[s]){
                    p[proj[s]]+=chi(j,s);o[orig[s]]+=chi(j,s);
                }
                for(int i=1;i<n;++i) coeff[j]+=(norm(p[i])-norm(o[i]))/(n*q*q);
            }
        }
        assert(F[1]==0 && events>0);
        long double mu=coeff[0]*q/(q-1);
        vector<long double> h(n);
        for(int r=2;r<n;++r) h[r]=F[r]-mu;
        for(int j=1;j<q;++j) coeff[j]+=mu/q;
        long double energy=0,direct=0,sym=0,cross=0;
        for(int j=1;j<q;++j){
            energy+=sq(coeff[j]);
            C actual{};
            for(int r=1;r<n;++r) actual+=h[r]*conj(chi(j,r))/C(q);
            assert(abs(actual-C(coeff[j]))<1e-12L);
            for(int l=1;l<q;++l){
                C J{};
                for(int r=2;r<n;++r) J+=chi(j,r)*conj(chi(l,n+1-r));
                assert(abs(J)<=sqrtl(n)+1e-10L);
                cross+=coeff[j]*coeff[l]*J.real()/q;
            }
        }
        for(int r=2;r<n;++r){
            int inv=power[(q-log[r])%q];
            direct+=sq(h[r])/q;
            sym+=sq(h[r]+h[n+1-r]+h[n+1-inv])/q;
        }
        assert(abs(energy-direct)<1e-12L);
        assert(abs(sym-3*energy-6*cross)<1e-12L);
        cout<<n<<" "<<events<<" "<<listed<<" "<<mu<<" "<<energy<<" "<<sym<<"\n";
    }
}
