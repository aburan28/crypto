#include <gmpxx.h>
#include <array>
#include <iostream>
#include <cassert>
#ifdef NDEBUG
#error assertions required
#endif
using Q=mpq_class;
using Z=mpz_class;
struct Cell{int i,j;const char* digits;};
void checkLaws();
void anchors();
void singular();
int main(){
    checkLaws();
    // The ideal row price is tested independently of the cover.
    int tests=0;
    for(int j=0;j<=32;j++){
        Q lo(9,491),hi(13,487),a=lo+(hi-lo)*j/32;
        Q last=0;
        for(int k=0;k<=64;k++){
            Q D=Q(k)/64,b=hi*(lo+D)/(hi+D);
            assert(lo<=b&&b<=hi&&last<=b);
            last=b;
            assert(1-D+b*(1+D/hi)==1+lo);
            assert(1-D+(b-Q(1,1000000))*(1+D/hi)<1+lo);
            for(int l=0;l<=32;l++){
                Q d=-a+(D+a)*l/32;
                Q F=1-d,G=1+d/a;
                assert(F>=0&&G>=0&&F+a*G==1+a);
                assert(F+b*G>=1+lo);
                for(Q price:{Q(0),Q(b/2),b,Q((b+hi)/2),hi}){
                    Q sharp=std::min(Q(1+lo),Q(1-D+price*(1+D/hi)));
                    assert(F+price*G>=sharp);
                    assert(sharp==(price>=b?Q(1+lo):Q(1-D+price*(1+D/hi))));
                }
                if(d<=a){
                    assert(2*F+(lo+hi)*G>=2*(1+lo));
                    assert(1000000*F+22512*G>=1018329);
                }
                tests++;
            }
        }
    }
    std::cout<<tests<<" exact row tests and 353925 price inequalities passed\n";
    anchors();
    singular();
}

#include <map>
#include <random>
#include <algorithm>
using Step=std::array<int,3>;

// Generate actual symmetric tables with the prescribed positive
// marginals. The samples are for identities only, with no feasibility
// assumption. All horizontal and cross denominators are exact.
void checkLaws(){
    std::mt19937 rng(8464);
    Q c=Q(1998056000L)/1998055962L,delta=Q(19)/1000000000;
    for(int task=0;task<8;task++)for(int n=0;n<1024;n++){
        auto index=[&](int i){return i<4?(i^(task%4)):i;};
        auto step=[&](int i,int j){
            Step d{};
            for(int k=0;k<3;k++)d[k]=((index(j)>>k)&1)-((index(i)>>k)&1);
            return d;
        };
        Q U=Q(n==0?18000000000L:n==1?26000000000L:18000000000L+(long(rng())*2)%8000000001L)/1000000000000L;
        Q A=1-U,a=U/A;
        Q price(9,500),theta=1-price/a,residual(163,500);
        assert(theta>=0&&theta<=residual&&a<=Q(267,10000));
        Q p=Q(496+rng()%33)/1024,t=Q(992+rng()%33)/1024,w=Q(960+rng()%65)/1024;
        if(n>=256){
            p=Q(480+rng()%65)/1024;
            t=Q(960+rng()%65)/1024;
            w=Q(896+rng()%129)/1024;
        }
        if(n>=512){
            bool wide=n>=768;
            p=wide?Q(256+rng()%513)/1024:Q(448+rng()%129)/1024;
            t=wide?Q(640+rng()%385)/1024:Q(896+rng()%129)/1024;
            w=wide?Q(512+rng()%513)/1024:Q(832+rng()%193)/1024;
        }
        Q h[]={p,p*t*t,1-p,(1-p)*t*t*w*w};
        if(task>=4)std::swap(h[2],h[3]);
        Q S=h[0]+h[1]+h[2]+h[3];
        Q x[]={Q(24+rng()%5)/64,Q(22+rng()%3)/64,0};
        x[2]=1-x[0]-x[1];
        if(n>=256){
            // Convex combinations of the three larger triangle vertices.
            int i=rng()%65,j=rng()%(65-i),k=64-i-j;
            x[0]=Q(46*i+46*j+84*k)/8192;
            x[1]=Q(41*i+60*j+22*k)/8192;
            x[2]=Q(41*i+22*j+22*k)/8192;
            if(n>=512){
                int a=n>=768?26:40,b=n>=768?0:16;
                x[0]=Q(a*(i+j)+(128-2*b)*k)/8192;
                x[1]=Q((64-a/2)*i+(128-a-b)*j+b*k)/8192;
                x[2]=Q((64-a/2)*i+b*(j+k))/8192;
            }
            assert(x[0]+x[1]+x[2]==1 && x[1]>=x[2]);
        }
        for(auto v:h)assert(v>=Q(25,1024)&&v<=Q(3,4));
        Q norm=x[0]*x[0]+x[1]*x[1]+x[2]*x[2];
        Q m[7],q[7][7]{};
        for(int i=0;i<7;i++){
            if(i<4)m[i]=A*h[i]/S;
            else m[i]=U*x[i-4]*x[i-4]/norm;
            q[i][i]=m[i];
        }
        for(int i=0;i<7;i++)for(int j=0;j<i;j++){
            Q weight=n%3==0?Q(rng()%2)/12:Q(1+rng()%100)/1200;
            q[i][j]=q[j][i]=weight*std::min(m[i],m[j]);
            q[i][i]-=q[i][j];q[j][j]-=q[i][j];
        }
        std::map<Step,Q> mass,heavy,light;
        for(int i=0;i<7;i++)for(int j=0;j<7;j++){
            auto d=step(i,j);
            mass[d]+=q[i][j];
            if(i<4&&j<4)heavy[d]+=q[i][j];
            if(i>=4&&j>=4)light[d]+=q[i][j];
        }
        auto product=[&](int i,int j,int u,int v)->Q{
            assert(step(i,j)==step(u,v));
            if(!q[i][j]||!q[u][v])return 0;
            return q[i][j]*q[u][v]/mass.at(step(i,j));
        };
        Q F[7]{},G[7]{},expanded[7]{};
        for(int i=0;i<7;i++)for(int j=0;j<7;j++){
            if(!q[i][j])continue;
            auto d=step(i,j);
            if((i<4)==(j<4)){
                Q layer=i<4?A:U;
                F[i]+=q[i][j]*heavy[d]/(mass.at(d)*layer*A);
                G[i]+=q[i][j]*light[d]/(mass.at(d)*layer*U);
            }else if(i<4)G[i]+=q[i][j]/(A*U);
            else F[i]+=q[i][j]/(A*U);
        }
        for(int i=0;i<7;i++)for(int j=4;j<7;j++){
            Q layer=i<4?A:U;
            expanded[i]+=product(i,i,j,j)/(layer*U);
            if(i!=j)expanded[i]+=product(i,j,i,j)/(layer*U);
        }
        int links=0;
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)
            for(int u=4;u<7;u++)for(int v=u+1;v<7;v++){
                if(step(i,j)!=step(u,v))continue;
                Q term=(product(i,j,u,v)+product(i,u,j,v))/(A*U);
                expanded[i]+=term;expanded[j]+=term;links++;
                for(int side:{i,j}){
                    int other=i^j^side;
                    Q L=m[u]/U,R=m[v]/U;
                    for(Q weight:{Q(1),w}){
                        Q base=m[side]/(weight*weight);
                        Q actual=S*S*weight*weight*h[other]*L*R/h[side];
                        assert(actual*base<=S*h[other]*L*R);
                    }
                }
            }
        assert(links==5);
        for(int i=0;i<7;i++){
            Q r=m[i]/(i<4?A:U);
            assert(G[i]==expanded[i]);
            Q paid=F[i]+price*expanded[i];
            assert(paid==(1+price)*r-theta*(r-F[i]));
            if(i<4){
                Q scale=i==2+(task<4)?w:Q(1);
                Q loss=std::max(Q(0),Q(scale*(r-F[i])/r));
                assert(scale*paid>=r*(scale*(1+price)-residual*loss));
            }else if(r-F[i]<=a*r)assert(paid>=Q(10093,10000)*r);
            Q lo(9,491),hi(13,487);
            Q D=r==0?Q(0):std::max(Q(0),Q((r-F[i])/r));
            Q b=hi*(lo+D)/(hi+D);
            assert(F[i]+b*G[i]>=(1+lo)*r);
            if(r-F[i]<=a*r)assert(1000000*F[i]+22512*G[i]>=1018329*r);
            assert(A*F[i]+U*G[i]==r);
            assert(r-c*F[i]==a*(c*G[i]-r)-(1+a)*(c-1)*r);
            assert(r-c*F[i]<=a*c*G[i]-(a+delta)*r);
        }
    }
    std::cout<<"57344 exact row blends and 163840 link bounds passed\n";
}
Q ten(int n){
    Q x=1;
    while(n>0){x*=10;--n;}
    while(n<0){x/=10;++n;}
    return x;
}
Q sq(Q a){return a*a;}
// Compare loss and residual by rational contraction of the original table.
int label(int i,int j){
    int w=0;
    for(int k=0;k<3;k++) w=3*w+1+((j>>k)&1)-((i>>k)&1);
    return w;
}
void fixture(int seed){
    Q q[7][7],m[7],s[27],p[27],total=0,U=0;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        int a=((i+1)*(j+1)*17+seed*13)%53;
        if(i==j||a>seed%41)q[i][j]=a+1;
        if(i<4&&j<4)q[i][j]*=ten(1+seed%12);
        total+=q[i][j];
    }
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        q[i][j]/=total;
        int w=label(i,j);
        m[i]+=q[i][j];s[w]+=q[i][j];
        if(i<4&&j<4)p[w]+=q[i][j];
        if(i>=4)U+=q[i][j];
    }
    Q a=0,b=0;
    for(int w=1;w<27;w+=3)if(s[w]>0){
        a+=sq(p[w])/s[w];
        b+=sq(s[w]-p[w])/s[w];
    }
    assert(a-sq(1-U)==b-sq(U));
    Q cap=0, labels[27]{}, D=sq(U);
    for(int j=4;j<7;j++)D-=sq(m[j]);
    assert(D>=0);
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(q[i][j]!=0){
        int w=label(i,j);
        labels[w]+=sq(q[i][j])/(m[i]*m[j]*s[w]);
    }
    Q K=*std::max_element(labels,labels+27);
    for(int i=0;i<7;i++){
        Q row=0;
        for(int j=0;j<7;j++)if(q[i][j]!=0)
            row+=sq(q[i][j])/(m[i]*m[j]*s[label(i,j)]);
        cap=std::max(cap,row);
    }
    for(int i=0;i<7;i++){
        Q core=0,extra=0;
        for(int j=0;j<7;j++)if(q[i][j]!=0){
            int w=label(i,j);
            if((i<4)==(j<4)){
                core+=q[i][j]*p[w]/s[w];
                extra+=q[i][j]*(s[w]-p[w])/s[w];
            }else if(i<4)extra+=q[i][j];
            else core+=q[i][j];
        }
        assert(core+extra==m[i]);
        if(i<4){
            Q H=0,C=0;
            for(int j=0;j<7;j++){
                int w=label(i,j);
                if(j>=4){
                    assert(s[w]<=m[i]+U-m[j]);
                    C+=m[j]*s[w];
                }else if(s[w]>0){
                    Q z=sq(s[w]-p[w])/s[w];
                    assert(z<=K*(i==j?sq(U):Q(D/2)));
                    H+=m[j]*z;
                }
            }
            Q pair=0,edges=0,weighted=0,clipped=0,actual=0;
            Q contact[7][7]{},priced=0;
            Q shared[7]{},big[7]{},arrival[7]{},joint=0;
            for(int k=4;k<7;k++)for(int l=4;l<k;l++){
                Q term=m[k]*m[l];
                pair=std::max(pair,term);
                int count=0;
                for(int v=0;v<4;v++){
                    count+=label(v,k)==label(i,l);
                    count+=label(v,l)==label(i,k);
                }
                assert(count<=1);
                // Enumerate horizontal differences directly, independently
                // of the cover's five XOR links.
                int matched=0;
                for(int j=0;j<4;j++){
                    int d=label(i,j);
                    if(d==label(k,l)||d==label(l,k)){
                        edges+=term;
                        int head=d==label(k,l)?l:k, other=k^l^head;
                        Q value=K*m[j]*m[head]*U;
                        Q scaled=value*ten(32);
                        Z floor=scaled.get_num()/scaled.get_den(),root;
                        mpz_sqrt(root.get_mpz_t(),floor.get_mpz_t());
                        Q upper=Q(root+1)*ten(-16);
                        assert(sq(upper)>value && sq(upper-ten(-16))<=value);
                        assert(label(i,other)==label(j,head));
                        assert(sq(q[j][head])<=value);
                        actual+=m[other]*q[j][head];
                        clipped+=m[other]*std::min(m[head],upper);
                        // Reconstruct the entire label independently in physical coordinates.
                        Q P=0,A=m[j]*m[head];
                        for(int h=0;h<4;h++)for(int g=4;g<7;g++)
                            if(label(h,g)==label(j,head))P+=m[h]*m[g];
                        assert(sq(2*q[j][head]-K*A)<=sq(K)*A*P);
                        Q grid=A*P*ten(32);
                        Z n=grid.get_num()/grid.get_den();
                        mpz_sqrt(root.get_mpz_t(),n.get_mpz_t());
                        Q projection=K*(A+Q(root+1)*ten(-16))/2;
                        assert(q[j][head]<=projection);
                        contact[head][other]=std::min({m[head],upper,projection});
                        shared[head]+=m[other]*contact[head][other];
                        big[head]=std::max(big[head],m[other]);
                        arrival[head]+=q[j][head];
                        weighted+=m[j]*term;
                        matched++;
                    }
                }
                assert(count==matched);
            }
            for(int head=4;head<7;head++){
                assert(arrival[head]<=m[head]);
                Q best=shared[head];
                for(int cut=4;cut<7;cut++){
                    Q price=m[cut],cost=price*m[head];
                    for(int k=4;k<7;k++)if(m[k]>price)
                        cost+=(m[k]-price)*contact[head][k];
                    best=std::min(best,cost);
                }
                priced+=best;
                joint+=std::min(shared[head],Q(big[head]*m[head]));
            }
            assert(actual<=priced && priced<=joint && joint<=clipped);
            Q top=std::max({m[4],m[5],m[6]});
            assert(C<=top*extra+actual);
            assert(H<=K*(m[i]*U*top+weighted));
            assert(H<=K*(m[i]*U*top+pair));
            assert(C<=U*extra+edges);
            assert(C<=U*extra+actual && actual<=clipped && clipped<=edges);
            assert(H<=K*(m[i]*sq(U)+weighted));
            assert(C<=U*extra+D/2);
            assert(H<=K*(m[i]*sq(U)+pair));
            assert(4*pair+D<=3*sq(U)/2 && 4*pair+D<=3*D);
            // Use measured budgets to check the square completion
            // even for samples which do not pass at two.
            Q shift=cap*m[i]*U/2;
            if(extra>=shift)
                assert(sq(extra-shift)<=(2*top/U-1)*sq(shift)+m[i]*cap*(K*(m[i]*U*top+weighted)+joint));
            assert(sq(extra-shift)<=sq(shift)+m[i]*cap*(K*(m[i]*sq(U)+pair)+D/2));
            assert(sq(extra-shift)<=sq(shift)+m[i]*cap*(K*(m[i]*sq(U)+weighted)+joint));
            assert(sq(extra)<=m[i]*cap*(H+C));
            assert(sq(extra)<=sq(U)*m[i]*cap*(cap+1));
        }
        else assert(extra<=U*m[i]*cap);
    }
}
// Exact upper square roots of the two endpoint quadratics.
Q upperRoot(Q a){
    Q grid=a*ten(32);
    Z n=grid.get_num()/grid.get_den(),v;
    mpz_sqrt(v.get_mpz_t(),n.get_mpz_t());
    return Q(v+1)*ten(-16);
}
void anchors(){
    int checks=0;
    for(int i=8;i<=24;i++)for(int k=0;k<=48;k++){
        Q alpha=Q(i)/24,a=1-alpha,K=6*alpha-1,j=Q(k*k*k)/16;
        Q t=std::max(upperRoot(j),Q(upperRoot(K+j+sq(a))-a));
        assert(sq(t)>=j && sq(t)+2*a*t>=K+j);
        if(a>0)assert(sq(t)<K+j);
        for(int h=0;h<=64;h++){
            Q w=Q(h)/64;
            assert(sq(t)+2*a*w*t>=K*sq(w)+j);
            ++checks;
        }
    }
    std::cout<<checks<<" centered quadratic checks passed\n";
    for(int i=0;i<128;i++)fixture(i);
    Q u=Q(13,500), anchor=(28900*ten(-6)-u)/2;
    Q base=83839*ten(-10),loss=63700*ten(-6);
    assert(anchor==1450*ten(-6) && (1-u)/2>=Q(974,2000));
    // Compute the exact lower endpoint from the trial product itself.
    Q trial=8383900*ten(-12), b=28900*ten(-6)-u-trial;
    assert(0<b && b<28900*ten(-6)-u && b*(28900*ten(-6)-u)>trial);
    assert(trial==base && anchor>=1450*ten(-6));
    assert(sq(loss)>base);
    assert(5*sq(u/(1-u))<sq(Q(59700,1000000)) && u/(1-u)<Q(2669405,100000000));
    assert(1-u/(1-u)>Q(973305)/1000000);
    assert(6*sq(u)<sq(loss) && sq(loss)<sq(Q(23))*base);
    assert(u/(1-u)<26694045175L*ten(-12));
    assert(18329938900L*ten(-12)<Q(9,491));
    for(Q p:{Q(1,4),Q(3,4)})for(Q t:{Q(5,8),Q(1)})
        for(Q w:{Q(1,2),Q(1)}){
            Q n[]={p,p*sq(t),1-p,(1-p)*sq(t*w)};
            Q sum=n[0]+n[1]+n[2]+n[3];
            for(auto z:n)assert(z>Q(9,500)*sum && z<Q(13,20)*sum);
        }
    Q cap=sq(Q(21,32))+sq(Q(11,32));
    assert(sq(Q(13,64))>Q(3,40)*cap);
    assert(sq(Q(3,16))>Q(8,125)*cap);
    assert(sq(Q(13,64))>Q(1,25));
    assert(sq(u/(1-u))<712600000*ten(-12));
    std::cout<<"128 exact signed identities, projected contact and row losses and window bounds passed\n";
}

// Sum the actual eight corners, including zero, degenerate p,
// and losses just below and above the divided clipping threshold.
void singular(){
    int n=0,clipped=0;
    for(int i=0;i<=16;i++)for(int j=0;j<16;j++)for(int k=0;k<16;k++)
    for(int z:{0,4,5,6,8,15,16,17,24,30,31,32,48,65,66,67,96,128,156,157,158,159,160}){
        Q p=Q(i)/16,a=Q(j)/16,b=Q(k)/16,h=Q(1,16);
        Q t=a+h/3,w=b+h*2/5,L=Q(z)/16;
        Q ordinary=std::max(Q(0),Q(1-L));
        assert(ordinary>=0&&ordinary<=1-std::min(Q(1),L));
        Q d=std::min(Q(1),Q(L/w));
        Q S=1+sq(t)*(p+(1-p)*sq(w)),E=sq(h)/4;
        Q lhs=0,raw=0,extra=0,blend=0,rate(509,500),rem(163,500);
        for(int r=0;r<2;r++)for(int s=0;s<2;s++)for(int u=0;u<2;u++){
            Q weight=(r?p:Q(1-p))*(s?Q(1,3):Q(2,3))*(u?Q(2,5):Q(3,5));
            Q T=a+s*h,W=b+u*h;
            Q norm=1+sq(T)*(r+(1-r)*sq(W));
            Q gap=(b+h)*E*(r+(1-r)*(sq(b+h)+3*sq(T)));
            raw+=weight*norm;
            extra+=weight*W*norm;
            blend+=weight*(rate*(W*norm-gap)-rem*L*norm);
            lhs+=weight*((W-L)*norm-gap);
        }
        assert(extra>=w*S&&blend<=w*S*(rate-rem*d));
        assert(raw>=S&&raw<=2&&lhs<=w*S*(1-d));
        if(k>=4&&j>=4){
            Q f=std::max(Q(0),Q(1-L/b));
            assert(f>=0&&f*S<=S*(1-d));
            Q paid=std::max(Q(0),Q(rate-rem*L/b));
            assert(paid*S<=S*(rate-rem*d));
            if(!f)clipped++;
        }
        n++;
    }
    assert(clipped>0);
    std::cout<<n<<" exact singular boxes passed, "<<clipped<<" clipped divided factors\n";
}
