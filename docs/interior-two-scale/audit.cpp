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
// #8280, check.txt, coordinates 0 through 19, floors at 10^25.
Cell cells[]={
{0,0,"933639631098235465723829"},
{0,1,"835126178775361590858879"},
{0,2,"771901601971499459637950"},
{0,4,"951656204780665043668038"},
{1,1,"839010323506927632464020"},
{1,2,"18923865510096717778053"},
{1,3,"824403757773658813020922"},
{1,4,"334559591593408808971768"},
{1,5,"431552722822013178998526"},
{2,2,"780742414698925385120986"},
{2,3,"826231272410884807052843"},
{2,6,"862878249237645914775774"},
{3,3,"893434277812908739993863"},
{3,6,"482330787452631609592912"},
{4,4,"1092864844706623031759338"},
{4,5,"910154249199596622349517"},
{4,6,"1416792083295626442685279"},
{5,5,"174089478427439341734934"},
{5,6,"70038899655634573228073"},
{6,6,"876097656677857793972964"},
};
void checkLaws();
void anchors();
void singular();
int main(){
    Z unit("10000000000000000000000000");
    Z lo[7]{},hi[7]{};
    // X rows count only X. Light rows count reverse cross cells and Z.
    for(auto c:cells)for(int i=0;i<7;i++){
        if(c.i!=i&&c.j!=i)continue;
        if(i<4&&c.j>=4)continue;
        lo[i]+=Z(c.digits);
        hi[i]+=Z(c.digits)+1;
    }
    const long ref[]={25440693,25174641,23977992,25406674,47060270,37081377,15858354};
    for(int i=0;i<7;i++){
        int v=i<4?(i^3):i;
        int j=(v&4)|((v&1)<<1)|((v&2)>>1);
        Q r=Q(ref[i])/100000000;
        if(i<4){
            assert(r*98660/100000-Q(1)/1000000000000L>Q(23,100));
            assert(r*101760/100000+Q(1)/1000000000000L<Q(13,50));
        }
        assert(r*(i<4?98660:98001)/100000-Q(i<4?1548:1)/1000000>Q(98)*hi[j]/(100*unit));
        assert(r*(i<4?101760:101999)/100000+Q(i<4?524:1)/1000000<Q(102)*lo[j]/(100*unit));
    }
    std::cout<<"seven exact chart conversions verified\n";
    checkLaws();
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
        Q U=Q(n==0?1000000000:n==1?2000000000:1000000000+rng()%1000000001)/1000000000000L;
        Q A=1-U,a=U/A;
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
                int a=n>=768?26:40,b=n>=768?10:16;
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
            }
        assert(links==5);
        for(int i=0;i<7;i++){
            Q r=m[i]/(i<4?A:U);
            assert(G[i]==expanded[i]);
            assert(A*F[i]+U*G[i]==r);
            assert(r-c*F[i]==a*(c*G[i]-r)-(1+a)*(c-1)*r);
            assert(r-c*F[i]<=a*c*G[i]-(a+delta)*r);
        }
    }
    std::cout<<"57344 exact positive-scale row identities passed\n";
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
            Q pair=0,edges=0,weighted=0;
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
                        weighted+=m[j]*term;
                        matched++;
                    }
                }
                assert(count==matched);
            }
            assert(C<=U*extra+edges);
            assert(H<=K*(m[i]*sq(U)+weighted));
            assert(C<=U*extra+D/2);
            assert(H<=K*(m[i]*sq(U)+pair));
            assert(4*pair+D<=3*sq(U)/2 && 4*pair+D<=3*D);
            // Use measured budgets to check the square completion
            // even for samples which do not pass at two.
            Q shift=cap*m[i]*U/2;
            assert(sq(extra-shift)<=sq(shift)+m[i]*cap*(K*(m[i]*sq(U)+pair)+D/2));
            assert(sq(extra-shift)<=sq(shift)+m[i]*cap*(K*(m[i]*sq(U)+weighted)+edges));
            assert(sq(extra)<=m[i]*cap*(H+C));
            assert(sq(extra)<=sq(U)*m[i]*cap*(cap+1));
        }
        else assert(extra<=U*m[i]*cap);
    }
}
void anchors(){
    for(int i=0;i<128;i++)fixture(i);
    Q u=Q(1,500), anchor=(2500*ten(-6)-u)/2;
    Q base=249*ten(-9),loss=4900*ten(-6);
    assert(anchor==250*ten(-6) && (1-u)/2>=Q(499,1000));
    // Compute the exact lower endpoint from the trial product itself.
    Q trial=249000*ten(-12), b=2500*ten(-6)-u-trial;
    assert(0<b && b<2500*ten(-6)-u && b*(2500*ten(-6)-u)>trial);
    assert(trial==base && anchor>=250*ten(-6));
    assert(sq(loss)>base);
    assert(5*sq(u/(1-u))<sq(Q(2241,500000)) && u/(1-u)<Q(200401,100000000));
    assert(1-u/(1-u)>Q(997995)/1000000);
    assert(6*sq(u)<sq(loss) && sq(loss)<sq(Q(10))*base);
    assert(u/(1-u)<2004008017*ten(-12));
    assert(u/(1-2*u)*77/100+ten(-12)<1548*ten(-6));
    assert(u/(1-2*u)*26/100+ten(-12)<524*ten(-6));
    assert(3*sq(Q(1,25))*48*u<500*ten(-6));
    assert(Q(998)/1000*99/100*sq(Q(3,4))/2>Q(1,4));
    for(Q p:{Q(1,4),Q(3,4)})for(Q t:{Q(5,8),Q(1)})
        for(Q w:{Q(1,2),Q(1)}){
            Q n[]={p,p*sq(t),1-p,(1-p)*sq(t*w)};
            Q sum=n[0]+n[1]+n[2]+n[3];
            for(auto z:n)assert(z>Q(9,500)*sum && z<Q(13,20)*sum);
        }
    Q cap=sq(Q(21,32))+sq(Q(11,32));
    assert(sq(Q(13,64))>Q(3,40)*cap);
    assert(sq(Q(3,16))>Q(8,125)*cap);
    assert(sq(Q(5,64))>Q(11,1000)*cap);
    assert(sq(u/(1-u))<4016049*ten(-12));
    std::cout<<"128 exact signed identities, directional row losses and window bounds passed\n";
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
        Q lhs=0,raw=0;
        for(int r=0;r<2;r++)for(int s=0;s<2;s++)for(int u=0;u<2;u++){
            Q weight=(r?p:Q(1-p))*(s?Q(1,3):Q(2,3))*(u?Q(2,5):Q(3,5));
            Q T=a+s*h,W=b+u*h;
            Q norm=1+sq(T)*(r+(1-r)*sq(W));
            Q gap=(b+h)*E*(r+(1-r)*(sq(b+h)+3*sq(T)));
            raw+=weight*norm;
            lhs+=weight*((W-L)*norm-gap);
        }
        assert(raw>=S&&raw<=2&&lhs<=w*S*(1-d));
        if(k>=4&&j>=4){
            Q f=std::max(Q(0),Q(1-L/b));
            assert(f>=0&&f*S<=S*(1-d));
            if(!f)clipped++;
        }
        n++;
    }
    assert(clipped>0);
    std::cout<<n<<" exact singular boxes passed, "<<clipped<<" clipped divided factors\n";
}
