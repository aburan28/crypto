#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include "ec_wiedemann_core.h"

static uint64_t P, A, B;

typedef struct { uint64_t key; uint32_t cnt; } Slot;
static Slot *tab; static size_t tabsz, mask;
static void tab_init(size_t want){ tabsz=1; while(tabsz<want) tabsz<<=1; mask=tabsz-1; tab=(Slot*)calloc(tabsz,sizeof(Slot)); }
static void tab_add(uint64_t x){ size_t i=(size_t)((x+1)*11400714819323198485ULL)&mask; while(tab[i].key && tab[i].key!=x+1) i=(i+1)&mask; if(!tab[i].key){tab[i].key=x+1;tab[i].cnt=1;} else tab[i].cnt++; }
static void tab_stats(uint64_t T, double *Eout, uint64_t *dist){
    double E=0; uint64_t d=0;
    for(size_t i=0;i<tabsz;i++) if(tab[i].key){ E += (double)tab[i].cnt*tab[i].cnt; d++; }
    *Eout=E; *dist=d;
}
static uint64_t pw(uint64_t x,uint64_t e){ uint64_t r=1; while(e){ if(e&1) r=(__uint128_t)r*x%P; x=(__uint128_t)x*x%P; e>>=1;} return r; }
static int lift(uint64_t x, ECPoint *out){ uint64_t rhs = ((__uint128_t)x*x%P*x%P + (__uint128_t)A*x%P + B)%P; uint64_t y; if(!mod_sqrt(rhs,P,&y)||y==0) return 0; if(y>P-y) y=P-y; out->x=x; out->y=y; out->inf=0; return 1; }

static int build(int kind, ECPoint *fb, int w, ECPoint G){
    int c=0; uint64_t x;
    if(kind==5){ for(int t=1;c<w;t++){ fb[c++]=ec_scalar_mul((uint64_t)t,G,A,P,NULL);} return c; }
    if(kind==12 || kind==13){ /* y-defined bases */
        for(uint64_t xx=1;c<w && xx<200000000ULL;xx++){
            ECPoint q; if(!lift(xx,&q)) continue;
            if(kind==12){ if(pw(q.y,(P-1)/2)!=1) continue; }   /* y is a QR */
            else { if(q.y%16) continue; }                       /* y = 0 mod 16 */
            fb[c++]=q;
        }
        return c;
    }
    if(kind==11){ /* x in multiplicative subgroup H of order 462 = 2*3*7*11 */
        uint64_t qs[7]={2,3,7,11,31,151,331}; uint64_t g=2;
        for(;g<1000;g++){ int ok=1; for(int i=0;i<7;i++) if(pw(g,(P-1)/qs[i])==1){ok=0;break;} if(ok) break; }
        uint64_t h=pw(g,(P-1)/462), v=1;
        for(int k=0;k<462;k++){ v=(__uint128_t)v*h%P; ECPoint q; if(lift(v,&q)){ int dup=0; for(int j=0;j<c;j++) if(fb[j].x==q.x){dup=1;break;} if(!dup&&c<w) fb[c++]=q; } }
        return c;
    }
    if(kind>=6){
        for(uint64_t t=1;c<w && t<1000000;t++){
            uint64_t ti=pw(t,P-2), cand;
            if(kind==6) cand=(t+ti)%P;                 /* x = t + 1/t */
            else if(kind==7) cand=(t+P-ti)%P;          /* x = t - 1/t */
            else if(kind==8) cand=((__uint128_t)t*t+t)%P; /* x = t^2 + t */
            else if(kind==9) cand=(__uint128_t)t*t%P*t%P; /* x = t^3 */
            else { uint64_t d=((__uint128_t)t*t+P-1)%P; if(!d) continue; cand=(__uint128_t)(((__uint128_t)t*t+1)%P)*pw(d,P-2)%P; }
            ECPoint q; if(!lift(cand,&q)) continue;
            int dup=0; for(int k=0;k<c;k++) if(fb[k].x==q.x){dup=1;break;} if(dup) continue;
            fb[c++]=q;
        }
        return c;
    }
    for(x= (kind==3? 1 : 1); c<w && x<200000000ULL; x++){
        uint64_t cand=x;
        if(kind==1){ /* QR x */ if(pw(x,(P-1)/2)!=1) continue; }
        if(kind==2){ /* x = t^2 */ uint64_t t=(uint64_t)sqrt((double)x); if(t*t!=x) continue; }
        if(kind==3){ /* interval [1000, ...) */ cand=1000+x-1; }
        if(kind==4){ /* x = 0 mod 16 */ if(x%16) continue; }
        ECPoint q; if(!lift(cand,&q)) continue;
        fb[c++]=q;
    }
    return c;
}

static int is_prime_u64(uint64_t n){ if(n<2) return 0; if(n%2==0) return n==2; for(uint64_t d=3; (__uint128_t)d*d<=n; d+=2) if(n%d==0) return 0; return 1; }

int main(int argc,char**argv){
    int w = argc>1? atoi(argv[1]) : 500;
    int bits = argc>2? atoi(argv[2]) : 31;
    P = (1ULL<<bits) - 1; while(!is_prime_u64(P)) P--;
    A = P-3; B = 1;
    ECPoint G; { int ok=0; for(uint64_t gx=1; gx<1000 && !ok; gx++) ok=lift(gx,&G); if(!ok){ printf("no G\n"); return 1; } }
    const char *names[]={"smallest-x","QR-x","square-x","interval-x","x=0mod16","anchor [t]G","x=t+1/t","x=t-1/t","x=t^2+t","x=t^3","x=(t^2+1)/(t^2-1)","x in H (ord 462)","y is QR","y=0mod16"};
    for(int kind=0; kind<14; kind++){
        ECPoint *fb=malloc(sizeof(ECPoint)*w);
        int c=build(kind,fb,w,G); if(c<w){ printf("%s: only %d points\n",names[kind],c); free(fb); continue; }
        tab_init((size_t)2*w*w+16);
        uint64_t T=0;
        for(int i=0;i<w;i++) for(int j=i+1;j<w;j++){
            ECPoint s=ec_add_single(fb[i],fb[j],A,P,NULL);
            ECPoint d=ec_add_single(fb[i],ec_neg(fb[j],P),A,P,NULL);
            if(!s.inf) { tab_add(s.x); T++; }
            if(!d.inf) { tab_add(d.x); T++; }
        }
        double E; uint64_t dist; tab_stats(T,&E,&dist);
        double E0 = (double)T*(double)T/(double)P + (double)T;
        printf("%-12s w=%d T=%llu distinct=%llu E=%.0f E/E0=%.3f\n", names[kind], w,
               (unsigned long long)T,(unsigned long long)dist,E,E/E0);
        free(fb); free(tab); tab=NULL;
    }
    return 0;
}
