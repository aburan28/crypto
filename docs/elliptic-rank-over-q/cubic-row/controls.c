/* Enumerate subgroups directly. Compute H^1 by row reduction on the
   cocycle equations, without using a group classification. */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum { N = 48, D = 2*N };
typedef uint64_t Set;
typedef struct { int a,b,c,d; } Mat;
static Mat m[N];
static int mul[N][N], det[N], order[N];
static Set sub[256];
static int count;
static Set bit(int i) { return UINT64_C(1)<<i; }

static int apply(Mat g,int v) {
    int x=v%3,y=v/3;
    return (g.a*x+g.b*y)%3+3*((g.c*x+g.d*y)%3);
}
static int prod(int i,int j) {
    for(int k=0;k<N;k++)
        if(apply(m[k],1)==apply(m[i],apply(m[j],1)) &&
           apply(m[k],3)==apply(m[i],apply(m[j],3))) return k;
    assert(0); return -1;
}

static void groups(void) {
    int n=0,id=-1;
    for(int a=0;a<3;a++) for(int b=0;b<3;b++)
    for(int c=0;c<3;c++) for(int d=0;d<3;d++) {
        int e=(a*d-b*c+6)%3;
        if(!e) continue;
        if(a==1 && !b && !c && d==1) id=n;
        m[n]=(Mat){a,b,c,d}; det[n++]=e;
    }
    assert(n==N && id>=0);
    for(int i=0;i<N;++i) {
        for(int j=0;j<N;++j) mul[i][j]=prod(i,j);
        int h=id;
        do { h=mul[i][h]; ++order[i]; } while(h!=id);
    }
    sub[count++]=bit(id);
    for(int h=0;h<count;h++) for(int x=0;x<N;x++) {
        if(sub[h]&bit(x)) continue;
        Set s=sub[h]|bit(x),old;
        do {
            old=s;
            for(int i=0;i<N;i++) if(s&bit(i))
            for(int j=0;j<N;j++) if(s&bit(j)) s|=bit(mul[i][j]);
        } while(s!=old);
        int k=0;
        while(k<count && sub[k]!=s) k++;
        if(k==count) { assert(count<256); sub[count++]=s; }
    }
}
static int piv[D][D];
static int add(int *r) {
    for(int i=0;i<D;i++) {
        if(!r[i]) continue;
        if(!piv[i][i]) {
            int inv=r[i];
            for(int j=i;j<D;j++) piv[i][j]=(r[j]*inv)%3;
            return 1;
        }
        int f=3-r[i];
        for(int j=i;j<D;j++) r[j]=(r[j]+f*piv[i][j])%3;
    }
    return 0;
}
static int h1(Set s,int fixed) {
    memset(piv,0,sizeof piv);
    int vars=0,rk=0;
    for(int i=0;i<N;i++) if(s&bit(i)) {
        vars+=2;
        for(int j=0;j<N;j++) if(s&bit(j)) for(int t=0;t<2;t++) {
            int r[D]={0};
            r[2*mul[i][j]+t]+=1;
            r[2*i+t]+=2;
            r[2*j]+=3-(t?m[i].c:m[i].a);
            r[2*j+1]+=3-(t?m[i].d:m[i].b);
            for(int k=0;k<D;k++) r[k]%=3;
            rk+=add(r);
        }
    }
    return vars-rk-(2-fixed);
}
static void images(void) {
    int onto=0,switched=0,defects=0,blind=0,good=0;
    for(int h=0;h<count;h++) {
        Set s=sub[h];
        int surj=0,fix=0,cyclo=0,span=0;
        for(int v=1;v<=8;v++) {
            int invariant=1,chi=1,length=0;
            Set rows=0;
            for(int i=0;i<N;i++) if(s&bit(i)) {
                int w=apply(m[i],v);
                surj |= det[i]==2;
                invariant &= (w==v);
                chi &= w==apply((Mat){det[i],0,0,det[i]},v);
                int l=apply((Mat){m[i].a,m[i].c,m[i].b,m[i].d},v);
                if(!(rows&bit(l))) ++length;
                rows |= bit(l);
            }
            fix |= invariant; cyclo |= chi;
            int neg=apply((Mat){2,0,0,2},v);
            if(rows & ~(bit(v)|bit(neg))) { span++; assert(length<=8); }
        }
        if(!surj) continue;
        onto++;
        assert(span>0);
        if(span<8) blind++;
        int e=h1(s,fix);
        assert(e>=0);
        if(cyclo && !fix) { switched++; continue; }
        assert(e+cyclo<=fix);
        defects+=e;
        good++;
    }
    assert(switched && defects && blind && good);
    printf("%d subgroups, %d onto, %d switched, %d cocycle losses, %d with blind rows\n",
           count,onto,switched,defects,blind);
}
static void local(void) {
    int n=0,bad=0;
    for(int i=0;i<N;i++) if(order[i]==1 || order[i]==3) for(int v=0;v<=8;v++) {
        int w=apply(m[i],v),z=apply(m[i],w);
        assert(apply(m[i],z)==v);
        assert(!((v%3+w%3+z%3)%3) && !((v/3+w/3+z/3)%3));
        if((v%3+w%3)%3 || (v/3+w/3)%3) bad++;
        n++;
    }
    int line=0,dropped=0;
    for(int a=0;a<3;a++) for(int b=0;b<3;b++)
    for(int c=0;c<3;c++) for(int d=0;d<3;d++) {
        if(b==0 && c==a) { dropped++; if(d==a) line++; }
    }
    assert(line==3 && dropped==9 && bad);
    printf("%d cubic norm checks, %d square failures, %d versus %d local patterns\n",
           n,bad,line,dropped);
}
int main(void) { groups(); images(); local(); return 0; }
