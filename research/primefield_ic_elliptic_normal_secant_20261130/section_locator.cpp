#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {

constexpr const char *kProtocol = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-SECTION-004";
constexpr const char *kMasterHex =
    "cdc27cba94a574af70eeaf4effdb2dab1efccf9eef907db1159fd7806bbf85cc";

struct Sha256 {
  std::array<std::uint32_t, 8> h{0x6a09e667U, 0xbb67ae85U, 0x3c6ef372U,
                                 0xa54ff53aU, 0x510e527fU, 0x9b05688cU,
                                 0x1f83d9abU, 0x5be0cd19U};
  std::array<std::uint8_t, 64> buf{};
  std::uint64_t bits = 0;
  std::size_t used = 0;

  static std::uint32_t rotr(std::uint32_t x, unsigned n) {
    return (x >> n) | (x << (32U - n));
  }
  void block(const std::uint8_t *p) {
    static constexpr std::array<std::uint32_t, 64> k{
        0x428a2f98U,0x71374491U,0xb5c0fbcfU,0xe9b5dba5U,0x3956c25bU,0x59f111f1U,0x923f82a4U,0xab1c5ed5U,
        0xd807aa98U,0x12835b01U,0x243185beU,0x550c7dc3U,0x72be5d74U,0x80deb1feU,0x9bdc06a7U,0xc19bf174U,
        0xe49b69c1U,0xefbe4786U,0x0fc19dc6U,0x240ca1ccU,0x2de92c6fU,0x4a7484aaU,0x5cb0a9dcU,0x76f988daU,
        0x983e5152U,0xa831c66dU,0xb00327c8U,0xbf597fc7U,0xc6e00bf3U,0xd5a79147U,0x06ca6351U,0x14292967U,
        0x27b70a85U,0x2e1b2138U,0x4d2c6dfcU,0x53380d13U,0x650a7354U,0x766a0abbU,0x81c2c92eU,0x92722c85U,
        0xa2bfe8a1U,0xa81a664bU,0xc24b8b70U,0xc76c51a3U,0xd192e819U,0xd6990624U,0xf40e3585U,0x106aa070U,
        0x19a4c116U,0x1e376c08U,0x2748774cU,0x34b0bcb5U,0x391c0cb3U,0x4ed8aa4aU,0x5b9cca4fU,0x682e6ff3U,
        0x748f82eeU,0x78a5636fU,0x84c87814U,0x8cc70208U,0x90befffaU,0xa4506cebU,0xbef9a3f7U,0xc67178f2U};
    std::array<std::uint32_t, 64> w{};
    for (std::size_t i = 0; i < 16; ++i) {
      w[i] = (static_cast<std::uint32_t>(p[4*i]) << 24) |
             (static_cast<std::uint32_t>(p[4*i+1]) << 16) |
             (static_cast<std::uint32_t>(p[4*i+2]) << 8) |
             static_cast<std::uint32_t>(p[4*i+3]);
    }
    for (std::size_t i = 16; i < 64; ++i) {
      const auto s0 = rotr(w[i-15],7) ^ rotr(w[i-15],18) ^ (w[i-15] >> 3);
      const auto s1 = rotr(w[i-2],17) ^ rotr(w[i-2],19) ^ (w[i-2] >> 10);
      w[i] = w[i-16] + s0 + w[i-7] + s1;
    }
    auto a=h[0], b=h[1], c=h[2], d=h[3], e=h[4], f=h[5], g=h[6], z=h[7];
    for (std::size_t i=0;i<64;++i) {
      const auto s1=rotr(e,6)^rotr(e,11)^rotr(e,25);
      const auto ch=(e&f)^((~e)&g);
      const auto t1=z+s1+ch+k[i]+w[i];
      const auto s0=rotr(a,2)^rotr(a,13)^rotr(a,22);
      const auto maj=(a&b)^(a&c)^(b&c);
      const auto t2=s0+maj;
      z=g; g=f; f=e; e=d+t1; d=c; c=b; b=a; a=t1+t2;
    }
    h[0]+=a; h[1]+=b; h[2]+=c; h[3]+=d; h[4]+=e; h[5]+=f; h[6]+=g; h[7]+=z;
  }
  void update(const void *data, std::size_t n) {
    const auto *p=static_cast<const std::uint8_t*>(data);
    bits += static_cast<std::uint64_t>(n)*8U;
    while (n) {
      const auto take=std::min(n,64-used);
      std::memcpy(buf.data()+used,p,take); used+=take; p+=take; n-=take;
      if (used==64) { block(buf.data()); used=0; }
    }
  }
  void update(const std::string &s) { update(s.data(),s.size()); }
  std::array<std::uint8_t,32> finish() {
    const auto total=bits;
    const std::uint8_t one=0x80; update(&one,1);
    const std::uint8_t zero=0;
    while (used!=56) update(&zero,1);
    std::array<std::uint8_t,8> len{};
    for (int i=0;i<8;++i) len[7-i]=static_cast<std::uint8_t>(total>>(8*i));
    update(len.data(),len.size());
    std::array<std::uint8_t,32> out{};
    for (std::size_t i=0;i<8;++i) for (int j=0;j<4;++j)
      out[4*i+j]=static_cast<std::uint8_t>(h[i]>>(24-8*j));
    return out;
  }
};

std::string hex_digest(const std::string &s) {
  Sha256 q; q.update(s); const auto d=q.finish();
  std::ostringstream o; o<<std::hex<<std::setfill('0');
  for (auto b:d) o<<std::setw(2)<<static_cast<unsigned>(b);
  return o.str();
}

std::array<std::uint8_t,32> unhex32(const std::string &s) {
  if (s.size()!=64) throw std::runtime_error("bad hex length");
  std::array<std::uint8_t,32> out{};
  auto val=[](char c)->int { if(c>='0'&&c<='9')return c-'0'; if(c>='a'&&c<='f')return c-'a'+10; throw std::runtime_error("bad hex"); };
  for(std::size_t i=0;i<32;++i) out[i]=static_cast<std::uint8_t>((val(s[2*i])<<4)|val(s[2*i+1]));
  return out;
}

void append_u64_be(std::string &s,std::uint64_t x) {
  for(int i=7;i>=0;--i) s.push_back(static_cast<char>((x>>(8*i))&255U));
}

std::uint64_t child_seed(const std::string &domain,int p,int n,const std::string &arm) {
  std::string key=domain; key.push_back('\0');
  const auto master=unhex32(kMasterHex);
  key.append(reinterpret_cast<const char*>(master.data()),master.size());
  append_u64_be(key,static_cast<std::uint64_t>(p));
  append_u64_be(key,static_cast<std::uint64_t>(n));
  key+=arm;
  Sha256 q; q.update(key); const auto d=q.finish();
  std::uint64_t x=0; for(int i=0;i<8;++i) x=(x<<8)|d[i]; return x;
}

struct SplitMix64 {
  std::uint64_t x;
  std::uint64_t next() {
    std::uint64_t z=(x+=0x9e3779b97f4a7c15ULL);
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
  }
};

struct Ops {
  std::uint64_t add=0,mul=0,inv=0,poly_mul=0,poly_reduce=0,group_add=0,sections=0,rows=0;
};

struct Field {
  int p;
  static int norm(long long x,int p) { x%=p; if(x<0)x+=p; return static_cast<int>(x); }
  int add(int a,int b,Ops *o=nullptr) const { if(o)++o->add; return norm(static_cast<long long>(a)+b,p); }
  int sub(int a,int b,Ops *o=nullptr) const { if(o)++o->add; return norm(static_cast<long long>(a)-b,p); }
  int mul(int a,int b,Ops *o=nullptr) const { if(o)++o->mul; return norm(static_cast<long long>(a)*b,p); }
  int pow(int a,std::uint64_t e,Ops *o=nullptr) const { int r=1; while(e){if(e&1)r=mul(r,a,o);e>>=1;if(e)a=mul(a,a,o);}return r; }
  int inv(int a,Ops *o=nullptr) const { if(a==0)throw std::runtime_error("zero inverse"); if(o)++o->inv; return pow(a,p-2,o); }
};

struct Point {
  bool inf=false;
  int x=0,y=0;
  friend bool operator==(const Point&a,const Point&b){return a.inf==b.inf&&(a.inf||(a.x==b.x&&a.y==b.y));}
  friend bool operator<(const Point&a,const Point&b){return std::tie(a.inf,a.x,a.y)<std::tie(b.inf,b.x,b.y);}
};

struct Curve {
  Field f; int a,b;
  int rhs(int x,Ops *o=nullptr) const { return f.add(f.add(f.mul(f.mul(x,x,o),x,o),f.mul(a,x,o),o),b,o); }
  bool on(const Point &p) const { return p.inf || f.mul(p.y,p.y)==rhs(p.x); }
  Point neg(Point p) const { if(!p.inf)p.y=f.sub(0,p.y); return p; }
  Point add(Point p,Point q,Ops *o=nullptr) const {
    if(o)++o->group_add;
    if(p.inf)return q;
    if(q.inf)return p;
    if(p.x==q.x && f.add(p.y,q.y,o)==0)return Point{true,0,0};
    int slope=0;
    if(p==q) {
      if(p.y==0)return Point{true,0,0};
      slope=f.mul(f.add(f.mul(3,f.mul(p.x,p.x,o),o),a,o),f.inv(f.mul(2,p.y,o),o),o);
    } else slope=f.mul(f.sub(q.y,p.y,o),f.inv(f.sub(q.x,p.x,o),o),o);
    const int xr=f.sub(f.sub(f.mul(slope,slope,o),p.x,o),q.x,o);
    const int yr=f.sub(f.mul(slope,f.sub(p.x,xr,o),o),p.y,o);
    return Point{false,xr,yr};
  }
};

int sqrt_small(const Curve &e,int v) {
  for(int y=0;y<e.f.p;++y) if(e.f.mul(y,y)==v)return y;
  return -1;
}

std::vector<int> roots_of_unity(const Field &f,int n) {
  std::vector<int> xs; for(int x=1;x<f.p;++x) if(f.pow(x,n)==1)xs.push_back(x); return xs;
}

std::vector<Point> factor_base(const Curve &e,int n,std::vector<int> *valid_x=nullptr) {
  std::vector<Point> out;
  for(int x:roots_of_unity(e.f,n)) {
    const int y=sqrt_small(e,e.rhs(x)); if(y<0)continue;
    if(valid_x)valid_x->push_back(x);
    out.push_back(Point{false,x,y}); if(y!=0)out.push_back(Point{false,x,e.f.sub(0,y)});
  }
  std::sort(out.begin(),out.end()); return out;
}

Point sum_points(const Curve &e,const std::vector<Point> &v,const std::vector<int> &ids,Ops *o=nullptr) {
  Point s{true,0,0}; for(int i:ids)s=e.add(s,v.at(static_cast<std::size_t>(i)),o); return s;
}

struct Target { Point r; std::vector<int> planted; std::uint64_t seed=0; };

Target make_target(const Curve &e,int n,const std::string &arm,const std::vector<Point> &base) {
  const auto seed=child_seed("elliptic-normal-section/target/v1",e.f.p,n,arm);
  SplitMix64 rng{seed};
  if(arm=="fresh") {
    for(std::uint64_t tries=0;tries<1000000;++tries) {
      const int x=static_cast<int>(rng.next()%static_cast<std::uint64_t>(e.f.p));
      if(x!=0 && e.f.pow(x,n)==1)continue;
      int y=sqrt_small(e,e.rhs(x)); if(y<0)continue;
      if(y!=0 && (rng.next()&1U))y=e.f.sub(0,y);
      return Target{Point{false,x,y},{},seed};
    }
  } else {
    for(std::uint64_t tries=0;tries<1000000;++tries) {
      std::vector<int> ids; std::set<int> xs;
      while(ids.size()<4) {
        const int id=static_cast<int>(rng.next()%base.size());
        if(xs.insert(base[static_cast<std::size_t>(id)].x).second)ids.push_back(id);
      }
      const Point r=sum_points(e,base,ids);
      if(r.inf || (r.x!=0 && e.f.pow(r.x,n)==1))continue;
      std::sort(ids.begin(),ids.end()); return Target{r,ids,seed};
    }
  }
  throw std::runtime_error("target derivation exhausted");
}

using V4=std::array<int,4>;
using M4=std::array<V4,4>;

V4 canonical(V4 c,const Field &f) {
  for(int x:c) if(x!=0) { const int z=f.inv(x); for(int &v:c)v=f.mul(v,z); return c; }
  throw std::runtime_error("zero projective vector");
}

template<class Fn> void enumerate_p3(const Field &f,Fn fn) {
  for(int a=0;a<f.p;++a)for(int b=0;b<f.p;++b)for(int c=0;c<f.p;++c)fn(V4{1,a,b,c});
  for(int b=0;b<f.p;++b)for(int c=0;c<f.p;++c)fn(V4{0,1,b,c});
  for(int c=0;c<f.p;++c)fn(V4{0,0,1,c});
  fn(V4{0,0,0,1});
}

std::uint64_t p3_count(int p) { return static_cast<std::uint64_t>(p)*p*p+static_cast<std::uint64_t>(p)*p+p+1; }

int det4(M4 m,const Field &f) {
  int det=1;
  for(int col=0;col<4;++col) {
    int piv=col; while(piv<4&&m[piv][col]==0)++piv; if(piv==4)return 0;
    if(piv!=col){std::swap(m[piv],m[col]);det=f.sub(0,det);}
    det=f.mul(det,m[col][col]); const int z=f.inv(m[col][col]);
    for(int j=col;j<4;++j)m[col][j]=f.mul(m[col][j],z);
    for(int i=col+1;i<4;++i){const int q=m[i][col];for(int j=col;j<4;++j)m[i][j]=f.sub(m[i][j],f.mul(q,m[col][j]));}
  }
  return det;
}

M4 basis_change(const Field &f,int n,const std::string &arm) {
  SplitMix64 rng{child_seed("elliptic-normal-section/basis/v1",f.p,n,arm)};
  for(;;) { M4 m{}; for(auto &r:m)for(int &x:r)x=static_cast<int>(rng.next()%f.p); if(det4(m,f)!=0)return m; }
}

V4 matvec(const M4&m,const V4&c,const Field&f,Ops*o=nullptr) {
  V4 r{}; for(int i=0;i<4;++i)for(int j=0;j<4;++j)r[i]=f.add(r[i],f.mul(m[i][j],c[j],o),o); return r;
}

std::array<int,6> norm_poly(const Curve&e,const Point&r,const V4&c,Ops&o) {
  const auto &f=e.f; const int rr=f.mul(r.x,r.x,&o);
  const int a0=f.add(f.sub(f.sub(f.mul(r.y,c[2],&o),f.mul(c[0],r.x,&o),&o),f.mul(c[1],rr,&o),&o),f.mul(c[3],f.mul(r.x,r.y,&o),&o),&o);
  const std::array<int,3>A{a0,c[0],c[1]}; const std::array<int,2>B{c[2],c[3]};
  std::array<int,6> h{};
  for(int i=0;i<3;++i)for(int j=0;j<3;++j){h[i+j]=f.add(h[i+j],f.mul(A[i],A[j],&o),&o);++o.poly_mul;}
  std::array<int,3> bb{};
  for(int i=0;i<2;++i)for(int j=0;j<2;++j){bb[i+j]=f.add(bb[i+j],f.mul(B[i],B[j],&o),&o);++o.poly_mul;}
  const std::array<int,4> curve{e.b,e.a,0,1};
  for(int i=0;i<3;++i)for(int j=0;j<4;++j){h[i+j]=f.sub(h[i+j],f.mul(bb[i],curve[j],&o),&o);++o.poly_mul;}
  return h;
}

bool quotient4(const Curve&e,const Point&r,const std::array<int,6>&h,std::array<int,5>&q,Ops&o) {
  const auto &f=e.f;
  q[4]=h[5];
  for(int k=3;k>=0;--k)q[k]=f.add(h[k+1],f.mul(r.x,q[k+1],&o),&o);
  const int rem=f.add(h[0],f.mul(r.x,q[0],&o),&o);
  if(rem!=0)throw std::runtime_error("target factor missing");
  if(q[4]==0)return false;
  const int z=f.inv(q[4],&o);
  for(int&x:q)x=f.mul(x,z,&o);
  return true;
}

using P4=std::array<int,4>;

P4 poly_mul_mod(const P4&a,const P4&b,const std::array<int,5>&q,const Field&f,Ops&o) {
  std::array<int,7> t{};
  for(int i=0;i<4;++i)for(int j=0;j<4;++j){t[i+j]=f.add(t[i+j],f.mul(a[i],b[j],&o),&o);++o.poly_mul;}
  for(int d=6;d>=4;--d){const int v=t[d];if(v)for(int j=0;j<4;++j)t[d-4+j]=f.sub(t[d-4+j],f.mul(v,q[j],&o),&o);++o.poly_reduce;}
  return P4{t[0],t[1],t[2],t[3]};
}

bool divides_xn_minus_one(const std::array<int,5>&q,int n,const Field&f,Ops&o) {
  P4 acc{1,0,0,0},x{0,1,0,0}; int e=n;
  while(e){if(e&1)acc=poly_mul_mod(acc,x,q,f,o);e>>=1;if(e)x=poly_mul_mod(x,x,q,f,o);}
  return acc==P4{1,0,0,0};
}

int eval_poly(const std::array<int,5>&q,int x,const Field&f,Ops*o=nullptr) {
  int v=0; for(int i=4;i>=0;--i)v=f.add(f.mul(v,x,o),q[i],o); return v;
}

struct Solution {
  std::array<int,4> ids{}; V4 coeff{}; std::array<int,5> quartic{};
};

std::string witness_key(std::array<int,4> ids) {
  std::sort(ids.begin(),ids.end()); std::ostringstream s; for(int x:ids)s<<x<<','; return s.str();
}

std::string solution_hash(const std::vector<Solution>&v) {
  std::vector<std::string> rows; for(const auto&s:v)rows.push_back(witness_key(s.ids)); std::sort(rows.begin(),rows.end()); rows.erase(std::unique(rows.begin(),rows.end()),rows.end());
  std::string all; for(const auto&r:rows)all+=r+"\n"; return hex_digest(all);
}

std::vector<Solution> quotient_solve(const Curve&e,int n,const Point&r,const std::vector<Point>&base,const M4*change,Ops&o) {
  std::map<std::string,Solution> found;
  enumerate_p3(e.f,[&](V4 c0){
    ++o.sections; V4 c=change?matvec(*change,c0,e.f,&o):c0; c=canonical(c,e.f);
    const auto h=norm_poly(e,r,c,o); std::array<int,5>q{}; if(!quotient4(e,r,h,q,o))return; if(!divides_xn_minus_one(q,n,e.f,o))return;
    std::vector<int> ids; std::set<int> xs;
    for(int i=0;i<static_cast<int>(base.size());++i){const auto&p=base[static_cast<std::size_t>(i)];if(eval_poly(q,p.x,e.f)==0){
      const int A0=e.f.add(e.f.sub(e.f.sub(e.f.mul(r.y,c[2]),e.f.mul(c[0],r.x)),e.f.mul(c[1],e.f.mul(r.x,r.x))),e.f.mul(c[3],e.f.mul(r.x,r.y)));
      const int av=e.f.add(e.f.add(A0,e.f.mul(c[0],p.x)),e.f.mul(c[1],e.f.mul(p.x,p.x)));
      const int bv=e.f.add(c[2],e.f.mul(c[3],p.x)); if(bv==0)continue;
      const int y=e.f.mul(e.f.sub(0,av),e.f.inv(bv)); if(y==p.y){ids.push_back(i);xs.insert(p.x);}
    }}
    if(ids.size()!=4||xs.size()!=4)return;
    if(!(sum_points(e,base,ids)==r))return;
    std::sort(ids.begin(),ids.end()); Solution s; for(int i=0;i<4;++i)s.ids[i]=ids[i];s.coeff=c;s.quartic=q;found[witness_key(s.ids)]=s;
  });
  std::vector<Solution> out; for(auto &kv:found)out.push_back(kv.second); return out;
}

std::vector<Solution> scan_solve(const Curve&e,const Point&r,const std::vector<Point>&base,Ops&o) {
  std::map<std::string,Solution> found;
  std::vector<V4> rows; rows.reserve(base.size());
  const int rr=e.f.mul(r.x,r.x);
  for(const auto&p:base)rows.push_back(V4{e.f.sub(p.x,r.x),e.f.sub(e.f.mul(p.x,p.x),rr),e.f.add(p.y,r.y),e.f.add(e.f.mul(p.x,p.y),e.f.mul(r.x,r.y))});
  enumerate_p3(e.f,[&](V4 c){++o.sections;std::vector<int>ids;for(int i=0;i<static_cast<int>(rows.size());++i){int z=0;for(int j=0;j<4;++j)z=e.f.add(z,e.f.mul(rows[i][j],c[j],&o),&o);++o.rows;if(z==0)ids.push_back(i);}if(ids.size()!=4)return;std::set<int>xs;for(int i:ids)xs.insert(base[i].x);if(xs.size()!=4||!(sum_points(e,base,ids)==r))return;std::sort(ids.begin(),ids.end());Solution s;for(int i=0;i<4;++i)s.ids[i]=ids[i];s.coeff=c;found[witness_key(s.ids)]=s;});
  std::vector<Solution>out;for(auto&kv:found)out.push_back(kv.second);return out;
}

std::vector<Solution> generic_2plus2(const Curve&e,const Point&r,const std::vector<Point>&base,Ops&o) {
  using Pair=std::pair<int,int>; std::map<Point,std::vector<Pair>> tab;
  for(int i=0;i<static_cast<int>(base.size());++i)for(int j=i+1;j<static_cast<int>(base.size());++j)if(base[i].x!=base[j].x)tab[e.add(base[i],base[j],&o)].push_back({i,j});
  std::map<std::string,Solution> found;
  for(const auto&kv:tab){const Point need=e.add(r,e.neg(kv.first),&o);auto it=tab.find(need);if(it==tab.end())continue;for(auto [i,j]:kv.second)for(auto[k,l]:it->second){std::set<int>xs{base[i].x,base[j].x,base[k].x,base[l].x};if(xs.size()!=4)continue;std::array<int,4>ids{i,j,k,l};std::sort(ids.begin(),ids.end());Solution s;s.ids=ids;found[witness_key(ids)]=s;}}
  std::vector<Solution>out;for(auto&kv:found)out.push_back(kv.second);return out;
}

struct RandomResult { std::uint64_t count=0; bool planted=false; std::string hash; Ops ops; std::uint64_t seed=0; V4 planted_c{}; };

RandomResult random_linear(const Field&f,int n,const std::string&arm,std::size_t row_count) {
  RandomResult z; z.seed=child_seed("elliptic-normal-section/random-linear/v1",f.p,n,arm); SplitMix64 rng{z.seed};
  std::vector<V4>rows; rows.reserve(row_count); V4 star{1,0,0,0};
  if(arm=="planted") { for(int&x:star)x=static_cast<int>(rng.next()%f.p); if(star==V4{0,0,0,0})star[0]=1; star=canonical(star,f); int piv=0;while(star[piv]==0)++piv;
    while(rows.size()<4){V4 r{};for(int&x:r)x=static_cast<int>(rng.next()%f.p);int dot=0;for(int j=0;j<4;++j)if(j!=piv)dot=f.add(dot,f.mul(r[j],star[j]));r[piv]=f.mul(f.sub(0,dot),f.inv(star[piv]));if(r!=V4{0,0,0,0})rows.push_back(r);} }
  while(rows.size()<row_count){V4 r{};for(int&x:r)x=static_cast<int>(rng.next()%f.p);if(r==V4{0,0,0,0})continue;if(arm=="planted"){int dot=0;for(int j=0;j<4;++j)dot=f.add(dot,f.mul(r[j],star[j]));if(dot==0)continue;}rows.push_back(r);}
  std::vector<std::string>sol;
  enumerate_p3(f,[&](V4 c){++z.ops.sections;std::vector<int>ids;for(int i=0;i<static_cast<int>(rows.size());++i){int dot=0;for(int j=0;j<4;++j)dot=f.add(dot,f.mul(rows[i][j],c[j],&z.ops),&z.ops);++z.ops.rows;if(dot==0)ids.push_back(i);}if(ids.size()==4){++z.count;std::ostringstream s;for(int i:ids)s<<i<<',';sol.push_back(s.str());if(arm=="planted"&&canonical(c,f)==star)z.planted=true;}});
  std::sort(sol.begin(),sol.end());std::string all;for(auto&s:sol)all+=s+"\n";z.hash=hex_digest(all);z.planted_c=star;return z;
}

std::string ops_json(const Ops&o){std::ostringstream s;s<<"{\"add\":"<<o.add<<",\"mul\":"<<o.mul<<",\"inv\":"<<o.inv<<",\"poly_mul\":"<<o.poly_mul<<",\"poly_reduce\":"<<o.poly_reduce<<",\"group_add\":"<<o.group_add<<",\"sections\":"<<o.sections<<",\"rows\":"<<o.rows<<"}";return s.str();}
std::string v4_json(const V4&v){std::ostringstream s;s<<'['<<v[0]<<','<<v[1]<<','<<v[2]<<','<<v[3]<<']';return s.str();}

struct Fixture { int p,a,b; };

std::tuple<int,int,std::array<int,2>> select_fixture(int p) {
  std::tuple<int,int,int,int,int,int> best{-1,-1,0,0,0,0};
  for(int a=1;a<p;++a)for(int b=1;b<p;++b){Field f{p};if(f.add(f.mul(4,f.mul(f.mul(a,a),a)),f.mul(27,f.mul(b,b)))==0)continue;Curve e{f,a,b};std::array<int,2>c{};for(int k=0;k<2;++k){const int n=k?10:5;std::vector<int>x;factor_base(e,n,&x);c[k]=static_cast<int>(x.size());}auto score=std::make_tuple(std::min(c[0],4)+std::min(c[1],6),c[0]+c[1],-a,-b,c[0],c[1]);if(score>best)best=score;}
  return {-std::get<2>(best),-std::get<3>(best),{std::get<4>(best),std::get<5>(best)}};
}

std::string certs_json(const std::vector<Solution>&v) {
  std::ostringstream s;s<<'[';for(std::size_t i=0;i<v.size();++i){if(i)s<<',';s<<"{\"ids\":["<<v[i].ids[0]<<','<<v[i].ids[1]<<','<<v[i].ids[2]<<','<<v[i].ids[3]<<"],\"coeff\":"<<v4_json(v[i].coeff)<<",\"quartic\":[";for(int j=0;j<5;++j){if(j)s<<',';s<<v[i].quartic[j];}s<<"]}";}s<<']';return s.str();
}

} // namespace

int main(int argc,char**argv) {
  try {
    if(argc==2&&std::string(argv[1])=="--selftest") {
      if(hex_digest("abc")!="ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")throw std::runtime_error("sha selftest");
      for(int p:{31,61,101}){auto [a,b,c]=select_fixture(p);(void)a;(void)b;if(c[0]<4||c[1]<6)throw std::runtime_error("fixture selftest");}
      std::cout<<"elliptic-normal section locator selftest: pass\n";return 0;
    }
    if(argc!=1)throw std::runtime_error("usage: section_locator [--selftest]");
    const std::array<Fixture,3> fixtures{{{31,5,10},{61,6,29},{101,8,15}}};
    std::ostringstream cells; bool first=true; bool all_equal=true,all_random_planted=true,all_full=true,advance=true;
    for(const auto&fx:fixtures){auto [sa,sb,counts]=select_fixture(fx.p);if(sa!=fx.a||sb!=fx.b)throw std::runtime_error("fixture selection mismatch");(void)counts;Curve e{Field{fx.p},fx.a,fx.b};
      for(int n:{5,10}){std::vector<int>valid_x;const auto base=factor_base(e,n,&valid_x);for(const std::string &arm:{std::string("fresh"),std::string("planted")}){
        const auto target=make_target(e,n,arm,base);Ops qops,sops,xops,gops;const auto qsol=quotient_solve(e,n,target.r,base,nullptr,qops);const auto ssol=scan_solve(e,target.r,base,sops);const auto change=basis_change(e.f,n,arm);const auto xsol=quotient_solve(e,n,target.r,base,&change,xops);const auto gsol=generic_2plus2(e,target.r,base,gops);const auto rnd=random_linear(e.f,n,arm,base.size());
        const auto qh=solution_hash(qsol),sh=solution_hash(ssol),xh=solution_hash(xsol),gh=solution_hash(gsol);const bool equal=qh==sh&&qh==xh&&qh==gh;all_equal=all_equal&&equal;all_random_planted=all_random_planted&&(arm!="planted"||rnd.planted);all_full=all_full&&qops.sections==p3_count(fx.p)&&sops.sections==p3_count(fx.p)&&xops.sections==p3_count(fx.p);if(n==10)advance=advance&&(qops.mul<sops.mul);
        if(!first)cells<<',';
        first=false;
        cells<<"{\"p\":"<<fx.p<<",\"a\":"<<fx.a<<",\"b\":"<<fx.b<<",\"n\":"<<n<<",\"arm\":\""<<arm<<"\",\"target\":["<<target.r.x<<','<<target.r.y<<"],\"target_seed\":"<<target.seed<<",\"planted_ids\":[";for(std::size_t i=0;i<target.planted.size();++i){if(i)cells<<',';cells<<target.planted[i];}cells<<"],\"base_points\":"<<base.size()<<",\"base_x\":"<<valid_x.size()<<",\"projective_sections\":"<<p3_count(fx.p)<<",\"candidate_count\":"<<qsol.size()<<",\"candidate_hash\":\""<<qh<<"\",\"scan_count\":"<<ssol.size()<<",\"scan_hash\":\""<<sh<<"\",\"basis_count\":"<<xsol.size()<<",\"basis_hash\":\""<<xh<<"\",\"generic_count\":"<<gsol.size()<<",\"generic_hash\":\""<<gh<<"\",\"random_count\":"<<rnd.count<<",\"random_hash\":\""<<rnd.hash<<"\",\"random_planted_recovered\":"<<(rnd.planted?"true":"false")<<",\"random_seed\":"<<rnd.seed<<",\"random_planted_coeff\":"<<v4_json(rnd.planted_c)<<",\"candidate_ops\":"<<ops_json(qops)<<",\"scan_ops\":"<<ops_json(sops)<<",\"basis_ops\":"<<ops_json(xops)<<",\"generic_ops\":"<<ops_json(gops)<<",\"random_ops\":"<<ops_json(rnd.ops)<<",\"certificates\":"<<certs_json(qsol)<<'}';
      }}
    }
    if(!all_equal||!all_random_planted||!all_full)throw std::runtime_error("frozen correctness gate failed");
    const std::string decision=advance?"QUOTIENT_SECTION_ADVANCE+SECTION_ENUMERATION_STOP":"SECTION_ENUMERATION_STOP";
    std::cout<<"{\"schema\":\"primefield-ic-elliptic-normal-section/v1\",\"protocol_id\":\""<<kProtocol<<"\",\"master_seed\":\""<<kMasterHex<<"\",\"cells\":["<<cells.str()<<"],\"all_witness_sets_equal\":true,\"all_random_plants_recovered\":true,\"all_projective_spaces_complete\":true,\"decision\":\""<<decision<<"\"}\n";
  } catch(const std::exception&e) { std::cerr<<"section locator error: "<<e.what()<<'\n'; return 1; }
}
