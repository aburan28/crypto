//! L11 two-prime Weil-body verification. The largest prescribed field is 1153.
mod roots;
use roots::{column,sign,sturm,sturm_column};
type I = i64;
fn prime(n:I) -> bool { n>=2 && (2..=n.isqrt()).all(|j| n%j!=0) }
fn gcd(mut x:I,mut y:I)->I {
    while y!=0 { (x,y)=(y,x%y); }
    x.abs()
}
fn phi(n:I)->I { (1..=n).filter(|x| gcd(*x,n)==1).count() as I }
fn in_block(r:I,t:I,scale:I)->bool {
    r.min(t)>=scale && r.max(t)<2*scale
}
fn intersects(p:I,scale:I)->bool {
    // ((sqrt(p) +/- 1)^6) compared to the exact half-open block.
    let (x,y) = ((p+1).pow(3)+12*p*(p+1),6*(p+1).pow(2)+8*p);
    sign(x-scale,y,p)>=0 && sign(x-2*scale,-y,p)<0
}
fn nearest(p:I,delta:I)->I {
    let u = p*p+1;
    2*(delta-p*(p+1)/2+u-1).div_euclid(2*u)
}
fn allowed(p:I,a:I,b:I,c:I)->bool {
    a>0 && a%2==0 && b%2==0 && c%2!=0 && c%p!=0
}

struct Sieve { lo:I, flags: Vec<bool>, primes:Vec<I> }
impl Sieve {
    fn new(p:I)->Self {
        let center = p.pow(3)+1;
        let radius = (36*p).isqrt()*(p*p+1)+15*p*(p+1)+(400*p.pow(3)).isqrt();
        let lo = (center-radius).max(2);
        let hi = center+radius;
        let mut flags = vec![true;(hi-lo+1) as usize];
        let mut small = vec![true;hi.isqrt() as usize+1];
        for d in 2..small.len() {
            if !small[d] { continue; }
            for i in (d*d..small.len()).step_by(d) { small[i]=false; }
            let start = ((d*d) as I).max(lo+(-lo).rem_euclid(d as I))-lo;
            for i in (start as usize..flags.len()).step_by(d) { flags[i]=false; }
        }
        let primes = (lo..=hi).filter(|v| flags[(v-lo) as usize]).collect();
        Self { lo,flags,primes }
    }
    fn has(&self,v:I)->bool { self.flags[(v-self.lo) as usize] }
    fn range(&self,l:I,r:I)->&[I] {
        let i = self.primes.partition_point(|v| *v<l);
        let j = self.primes.partition_point(|v| *v<=r);
        &self.primes[i..j]
    }
}

#[derive(Default)]
struct Counts {
    lattice:I, raw:I, bad:I, in_window:I, same:I, pairs:Vec<(I,I)>
}
fn census(p:I)->Counts {
    assert!(prime(p) && (17..=1153).contains(&p));
    let s = Sieve::new(p);
    let (base,u,mid) = (p.pow(3)+1,p*p+1,p*(p+1)/2);
    let (q,cap) = (4*(p+1),p.pow(3).isqrt()/8);
    let h = 2*cap+1;
    let power = (p as i128).pow(5);
    let lo = base+((power-1).isqrt()/32) as I;
    let hi = base-1+((9*power).isqrt()/32) as I;
    assert_eq!(phi(q),4*phi(p+1));
    for i in 0..q {
        let v = (2*base-i).rem_euclid(q);
        assert_eq!(gcd(i,q)==1,gcd(v,q)==1);
        assert_eq!((2*base-v).rem_euclid(q),i);
    }
    let mut count = Counts::default();
    let (mut f,mut g) = (Vec::new(),Vec::new());
    for a in (2..=(36*p).isqrt()).step_by(2) {
        let start = (lo-base-u*a).max(mid-u+1);
        let end = (hi-base-u*a).min(mid+u);
        for b in (-15*p+1..=15*p).step_by(2) {
            let direct = column(p,a,b);
            let reverse = sturm_column(p,a,b);
            assert_eq!(direct,reverse,"p={p} a={a} b={b}");
            if p==17 {
                let limit = (400*p.pow(3)).isqrt();
                for c in -limit..=limit {
                    if c%2!=0 {
                        assert_eq!(direct.is_some_and(|(l,r)| l<=c && c<=r),sturm(p,a,b,c));
                    }
                }
            }
            let Some((l,r)) = direct else { continue; };
            for c in [l-2,l,r,r+2] {
                assert_eq!(sturm(p,a,b,c),l<=c && c<=r);
            }
            count.lattice+=(r-l)/2+1;
            let center = base+(p+1)*b;
            let (up,down) = (center+u*a,center-u*a);
            f.clear();
            g.clear();
            for c in (l..=r).step_by(2) {
                if s.has(up+c) && s.has(down-c) { f.push((up+c,down-c)); }
            }
            let (left,right) = reverse.unwrap();
            for &t in s.range(down-right,down-left).iter().rev() {
                let other = 2*center-t;
                if s.has(other) { g.push((other,t)); }
            }
            assert_eq!(f,g);
            for &(r,t) in &g {
                let c = (r-t)/2-u*a;
                assert!(sturm(p,a,b,c) && c%2!=0);
                assert_eq!((r+t-2*base).rem_euclid(q),0);
                assert_eq!((r+t-2*base)/(2*(p+1)),b);
                assert!(r>q && t>q);
                if count.raw%100003==0 { assert!(prime(r) && prime(t)); }
                count.raw+=1;
                if c%p==0 { count.bad+=1; continue; }
                assert!(allowed(p,a,b,c));
                count.pairs.push((r,t));
                if r>=lo && r<=hi && nearest(p,r-base)==a && 64*a*a<=p &&
                    8*b>= -5*p && 8*b<=13*p && c.abs()<=cap {
                    count.in_window+=1;
                    let x = r-base-u*a;
                    let y = t-base+u*a;
                    assert!(start<=x && x<=end);
                    let i = (x-start)/h;
                    if i<(end-start+1)/h && (y-start).div_euclid(h)==i { count.same+=1; }
                }
            }
        }
    }
    assert_eq!(count.raw-count.bad,count.pairs.len() as I);
    count
}

fn peak(v:&[I])->usize {
    let (mut best,mut k) = (0,0);
    for i in 0..v.len() {
        if v[k]!=v[i] { k=i; }
        best=best.max(i-k+1);
    }
    best
}
fn predicted(p:I)->f64 {
    (512.0/45.0)*(p.pow(3) as f64)*(p+1) as f64/
        (36.0*phi(p+1) as f64*(p as f64).ln().powi(2))
}
fn field(p:I,old:Option<(I,I)>) {
    let mut c = census(p);
    if let Some(prior) = old { assert_eq!((c.in_window,c.same),prior); }
    let full = c.pairs.len();
    c.pairs.sort_unstable();
    let unique = 1+c.pairs.windows(2).filter(|w| w[0]!=w[1]).count();
    assert!(full>0);
    if p>400 { assert_eq!(full,unique); }
    let plus = peak(&c.pairs.iter().map(|v| v.0).collect::<Vec<_>>());
    let mut minus:Vec<_> = c.pairs.iter().map(|v| v.1).collect();
    minus.sort_unstable();
    let minus = peak(&minus);
    let lattice = (512.0/45.0)*(p.pow(3) as f64)/8.0;
    println!("p={p} lattice={} lattice_ratio={:.6} raw={} bad={} kept={full} distinct={unique}",
        c.lattice,c.lattice as f64/lattice,c.raw,c.bad);
    println!("  plus_peak={plus} minus_peak={minus} L8={} same={} prediction={:.3} ratio={:.6}",
        c.in_window,c.same,predicted(p),full as f64/predicted(p));
}
fn block(scale:I) {
    let (mut fields,mut central,mut loss) = (0,0,0);
    let mut by_region = [0;3];
    let mut mean = 0.0;
    // scale^(1/3) is an integer in this protocol.
    let root = 1_i64 << (scale.trailing_zeros()/3);
    assert_eq!(root.pow(3),scale);
    for p in root/2..=2*root {
        if !prime(p) || !intersects(p,scale) { continue; }
        fields+=1;
        let c = census(p);
        let valid = c.pairs.iter().filter(|&&(r,t)| in_block(r,t,scale)).count();
        let cube = p.pow(3);
        let i = if 5*scale<=4*cube && 4*cube<=7*scale { 0 }
            else if cube>=scale && cube<2*scale { 1 } else { 2 };
        by_region[i]+=valid;
        if i<2 {
            central+=1;
            mean+=predicted(p);
            loss+=c.pairs.len()-valid;
        }
    }
    let full:usize = by_region.iter().sum();
    let [inner,edge,outside] = by_region;
    println!("R={scale} fields={fields} central={central} inner={inner} edge={edge} outside={outside} loss={loss} full={full}");
    println!("  central_prediction={mean:.3} ratio={:.6}",full as f64/mean);
}
fn coeff(x:I,y:I,z:I)->[I;3] {
    let a = -x-y-z;
    [a,3+x*y+x*z+y*z,2*a-x*y*z]
}
fn controls() {
    assert!(in_block(8,15,8) && !in_block(16,8,8) && !in_block(9,7,8));
    assert!(!allowed(17,0,2,1) && !allowed(17,2,2,17) && !allowed(17,2,1,1));
    assert!(!allowed(17,2,2,2) && !allowed(17,1,2,1));
    let tie = 17*18/2+3*(17*17+1);
    assert_eq!(nearest(17,tie),2);
    assert_eq!(nearest(17,tie+1),4);
    for p in [17,43,101] {
        assert!(sturm(p,0,3*p-1,0));
        assert!(!sturm(p,0,3*p,0)); // triple zero
        assert!(!sturm(p,0,-p,0)); // two endpoints
        assert!(!sturm(p,0,-p-1,0)); // three real roots, two exterior
        // The residual-order matrix maps unit increments to its columns.
        let order = |b:I,c:I| [(p+1)*b+c,(p+1)*b-c];
        let [u,v] = order(1,0);
        let [w,z] = order(0,1);
        assert_eq!((u*z-v*w).abs(),2*(p+1));
        let q = 4*(p+1);
        for x in 0..q {
            for y in 0..q {
                let coef = (x+y)%(2*(p+1))==0 && ((x+y)/(2*(p+1)))%2==0 &&
                    (x-y).rem_euclid(4)==2;
                assert_eq!(coef,x%2!=0 && y%2!=0 && (x+y)%q==0);
            }
        }
    }
    // Midpoint grid on [-2,2]. Sixth differences recover the leading term.
    let mut sums = vec![];
    for n in 1..=9 {
        let mut sum = 0;
        let mut half = 0;
        for x in 0..n {
            for y in x+1..n {
                for z in y+1..n {
                    let base = coeff(x,y,z);
                    let diff = |v:[I;3]| [v[0]-base[0],v[1]-base[1],v[2]-base[2]];
                    let [a,b,c] = diff(coeff(x+1,y,z));
                    let [d,e,f] = diff(coeff(x,y+1,z));
                    let [g,h,i] = diff(coeff(x,y,z+1));
                    let jac = (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)).abs();
                    assert_eq!(jac,(y-x)*(z-x)*(z-y));
                    sum+=jac;
                    if 2*(x+y+z)<3*(n-1) { half+=jac; }
                }
            }
        }
        if n%2==0 { assert_eq!(2*half,sum); }
        sums.push(sum);
    }
    for _ in 0..6 { sums=sums.windows(2).map(|v| v[1]-v[0]).collect(); }
    assert_eq!(sums,vec![4,4,4]);
    assert_eq!(4_i64.pow(6)*sums[0]*45,512*2*720);
    println!("controls=ok sixth_differences={sums:?} volume=512/45");
}
fn main() {
    controls();
    for p in [17,43,101] { field(p,None); }
    field(257,Some((2,0)));
    field(521,Some((4359,2127)));
    field(1153,Some((42374,21094)));
    for k in [18,21,24] { block(1<<k); }
}
