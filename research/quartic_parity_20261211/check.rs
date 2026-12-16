//! Frozen L12 census, using the L11 column predicates.
mod powers;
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


#[derive(Default,Clone,Copy)]
struct Counts { raw:I, bad:I, zero:I, cube:I, seventh:I, checked:I }
impl Counts {
    fn kept(&self)->I { self.raw-self.bad }
    fn simple(&self)->I { self.kept()-self.cube-self.seventh }
}
fn census(p:I,scale:I,result:&mut [Counts;4]) {
    assert!(prime(p) && (17..=1153).contains(&p));
    let s = Sieve::new(p);
    let (base,u,q) = (p.pow(3)+1,p*p+1,4*(p+1));
    assert_eq!(phi(q),4*phi(p+1));
    for j in 0..=1 {
        let sum = 2*base+2*j*(p+1);
        for i in 0..q {
            let v = (sum-i).rem_euclid(q);
            assert_eq!(gcd(i,q)==1,gcd(v,q)==1);
            assert_eq!((sum-v).rem_euclid(q),i);
        }
    }
    let exceptions = powers::seventh(p);
    let (mut f,mut g) = (Vec::new(),Vec::new());
    for a in 0..=(36*p).isqrt() {
        for b in -15*p..=15*p {
            let idx = (2*(a%2)+b.rem_euclid(2)) as usize;
            let count = &mut result[idx];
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
                assert_eq!((r+t-2*base).rem_euclid(q),2*(p+1)*b.rem_euclid(2));
                assert_eq!((r+t-2*base)/(2*(p+1)),b);
                assert!(r>q && t>q);
                if a==0 && c<0 { continue; }
                if scale!=0 && !in_block(r,t,scale) { continue; }
                count.raw+=1;
                if c%p==0 { count.bad+=1; continue; }
                let d3 = a==0 && b==0;
                let d7 = exceptions.contains(&(a,b,c));
                assert!(!(d3 && d7));
                count.zero+=I::from(a==0);
                count.cube+=I::from(d3);
                count.seventh+=I::from(d7);
                let sample = count.kept()%100003==1;
                if p<=101 || d3 || d7 || sample {
                    assert_eq!(powers::drops(p,a,b,c),(d3,d7),"{p} {a} {b} {c}");
                    count.checked+=1;
                }
                if sample { assert!(prime(r) && prime(t)); }
            }
        }
    }
}
fn predicted(p:I)->f64 {
    (512.0/45.0)*(p.pow(3) as f64)*(p+1) as f64/
        (36.0*phi(p+1) as f64*(p as f64).ln().powi(2))
}

fn report(t:[Counts;4],mean:f64,prior:I) {
    assert_eq!(t[0].kept()-t[0].zero,prior);
    let (mut total,mut certified) = (0,0);
    for (idx,c) in t.iter().enumerate() {
        let safe = if idx%2==0 { c.simple() } else { 0 };
        total+=c.simple();
        certified+=safe;
        println!("  {}{} raw={} bad={} ordinary={} zero={} d3={} d7={} simple={} excluded_hyp={} checked={} ratio={:.6}",
            idx/2,idx%2,c.raw,c.bad,c.kept(),c.zero,c.cube,c.seventh,c.simple(),safe,c.checked,c.simple() as f64/mean);
    }
    println!("  L11={prior} per_parity={mean:.3} total={total} certified={certified} factors={:.6},{:.6}",
        total as f64/mean,certified as f64/mean);
}
fn block(scale:I,prior:I) {
    let mut t = [Counts::default();4];
    let mut mean = 0.0;
    let root = 1_i64 << (scale.trailing_zeros()/3);
    assert_eq!(root.pow(3),scale);
    for p in root/2..=2*root {
        if !prime(p) || !intersects(p,scale) { continue; }
        census(p,scale,&mut t);
        if p.pow(3)>=scale && p.pow(3)<2*scale { mean+=predicted(p); }
    }
    println!("R={scale}");
    report(t,mean,prior);
}
fn coeff(x:I,y:I,z:I)->[I;3] {
    let a = -x-y-z;
    [a,3+x*y+x*z+y*z,2*a-x*y*z]
}
fn controls() {
    assert!(in_block(8,15,8) && !in_block(16,8,8) && !in_block(9,7,8));
    assert_eq!(powers::drops(5,0,0,1),(true,false));
    assert!(!powers::seventh(11).is_empty());
    assert_eq!(powers::drops(7,2,-4,-15),(false,false));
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
                for j in 0..=1 {
                    let coef = (x+y)%(2*(p+1))==0 && ((x+y)/(2*(p+1)))%2==j &&
                        (x-y).rem_euclid(4)==2;
                    assert_eq!(coef,x%2!=0 && y%2!=0 && (x+y)%q==2*j*(p+1));
                }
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
    for (p,old) in [(17,438),(43,3403),(101,45295),(257,512836),(521,3447849),(1153,19171113)] {
        let mut counts = [Counts::default();4];
        census(p,0,&mut counts);
        println!("p={p}");
        report(counts,predicted(p),old);
    }
    for (k,old) in [(18,38732),(21,497998),(24,6123606)] { block(1<<k,old); }
}
