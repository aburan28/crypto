//! Real-root tests for the finite range p <= 1153. No floating point.
type I = i64;
type Span = Option<(I,I)>;

fn odd(lo:I,hi:I) -> Span {
    let (l,r) = (lo+1-lo.rem_euclid(2),hi-1+hi.rem_euclid(2));
    (l<=r).then_some((l,r))
}

pub fn column(p:I,a:I,b:I) -> Span {
    let d = b-3*p;
    let h = a*a-3*d;
    if a*a>=36*p || h<=0 || b+p<=0 || b+9*p<=0 || (b+9*p).pow(2)<=16*a*a*p {
        return None;
    }
    let j = 2*a.pow(3)-9*a*d-54*p*a;
    let delta = (4*h.pow(3)-1).isqrt();
    let limit = (4*p*(b+p).pow(2)-1).isqrt();
    let cap = (400*p.pow(3)).isqrt();
    let lo = (-(delta+j).div_euclid(27)).max(-limit-2*p*a).max(-cap);
    let hi = (delta-j).div_euclid(27).min(limit-2*p*a).min(cap);
    odd(lo,hi)
}

// Sign of x+y sqrt(p), including zeros. Squares restricted to this test range.
pub fn sign(x:I,y:I,p:I) -> I {
    if x==0 { return y.signum(); }
    if x<0 { return -sign(-x,-y,p); }
    if y>=0 { return 1; }
    ((x as i128).pow(2)-(p as i128)*(y as i128).pow(2)).signum() as I
}
fn last(h:I,k:I,a:I,d:I) -> I {
    4*a*h*k-3*k*k-4*d*h*h
}
fn changes(s:[I;4]) -> I {
    let mut n = 0;
    let mut prev = 0;
    for x in s {
        if x==0 { continue; }
        if prev*x<0 { n+=1; }
        prev=x;
    }
    n
}
pub fn sturm(p:I,a:I,b:I,c:I) -> bool {
    let (d,e) = (b-3*p,c-2*p*a);
    let (h,k) = (a*a-3*d,a*d-9*e);
    let z = last(h,k,a,d);
    if h<=0 || z==0 { return false; }
    let at = |s:I| [
        sign(e+4*p*a,s*(8*p+2*d),p),
        sign(d+12*p,s*4*a,p),
        sign(k,s*4*h,p),
        z.signum()
    ];
    let (l,r) = (at(-1),at(1));
    l[0]!=0 && r[0]!=0 && changes(l)-changes(r)==3
}

// First integer in [l,r] satisfying an increasing predicate, or r+1.
fn first(mut l:I, r:I, f:impl Fn(I)->bool) -> I {
    let mut stop = r+1;
    while l<stop {
        let mid = l+(stop-l)/2;
        if f(mid) { stop=mid; } else { l=mid+1; }
    }
    l
}
pub fn sturm_column(p:I,a:I,b:I) -> Span {
    let d = b-3*p;
    let h = a*a-3*d;
    if h<=0 || [-1,1].iter().any(|s| sign(d+12*p,s*4*a,p)<=0) { return None; }
    let k0 = a*d+18*p*a;
    let cap = (400*p.pow(3)).isqrt();
    // Required endpoint signs on cubic and linear remainders are monotone.
    let lo = first(-cap,cap,|c| sign(c+2*p*a,8*p+2*d,p)>0 && sign(k0-9*c,-4*h,p)<0);
    let hi = first(-cap,cap,|c| sign(c+2*p*a,-8*p-2*d,p)>=0 || sign(k0-9*c,4*h,p)<=0)-1;
    if lo>hi { return None; }
    // The final remainder is a concave quadratic in c.
    let value = |c:I| last(h,k0-9*c,a,d);
    let peak = first(lo,hi-1,|c| value(c)>=value(c+1));
    if value(peak)<=0 { return None; }
    odd(first(lo,peak,|c| value(c)>0),first(peak,hi,|c| value(c)<=0)-1)
}
