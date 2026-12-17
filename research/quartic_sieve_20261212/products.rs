use std::collections::{BTreeMap,BTreeSet};
type I=i64;
const PRIMES:[I;12]=[5,13,17,29,37,41,53,61,73,89,97,101];
fn gcd(mut x:I,mut y:I)->I{while y!=0{(x,y)=(y,x%y);}x}
fn inv(x:I,m:I)->I{if m==1{0}else{(1..m).find(|i|i*x%m==1).unwrap()}}
fn center(x:I,m:I)->I{(x+m/2).rem_euclid(m)-m/2}

fn spectrum(l:I){
    for p in 1..l {
        let mut slopes=BTreeMap::new();
        for t in 1..l{
            if (t*t-p)%l==0 {continue;}
            let w=(t+p*inv(t,l))%l;
            *slopes.entry(w).or_insert(0_i64)+=1;
        }
        let size:I=slopes.values().sum();
        let mut second=0;
        let mut zeros=0;
        let mut sum=0;
        for a in 0..l{for d in 0..l{for e in 0..l{
            let roots=(1..l).filter(|&t|{
                if (t*t-p)%l==0{return false;}
                let b=d+3*p;
                (t.pow(6)+a*t.pow(5)+b*t.pow(4)+(e+2*p*a)*t.pow(3)+p*b*t*t+p*p*a*t+p.pow(3))%l==0
            }).count() as I;
            let v=l*roots-size;
            if roots==0 {zeros+=1;assert_eq!(v,-size);}
            sum+=v;second+=v*v;
        }}}
        assert!(zeros>0);
        assert_eq!(sum,0);
        assert_eq!(second,l.pow(3)*(l-1)*slopes.values().map(|k|k*k).sum::<I>());
        assert!(slopes.values().all(|&m|m==2));
        // Cone coordinate changes under integral polynomial translation.
        for w in 0..l {for j in 0..l {for u in 1..l{
            let (x,y,z)=(u*w*w,u*w,u);
            let (xx,yy)=(x-2*j*y+j*j*z,y-j*z);
            assert_eq!([xx,yy],[u*(w-j).pow(2),u*(w-j)]);
            assert_eq!(xx*z-yy*yy,x*z-y*y);
        }}}
    }
    println!("l={l} local_variance_and_shear=pass");
}
fn direct(q:I,r:I,[x,y,z]:[I;3])->(I,I){
    let m=q*r;
    let mut pairs=0;
    let mut off=0;
    for u in 1..q {if gcd(u,q)!=1{continue;}
        for v in 1..r {if gcd(v,r)!=1{continue;}
            let c=center(r*u-q*v,m);
            if c.abs()*z>m{continue;}
            for w in 0..q {for t in 0..r {
                let b=center(r*u*w-q*v*t,m);
                if b.abs()*y>m{continue;}
                let a=center(r*u*w*w-q*v*t*t,m);
                if a.abs()*x>m{continue;}
                assert_eq!(a*c,b*b);
                pairs+=1;
                off+=I::from(c!=0);
            }}
        }
    }
    (pairs,off)
}
fn lifts(q:I,r:I,limit:I)->Vec<(I,I)>{
    let g=gcd(q,r);
    let (a,b)=(q/g,r/g);
    let rev=inv(b,a);
    let mut out=vec![];
    for k in -(limit/g)..=limit/g{
        for j in 0..g{
            let u=(k*rev).rem_euclid(a)+j*a;
            let v=((b*u-k)/a).rem_euclid(r);
            assert_eq!((r*u-q*v-k*g)%(q*r),0);
            out.push((u,v));
        }
    }
    out
}
fn crt(q:I,r:I,[x,y,z]:[I;3])->(I,I){
    let m=q*r;
    let (mut pairs,mut off)=(0,0);
    let middle=lifts(q,r,m/y);
    for (u,v) in lifts(q,r,m/z){
        if gcd(u,q)!=1||gcd(v,r)!=1 {continue;}
        let (a,b)=(inv(u,q),inv(v,r));
        for &(s,t) in &middle{
            if center(r*s*s*a-q*t*t*b,m).abs()*x<=m {
                pairs+=1;
                off+=I::from(u*r!=v*q);
            }
        }
    }
    (pairs,off)
}
fn blocks(){
    let mut all=BTreeSet::new();
    for &p in &PRIMES {for &q in &PRIMES {if q>p{
        all.insert(p*q);
        for &r in &PRIMES {if r>q{all.insert(p*q*r);}}
    }}}
    let mut nonzero=0;
    for lower in [128,256,512,1024,2048,4096]{
        let h=4*lower;
        let grid:Vec<I>=all.range(lower..2*lower).copied().collect();
        let (mut sum,mut diagonal,mut compare,mut shared)=(0,0,0,0);
        let (mut pairs,mut off)=(0,0);
        for &q in &grid{
            diagonal+=q;
            for &r in &grid{
                if q!=r {sum+=gcd(q,r);shared+=I::from(gcd(q,r)>1);}
                if lower<=256 && q<=r{
                    let bounds=[32,h,h*h/32];
                    let t=direct(q,r,bounds);
                    assert_eq!(t,crt(q,r,bounds));
                    let wt=if q==r {1}else{2};
                    pairs+=t.0*wt;off+=t.1*wt;
                }
            }
        }
        let mut full=0;
        for d in 1..2*lower{
            let n=grid.iter().filter(|&&q|q%d==0).count() as I;
            if n==0 {continue;}
            let phi=(1..=d).filter(|&k|gcd(k,d)==1).count() as I;
            compare+=phi*n*(n-1);
            full+=phi*n*n;
        }
        assert_eq!(sum,compare);
        assert_eq!(sum+diagonal,full);
        println!("lo={lower} size={} shared={shared} gcd_off={sum} diagonal={diagonal}",grid.len());
        if lower<=256{
            let diag:I=grid.iter().map(|&q|q*(1..q).filter(|&k|gcd(k,q)==1).count() as I).sum();
            assert_eq!(pairs,off+diag);
            println!("  widths=32,{h},{} ordered={pairs} off={off}",h*h/32);
            nonzero+=off;
        }
    }
    assert!(nonzero>0);
}
fn rotations(){
    let mut outside=0;
    for p in [101,1009,10007,100003]{
        let mut seen=BTreeSet::new();
        let mut all=BTreeSet::new();
        let mut short=0;
        for l in PRIMES {
            if l==p {continue;}
            let (x,y)=(1..=l.isqrt()).find_map(|x|{
                let y=(l-x*x).isqrt();
                (x>y && x*x+y*y==l).then_some((x,y))
            }).unwrap();
            let (a,b)=(x*x-y*y,2*x*y);
            assert_eq!(gcd(a,b),1);
            let (u,v)=((a*inv(l,p))%p,(b*inv(l,p))%p);
            if 2*l*l<p {assert!(seen.insert((u,v)));}
            if !all.insert((u,v)){outside+=1;}
            let (mut i,mut j)=(1,0);
            for k in 1..=p+1{
                (i,j)=((i*u-j*v).rem_euclid(p),(j*u+i*v)%p);
                if (i,j)==(1,0){
                    assert_eq!((p-if p%4==1{1}else{-1})%k,0);
                    short+=I::from(k<=16);break;
                }
                assert!(k<p+1);
            }
        }
        println!("p={p} distinct_safe={} distinct_all={} order_le16={short}",seen.len(),all.len());
    }
    // Explicitly collide two different rational rotations mod 5 (denominator above cutoff).
    let mut tiny=BTreeSet::new();
    for l in PRIMES.into_iter().skip(1){
        for x in 1..=l.isqrt(){
            let y=(l-x*x).isqrt();
            if x>y && x*x+y*y==l && !tiny.insert(((x*x-y*y)*inv(l,5)%5,2*x*y*inv(l,5)%5)) {outside+=1;}
        }
    }
    assert!(outside>0);
    println!("outside_collisions={outside}");
}
fn main(){spectrum(5);spectrum(13);blocks();rotations();}
