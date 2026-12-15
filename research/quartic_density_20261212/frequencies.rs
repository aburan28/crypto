// Exact integer tests for Fourier support, spacing and the determinant restriction.
type I=i64;
fn gcd(mut a:I,mut b:I)->I{while b!=0{(a,b)=(b,a%b);}a}
fn inv(x:I,m:I)->I{if m==1 {0}else{(1..m).find(|&v|v*x%m==1).unwrap()}}
fn centered(x:I,m:I)->I{(x+m/2).rem_euclid(m)-m/2}

// Discrete transform in Z[zeta_l]. Coefficients agree iff their difference is constant.
fn spectrum(l:I){
    let mut checked=0;
    for p in 1..l {
        let ws:Vec<_>=(1..l).filter(|&t|(t*t-p)%l!=0).map(|t|(t+p*inv(t,l))%l).collect();
        let mut terms=vec![];
        for a in 0..l {for d in 0..l {for e in 0..l {
            // Direct sextic evaluation with b=d+3p,c=e+2pa.
            let mut n=0;
            for t in 1..l {
                if (t*t-p)%l==0 {continue;}
                let b=d+3*p;
                let f=t.pow(6)+a*t.pow(5)+b*t.pow(4)+(e+2*p*a)*t.pow(3)+p*b*t*t+p*p*a*t+p.pow(3);
                n+=I::from(f%l==0);
            }
            terms.push((a,d,e,l*n-ws.len() as I));
        }}}
        for x in 0..l {for y in 0..l {for z in 0..l {
            let mut coef=[0_i64;13];
            for &(a,d,e,n) in &terms {
                coef[((x*a+y*d+z*e)%l) as usize]+=n;
            }
            if z!=0 {
                for &w in &ws {
                    if x==z*w*w%l && y==z*w%l {
                        coef[(-z*w.pow(3)).rem_euclid(l) as usize]-=l.pow(3);
                    }
                }
            }
            assert!(coef[..l as usize].iter().all(|&v|v==coef[0]));
            checked+=1;
        }}}
    }
    println!("prime={l} spectra_entries={checked}");
}
#[derive(Debug,Default,PartialEq)]
struct Counts {pairs:I, off:I, failed:I}
impl Counts {
    fn add(&mut self,a:I,b:I,c:I,m:I){
        let det=a*c-b*b;
        assert_eq!(det%m,0);
        self.pairs+=1;
        self.off+=I::from([a,b,c]!=[0;3]);
        self.failed+=I::from(det!=0);
    }
}
fn direct(q:I,r:I,s:I)->Counts{
    let n=q*r;
    let mut out=Counts::default();
    for u in 1..q {if gcd(u,q)!=1{continue;}
        for v in 1..r {if gcd(v,r)!=1{continue;}
            let c=centered(r*u-q*v,n);
            if c.abs()*s.pow(3)>n{continue;}
            for w in 0..q {for t in 0..r {
                let b=centered(r*u*w-q*v*t,n);
                if b.abs()*s*s>n{continue;}
                let a=centered(r*u*w*w-q*v*t*t,n);
                if a.abs()*s<=n{out.add(a,b,c,n);}
            }}
        }
    }
    out
}
fn lifts(q:I,r:I,range:I)->Vec<(I,I,I)>{
    let g=gcd(q,r);
    let (j,k)=(q/g,r/g);
    let mut v=vec![];
    for t in -(range/g)..=range/g {
        let x=(t*inv(k,j)).rem_euclid(j);
        for i in 0..g {
            let a=x+i*j;
            let b=((a*k-t)/j).rem_euclid(r);
            assert_eq!((a*r-b*q-t*g)%(q*r),0);
            v.push((a,b,t*g));
        }
    }
    v
}
fn crt(q:I,r:I,s:I)->Counts{
    let n=q*r;
    let mut out=Counts::default();
    let middle=lifts(q,r,n/(s*s));
    for (u,v,c) in lifts(q,r,n/s.pow(3)){
        if gcd(u,q)!=1||gcd(v,r)!=1{continue;}
        let (i,j)=(inv(u,q),inv(v,r));
        for &(x,y,b) in &middle {
            let a=centered(r*x*x*i-q*y*y*j,n);
            if a.abs()<=n/s{out.add(a,b,c,n);}
        }
    }
    out
}
fn test(q:I,r:I,s:I)->Counts{
    let t=direct(q,r,s);
    assert_eq!(t,crt(q,r,s));
    if 2*q*r<s.pow(4){assert_eq!(t.failed,0);}
    println!("P={} q={q} r={r} count={} off={} det_nonzero={}",s*s,t.pairs,t.off,t.failed);
    t
}
fn main(){
    for l in [5,13]{spectrum(l);}
    let orig=[5,13,17,65,85,221];
    let mut nontrivial=0;
    for s in [20,30,40]{
        for (k,&q) in orig.iter().enumerate(){for &r in &orig[k..]{test(q,r,s);}}
        for (q,r) in [(85,377),(185,221),(145,221),(185,377),(377,221)]{
            let t=test(q,r,s);
            if 2*q*r<s.pow(4){nontrivial+=t.off;}
        }
    }
    assert!(nontrivial>0);
    assert!(test(13,17,2).failed>0);
}
