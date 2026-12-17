use super::{powers,roots};
pub type Triple = [i64;3];
pub struct Target { pub abc:Triple, pub n:Triple, pub r:i64 }
pub fn prime(n:i64)->bool { n>=2 && (2..=n.isqrt()).all(|x| n%x!=0) }
pub fn orders(p:i64,[a,b,c]:Triple)->(i64,i64) {
    let x=p.pow(3)+1+(p+1)*b;
    let y=(p*p+1)*a+c;
    (x+y,x-y)
}
pub fn points(p:i64,[a,b,c]:Triple)->Triple {
    [p+1+a,p*p+1+2*b-a*a,p.pow(3)+1+a.pow(3)-3*a*b+3*c]
}
pub fn list(p:i64)->Vec<Target> {
    let mut result=Vec::new();
    let exceptions=powers::seventh(p);
    let mut dropped=0;
    let cap=(400*p.pow(3)).isqrt();
    for a in 0..=(36*p).isqrt() {
        for b in -15*p..=15*p {
            let bounds=roots::column(p,a,b);
            assert_eq!(bounds,roots::sturm_column(p,a,b));
            for c in -cap..=cap {
                if c%2==0 { continue; }
                let ok=roots::sturm(p,a,b,c);
                assert_eq!(ok,bounds.is_some_and(|(l,r)|l<=c && c<=r));
                if !ok || (a==0 && c<0) || c%p==0 { continue; }
                let (r,t)=orders(p,[a,b,c]);
                if !prime(r) || !prime(t) { continue; }
                let bad=powers::drops(p,a,b,c);
                assert_eq!(bad,(a==0 && b==0,exceptions.contains(&(a,b,c))));
                if bad!=(false,false) { dropped+=1; continue; }
                for abc in [[a,b,c],[-a,b,-c]] {
                    let n=points(p,abc);
                    result.push(Target {abc,n,r:orders(p,abc).0});
                }
            }
        }
    }
    let mut ns:Vec<_>=result.iter().map(|t|t.n).collect();
    ns.sort_unstable();
    assert!(ns.windows(2).all(|w|w[0]!=w[1]));
    if p==5 {
        for abc in [[-1,-3,7],[0,5,7]] { assert!(result.iter().any(|t| t.abc==abc)); }
    }
    println!("p={p} orbits={} degree_drops={dropped} N1_negative={} N1_zero={} N1_positive={}",
        result.len()/2,ns.iter().filter(|n|n[0]<0).count(),ns.iter().filter(|n|n[0]==0).count(),ns.iter().filter(|n|n[0]>0).count());
    result
}
