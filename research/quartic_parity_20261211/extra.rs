//! Supplemental checks following the frozen census.
mod powers;
mod roots;
type I = i64;
fn prime(n:I)->bool { n>=2 && (2..=n.isqrt()).all(|k| n%k!=0) }
fn orders(p:I,a:I,b:I,c:I)->(I,I) {
    let x=p.pow(3)+1+(p+1)*b;
    let y=(p*p+1)*a+c;
    (x+y,x-y)
}
fn main() {
    let scale=1_i64<<21;
    let mut found=0;
    for p in (64..=256).filter(|&p|prime(p)) {
        for (a,b,c) in powers::seventh(p) {
            let (r,t)=orders(p,a,b,c);
            if r.min(t)<scale || r.max(t)>=2*scale || !prime(r) || !prime(t) || c%p==0 { continue; }
            assert!(roots::sturm(p,a,b,c));
            assert_eq!(powers::drops(p,a,b,c),(false,true));
            println!("seventh p={p} a={a} b={b} c={c} r={r} t={t}");
            found+=1;
        }
    }
    assert_eq!(found,1);
    let p=17_i64;
    let mut compatible=[0;2];
    let mut extra=[0;2];
    for a in 0..=(36*p).isqrt() {
        for b in (-15*p..=15*p).step_by(2) {
            let span=roots::column(p,a,b);
            assert_eq!(span,roots::sturm_column(p,a,b));
            let Some((l,u))=span else {continue};
            for c in (l..=u).step_by(2) {
                if c%p==0 || (a==0 && c<0) {continue;}
                let (r,t)=orders(p,a,b,c);
                if !prime(r) || !prime(t) || powers::drops(p,a,b,c)!=(false,false) {continue;}
                let i=(a%2) as usize;
                compatible[i]+=1;
                if a>p+1-a%2 { extra[i]+=1; }
            }
        }
    }
    assert_eq!(compatible,[534,539]);
    println!("p={p} compatible={compatible:?} extra_point_exclusions={extra:?}");
}
