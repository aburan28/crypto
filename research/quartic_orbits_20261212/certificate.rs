//! Sufficient test for mixed sign orbits. No plane witnesses are read.
include!("lib.rs");
use std::collections::{BTreeMap,BTreeSet};
type I=i64;

fn cm(q:I,a:I,b:I,c:I)->I {4*q*(b+q).pow(2)-(c+2*q*a).pow(2)}
fn real(q:I,a:I,b:I,c:I)->I {
    let h=a*a-3*(b-3*q);
    let j=2*a.pow(3)-9*a*(b-3*q)-54*q*a+27*c;
    (4*h.pow(3)-j*j)/27
}
fn kernel(mut n:I)->I {
    assert!(n>0);
    let mut k=2;
    while k*k<=n {
        while n%(k*k)==0 {n/=k*k;}
        k+=1;
    }
    n
}
fn main(){
    // Key = (absolute discriminant class of CM field, real discriminant class).
    let mut keys=BTreeSet::new();
    let mut input=Vec::new();
    for p in [5_i64,7,11,13,17] {
        let t=targets::list(p);
        let data=std::fs::read_to_string(format!("freq{p}.csv")).unwrap();
        assert_eq!(data.lines().count(),t.len()/2);
        for (i,x) in data.lines().enumerate() {
            let [a,b,c]=t[2*i].abc;
            let h:U=x.parse().unwrap();
            if a%2==0 || b%2==0 || !(1..=6).contains(&h) {continue;}
            let key=(kernel(cm(p,a,b,c)),kernel(real(p,a,b,c)));
            input.push((p,i+1,h,key));
            keys.insert(key);
        }
    }
    let mut possible=BTreeMap::new();
    for d in 1..=6 {
        let q=1_i64<<d;
        let mut wanted=BTreeMap::new();
        for &(nk,dk) in &keys {
            for i in 1..=((4*q).pow(3)/nk).isqrt() {
                wanted.entry(nk*i*i).or_insert_with(Vec::new).push((nk,dk));
            }
            for w in 0..=(4*q-1).isqrt() {
                if w%2==1 && kernel(4*q-w*w)==nk {
                    possible.entry((nk,dk)).or_insert(d);
                }
            }
        }
        let mut count=0_usize;
        for a in 0..=(36*q).isqrt() {
            for b in -15*q..=15*q {
                assert_eq!(roots::column(q,a,b),roots::sturm_column(q,a,b));
                let Some((lo,hi))=roots::column(q,a,b) else {continue;};
                for c in (lo..=hi).step_by(2) {
                    count+=1;
                    let disc=cm(q,a,b,c);
                    assert!(disc>0 && disc<=(4*q).pow(3));
                    if let Some(list)=wanted.get(&disc) {
                        let det=kernel(real(q,a,b,c));
                        for &key in list {
                            if det==key.1 {possible.entry(key).or_insert(d);}
                        }
                    }
                }
            }
        }
        println!("q={q} real_candidates={count}");
    }
    let mut csv=String::from("p,orbit,septic_bound,cm_squareclass,real_squareclass,first_possible_through_6,certified\n");
    for p in [5,7,11,13,17] {
        let mut tested=0;
        let mut yes=0;
        for &(field,id,h,(cm,real)) in &input {
            if p!=field {continue;}
            let min=*possible.get(&(cm,real)).unwrap_or(&7);
            let ok=h<min;
            tested+=1;
            yes+=U::from(ok);
            csv.push_str(&format!("{p},{id},{h},{cm},{real},{},{ok}\n",if min==7 {">6".into()} else {min.to_string()}));
        }
        println!("p={p} tested={tested} certified={yes}");
    }
    std::fs::write("certificate.csv",csv).unwrap();
}
