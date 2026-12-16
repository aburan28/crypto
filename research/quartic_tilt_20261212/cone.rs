type Z=i64;
const MODS:[Z;6]=[15,21,33,35,55,65];
fn gcd(a:Z,b:Z)->Z {if b==0 {a} else {gcd(b,a%b)}}
fn inv(x:Z,q:Z)->Z {(1..q).find(|k| k*x%q==1).unwrap()}
fn ctr(x:Z,m:Z)->Z {(x+m/2).rem_euclid(m)-m/2}
fn diff(x:Z,y:Z,q:Z,r:Z)->Z {ctr(r*x-q*y,q*r)}
fn lifts(q:Z,r:Z,width:Z)->Vec<(Z,Z)> {
    let g=gcd(q,r);
    let m=q*r/g;
    let mut out=Vec::new();
    for u in -(m/width)..=m/width {
        let before=out.len();
        for x in 0..q {
            let t=r/g*x-u;
            if t%(q/g)==0 {out.push((x,(t/(q/g)).rem_euclid(r)));}
        }
        assert_eq!(out.len()-before,g as usize);
    }
    out
}
fn reconstructed(q:Z,r:Z,[l1,l2,l3]:[Z;3],a:Z,b:Z)->Z {
    let mut total=0;
    let ys=lifts(q,r,l2);
    for (z,w) in lifts(q,r,l3) {
        if gcd(z,q)!=1 || gcd(w,r)!=1 {continue}
        let (i,j)=(inv(z,q),inv(w,r));
        for &(y,v) in &ys {
            let x=i*y*y-a*y-b*z;
            let u=j*v*v-a*v-b*w;
            total+=Z::from(diff(x,u,q,r).abs()*l1<=q*r);
        }
    }
    total
}
fn direct(q:Z,r:Z,[l1,l2,l3]:[Z;3],a:Z,b:Z,safe:bool)->[Z;5] {
    let mut stats=[0;5];
    let m=q*r;
    let g=gcd(q,r);
    let numerator=l2*l2*l3+a.abs()*l1*l2*l3+b.abs()*l1*l2*l2+l1*l3*l3;
    assert_eq!(safe,m*numerator<l1*l2*l2*l3*l3);
    for z in 1..q {
        if gcd(z,q)!=1 {continue}
        for w in 1..r {
            if gcd(w,r)!=1 {continue}
            let last=diff(z,w,q,r);
            if last.abs()*l3>m {continue}
            for s in 0..q {for t in 0..r {
                let v=diff(z*s,w*t,q,r);
                if v.abs()*l2>m {continue}
                let u=diff(z*(s*s-a*s-b),w*(t*t-a*t-b),q,r);
                if u.abs()*l1>m {continue}
                let det=(u+a*v+b*last)*last-v*v;
                assert_eq!(det%m,0);
                assert_eq!(u%g,0);
                if safe {
                    assert_eq!(det,0);
                    assert_eq!(q==r,last==0);
                    if q==r {assert_eq!((z,s),(w,t));}
                }
                stats[0]+=1;
                stats[1]+=Z::from(q!=r);
                stats[2]+=Z::from(q!=r && g>1);
                stats[3]+=Z::from(u*last!=v*v);
                stats[4]+=Z::from(det!=0);
            }}
        }
    }
    stats
}
fn test(widths:[Z;3],a:Z,b:Z,safe:bool)->[Z;5] {
    let mut sum=[0;5];
    for q in MODS {for r in MODS {
        let stats=direct(q,r,widths,a,b,safe);
        assert_eq!(stats[0],reconstructed(q,r,widths,a,b));
        if q==r && safe {
            assert_eq!(stats[0],q*(1..q).filter(|&v| gcd(v,q)==1).count() as Z);
        }
        for j in 0..5 {sum[j]+=stats[j];}
    }}
    println!("widths={widths:?} a={a} b={b} total={} off={} shared={} naive={} nonzero={}",
             sum[0],sum[1],sum[2],sum[3],sum[4]);
    sum
}
fn main() {
    let mut naive=0;
    for widths in [[16,256,4096],[32,512,2048],[64,512,1024]] {
        for (a,b) in [(0,0),(8,0),(-16,0),(0,128)] {
            let row=test(widths,a,b,true);
            assert_eq!(row[2],0);
            naive+=row[3];
        }
    }
    assert!(naive>0);
    let mut shared=0;
    for a in [0,8,-8] {shared+=test([128,512,512],a,0,true)[2];}
    assert!(shared>0);
    assert!(test([4,8,16],8,0,false)[4]>0);
}
