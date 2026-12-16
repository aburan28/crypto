use std::collections::BTreeMap;
type Z=i128;
type Cycles=BTreeMap<Vec<Z>,Z>;
fn gcd(a:Z,b:Z)->Z {if b==0 {a.abs()} else {gcd(b,a%b)}}
fn frac(a:Z,b:Z)->String {let g=gcd(a,b);format!("{}/{}",a/g,b/g)}
fn legendre(a:Z,q:Z)->Z {
    if a%q==0 {0} else if (1..q).any(|x|(x*x-a)%q==0) {1} else {-1}
}
fn trim(a:&mut Vec<Z>) {while a.last()==Some(&0) {a.pop();}}
fn regular(f:&[Z],q:Z)->bool {
    let mut a=f.to_vec();
    let mut b:Vec<_>=(1..a.len()).map(|i|i as Z*a[i]%q).collect();
    trim(&mut b);
    while !b.is_empty() {
        let inv=(1..q).find(|t|t*b.last().unwrap()%q==1).unwrap();
        while a.len()>=b.len() {
            let start=a.len()-b.len();
            let c=inv*a.last().unwrap()%q;
            for j in 0..b.len() {a[start+j]=(a[start+j]-c*b[j]).rem_euclid(q);}
            trim(&mut a);
        }
        std::mem::swap(&mut a,&mut b);
    }
    a.len()==1
}
fn choose(n:Z,k:Z)->Z {
    if n<k {return 0}
    (0..k).fold(1,|t,i|t*(n-i)/(i+1))
}
fn extensions(q:Z,m:Z)->Cycles {
    // In F_Q the sum of the quadratic character of u^2-4m is -1.
    let mut base=[0,0];
    let mut out=Cycles::new();
    for d in 1..=3 {
        let big=q.pow(d);
        let fixed=if d==2 {2} else {1+legendre(m,q)};
        let mut pm=[(big-fixed-1)/2,(big-fixed+1)/2];
        if d==1 {base=pm;}
        if d==2 {pm[0]-=base[0]+base[1];}
        if d==3 {for i in 0..2 {pm[i]-=base[i];}}
        for i in 0..2 {assert_eq!(pm[i]%Z::from(d),0);pm[i]/=Z::from(d);}
        match d {
            1=>for k in 0..=3 {
                let key=(0..3).map(|j|if j<k {-1} else {1}).collect();
                out.insert(key,choose(base[1],k)*choose(base[0],3-k));
            },
            2=>for i in 0..2 {for j in 0..2 {
                let mut key=vec![[2,-2][i],[1,-1][j]];
                key.sort();
                out.insert(key,pm[i]*base[j]);
            }},
            _=>{out.insert(vec![3],pm[0]);out.insert(vec![-3],pm[1]);}
        }
    }
    out.retain(|_,x| *x>0);
    out
}
fn panel(q:Z,m:Z)->(Z,Z,bool,bool) {
    let mut cycles=Cycles::new();
    for a in 0..q {for b in 0..q {for c in 0..q {
        let f=[m.pow(3),a*m*m,m*(b+3*m),c+2*a*m,b+3*m,a,1].map(|x|x%q);
        let disc=a*a*b*b-4*b.pow(3)-4*a.pow(3)*c-27*c*c+18*a*b*c;
        let norm=(c+4*m*a).pow(2)-4*m*(b+4*m).pow(2);
        let ok=disc%q!=0 && norm%q!=0;
        assert_eq!(regular(&f,q),ok);
        if !ok {continue}
        let roots:Vec<_>=(0..q).filter(|&x|(((x+a)*x+b)*x+c)%q==0).collect();
        let mut key:Vec<_>=roots.iter().map(|&x|legendre(x*x-4*m,q)).collect();
        match roots.len() {
            0=>key.push(3*legendre(norm,q)),
            1=>{
                let s=a+roots[0];
                let t=b+s*roots[0];
                key.push(2*legendre((t+4*m).pow(2)-4*m*s*s,q));
            }
            3=>{},
            _=>unreachable!()
        }
        let nr=(0..q).filter(|&x|f.iter().rev().fold(0,|v,u|(v*x+u)%q)==0).count();
        let signed:Z=key.iter().filter(|s|s.abs()==1).sum();
        assert_eq!(signed,nr as Z-roots.len() as Z);
        key.sort();
        *cycles.entry(key).or_default()+=1;
    }}}
    assert_eq!(cycles,extensions(q,m));
    let denom=(q*q-1).pow(3)*(q.pow(4)-1)*(q.pow(6)-1);
    let (mut regular_count,mut mass,mut split,mut local)=(0,0,0,0);
    for (key,n) in cycles {
        let central:Z=key.iter().map(|d|q.pow(d.unsigned_abs() as u32)-d.signum()).product();
        assert_eq!(denom%central,0);
        let wt=denom/central*n;
        regular_count+=n;mass+=wt;local+=wt*central;
        if key==[1,1,1] {split=wt;}
    }
    assert!(mass<denom);
    let pairs=(q-2-legendre(m,q))/2;
    assert_eq!(split*(q-1).pow(3),denom*choose(pairs,3));
    assert_eq!(local,denom*regular_count);
    let num=local+(denom-mass)*(q+1).pow(3);
    let den=denom*q.pow(3);
    let wrong=mass*q.pow(3)!=regular_count*denom;
    println!("q={q} m={m} regular={regular_count} probability={} split={} mean={} naive_wrong={wrong}",
             frac(mass,denom),frac(split,denom),frac(num,den));
    let diff=(num-den).abs()*q*q;
    let common=gcd(diff,den);
    (diff/common,den/common,wrong,split>0)
}
fn main() {
    let (mut a,mut b,mut wrong,mut split)=(0,1,0,0);
    for q in [3,5,7,11,13,17] {for m in 1..q {
        let (c,d,w,s)=panel(q,m);
        if c*b>a*d {(a,b)=(c,d);}
        wrong+=i32::from(w);split+=i32::from(s);
    }}
    assert!(wrong>0 && split>0);
    println!("max_scaled={a}/{b} naive_wrong_rows={wrong} split_positive_rows={split}");
}
