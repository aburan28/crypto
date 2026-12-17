use std::collections::BTreeMap;
type Part=[usize;9];
type Table=BTreeMap<Part,usize>;
type Poly=[usize;9];

fn monic(p:usize,n:usize,mut code:usize)->Poly {
    let mut a=[0;9];
    for c in &mut a[..n] {*c=code%p;code/=p;}
    a[n]=1;
    a
}
fn product(p:usize,a:&Poly,m:usize,b:&Poly,n:usize)->Poly {
    let mut c=[0;9];
    for i in 0..=m {for j in 0..=n {c[i+j]+=a[i]*b[j];}}
    c.map(|x|x%p)
}
fn divides(p:usize,mut a:Poly,m:usize,b:&Poly,n:usize)->bool {
    for i in (n..=m).rev() {
        let c=a[i];
        for j in 0..=n {a[i-n+j]=(a[i-n+j]+p*p-c*b[j])%p;}
    }
    a[..n].iter().all(|&x|x==0)
}
fn count(p:usize,n:usize,t:&mut Table) {
    // Sieve the array of all monic polynomials by explicit products.
    // One nibble per small degree. Bit 16 marks a square divisor.
    let mut cells=vec![0_u32;p.pow(n as u32)];
    let mut irr:Vec<(Poly,usize)>=vec![];
    for d in 1..=n/2 {
        for j in 0..p.pow(d as u32) {
            let f=monic(p,d,j);
            if irr.iter().any(|(g,e)|2*e<=d && divides(p,f,d,g,*e)) {continue;}
            irr.push((f,d));
            for (factor,deg,mark) in [(f,d,1<<(4*(d-1))),(product(p,&f,d,&f,d),2*d,1<<16)] {
                for i in 0..p.pow((n-deg) as u32) {
                    let g=monic(p,n-deg,i);
                    let h=product(p,&factor,deg,&g,n-deg);
                    let k=h[..n].iter().rev().fold(0,|s,x|p*s+x);
                    if deg==d {cells[k]+=mark;} else {cells[k]|=mark;}
                }
            }
        }
    }
    let mut total=0;
    for c in cells {
        if c>>16!=0 {continue;}
        let mut part=[0;9];
        let mut rem=n;
        for (d,x) in part.iter_mut().enumerate().take(5).skip(1) {
            *x=((c>>(4*(d-1)))&15) as usize;
            rem-=d*(*x);
        }
        if rem>0 {assert!(rem>n/2);part[rem]+=1;}
        if n==7 {part[1]+=1;}
        *t.entry(part).or_default()+=1;
        total+=1;
    }
    assert_eq!(total,p.pow(n as u32)-p.pow((n-1) as u32));
}
fn cycles(a:&mut [usize;8],i:usize,t:&mut Table) {
    if i<8 {
        for j in i..8 {a.swap(i,j);cycles(a,i+1,t);a.swap(i,j);}
        return;
    }
    let mut part=[0;9];
    let mut seen=[false;8];
    for u in 0..8 {
        let (mut v,mut len)=(u,0);
        while !seen[v] {seen[v]=true;v=a[v];len+=1;}
        if len>0 {part[len]+=1;}
    }
    *t.entry(part).or_default()+=1;
}
fn main() {
    let mut perms=Table::new();
    cycles(&mut [0,1,2,3,4,5,6,7],0,&mut perms);
    assert_eq!((perms.len(),perms.values().sum::<usize>()),(22,40320));
    for p in [3usize,5,7] {
        let mut actual=Table::new();
        count(p,7,&mut actual);
        count(p,8,&mut actual);
        let mut exact=[0;9];
        for d in 1..=8 {
            exact[d]=p.pow(d as u32)+1-(1..d).filter(|e|d%e==0).map(|e|exact[e]).sum::<usize>();
            assert_eq!(exact[d]%d,0);
        }
        let mut sum=0;
        let mut split=0;
        for (part,&multiplicity) in &perms {
            let mut ordered=1;
            for d in 1..=8 {
                for j in 0..part[d] {ordered*=exact[d].saturating_sub(j*d);}
            }
            let measured=actual.get(part).copied().unwrap_or_default();
            assert_eq!(measured*40320,ordered*multiplicity);
            if part[1]==8 {split=measured;}
            let label:String=(1..=8).flat_map(|d|std::iter::repeat_n(char::from_digit(d as u32,10).unwrap(),part[d])).collect();
            println!("p={p} type={label} permutations={multiplicity} fixed={ordered} divisors={measured}");
            sum+=measured;
        }
        assert_eq!(sum,p.pow(8)-p.pow(6));
        assert!(split<sum);
        println!("p={p} total={sum} split={split} omitted={}",sum-split);
    }
}
