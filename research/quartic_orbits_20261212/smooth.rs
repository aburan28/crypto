//! Macaulay criterion over the algebraic closure, monomials indexed by x,y exponents.
use super::field::U;
pub type Form = [U;15];
pub fn pos(i:U,j:U)->U { (i+j)*(i+j+1)/2+i }
pub fn smooth(p:U,f:&Form)->bool {
    // Cubic partials times every monomial of degree four span all septics iff smooth.
    let mut pivots=[[0_i32;36];36];
    let p=p as i32;
    let mut rank=0;
    for r in 0..3 {
        for u in 0..=4 {
            for v in 0..=4-u {
                let mut col=[0_i32;36];
                for i in 0..=4 {
                    for j in 0..=4-i {
                        let e=[i,j,4-i-j][r];
                        if e==0 {continue;}
                        let h=pos(i+u-U::from(r==0),j+v-U::from(r==1));
                        col[h]=((f[pos(i,j)]*e) as i32)%p;
                    }
                }
                for k in 0..36 {
                    if col[k]==0 {continue;}
                    if pivots[k][k]==0 {
                        let inv=(1..p).find(|t| t*col[k]%p==1).unwrap();
                        for a in k..36 { pivots[k][a]=col[a]*inv%p; }
                        rank+=1;
                        if rank==36 { return true; }
                        break;
                    }
                    let t=p-col[k];
                    for a in k..36 { col[a]=(col[a]+t*pivots[k][a])%p; }
                }
            }
        }
    }
    false
}
pub fn squarefree(p:U,f:&[U])->bool {
    let mut a=f.to_vec();
    let mut b:Vec<_>=(1..a.len()).map(|i| i*a[i]%p).collect();
    while b.last()==Some(&0) {b.pop();}
    while !b.is_empty() {
        let inv=(1..p).find(|t| t*b.last().unwrap()%p==1).unwrap();
        while a.len()>=b.len() {
            let d=a.len()-b.len();
            let c=a.last().unwrap()*inv%p;
            for j in 0..b.len() { a[d+j]=(a[d+j]+(p-c)*b[j])%p; }
            while a.last()==Some(&0) {a.pop();}
        }
        (a,b)=(b,a);
    }
    a.len()==1
}
pub fn controls(p:U) {
    let mut f=[0;15];
    for (x,y) in [(4,0),(0,4),(0,0)] {f[pos(x,y)]=1;}
    assert!(smooth(p,&f));
    f[pos(0,0)]=0;
    assert!(!smooth(p,&f));
    // (x^2+ay^2)^2+z^4. Both singularities have degree two.
    f[pos(0,0)]=1;
    let a=(1..p).find(|a|(0..p).all(|x|(x*x+a)%p!=0)).unwrap(); f[pos(2,2)]=2*a%p;
    f[pos(0,4)]=a*a%p;
    assert!((0..p).all(|x| (x*x+a)%p!=0) && !smooth(p,&f));
    assert!(!squarefree(p,&[1,2,1]) && squarefree(p,&[1,0,1]));
}
