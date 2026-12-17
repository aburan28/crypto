//! Independent equation verifier. Does not load the search field or geometry modules.
use std::collections::BTreeSet;
type U=usize;
type I=i64;
type Counts=[I;3];


type Poly=[U;5];
struct Field {
    q:U, packed:Vec<U>, back:Vec<U>, log:Vec<U>, pow:Vec<U>,
    square:Vec<I>, xs:Vec<(U,U)>,
}
fn digits(mut x:U,p:U,d:U)->Vec<U> {
    let mut v=vec![];
    for _ in 0..d { v.push(x%p); x/=p; }
    v
}
impl Field {
    fn new(p:U,n:U)->Self {
        let q=p.pow(n as u32);
        let packed:Vec<_>=(0..q).map(|i|digits(i,p,n).iter().rev().fold(0,|a,&v|2*p*a+v)).collect();
        let back:Vec<_>=(0..(2*p).pow(n as u32)).map(|i|digits(i,2*p,n).iter().rev().fold(0,|a,&v|p*a+v%p)).collect();
        // Find a quotient in which multiplication by T cycles through every
        // nonzero element, so every nonzero residue is a unit.
        for code in (1..q).rev() {
            let coeffs=digits(code,p,n);
            let mut pow=vec![];
            let mut x=1;
            let mut seen=vec![false;q];
            while x!=0 && !seen[x] {
                seen[x]=true;
                pow.push(x);
                let lead=x/(q/p);
                let red=coeffs.iter().rev().fold(0,|z,v|z*p+(lead*v)%p);
                x=back[packed[x*p%q]+packed[red]];
            }
            if x!=1 || pow.len()!=q-1 {continue;}

            let mut log=vec![0;q];
            for (i,&v) in pow.iter().enumerate(){log[v]=i;}
            pow.extend_from_within(..);
            let mut square=vec![0;q];
            square[0]=1;
            for i in 0..q-1 {square[pow[2*i]]+=1;}
            let mut xs=vec![(0,1)];
            let mut used=vec![false;q-1];
            for i in 0..q-1 {
                if used[i] {continue;}
                let (mut j,mut count)=(i,0);
                while !used[j] {
                    used[j]=true;
                    count+=1;
                    j=j*p%(q-1);
                }
                assert!(j==i && (count==1 || count==n));
                xs.push((pow[i],count));
            }
            println!("  q={q} generator_power={coeffs:?}");
            return Self{q,packed,back,log,pow,square,xs};
        }
        unreachable!()
    }
    fn add(&self,a:U,b:U)->U {self.back[self.packed[a]+self.packed[b]]}
    fn mul(&self,a:U,b:U)->U {
        if a==0 || b==0 {0} else {self.pow[self.log[a]+self.log[b]]}
    }
    fn neg(&self,a:U)->U {if a==0 {0} else {self.pow[self.log[a]+(self.q-1)/2]}}
    fn polynomial(&self,v:&[U],x:U)->U {
        v.iter().rev().fold(0,|z,&a|self.add(a,self.mul(z,x)))
    }
    fn product(&self,a:Poly,b:Poly,f:Poly,d:U)->Poly {
        let mut w=[0;7];
        for i in 0..d {
            for j in 0..d {w[i+j]=self.add(w[i+j],self.mul(a[i],b[j]));}
        }
        for i in (d..=2*d-2).rev() {
            let t=self.neg(w[i]);
            for j in 0..d { w[i-d+j]=self.add(w[i-d+j],self.mul(t,f[j])); }
            w[i]=0;
        }
        w[..5].try_into().unwrap()
    }
    fn roots(&self,mut f:Poly)->U {
        let mut d=if f[4]==0 {3} else {4};
        assert_eq!(f[d],1);
        let (mut g,mut v,mut k)=([1,0,0,0,0],[0,1,0,0,0],self.q);
        while k>0 {
            if k%2==1 {g=self.product(g,v,f,d);}
            k/=2;
            if k>0 {v=self.product(v,v,f,d);}
        }
        g[1]=self.add(g[1],self.neg(1));
        while let Some(e)=g.iter().rposition(|&x|x!=0) {
            if e==0 {return 0;}
            let inv=self.pow[self.q-1-self.log[g[e]]];
            for i in (e..=d).rev(){
                let c=self.neg(self.mul(f[i],inv));
                for j in 0..=e {f[i-e+j]=self.add(f[i-e+j],self.mul(c,g[j]));}
            }
            (f,g)=(g,f);
            d=e;
        }
        d
    }
    fn plane(&self,poly:&[U])->I {
        let scan=|v:&[U]|(0..self.q).filter(|&y|self.polynomial(v,y)==0).count();
        let at_inf:Vec<_>=poly[10..].iter().copied().rev().collect();
        let mut count=U::from(poly[10]==0)+scan(&at_inf);
        for &(x,wt) in &self.xs {
            let mut f=[0;5];
            for d in (0..=4).rev() {
                for j in 0..=d {
                    f[j]=self.add(self.mul(f[j],x),poly[d*(d+1)/2+d-j]);
                }
            }
            let hits=self.roots(f);
            if x==0 || self.q<=49 {assert_eq!(hits,scan(&f));}
            count+=wt*hits;
        }
        count as I
    }
    fn hyper(&self,f:&[U])->I {
        let mut count=if f.len()==8 {1} else {self.square[*f.last().unwrap()]};
        for x in 0..self.q {
            count+=self.square[self.polynomial(f,x)];
        }
        count
    }
}
fn rank(p:U,mut rows:Vec<Vec<U>>)->U {
    let mut k=0;
    for c in 0..rows[0].len() {
        let Some(i)=(k..rows.len()).find(|&j|rows[j][c]!=0) else {continue};
        rows.swap(i,k);
        for j in k+1..rows.len() {
            let (a,b)=(rows[k][c],rows[j][c]);
            if b==0 {continue;}
            for t in c..rows[j].len() {
                rows[j][t]=(a*rows[j][t]+(p-b)*rows[k][t])%p;
            }
        }
        k+=1;
    }
    k
}
fn monomials(d:U)->Vec<[U;3]> {
    (0..=d).flat_map(|x|(0..=d-x).map(move |y|[x,y,d-x-y])).collect()
}
fn check_smooth(p:U,f:&[U]) {
    assert_eq!(f.len(),15);
    // Degree-eight gradient span by coefficient matching, with x-major row order.
    let mut rows=Vec::new();
    for exp in monomials(8) {
        let mut row=Vec::new();
        for m in monomials(5) {
            for j in 0..3 {
                if (0..3).any(|k| exp[k]<m[k]) {row.push(0); continue;}
                let mut e=[0;3];
                for k in 0..3 { e[k]=exp[k]-m[k]; }
                e[j]+=1;
                let d=4-e[2];
                row.push(f[d*(d+1)/2+e[0]]*e[j]%p);
            }
        }
        rows.push(row);
    }
    assert_eq!(rank(p,rows),45);
}
fn check_branch(p:U,f:&[U]) {
    assert!([8,9].contains(&f.len()) && f.last().unwrap()!=&0);
    let d=f.len()-1;
    let mut rows=Vec::new();
    let derivative:Vec<_>=(1..=d).map(|k|k*f[k]%p).collect();
    for v in [f,derivative.as_slice()] {
        for i in 0..=2*d-1-v.len() {
            let mut row=vec![0;2*d-1];
            row[i..i+v.len()].copy_from_slice(v);
            rows.push(row);
        }
    }
    assert_eq!(rank(p,rows),2*d-1);
}
fn effective(p:I,[x,y,z]:Counts)->I {
    assert!(x>=0 && y>=x && z>=x && (y-x)%2==0 && (z-x)%3==0);
    x*(x+1)*(x+2)/6+x*(y-x)/2+(z-x)/3-p*x
}
fn verify_counts(p:I,n:Counts,abc:Counts,r:I) {
    let [x,y,z]=n;
    let a=x-p-1;
    let b=(y-p*p-1+a*a)/2;
    let c=(z-p.pow(3)-1-a.pow(3)+3*a*b)/3;
    assert_eq!([a,b,c],abc);
    assert_eq!(2*b,y-p*p-1+a*a);
    assert_eq!(3*c,z-p.pow(3)-1-a.pow(3)+3*a*b);
    assert_eq!(effective(p,n),r);
}
fn decode(s:&str,p:U)->Vec<U> {
    s.chars().map(|c| c.to_digit(p as u32).unwrap() as U).collect()
}


fn main() {
    for p in [5_usize,7,11,13,17] {
        let fields:Vec<_>=(1..=3).map(|n|Field::new(p,n)).collect();
        let mut targets=BTreeSet::new();
        let mut hyper=BTreeSet::new();
        let mut planes=0;
        let mut same=0;
        let mut previous=None;
        let mut ids=BTreeSet::new();
        for i in 0..4 {
            let data=std::fs::read_to_string(format!("p{p}_{i:02b}.csv")).unwrap();
            for s in data.lines().skip(1) {
                let row:Vec<_>=s.split(',').collect();
                assert_eq!(row.len(),8);
                let v=|j:U|row[j].parse::<I>().unwrap();
                let (pp,a,b,c)=(p as I,v(2),v(3),v(4));
                assert_eq!(2*a.rem_euclid(2)+b.rem_euclid(2),i);
                let (r,t)=(v(5),pp.pow(3)+1-a*(pp*pp+1)+b*(pp+1)-c);
                let abc=[a,b,c];
                let n=[pp+1+a,pp*pp+1+2*b-a*a,pp.pow(3)+1+3*c-3*a*b+a.pow(3)];
                assert!(targets.insert(n) && c%pp!=0);
                assert_eq!(r,pp.pow(3)+1+a*(pp*pp+1)+b*(pp+1)+c);
                for order in [r,t] {
                    assert!(order>1 && (2..order).all(|k| order%k!=0));
                }
                if row[1]=="+" {
                    assert!(ids.insert(v(0)) && previous.is_none() && (a>0 || (a==0 && c>0)));
                    previous=Some((v(0),[-a,b,-c],t,r));
                } else {
                    assert_eq!(row[1],"-");
                    assert_eq!(previous.take(),Some((v(0),abc,r,t)));
                }
                if row[6]!="-" {
                    let f=decode(row[6],p);
                    check_smooth(p,&f);
                    let actual=std::array::from_fn(|k|fields[k].plane(&f));
                    assert_eq!(actual,n);
                    verify_counts(pp,actual,abc,r);
                    planes+=1;
                }
                if row[7]!="-" {
                    let f=decode(row[7],p);
                    check_branch(p,&f);
                    let actual=std::array::from_fn(|k|fields[k].hyper(&f));
                    assert_eq!(actual,n);
                    verify_counts(pp,actual,abc,r);
                    let other=[2*(pp+1)-n[0],n[1],2*(pp.pow(3)+1)-n[2]];
                    assert_eq!(effective(pp,other),t);
                    assert!(hyper.insert(n));
                    if row[6]!="-" {same+=1;}
                }
            }
        }
        assert!(ids.iter().copied().eq(1..=ids.len() as I));
        assert!(previous.is_none() && !targets.is_empty());

        println!("p={p} targets={} plane={planes} hyper={} same_polynomial={same}",targets.len(),hyper.len());
    }
}
