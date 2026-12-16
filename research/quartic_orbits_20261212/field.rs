//! Base-p digit encodings, constant coefficient first.
pub type U = usize;
pub fn digits(mut n:U,p:U,d:U)->Vec<U> {
    (0..d).map(|_| {let x=n%p; n/=p; x}).collect()
}
pub struct Field {
    pub p:U, pub q:U, pub n:U, pub poly:Vec<U>,
    sum:Vec<U>, product:Vec<U>, pub neg:Vec<U>
}
impl Field {
    pub fn new(p:U,n:U,alt:bool)->Self {
        let q=p.pow(n as u32);
        let poly = if n==1 {vec![0]} else {
            (0..q).map(|x|digits(x,p,n)).filter(|v|
                (0..p).all(|x|v.iter().rev().fold(1,|s,&c|(s*x+c)%p)!=0)
            ).nth(U::from(alt)).unwrap()
        };
        let parts:Vec<_>=(0..q).map(|v|digits(v,p,n)).collect();
        let encode=|v:&[U]| v[..n].iter().rev().fold(0,|s,&u|s*p+u%p);
        let mut sum=vec![0;q*q];
        let mut product=vec![0;q*q];
        let mut neg=vec![0;q];
        for i in 0..q {
            for j in 0..q {
                let mut a=[0;3];
                let mut b=[0;5];
                for k in 0..n {
                    a[k]=parts[i][k]+parts[j][k];
                    for l in 0..n {b[k+l]+=parts[i][k]*parts[j][l];}
                }
                for k in (n..2*n-1).rev() {
                    for l in 0..n { b[k-n+l]+= (p-b[k]%p)*poly[l]; }
                }
                sum[i*q+j]=encode(&a);
                if sum[i*q+j]==0 { neg[i]=j; }
                product[i*q+j]=encode(&b);
            }
            if i>0 {
                let mut row=product[i*q..(i+1)*q].to_vec();
                row.sort_unstable();
                assert!(row.into_iter().eq(0..q));
            }
        }
        Self {p,q,n,poly,sum,product,neg}
    }
    pub fn add(&self,x:U,y:U)->U {self.sum[x*self.q+y]}
    pub fn mul(&self,x:U,y:U)->U {self.product[x*self.q+y]}
    pub fn pow(&self,x:U,k:U)->U { (0..k).fold(1,|v,_|self.mul(v,x)) }
    pub fn value(&self,v:&[U],x:U)->U {
        v.iter().rev().fold(0,|s,&c|self.add(self.mul(s,x),c))
    }
    pub fn reps(&self)->Vec<(U,U)> {
        let mut seen=vec![false;self.q];
        let mut rows=Vec::new();
        for i in 0..self.q {
            if seen[i] {continue;}
            let mut y=i;
            let mut k=0;
            loop {
                assert!(!seen[y]);
                seen[y]=true;
                k+=1;
                y=self.pow(y,self.p);
                if y==i { break; }
            }
            assert!(k==1 || k==self.n);
            rows.push((i,k));
        }
        assert_eq!(rows.iter().map(|v| v.1).sum::<U>(),self.q);
        rows
    }
}
