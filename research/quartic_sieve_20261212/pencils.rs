type U=usize;
type I=i64;
include!("generator.rs");
const AUX:[U;6]=[5,13,17,29,37,41];

fn inv(x:U,p:U)->U{(1..p).find(|k|k*x%p==1).unwrap()}
fn diff(v:&[U],p:U)->Vec<U>{(1..v.len()).map(|i|i*v[i]%p).collect()}
fn trim(v:&mut Vec<U>){while v.last()==Some(&0){v.pop();}}
fn rem(mut f:Vec<U>,g:&[U],p:U)->Vec<U>{
    let i=inv(*g.last().unwrap(),p);
    trim(&mut f);
    while f.len()>=g.len(){
        let k=f.len()-g.len();
        let t=p-f.last().unwrap()*i%p;
        for j in 0..g.len(){f[k+j]=(f[k+j]+t*g[j])%p;}
        trim(&mut f);
    }
    f
}
fn simple(f:&[U],p:U)->bool{
    let (mut a,mut b)=(f.to_vec(),diff(f,p));
    trim(&mut b);
    while !b.is_empty(){let c=rem(a,&b,p);a=b;b=c;}
    a.len()==1
}
fn det(mut mat:Vec<Vec<U>>,p:U)->U{
    let n=mat.len();
    let mut t=1;
    for j in 0..n{
        let Some(k)=(j..n).find(|&i|mat[i][j]!=0) else{return 0;};
        if j!=k {mat.swap(j,k);t=p-t;}
        t=t*mat[j][j]%p;
        let v=inv(mat[j][j],p);
        for i in j+1..n{
            let c=p-v*mat[i][j]%p;
            for h in j..n{mat[i][h]=(mat[i][h]+c*mat[j][h])%p;}
        }
    }
    t
}
fn times(f:&[U],g:&[U],p:U)->Vec<U>{
    let mut out=vec![0;f.len()+g.len()-1];
    for (i,x) in f.iter().enumerate(){for (j,y) in g.iter().enumerate(){
        out[i+j]=(out[i+j]+x*y)%p;
    }}
    out
}
fn morse(f:&[U],p:U)->bool{
    let d=diff(f,p);
    let mut h=vec![1];
    let mut rows=vec![];
    for _ in 0..7{
        h.resize(7,0);
        rows.push(h.clone());
        h=rem(times(&h,f,p),&d,p);
    }
    let good=simple(&d,p) && det(rows,p)!=0;
    // Degree-seven resultant in the constant parameter by interpolation.
    let mut poly=vec![0;8];
    for t in 0..8{
        let mut ft=f.to_vec();ft[0]=t;
        let mut syl=vec![];
        for v in [&ft,&d]{
            for j in 0..=15-v.len(){
                let mut row=vec![0;15];row[j..j+v.len()].copy_from_slice(v);
                syl.push(row);
            }
        }
        let mut l=vec![1];
        let mut value=det(syl,p);
        for a in 0..8{
            if a==t {continue;}
            l=times(&l,&[p-a,1],p);
            value=value*inv(t+p-a,p)%p;
        }
        for j in 0..8{poly[j]=(poly[j]+value*l[j])%p;}
    }
    assert_ne!(poly[7],0);
    assert_eq!(good,simple(&poly,p));
    for t in 0..p{
        let mut ft=f.to_vec();ft[0]=t;
        let val=poly.iter().rev().fold(0,|v,&a|(v*t+a)%p);
        assert_eq!(val!=0,simple(&ft,p));
    }
    good
}

struct Residues {p:U,n:U,q:U,coeff:Vec<U>}
impl Residues {
    fn new(p:U,n:U)->Self{
        let q=p.pow(n as u32);
        let coeff=if n==1 {vec![0]}else{
            (1..q).map(|k|expand(k,p,n)).find(|v|(0..p).all(|x|
                v.iter().rev().fold(1,|t,a|(t*x+a)%p)!=0)).unwrap()
        };
        Self{p,n,q,coeff}
    }
    fn mul(&self,mut x:U,y:U)->U{
        let (p,n)=(self.p,self.n);
        let mut w=[0;5];
        for i in 0..n{
            let mut b=y;
            for j in 0..n{w[i+j]+=x%p*(b%p);b/=p;}
            x/=p;
        }
        for i in (n..2*n-1).rev(){
            for j in 0..n{w[i-n+j]+=(p-w[i]%p)*self.coeff[j];}
        }
        w[..n].iter().rev().fold(0,|u,v|u*p+v%p)
    }
    fn add(&self,x:U,y:U)->U{x-x%self.p+(x%self.p+y)%self.p}
    fn counts(&self,f:&[U],c:&Check)->Vec<I>{
        let mut n=vec![2;self.p];
        let mut square=vec![0;self.q];
        for x in 0..self.q{square[self.mul(x,x)]+=1;}
        for x in 0..self.q {
            let v=f.iter().rev().fold(0,|t,&a|self.add(self.mul(t,x),a));
            for t in 0..self.p{n[t]+=square[self.add(v,t)];}
        }
        let mut m=vec![2;self.p];
        for &(x,wt) in &c.xs {
            let v=c.polynomial(f,x);
            for t in 0..self.p{m[t]+=wt as I*c.square[c.add(v,t)];}
        }
        assert_eq!(n,m);n
    }
}
fn pairs(p:U,l:U)->Vec<(I,I)>{
    (1..l).filter_map(|x|{
        let y=p*inv(x,l)%l;
        (x<y).then_some((x as I,y as I))
    }).collect()
}
fn statistic(p:I,[a,b,c]:[I;3],aux:U)->bool{
    let l=aux as I;
    let f=|t:I|[a,b,c,p*b,p*p*a,p.pow(3)].into_iter().fold(1,|v,u|(v*t+u).rem_euclid(l));
    let roots:Vec<_>=(1..l).filter(|&t|f(t)==0).collect();
    let full=roots.len()==6 && roots.iter().all(|t|(t*t-p)%l!=0);
    let split=pairs(p as U,aux).iter().filter(|&&(x,y)|{
        let w=(x+y)%l;
        (w.pow(3)+a*w*w+(b-3*p)*w+c-2*p*a)%l==0
    }).count();
    assert_eq!(full,split==3);full
}
fn main(){
    let mut total=[0;2];
    let mut success=[0;2];
    let mut singular=0;
    for p in [11,13,17,19,23,29,31]{
        let fields:Vec<_>=(1..=3).map(|n|(Residues::new(p,n),Check::new(p,n))).collect();
        let mut nums=vec![];
        for l in AUX{
            if l==p{nums.push(0);continue;}
            let m=pairs(p,l);
            let fixed=(1..l).filter(|x|x*x%l==p%l).count();
            let k=(l-1-fixed)/2;
            let mut cnt=0;
            for i in 0..m.len(){for j in i+1..m.len(){for _ in j+1..m.len(){cnt+=1;}}}
            assert_eq!(cnt,k*(k-1)*(k.saturating_sub(2))/6);
            nums.push(cnt);
        }
        println!("p={p} split_numerators={nums:?}");
        for (j,exponents) in [vec![1],vec![2],vec![1,3],vec![]].iter().enumerate(){
            let mut f=vec![0;9];f[8]=1;
            for &e in exponents{f[e]=1;}
            let flag=morse(&f,p);
            if j==0{assert!(flag);}
            if j==3{assert!(!flag);}
            let ns:Vec<_>=fields.iter().map(|(r,c)|r.counts(&f,c)).collect();
            let mut hits=[0;6];
            let mut bad=0;
            for t in 0..p{
                f[0]=t;
                if !simple(&f,p){bad+=1;continue;}
                let q=p as I;
                let a=ns[0][t]-q-1;
                let b2=ns[1][t]-q*q-1+a*a;
                assert_eq!(b2%2,0);
                let b=b2/2;
                let c3=ns[2][t]-q.pow(3)-1-a.pow(3)+3*a*b;
                assert_eq!(c3%3,0);
                for (i,l) in AUX.into_iter().enumerate(){
                    if l!=p && statistic(q,[a,b,c3/3],l){hits[i]+=1;}
                }
            }
            println!("  pencil={j} morse={flag} singular={bad} split={hits:?}");
            total[flag as U]+=p-bad;
            singular+=bad;
            success[flag as U]+=hits.iter().sum::<U>();
        }
    }
    println!("smooth_nonmorse_morse={total:?} split_incidence={success:?} singular={singular}");
}
