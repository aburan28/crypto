//! Witness search in the order specified by MODEL.md. Field operations adapted from L9.
mod powers;
type Z = i64;
fn prime(n:Z)->bool { n>=2 && (2..=n.isqrt()).all(|d| n%d!=0) }
struct Field {
    p: Z,
    n: usize,
    lower: [Z;3],
}

impl Field {
    fn digits(&self, mut x: Z) -> [Z;3] {
        let mut v=[0;3];
        for a in &mut v[..self.n] { *a=x%self.p; x/=self.p; }
        v
    }

    fn encode(&self, v: &[Z]) -> Z {
        v[..self.n].iter().rev().fold(0,|s,x| s*self.p+x.rem_euclid(self.p))
    }

    fn sum(&self, x: Z, y: Z) -> Z {
        let a=self.digits(x);
        let b=self.digits(y);
        self.encode(&[a[0]+b[0],a[1]+b[1],a[2]+b[2]])
    }

    fn mul(&self, x: Z, y: Z) -> Z {
        let (a,b)=(self.digits(x),self.digits(y));
        let mut out=[0;5];
        for i in 0..self.n {
            for j in 0..self.n { out[i+j]+=a[i]*b[j]; }
        }
        for i in (self.n..2*self.n-1).rev() {
            for j in 0..self.n { out[i-self.n+j]-=out[i]*self.lower[j]; }
        }
        self.encode(&out)
    }


    fn count(&self, f:&[Z])->Z {
        let size = self.p.pow(self.n as u32);
        let mut squares = vec![0;size as usize];
        for y in 0..size { squares[self.mul(y,y) as usize]+=1; }
        // Monic odd degree has one point at infinity. Monic even degree has two.
        let mut total = 1+Z::from(f.len()==9);
        for x in 0..size {
            let rhs = f.iter().rev().fold(0,|v,&u| self.sum(self.mul(v,x),u));
            total+=squares[rhs as usize];
        }
        total
    }
}
fn monic(mut i:Z,d:usize,p:Z)->Vec<Z> {
    let mut f=Vec::new();
    for _ in 0..d { f.push(i%p); i/=p; }
    f.push(1);
    f
}
fn divides(f:&[Z],g:&[Z],p:Z)->bool {
    let mut rem=f.to_vec();
    for i in (0..=f.len()-g.len()).rev() {
        let lead=rem[i+g.len()-1];
        for (j,&u) in g.iter().enumerate() {
            rem[i+j]=(rem[i+j]-lead*u).rem_euclid(p);
        }
    }
    rem.iter().all(|&a|a==0)
}
fn effective(p:Z,[x,y,z]:[Z;3])->Z {
    x*(x+1)*(x+2)/6+x*(y-x)/2+(z-x)/3-p*x
}
fn search(d:usize)->bool {
    for p in [5_i64,7,11,13,17] {
        let factors:Vec<Vec<Vec<Z>>> = (1..=3).map(|k|
            (0..p.pow(k as u32)).map(|i|monic(i,k,p)).collect()).collect();
        let fields:Vec<Field> = (1..=3).map(|n| {
            let poly = factors[n-1].iter().find(|g| n==1 ||
                (0..p).all(|x|g.iter().rev().fold(0,|v,&a|(v*x+a)%p)!=0)).unwrap();
            let mut lower=[0;3];
            lower[..n].copy_from_slice(&poly[..n]);
            Field {p,n,lower}
        }).collect();
        let limit = 20000.min(p.pow(d as u32));
        for i in 0..limit {
            let f=monic(i,d,p);
            if factors[..2].iter().flatten().any(|g| divides(&f,g,p)) { continue; }
            let cub=factors[2].iter().find(|g| divides(&f,g,p));
            if cub.is_some()!=(d==8) { continue; }
            let n:[Z;3] = std::array::from_fn(|j| fields[j].count(&f));
            let a=n[0]-p-1;
            let b=(a*a+n[1]-p*p-1)/2;
            let c=(n[2]-p.pow(3)-1-a.pow(3)+3*a*b)/3;
            assert_eq!(2*b,a*a+n[1]-p*p-1);
            assert_eq!(3*c,n[2]-p.pow(3)-1-a.pow(3)+3*a*b);
            assert_eq!((a.rem_euclid(2),b.rem_euclid(2),c.rem_euclid(2)),((d%2) as Z,1,1));
            let center = p.pow(3)+1+b*(p+1);
            let offset = a*(p*p+1)+c;
            let (r,t)=(center+offset,center-offset);
            let twist = [2*(p+1)-n[0],n[1],2*(p.pow(3)+1)-n[2]];
            assert_eq!(r,effective(p,n));
            assert_eq!(t,effective(p,twist));
            if c%p!=0 && prime(r) && prime(t) && powers::drops(p,a,b,c)==(false,false) {
                assert!(!powers::seventh(p).contains(&(a.abs(),b,if a<0 {-c} else {c})));
                println!("degree={d} p={p} index={i} f={f:?} cubic={cub:?}");
                println!("  extensions={:?},{:?} counts={n:?} twist={twist:?} (a,b,c)=({a},{b},{c}) orders=({r},{t})",
                    fields[1].lower,fields[2].lower);
                return true;
            }
        }
        println!("degree={d} p={p} no match in {limit}");
    }
    false
}
fn main() {
    for d in [7,8] { println!("degree={d} found={}",search(d)); }
}
