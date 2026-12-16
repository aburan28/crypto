//! Marked grids, diagonal orbits and active prefixes.
include!("lib.rs");

struct Table<'a> {
    f:&'a Field, sites:Vec<(U,U)>, cube:Vec<u8>, block:U,
    low:Vec<u16>, high:Vec<u16>, adj:Vec<(U,U)>, infinity:Vec<U>,
}
impl<'a> Table<'a> {
    fn new(f:&'a Field)->Self {
        let (p,q)=(f.p,f.q);
        let sites=f.reps();
        // Number of y with y^3 + u y + v = 0.
        let mut cube=vec![0;q*q];
        for u in 0..q {
            for y in 0..q {
                let v=f.neg[f.mul(y,f.add(u,f.mul(y,y)))];
                cube[u*q+v]+=1;
            }
        }
        let block=if f.n<3 {p.pow(5)} else {p*p};
        let table=|size:U,shift:U|{
            let mut out=Vec::with_capacity(size*sites.len());
            for i in 0..size {
                let v=digits(i*shift,p,5);
                for &(x,_) in &sites {out.push(f.value(&v,x) as u16);}
            }
            out
        };
        let low=table(block,1);
        let high=if f.n==3 {table(p.pow(3),block)} else {vec![]};
        Self {f,sites,cube,block,low,high,adj:vec![],infinity:vec![]}
    }
    fn prepare(&mut self,a:U,c:U) {
        let f=self.f;
        let (p,q)=(f.p,f.q);
        let v=digits(c,p,4);
        self.infinity=vec![1;p];
        for y in 0..q {
            let d=f.neg[f.mul(y,f.add(f.mul(a,y),v[3]))];
            if d<p {self.infinity[d]+=1;}
        }
        self.adj.clear();
        let third=power(3,p-2,p);
        for &(x,_) in &self.sites {
            let h=f.mul(f.mul(a,third),f.mul(x,x));
            let b=f.value(&v,x);
            let sq=f.mul(h,h);
            let u=f.add(b,f.neg[f.mul(3,sq)]);
            let shift=f.mul(h,f.add(f.mul(2,sq),f.neg[b]));
            self.adj.push((u*q,shift));
        }
    }
    #[inline]
    fn count(&self,d:U,d4:U)->U {
        let w=self.sites.len();
        let i=(d%self.block)*w;
        let low=&self.low[i..i+w];
        let mut n=self.infinity[d4];
        let f=self.f;
        if f.n<3 {
            for ((&v,&(start,k)),&(_,wt)) in low.iter().zip(&self.adj).zip(&self.sites) {
                n+=wt*self.cube[start+f.add(k,v as U)] as U;
            }
        } else {
            let j=d/self.block*w;
            for (((&v,&h),&(start,k)),&(_,wt)) in low.iter().zip(&self.high[j..j+w]).zip(&self.adj).zip(&self.sites) {
                n+=wt*self.cube[start+f.add(k,f.add(h as U,v as U))] as U;
            }
        }
        n
    }
}
fn equation(p:U,a:U,c:U,d:U)->Form {
    let mut g=[0;15];
    g[pos(0,3)]=1; g[pos(2,2)]=a;
    for (i,u) in digits(c,p,4).into_iter().enumerate() {g[pos(i,1)]=u;}
    for (i,u) in digits(d,p,5).into_iter().enumerate() {g[pos(i,0)]=u;}
    g
}
fn run(p:U) {
    let targets=targets::list(p as i64);
    let mut need=Need::new(&targets,false);
    let fields=fields(p);
    let mut table:Vec<_>=fields.iter().map(Table::new).collect();
    let mut checked=0;
    let mut total=0;
    let mut multi=0;
    let mut second=0;
    let mut third=0;
    let mut mass=0;
    let mut expected=0;
    let mut out=String::new();
    for (kind,a,c0,nc,d0,nd,cw,dw) in [
        (2,1,0,p.pow(3),0,p.pow(5),[4,3,2,1],[6,5,4,3,2]),
        (3,0,p.pow(3),p.pow(2),0,p.pow(5),[6,4,2,0],[9,7,5,3,1]),
        (4,0,0,p.pow(3),p.pow(4),p.pow(3),[8,5,2,0],[12,9,6,3,0])
    ] {
        expected+=nc*nd;
        let mut scale_mass=0;
        for c in c0..c0+nc {
            let stab=stabilizer(p,c,&cw);
            if stab.is_empty() {continue;}
            scale_mass+=(p-1)/stab.len();
            for t in &mut table { t.prepare(a,c); }
            let chunk=p.pow(4);
            for d in d0..d0+nd {
                let mut fixed=1;
                let mut least=true;
                for &t in &stab[1..] {
                    let e=weighted(p,d,&dw,t);
                    if e<d {least=false;break;}
                    if e==d {fixed+=1;}
                }
                if !least {continue;}
                total+=1;
                multi+=U::from(fixed>1);
                mass+=(p-1)/fixed;
                if need.left==0 {continue;}
                checked+=1;
                let d4=d/chunk;
                let x=table[0].count(d,d4);
                if x>=64 || need.first[x]==0 {continue;}
                second+=1;
                let y=table[1].count(d,d4);
                if y>=512 || need.pair[x*512+y]==0 {continue;}
                third+=1;
                let z=table[2].count(d,d4);
                need.accept(p,[x,y,z],checked,||equation(p,a,c,d));
            }
        }
        assert_eq!(scale_mass,nc);
        assert_eq!(mass,expected);
        let missing_odd=targets.chunks(2).enumerate().filter(|(j,t)|!need.orbits[*j] && t[0].abc[1]%2!=0).count();
        println!("  contact={kind} mass={mass} reps={total} symmetric={multi} evaluated={checked} n2={second} n3={third} positive_left={} orbits_left={} compatible_left={missing_odd} last_first={}",need.left,need.open,need.last_orbit);
    }
    for (t,f) in targets.iter().zip(need.forms.iter()) {
        let [a,b,c]=t.abc;
        out.push_str(&format!("{a},{b},{c},{}\n",label(f)));
    }
    std::fs::write(format!("m{p}.csv"),out).unwrap();
}
fn main() {
    for arg in std::env::args().skip(1) {run(arg.parse().unwrap());}
}
