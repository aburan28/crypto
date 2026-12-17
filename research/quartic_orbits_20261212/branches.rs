//! Irreducible septic and cubic-quintic branch models.
include!("lib.rs");
use std::collections::HashMap;
struct Evaluator<'a> {
    f:&'a Field, roots:Vec<U>, low:Vec<u16>, high:Vec<u16>, wt:Vec<U>, cubic:Vec<U>
}
impl<'a> Evaluator<'a> {
    fn new(f:&'a Field,cubic:&[U],d:U)->Self {
        let p=f.p;
        let sites=f.reps();
        let mut roots=vec![0;f.q];
        for t in 0..f.q {roots[f.mul(t,t)]+=1;}
        let mut low=Vec::new();
        let mut high=Vec::new();
        for v in 0..p.pow(3) {
            let mut l=digits(v,p,3);
            let mut h=digits(v,p,3);
            if d==5 {h.truncate(2);}
            if d==7 {
                l.insert(0,1);
                if p!=7 {h[2]=0;}
            }
            h.push(1);
            assert_eq!(l.len()+h.len(),d+1);
            for &(x,_) in &sites {
                low.push(f.value(&l,x) as u16);
                high.push(f.mul(f.pow(x,l.len()),f.value(&h,x)) as u16);
            }
        }
        let mult=sites.iter().map(|&(x,_)| if d==5 {f.value(cubic,x)} else {1}).collect();
        Self {f,roots,low,high,wt:sites.iter().map(|v|v.1).collect(),cubic:mult}
    }
    fn count(&self,d:U,j:U,i:U)->Option<U> {
        let width=self.wt.len();
        let mut n=if d==5 {2} else {1};
        for k in 0..width {
            let x=self.f.add(self.low[j*width+k] as U,self.high[i*width+k] as U);
            if x==0 {return None;}
            n+=self.wt[k]*self.roots[self.f.mul(self.cubic[k],x)];
        }
        Some(n)
    }
}
fn run(p:U) {
    let list=targets::list(p as i64);
    let mut todo=HashMap::new();
    for (i,t) in list.iter().enumerate() {
        if t.abc[1]%2!=0 {todo.insert(t.n,i);}
    }
    let fs=fields(p);
    let cubic=(0..p.pow(3)).map(|i| {
        let mut f=digits(i,p,3);f.push(1);f
    }).find(|v|(0..p).all(|x|fs[0].value(v,x)!=0)).unwrap();
    let ns=(2..p).find(|c|(1..p).all(|x|x*x%p!=*c)).unwrap();
    let mut answers=vec!["-".to_string();list.len()];
    let mut mult=vec![0_usize;list.len()/2];
    let mut image=vec![false;p];
    for x in 1..p {image[power(x,7,p)]=true;}
    assert!(image[1..].iter().all(|&v|v));
    for d in [5,7] {
        let tables:Vec<_>=fs.iter().map(|f|Evaluator::new(f,&cubic,d)).collect();
        let hi=if d==7 && p==7 {p.pow(3)} else {p*p};
        let mut hits=0;
        let mut irr=0;
        let mut seen=0;
        for i in 0..hi {
            for j in 0..p.pow(3) {
                seen+=1;
                let Some(x)=tables[0].count(d,j,i) else {continue;};
                let Some(y)=tables[1].count(d,j,i) else {continue;};
                let Some(z)=tables[2].count(d,j,i) else {continue;};
                irr+=1;
                let n=[x as i64,y as i64,z as i64];
                if let Some(&k)=todo.get(&n) {
                    mult[k/2]+=1;
                    if answers[k]!="-" {continue;}
                    assert_eq!(list[k].abc[0].rem_euclid(2),i64::from(d==7));
                    let v=j+i*p.pow(3);
                    let mut g=if d==7 {
                        let mut f=digits(v*p+1,p,7);f.push(1);f
                    } else {
                        let mut f=digits(v,p,5);f.push(1);
                        let mut prod=vec![0;9];
                        for u in 0..4 {for w in 0..6 {prod[u+w]=(prod[u+w]+cubic[u]*f[w])%p;}}
                        prod
                    };
                    assert!(smooth::squarefree(p,&g));
                    answers[k]=code(&g);
                    for t in &mut g {*t=*t*ns%p;}
                    answers[k^1]=code(&g);
                    hits+=1;
                }
            }
        }
        let factor=if d==5 {1} else if p==7 {p-1} else {p*(p-1)};
        let recovered=irr*factor;
        assert_eq!(recovered,(p.pow(d as u32)-p)/d);
        println!("  degree={d} candidates={seen} irreducible={irr} mass={recovered} orbits={hits}");
    }
    std::fs::write(format!("freq{p}.csv"),mult.iter().map(|i|format!("{i}\n")).collect::<String>()).unwrap();
    std::fs::write(format!("h{p}.csv"),answers.join("\n")+"\n").unwrap();
}
fn main(){for arg in std::env::args().skip(1) {run(arg.parse().unwrap());}}
