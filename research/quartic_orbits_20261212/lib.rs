pub mod field;
pub mod roots;
pub mod powers;
pub mod targets;
pub mod smooth;
pub use field::{digits,Field,U};
pub use smooth::{Form,pos};
pub use targets::Target;
pub fn code(v:&[U])->String {v.iter().map(|&u|char::from_digit(u as u32, 17).unwrap()).collect()}
pub fn label(v:&Option<Form>)->String {v.as_ref().map_or("-".to_string(),|f|code(f))}
pub fn fields(p:U)->Vec<Field> {(1..=3).map(|n|Field::new(p,n,false)).collect()}
pub fn power(mut x:U,mut n:U,p:U)->U {
    let mut t=1;
    while n!=0 {if n%2==1 {t=t*x%p;} n/=2; x=x*x%p;}
    t
}
pub fn weighted(p:U,d:U,weights:&[U],t:U)->U {
    let mut s=0;
    let mut v=d;
    let mut w=1;
    for &j in weights {s+=w*((v%p)*power(t,j,p)%p); w*=p;v/=p;}
    s
}
// Lexicographic minimum for the first block, then its exact stabilizer.
pub fn stabilizer(p:U,v:U,weights:&[U])->Vec<U> {
    let mut out=Vec::new();
    for t in 1..p {
        let y=weighted(p,v,weights,t);
        if y<v {return vec![];}
        if y==v {out.push(t);}
    }
    out
}

pub struct Need {
    pub first:Vec<U>, pub pair:Vec<U>, pub keys:Vec<Vec<(U,U)>>,
    pub left:U, pub forms:Vec<Option<Form>>, pub orbits:Vec<bool>,
    pub open:U, pub last_orbit:U,
}
impl Need {
    pub fn new(list:&[Target],zero:bool)->Self {
        let mut v=Need {first:vec![0;64],pair:vec![0;64*512],keys:vec![vec![];64*512],
            left:0,forms:vec![None;list.len()],orbits:vec![false;list.len()/2],
            open:list.len()/2,last_orbit:0};
        for (i,t) in list.iter().enumerate() {
            if t.n.iter().any(|&u| u<0) || (t.n[0]==0)!=zero {continue;}
            let [x,y,z]=t.n.map(|u| u as U);
            assert!(x<64 && y<512);
            v.first[x]+=1;
            v.pair[x*512+y]+=1;
            v.keys[x*512+y].push((z,i));
            v.left+=1;
        }
        v
    }
    pub fn accept(&mut self,p:U,n:[U;3],steps:U,f:impl FnOnce()->Form) {
        let [x,y,z]=n;
        let j=x*512+y;
        if let Some(k)=self.keys[j].iter().position(|&(u,_)| u==z) {
            let form=f();
            if !smooth::smooth(p,&form) {return;}
            let (_,i)=self.keys[j].swap_remove(k);
            self.forms[i]=Some(form);
            self.left-=1;
            self.first[x]-=1;
            self.pair[j]-=1;
            if !self.orbits[i/2] {
                self.open-=1; self.orbits[i/2]=true;
                self.last_orbit=steps;
            }
        }
    }
}
