// Unmodified field.rs and poly.rs of tools/generalized-rootfinder are included by path
// (the crate itself needs the full `crypto` lib, whose build was OOM-killed here).
mod solver {
    #[path = "/home/user/crypto/tools/generalized-rootfinder/src/field.rs"]
    pub mod field;
    #[path = "/home/user/crypto/tools/generalized-rootfinder/src/poly.rs"]
    pub mod poly;
}
use solver::{field::{op_tally, Field}, poly::{self, SplitBudget}};
use num_bigint::BigUint as N;
use std::time::Instant;

struct Sm(u64);
impl Sm { fn next(&mut self)->u64{ self.0=self.0.wrapping_add(0x9E3779B97F4A7C15); let mut z=self.0; z=(z^(z>>30)).wrapping_mul(0xBF58476D1CE4E5B9); z=(z^(z>>27)).wrapping_mul(0x94D049BB133111EB); z^(z>>31)} }
fn mm(a:u128,b:u128,p:u128)->u128{ (a*b)%p } // p < 2^61 so product < 2^122
fn pw(mut a:u128,mut e:u128,p:u128)->u128{let mut r=1;while e>0{if e&1==1{r=mm(r,a,p)}a=mm(a,a,p);e>>=1}r}
fn pmul(a:&[u128],b:&[u128],p:u128)->Vec<u128>{let mut o=vec![0u128;a.len()+b.len()-1];for(i,x)in a.iter().enumerate(){for(j,y)in b.iter().enumerate(){o[i+j]=(o[i+j]+mm(*x,*y,p))%p}}o}
fn nonres(s:&mut Sm,p:u128,used:&mut Vec<u128>)->u128{loop{let n=(s.next() as u128)%p;if n!=0&&!used.contains(&n)&&pw(n,(p-1)/2,p)==p-1{used.push(n);return n}}}
fn main(){
    let t=std::fs::read_to_string(std::env::args().nth(1).unwrap()).unwrap();
    let mut seedmap=std::collections::BTreeMap::new();
    for line in t.lines(){ if let Some((k,v))=line.split_once("\": "){ let k=k.trim().trim_start_matches('"'); let v=v.trim().trim_end_matches(',').trim(); if let Ok(x)=v.parse::<u64>(){seedmap.insert(k.to_string(),x);} } }
    for &p in &[2147483647u128, 2305843009213693951u128]{
        let f=Field::prime(N::from(p),None).unwrap();
        for &d in &[32usize,64,128,256]{
            for tag in ["0","1","2","3","4","neg"]{
                let key=format!("{p}-{d}-{tag}"); if let Some(c)=std::env::args().nth(2){ if c!=key {continue} }
                let seed=*seedmap.get(&key).expect(&key);
                let mut s=Sm(seed);
                let mut planted:Vec<u128>=vec![];
                let mut poly:Vec<u128>=vec![1];
                let mut used=vec![];
                if tag=="neg" {
                    for _ in 0..d/2 { let n=nonres(&mut s,p,&mut used); poly=pmul(&poly,&[(p-n)%p,0,1],p); }
                } else {
                    let nl=d-2;
                    while planted.len()<nl { let r=(s.next() as u128)%p; if !planted.contains(&r){planted.push(r)} }
                    for &r in &planted { poly=pmul(&poly,&[(p-r)%p,1],p); }
                    let n=nonres(&mut s,p,&mut used); poly=pmul(&poly,&[(p-n)%p,0,1],p);
                }
                planted.sort();
                let coeffs:Vec<N>=poly.iter().map(|&c|N::from(c)).collect();
                let mut res=vec![];
                let reps:usize=std::env::var("REPS").ok().and_then(|x|x.parse().ok()).unwrap_or(2);
                for rep in 0..reps {
                    let mut b=SplitBudget{remaining:1_000_000,state:seed|1};
                    let (m0,i0)=op_tally(); let t0=Instant::now();
                    let r=poly::roots(&f,coeffs.clone(),1<<20,1024,&mut b);
                    let wall=t0.elapsed().as_secs_f64(); let (m1,i1)=op_tally();
                    let mut roots:Vec<u128>=match &r{Ok(v)=>v.iter().map(|x|{let d=x.to_u64_digits();(d.get(0).copied().unwrap_or(0) as u128)|((d.get(1).copied().unwrap_or(0) as u128)<<64)}).collect(),Err(_)=>vec![]};
                    roots.sort();
                    res.push((rep,r.is_ok(),roots,m1-m0,i1-i0,wall));
                }
                for (rep,ok,roots,m,i,w) in &res{
                    let eq= if tag=="neg" {roots.is_empty()} else {*roots==planted};
                    let rl=if *rep==0 {format!(",\"roots\":{:?}",roots)} else {String::new()}; let same0= *roots==res[0].2;
                    println!("{{\"p\":{p},\"d\":{d},\"poly\":\"{tag}\",\"rep\":{rep},\"seed\":{seed},\"ok\":{ok},\"nroots\":{},\"expected_roots\":{},\"match\":{eq},\"muls\":{m},\"invs\":{i},\"wall_s\":{w:.9},\"same_as_rep0\":{same0}{rl}}}",roots.len(),planted.len());
                }
                let aa= res.iter().all(|r|r.2==res[0].2 && r.3==res[0].3 && r.4==res[0].4);
                println!("{{\"aa\":\"{key}\",\"identical_roots_counts\":{aa}}}");
                eprintln!("{key} done {:.2}s muls {}",res[0].5,res[0].3);
            }
        }
    }
}
