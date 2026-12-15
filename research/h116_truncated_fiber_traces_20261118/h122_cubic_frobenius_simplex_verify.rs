#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::Path;

use sha256_impl::sha256;

const MASTER_HEX: &str = "8f928b33e7a277fef2da1ca76ba3f7d98854f2872431377a010d281a332f1df2";

#[derive(Clone, Copy)]
struct Spec { p: u64, a: u64, b: u64, r: u64, order3: u64, kernel: usize }

const PANEL: [Spec; 4] = [
    Spec { p: 43, a: 1, b: 3, r: 47, order3: 79_148, kernel: 1_684 },
    Spec { p: 47, a: 1, b: 4, r: 59, order3: 103_604, kernel: 1_756 },
    Spec { p: 59, a: 1, b: 13, r: 67, order3: 204_484, kernel: 3_052 },
    Spec { p: 67, a: 1, b: 8, r: 79, order3: 299_884, kernel: 3_796 },
];

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct F([u64; 3]);

impl F {
    const Z: Self = Self([0, 0, 0]);
    const I: Self = Self([1, 0, 0]);
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum P { O, A(F, F) }

impl P {
    fn tuple(self) -> [u64; 6] {
        match self {
            Self::O => [u64::MAX; 6],
            Self::A(x, y) => [x.0[0], x.0[1], x.0[2], y.0[0], y.0[1], y.0[2]],
        }
    }
}

#[derive(Clone, Copy)]
struct Ec { p: u64, a: u64, b: u64, f: [u64; 3] }

impl Ec {
    fn addf(self, x: F, y: F) -> F { F(std::array::from_fn(|i| (x.0[i] + y.0[i]) % self.p)) }
    fn subf(self, x: F, y: F) -> F { F(std::array::from_fn(|i| (x.0[i] + self.p - y.0[i]) % self.p)) }
    fn negf(self, x: F) -> F { F(std::array::from_fn(|i| (self.p - x.0[i]) % self.p)) }
    fn mulf(self, x: F, y: F) -> F {
        let mut t = [0_u64; 5];
        for i in 0..3 { for j in 0..3 { t[i+j] = (t[i+j] + x.0[i] * y.0[j]) % self.p; } }
        let [c2,c1,c0]=self.f;
        let u3=[(self.p-c0)%self.p,(self.p-c1)%self.p,(self.p-c2)%self.p];
        let u4=[c2*c0%self.p,(c2*c1+self.p-c0)%self.p,(c2*c2+self.p-c1)%self.p];
        F(std::array::from_fn(|i| (t[i]+t[3]*u3[i]+t[4]*u4[i])%self.p))
    }
    fn pow(self, mut x:F, mut n:u64)->F { let mut z=F::I; while n>0 { if n&1==1 {z=self.mulf(z,x);} n>>=1; if n>0{x=self.mulf(x,x);} } z }
    fn inv(self,x:F)->Result<F,String>{if x==F::Z{Err("zero denominator".into())}else{Ok(self.pow(x,self.p*self.p*self.p-2))}}
    fn frob(self,x:F)->F{self.pow(x,self.p)}
    fn neg(self,p:P)->P{match p{P::O=>P::O,P::A(x,y)=>P::A(x,self.negf(y))}}
    fn fp(self,p:P)->P{match p{P::O=>P::O,P::A(x,y)=>P::A(self.frob(x),self.frob(y))}}
    fn on(self,p:P)->bool{match p{P::O=>true,P::A(x,y)=>self.mulf(y,y)==self.addf(self.addf(self.mulf(self.mulf(x,x),x),self.mulf(F([self.a,0,0]),x)),F([self.b,0,0]))}}
    fn plus(self,l:P,r:P)->Result<P,String>{
        let(P::A(x1,y1),P::A(x2,y2))=(l,r)else{return Ok(if l==P::O{r}else{l})};
        if x1==x2&&self.addf(y1,y2)==F::Z{return Ok(P::O)}
        let m=if l==r{
            let n=self.addf(self.mulf(F([3%self.p,0,0]),self.mulf(x1,x1)),F([self.a,0,0]));
            self.mulf(n,self.inv(self.mulf(F([2,0,0]),y1))?)
        }else{self.mulf(self.subf(y2,y1),self.inv(self.subf(x2,x1))?)};
        let x3=self.subf(self.subf(self.mulf(m,m),x1),x2);
        Ok(P::A(x3,self.subf(self.mulf(m,self.subf(x1,x3)),y1)))
    }
    fn det(self,p:P)->Result<u64,String>{
        let p1=self.fp(p);let p2=self.fp(p1);
        let(P::A(x0,y0),P::A(x1,y1),P::A(x2,y2))=(p,p1,p2)else{return Err("bad determinant row".into())};
        let a=self.addf(self.addf(self.mulf(x0,y1),self.mulf(x1,y2)),self.mulf(x2,y0));
        let b=self.addf(self.addf(self.mulf(y0,x1),self.mulf(y1,x2)),self.mulf(y2,x0));
        let d=self.subf(a,b);if d.0[1]!=0||d.0[2]!=0||d.0[0]==0{Err("bad determinant".into())}else{Ok(d.0[0])}
    }
    fn trace(self,p:P)->Result<P,String>{self.plus(self.plus(p,self.fp(p))?,self.fp(self.fp(p)))}
}

fn mpow(mut a:u64,mut n:u64,p:u64)->u64{let mut z=1;while n>0{if n&1==1{z=(z as u128*a as u128%p as u128)as u64}n>>=1;if n>0{a=(a as u128*a as u128%p as u128)as u64}}z}
fn character(x:u64,p:u64)->u8{if mpow(x,(p-1)/2,p)==1{0}else{1}}
fn irreducibles(p:u64)->Vec<[u64;3]>{let mut v=vec![];for c2 in 0..p{for c1 in 0..p{'c:for c0 in 0..p{for x in 0..p{if(mpow(x,3,p)+c2*mpow(x,2,p)+c1*x+c0)%p==0{continue 'c}}v.push([c2,c1,c0]);if v.len()==2{return v}}}}v}
fn hx(s:&[u8])->String{s.iter().map(|b|format!("{b:02x}")).collect()}
fn unhex(s:&str)->[u8;32]{assert_eq!(s.len(),64);std::array::from_fn(|i|u8::from_str_radix(&s[2*i..2*i+2],16).unwrap())}
fn seed(domain:&str,ids:&[u8])->[u8;32]{let mut v=domain.as_bytes().to_vec();v.push(0);v.extend_from_slice(&unhex(MASTER_HEX));v.extend_from_slice(ids);sha256(&v)}

fn enumerate(ec:Ec,expected:u64)->Result<BTreeMap<P,Vec<P>>,String>{
    let mut map:BTreeMap<P,Vec<P>>=BTreeMap::new();map.entry(P::O).or_default().push(P::O);
    let q=ec.p*ec.p*ec.p;let exp=(q+1)/4;let mut count=1_u64;
    for x2 in(0..ec.p).rev(){for x1 in(0..ec.p).rev(){for x0 in(0..ec.p).rev(){
        let x=F([x0,x1,x2]);let rhs=ec.addf(ec.addf(ec.mulf(ec.mulf(x,x),x),ec.mulf(F([ec.a,0,0]),x)),F([ec.b,0,0]));
        let y=ec.pow(rhs,exp);if ec.mulf(y,y)!=rhs{continue}
        let ys=if y==F::Z{vec![y]}else{vec![ec.negf(y),y]};
        for yy in ys{let p=P::A(x,yy);count+=1;if ec.fp(ec.fp(ec.fp(p)))!=p{return Err("F3 mismatch".into())}let t=ec.trace(p)?;match t{P::O=>{},P::A(tx,ty)if tx.0[1]==0&&tx.0[2]==0&&ty.0[1]==0&&ty.0[2]==0=>{},_=>return Err("nonrational trace".into())}map.entry(t).or_default().push(p)}
    }}}
    if count!=expected{return Err(format!("field point count {count} != {expected}"))}
    for fiber in map.values_mut(){fiber.sort_by_key(|p|p.tuple())}
    Ok(map)
}

fn expected_selected(ec:Ec,map:&BTreeMap<P,Vec<P>>,q:P,curve:usize,arm:&str)->Result<P,String>{
    let qn=ec.neg(q);let(qp,negate)=if q.tuple()<=qn.tuple(){(q,false)}else{(qn,true)};
    let fiber=map.get(&qp).ok_or("missing reconstructed fiber")?;
    let exact:Vec<P>=fiber.iter().copied().filter(|p|ec.fp(*p)!=*p).collect();
    let index=if arm=="seeded"{let P::A(x,y)=qp else{return Err("canonical target infinity".into())};let mut ids=vec![];ids.extend_from_slice(&(curve as u32).to_be_bytes());ids.extend_from_slice(&x.0[0].to_be_bytes());ids.extend_from_slice(&y.0[0].to_be_bytes());u64::from_be_bytes(seed("h122/random-section/v1",&ids)[..8].try_into().unwrap())as usize%exact.len()}else{0};
    let p=*exact.get(index).ok_or("empty reconstructed exact fiber")?;Ok(if negate{ec.neg(p)}else{p})
}

#[derive(Clone)]
struct Row{arm:String,curve:usize,d:u64,qx:u64,qy:u64,s:P,det:u64,bit:u8}

fn parse_rows(text:&str)->Result<Vec<Row>,String>{
    let mut out=vec![];
    for(line_no,line)in text.lines().enumerate().skip(1){
        let c:Vec<&str>=line.split('\t').collect();if c.len()!=13{return Err(format!("row {line_no} width"))}
        let n=|i:usize|c[i].parse::<u64>().map_err(|_|format!("row {line_no} integer"));
        out.push(Row{arm:c[0].into(),curve:n(1)?as usize,d:n(2)?,qx:n(3)?,qy:n(4)?,s:P::A(F([n(5)?,n(6)?,n(7)?]),F([n(8)?,n(9)?,n(10)?])),det:n(11)?,bit:n(12)?as u8});
    }Ok(out)
}

fn json_string(text:&str,key:&str)->Result<String,String>{let needle=format!("\"{key}\":\"");let start=text.find(&needle).ok_or_else(||format!("missing {key}"))?+needle.len();let end=text[start..].find('"').ok_or_else(||format!("bad {key}"))?+start;Ok(text[start..end].into())}
fn json_u64(text:&str,key:&str)->Result<u64,String>{let needle=format!("\"{key}\":");let start=text.find(&needle).ok_or_else(||format!("missing {key}"))?+needle.len();let end=text[start..].find(|c:char|!c.is_ascii_digit()).unwrap_or(text.len()-start)+start;text[start..end].parse().map_err(|_|format!("bad {key}"))}

fn verify(dir:&Path)->Result<String,String>{
    let ledger=fs::read_to_string(dir.join("ledger.tsv")).map_err(|e|e.to_string())?;
    let streams=fs::read_to_string(dir.join("seed-streams.tsv")).map_err(|e|e.to_string())?;
    let result=fs::read_to_string(dir.join("result.json")).map_err(|e|e.to_string())?;
    if hx(&sha256(ledger.as_bytes()))!=json_string(&result,"ledger_sha256")?{return Err("ledger digest".into())}
    if hx(&sha256(streams.as_bytes()))!=json_string(&result,"seed_streams_sha256")?{return Err("stream digest".into())}
    let rows=parse_rows(&ledger)?;if rows.len()!=992{return Err("row count".into())}
    let mut maps:BTreeMap<(usize,String),BTreeMap<P,Vec<P>>>=BTreeMap::new();
    for(ci,spec)in PANEL.iter().enumerate(){let ps=irreducibles(spec.p);for arm in["primary","seeded","second","scaled"]{if arm=="seeded"{continue}let(poly,a,b)=match arm{"primary"=>(ps[0],spec.a,spec.b),"second"=>(ps[1],spec.a,spec.b),"scaled"=>(ps[0],spec.a*mpow(4,4,spec.p)%spec.p,spec.b*mpow(4,6,spec.p)%spec.p),_=>unreachable!()};let ec=Ec{p:spec.p,a,b,f:poly};maps.insert((ci,arm.into()),enumerate(ec,spec.order3)?);}let primary=maps.get(&(ci,"primary".into())).ok_or("missing primary reconstructed map")?.clone();maps.insert((ci,"seeded".into()),primary);}
    let mut seen=BTreeSet::new();let mut primary=vec![];
    for row in &rows{
        if row.curve>=4||row.d==0||row.d>=PANEL[row.curve].r{return Err("row domain".into())}
        if !seen.insert((row.arm.clone(),row.curve,row.d)){return Err("duplicate row".into())}
        let spec=PANEL[row.curve];let ps=irreducibles(spec.p);
        let(poly,a,b,qx,qy)=match row.arm.as_str(){
            "primary"|"seeded"=>(ps[0],spec.a,spec.b,row.qx,row.qy),
            "second"=>(ps[1],spec.a,spec.b,row.qx,row.qy),
            "scaled"=>(ps[0],spec.a*mpow(4,4,spec.p)%spec.p,spec.b*mpow(4,6,spec.p)%spec.p,row.qx,row.qy),
            _=>return Err("arm".into())};
        let ec=Ec{p:spec.p,a,b,f:poly};let q=P::A(F([qx,0,0]),F([qy,0,0]));
        if !ec.on(q)||!ec.on(row.s){return Err("off-curve row".into())}
        let tr=ec.plus(ec.plus(row.s,ec.fp(row.s))?,ec.fp(ec.fp(row.s)))?;if tr!=q{return Err("trace mismatch".into())}
        if ec.fp(row.s)==row.s{return Err("non-exact orbit".into())}
        let det=ec.det(row.s)?;if det!=row.det{return Err("determinant mismatch".into())}
        if character(det,spec.p)!=row.bit{return Err("bit mismatch".into())}
        if(ec.det(ec.neg(row.s))?+det)%spec.p!=0{return Err("negation determinant".into())}
        let map=maps.get(&(row.curve,row.arm.clone())).ok_or("missing arm reconstructed map")?;
        if map.get(&q).map(Vec::len)!=Some(spec.kernel){return Err("reconstructed fiber size".into())}
        if map.get(&q).ok_or("missing target fiber")?.iter().filter(|p|ec.fp(**p)==**p).count()!=1{return Err("reconstructed rational section count".into())}
        if expected_selected(ec,map,q,row.curve,&row.arm)?!=row.s{return Err("coordinate section mismatch".into())}
        if row.arm=="primary"{primary.push(row.clone())}
    }
    for arm in ["primary","seeded","second","scaled"]{if seen.iter().filter(|(a,_,_)|a==arm).count()!=248{return Err(format!("arm count {arm}"))}}
    let mut matches0=0_u64;for row in &primary{if row.bit as u64==row.d%2{matches0+=1}}
    let observed=matches0.max(248-matches0);if observed!=json_u64(&result,"primary_matches")?{return Err("primary score".into())}
    for ci in 0..4{let spec=PANEL[ci];for d in 1..spec.r{let a=primary.iter().find(|x|x.curve==ci&&x.d==d).ok_or("missing pair a")?;let b=primary.iter().find(|x|x.curve==ci&&x.d==spec.r-d).ok_or("missing pair b")?;if a.bit+b.bit!=1{return Err("pair bit".into())}let ec=Ec{p:spec.p,a:spec.a,b:spec.b,f:irreducibles(spec.p)[0]};if ec.neg(a.s)!=b.s{return Err("pair selected".into())}}}
    let lines:Vec<&str>=streams.lines().collect();if lines.len()!=4101{return Err("stream row count".into())}
    for rep in 0..4096_u32{let c:Vec<&str>=lines[5+rep as usize].split('\t').collect();if c.len()!=4||c[0]!="null"||c[2].parse::<u32>().ok()!=Some(rep){return Err("stream row".into())}let mut ids=vec![];ids.extend_from_slice(&rep.to_be_bytes());ids.extend_from_slice(&0_u32.to_be_bytes());if c[3]!=hx(&seed("h122/pair-sign-null/v1",&ids)){return Err("seed mismatch".into())}}
    if json_u64(&result,"targets")?!=248||json_u64(&result,"pairs")?!=124||json_u64(&result,"planted_matches")?!=248{return Err("result constants".into())}
    Ok(format!("H122 verifier PASS rows={} primary_matches={observed} ledger_sha256={}",rows.len(),hx(&sha256(ledger.as_bytes()))))
}

fn main(){let a:Vec<String>=env::args().collect();if a.len()==2&&a[1]=="--self-test"{assert_eq!(irreducibles(5),vec![[0,1,1],[0,1,4]]);assert_eq!(hx(&sha256(b"abc")),"ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");println!("H122 verifier self-test: PASS");return}if a.len()!=2{eprintln!("usage: h122_verify DIR | --self-test");std::process::exit(2)}match verify(Path::new(&a[1])){Ok(x)=>println!("{x}"),Err(e)=>{eprintln!("H122 verifier refusal: {e}");std::process::exit(1)}}}
