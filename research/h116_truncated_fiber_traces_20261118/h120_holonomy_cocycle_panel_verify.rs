#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Point { Infinity, Affine { x: u64, y: u64 } }

#[derive(Clone, Copy)]
struct Projection { q: u64, exponent: u32, e: u64, eligible: bool, vx: u64, vy: u64 }

#[derive(Clone, Copy)]
struct Row {
    arm: &'static str, slug: &'static str, p: u64, a: u64, b: u64, r: u64,
    trace: u64, m: u64, factors: &'static [(u64, u32)], j: u64, nu: u64,
    gx: u64, gy: u64, primary_q: u64, primary_e: u64,
    projections: &'static [Projection],
}

const PANEL: [Row; 8] = [
    Row { arm: "control", slug: "h120-control-463-1-5", p: 463, a: 1, b: 5, r: 457, trace: 7, m: 471, factors: &[(3,1),(157,1)], j: 32, nu: 3, gx: 2, gy: 101, primary_q: 157, primary_e: 114, projections: &[Projection{q:157,exponent:1,e:114,eligible:false,vx:6,vy:34},Projection{q:3,exponent:1,e:228,eligible:false,vx:255,vy:171}] },
    Row { arm: "control", slug: "h120-control-467-1-1", p: 467, a: 1, b: 1, r: 443, trace: 25, m: 493, factors: &[(17,1),(29,1)], j: 464, nu: 2, gx: 0, gy: 1, primary_q: 17, primary_e: 221, projections: &[Projection{q:17,exponent:1,e:221,eligible:false,vx:143,vy:184},Projection{q:29,exponent:1,e:442,eligible:false,vx:30,vy:109}] },
    Row { arm: "control", slug: "h120-control-479-1-88", p: 479, a: 1, b: 88, r: 467, trace: 13, m: 493, factors: &[(17,1),(29,1)], j: 306, nu: 13, gx: 0, gy: 137, primary_q: 17, primary_e: 233, projections: &[Projection{q:17,exponent:1,e:233,eligible:false,vx:35,vy:199},Projection{q:29,exponent:1,e:466,eligible:false,vx:6,vy:150}] },
    Row { arm: "control", slug: "h120-control-487-1-28", p: 487, a: 1, b: 28, r: 467, trace: 21, m: 509, factors: &[(509,1)], j: 460, nu: 3, gx: 1, gy: 70, primary_q: 509, primary_e: 466, projections: &[Projection{q:509,exponent:1,e:466,eligible:false,vx:0,vy:114}] },
    Row { arm: "stress", slug: "h120-stress-491-2-217", p: 491, a: 2, b: 217, r: 449, trace: 43, m: 535, factors: &[(5,1),(107,1)], j: 459, nu: 2, gx: 1, gy: 165, primary_q: 5, primary_e: 14, projections: &[Projection{q:5,exponent:1,e:14,eligible:true,vx:56,vy:136},Projection{q:107,exponent:1,e:448,eligible:false,vx:5,vy:118}] },
    Row { arm: "stress", slug: "h120-stress-547-1-8", p: 547, a: 1, b: 8, r: 521, trace: 27, m: 575, factors: &[(5,2),(23,1)], j: 100, nu: 2, gx: 1, gy: 253, primary_q: 5, primary_e: 10, projections: &[Projection{q:5,exponent:2,e:10,eligible:true,vx:361,vy:22},Projection{q:23,exponent:1,e:520,eligible:false,vx:29,vy:267}] },
    Row { arm: "stress", slug: "h120-stress-571-1-43", p: 571, a: 1, b: 43, r: 547, trace: 25, m: 597, factors: &[(3,1),(199,1)], j: 320, nu: 2, gx: 0, gy: 155, primary_q: 3, primary_e: 14, projections: &[Projection{q:3,exponent:1,e:14,eligible:true,vx:264,vy:66},Projection{q:199,exponent:1,e:39,eligible:false,vx:2,vy:45}] },
    Row { arm: "stress", slug: "h120-stress-607-1-43", p: 607, a: 1, b: 43, r: 601, trace: 7, m: 615, factors: &[(3,1),(5,1),(41,1)], j: 188, nu: 3, gx: 0, gy: 154, primary_q: 5, primary_e: 12, projections: &[Projection{q:5,exponent:1,e:12,eligible:true,vx:149,vy:186},Projection{q:3,exponent:1,e:75,eligible:false,vx:107,vy:99},Projection{q:41,exponent:1,e:600,eligible:false,vx:6,vy:257}] },
];

fn add(x:u64,y:u64,p:u64)->u64{(x+y)%p}
fn sub(x:u64,y:u64,p:u64)->u64{(x+p-y)%p}
fn mul(x:u64,y:u64,p:u64)->u64{((x as u128*y as u128)%p as u128)as u64}
fn pow(mut x:u64,mut n:u64,p:u64)->u64{let mut z=1;while n>0{if n&1==1{z=mul(z,x,p)}x=mul(x,x,p);n>>=1}z}
fn inv(x:u64,p:u64)->Result<u64,String>{if x==0{Err("zero denominator".into())}else{Ok(pow(x,p-2,p))}}
fn prime(n:u64)->bool{if n<2{return false}let mut d=2;while d*d<=n{if n%d==0{return false}d+=1}true}
fn legendre(x:u64,p:u64)->i8{if x==0{0}else if pow(x,(p-1)/2,p)==1{1}else{-1}}
fn rhs(row:Row,x:u64)->u64{add(add(mul(mul(x,x,row.p),x,row.p),mul(row.a,x,row.p),row.p),row.b,row.p)}

fn point_add(row:Row,left:Point,right:Point,anti:bool)->Result<Point,String>{
    let(Point::Affine{x:x1,y:y1},Point::Affine{x:x2,y:y2})=(left,right)else{return Ok(if left==Point::Infinity{right}else{left})};
    if x1==x2&&add(y1,y2,row.p)==0{return Ok(Point::Infinity)}
    let slope=if left==right{
        let num=add(mul(3,mul(x1,x1,row.p),row.p),row.a,row.p);
        let den=if anti{mul(mul(2,y1,row.p),row.nu,row.p)}else{mul(2,y1,row.p)};
        mul(num,inv(den,row.p)?,row.p)
    }else{mul(sub(y2,y1,row.p),inv(sub(x2,x1,row.p),row.p)?,row.p)};
    let square=mul(slope,slope,row.p);let geometric=if anti{mul(row.nu,square,row.p)}else{square};
    let x3=sub(sub(geometric,x1,row.p),x2,row.p);let y3=sub(mul(slope,sub(x1,x3,row.p),row.p),y1,row.p);
    Ok(Point::Affine{x:x3,y:y3})
}

fn point_mul(row:Row,mut n:u64,mut point:Point,anti:bool)->Result<Point,String>{
    let mut out=Point::Infinity;while n>0{if n&1==1{out=point_add(row,out,point,anti)?}n>>=1;if n>0{point=point_add(row,point,point,anti)?}}Ok(out)
}

fn exact_order(row:Row,point:Point,order:u64,factors:&[(u64,u32)],anti:bool)->Result<bool,String>{
    if point==Point::Infinity||point_mul(row,order,point,anti)?!=Point::Infinity{return Ok(false)}
    for&(q,_)in factors{if point_mul(row,order/q,point,anti)?==Point::Infinity{return Ok(false)}}Ok(true)
}

fn enumerate(row:Row,anti:bool)->Vec<Point>{
    let mut out=vec![Point::Infinity];for x in 0..row.p{for y in 0..row.p{let square=mul(y,y,row.p);let left=if anti{mul(row.nu,square,row.p)}else{square};if left==rhs(row,x){out.push(Point::Affine{x,y})}}}out
}

fn floor_sqrt(n:u64)->u64{let mut z=0;while(z+1)*(z+1)<=n{z+=1}z}
fn order(base:u64,modulus:u64)->Result<u64,String>{let mut z=1;for e in 1..modulus{z=mul(z,base%modulus,modulus);if z==1{return Ok(e)}}Err("order missing".into())}
fn power_leq(base:u64,exponent:u64,bound:u128)->bool{let mut z=1_u128;for _ in 0..exponent{let Some(n)=z.checked_mul(base as u128)else{return false};if n>bound{return false}z=n}true}
fn factor_product(xs:&[(u64,u32)])->u64{xs.iter().map(|(q,e)|q.pow(*e)).product()}
fn factor_text(xs:&[(u64,u32)])->String{xs.iter().map(|(q,e)|if *e==1{q.to_string()}else{format!("{q}^{e}")}).collect::<Vec<_>>().join("*")}
fn projection_text(xs:&[Projection])->String{xs.iter().map(|x|format!("{}:{}:{}:{}:{}:{}",x.q,x.exponent,x.e,u8::from(x.eligible),x.vx,x.vy)).collect::<Vec<_>>().join(",")}

fn verify(row:Row)->Result<(),String>{
    if !prime(row.p)||row.p%4!=3||!prime(row.r)||row.r!=row.p+1-row.trace||row.m!=row.p+1+row.trace{return Err(format!("{} order identities",row.slug))}
    if factor_product(row.factors)!=row.m||row.factors.len()!=row.projections.len(){return Err(format!("{} factorization",row.slug))}
    if(2..row.p).find(|&x|legendre(x,row.p)==-1)!=Some(row.nu){return Err(format!("{} nonresidue",row.slug))}
    let four_a3=mul(4,mul(mul(row.a,row.a,row.p),row.a,row.p),row.p);let denominator=add(four_a3,mul(27,mul(row.b,row.b,row.p),row.p),row.p);
    if mul(mul(1728%row.p,four_a3,row.p),inv(denominator,row.p)?,row.p)!=row.j{return Err(format!("{} j",row.slug))}
    let base=enumerate(row,false);let anti=enumerate(row,true);if base.len()as u64!=row.r||anti.len()as u64!=row.m{return Err(format!("{} cardinality",row.slug))}
    let g=Point::Affine{x:row.gx,y:row.gy};if base.iter().copied().find(|p|*p!=Point::Infinity)!=Some(g)||!exact_order(row,g,row.r,&[(row.r,1)],false)?{return Err(format!("{} base generator",row.slug))}
    let bound=floor_sqrt(row.r-1);let r4=(row.r as u128).pow(4);let mut eligible=0;
    for x in row.projections{
        if row.factors.iter().find(|(q,_)|*q==x.q).map(|v|v.1)!=Some(x.exponent){return Err(format!("{} factor q={}",row.slug,x.q))}
        let e=order(x.q,row.r)?;let ok=e<=bound&&power_leq(x.q,e,r4);if(e,ok)!=(x.e,x.eligible){return Err(format!("{} eligibility q={}",row.slug,x.q))}eligible+=usize::from(ok);
        let expected=Point::Affine{x:x.vx,y:x.vy};let canonical=anti.iter().copied().filter(|p|*p!=Point::Infinity).find(|&p|exact_order(row,p,x.q,&[(x.q,1)],true).unwrap_or(false));
        if canonical!=Some(expected){return Err(format!("{} projection generator q={}",row.slug,x.q))}
    }
    if(row.arm=="stress")!=(eligible>0){return Err(format!("{} arm",row.slug))}
    let primary=row.projections.iter().filter(|x|row.arm!="stress"||x.eligible).min_by_key(|x|(x.e,x.q)).ok_or("primary missing")?;
    if(primary.q,primary.e)!=(row.primary_q,row.primary_e){return Err(format!("{} primary",row.slug))}Ok(())
}

fn panel_text()->String{
    let mut out="arm\tslug\tp\tA\tB\tr\ttrace\tm\tfactors\tj\tnu\tgx\tgy\tprimary_q\tprimary_e\tprojections\n".to_string();
    for row in PANEL{out.push_str(&format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",row.arm,row.slug,row.p,row.a,row.b,row.r,row.trace,row.m,factor_text(row.factors),row.j,row.nu,row.gx,row.gy,row.primary_q,row.primary_e,projection_text(row.projections)))}out
}

fn main(){
    let mut js=std::collections::BTreeSet::new();for row in PANEL{if !js.insert(row.j){eprintln!("h120 panel verifier error: repeated j");std::process::exit(1)}if let Err(e)=verify(row){eprintln!("h120 panel verifier error: {e}");std::process::exit(1)}}
    let digest=sha256_impl::sha256(panel_text().as_bytes()).iter().map(|x|format!("{x:02x}")).collect::<String>();
    if digest!="ca71fe2ec0869d7f19ff5b9fb43b8415ee144acf691f9fb4058c7551a6692c95"{eprintln!("h120 panel verifier error: digest {digest}");std::process::exit(1)}
    println!("h120 independent panel verifier: pass curves=8 digest={digest}")
}
