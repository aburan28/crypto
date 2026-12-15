#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

use std::collections::BTreeSet;
use std::fs;
use std::path::Path;

const PROTOCOL: &str = "H117-QUADRATIC-TRACE-FIBER-RELATIVE-HOLONOMY-OOS-001";
const COHORT_SHA256: &str = "29e2fd5596ce3ed8e93933161e05b92229cd3065a892bc8ee59d6265f6fa2d99";
const OOS_SHA256: &str = "bf89357661d122371585a008cede2c521063d238292ff5c6defd1f33d526134d";
const SEEDS_SHA256: &str = "24826ad6f07879bac8621ff5de4e1ea9c581625a2859afaa2eedc178ca524e55";
const MASTER_HEX: &str = "f70d7ce976f99423c7a7326bfad13b10e5d91bd110fff187c06d621ab28beac6";
const SHUFFLES: u32 = 4096;

#[derive(Clone, Copy)]
struct Spec {
    slug: &'static str,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    trace: i64,
}

const PANEL: [Spec; 4] = [
    Spec { slug: "fp211-r197-oos", p: 211, a: 2, b: 24, r: 197, trace: 15 },
    Spec { slug: "fp241-r257-oos", p: 241, a: 2, b: 4, r: 257, trace: -15 },
    Spec { slug: "fp431-r397-oos", p: 431, a: 1, b: 225, r: 397, trace: 35 },
    Spec { slug: "fp587-r547-oos", p: 587, a: 1, b: 342, r: 547, trace: 41 },
];

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Quad(u64, u64);

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Point {
    Zero,
    Finite(Quad, Quad),
}

#[derive(Clone, Copy)]
struct Model {
    p: u64,
    a: u64,
    b: u64,
    nonsquare: u64,
}

impl Model {
    fn fadd(self, x: u64, y: u64) -> u64 { (x + y) % self.p }
    fn fsub(self, x: u64, y: u64) -> u64 { (x + self.p - y) % self.p }
    fn fmul(self, x: u64, y: u64) -> u64 { ((x as u128 * y as u128) % self.p as u128) as u64 }
    fn fpow(self, mut x: u64, mut n: u64) -> u64 {
        let mut z = 1;
        while n > 0 {
            if n & 1 == 1 { z = self.fmul(z, x); }
            x = self.fmul(x, x);
            n >>= 1;
        }
        z
    }
    fn finv(self, x: u64) -> Result<u64, String> {
        if x == 0 { Err("verifier zero denominator".to_string()) } else { Ok(self.fpow(x, self.p - 2)) }
    }
    fn qadd(self, x: Quad, y: Quad) -> Quad { Quad(self.fadd(x.0, y.0), self.fadd(x.1, y.1)) }
    fn qsub(self, x: Quad, y: Quad) -> Quad { Quad(self.fsub(x.0, y.0), self.fsub(x.1, y.1)) }
    fn qneg(self, x: Quad) -> Quad { Quad((self.p - x.0) % self.p, (self.p - x.1) % self.p) }
    fn qmul(self, x: Quad, y: Quad) -> Quad {
        Quad(
            self.fadd(self.fmul(x.0, y.0), self.fmul(self.nonsquare, self.fmul(x.1, y.1))),
            self.fadd(self.fmul(x.0, y.1), self.fmul(x.1, y.0)),
        )
    }
    fn qinv(self, x: Quad) -> Result<Quad, String> {
        let norm = self.fsub(self.fmul(x.0, x.0), self.fmul(self.nonsquare, self.fmul(x.1, x.1)));
        let inv = self.finv(norm)?;
        Ok(Quad(self.fmul(x.0, inv), self.fmul((self.p - x.1) % self.p, inv)))
    }
    fn neg(self, p: Point) -> Point {
        match p { Point::Zero => Point::Zero, Point::Finite(x, y) => Point::Finite(x, self.qneg(y)) }
    }
    fn frob(self, p: Point) -> Point {
        match p { Point::Zero => Point::Zero, Point::Finite(Quad(x0, x1), Quad(y0, y1)) => Point::Finite(Quad(x0, (self.p-x1)%self.p), Quad(y0, (self.p-y1)%self.p)) }
    }
    fn add(self, left: Point, right: Point) -> Result<Point, String> {
        let (Point::Finite(x1, y1), Point::Finite(x2, y2)) = (left, right) else {
            return Ok(if left == Point::Zero { right } else { left });
        };
        if x1 == x2 && self.qadd(y1, y2) == Quad(0, 0) { return Ok(Point::Zero); }
        let slope = if left == right {
            let numerator = self.qadd(self.qmul(Quad(3 % self.p, 0), self.qmul(x1, x1)), Quad(self.a, 0));
            self.qmul(numerator, self.qinv(self.qmul(Quad(2, 0), y1))?)
        } else {
            self.qmul(self.qsub(y2, y1), self.qinv(self.qsub(x2, x1))?)
        };
        let x3 = self.qsub(self.qsub(self.qmul(slope, slope), x1), x2);
        let y3 = self.qsub(self.qmul(slope, self.qsub(x1, x3)), y1);
        Ok(Point::Finite(x3, y3))
    }
    fn sub(self, left: Point, right: Point) -> Result<Point, String> { self.add(left, self.neg(right)) }
    fn repeated(self, n: u64, p: Point, steps: &mut u64) -> Result<Point, String> {
        let mut out = Point::Zero;
        for _ in 0..n { out = self.add(out, p)?; *steps += 1; }
        Ok(out)
    }
    fn legendre(self, x: u64) -> i8 { if x == 0 { 0 } else if self.fpow(x, (self.p-1)/2) == 1 { 1 } else { -1 } }
    fn base_points(self) -> Vec<Point> {
        let mut out = vec![Point::Zero];
        for x in 0..self.p {
            let rhs = self.fadd(self.fadd(self.fmul(self.fmul(x,x),x), self.fmul(self.a,x)), self.b);
            for y in 0..self.p {
                if self.fmul(y,y) == rhs { out.push(Point::Finite(Quad(x,0), Quad(y,0))); }
            }
        }
        out
    }
    fn anti_fixed_reverse(self) -> Result<Vec<Point>, String> {
        let mut out = vec![Point::Zero];
        for beta in (0..self.p).rev() {
            for x in (0..self.p).rev() {
                let rhs = self.fadd(self.fadd(self.fmul(self.fmul(x,x),x), self.fmul(self.a,x)), self.b);
                if self.fmul(self.nonsquare, self.fmul(beta,beta)) == rhs {
                    out.push(Point::Finite(Quad(x,0), Quad(0,beta)));
                }
            }
        }
        let set: BTreeSet<_> = out.iter().copied().collect();
        if set.len() != out.len() { return Err("verifier anti-fixed duplicate".to_string()); }
        Ok(out)
    }
}

#[derive(Clone)]
struct Row {
    slug: String,
    d: u64,
    qx: u64,
    qy: u64,
    rx: u64,
    ry: u64,
    selected: [u64; 4],
    h: Point,
    bit: u8,
    scaled_bit: u8,
    selected_scaled: [u64; 4],
    selected_rational: bool,
    spectrum: String,
}

#[derive(Clone, Copy)]
struct Score { matches: u64, excess_sq: u64 }

fn score(bits: &[u8], labels: &[u8]) -> Score {
    let m = bits.iter().zip(labels).filter(|(x,y)| x == y).count() as u64;
    let matches = m.max(bits.len() as u64 - m);
    let excess = (2_i64 * matches as i64 - bits.len() as i64).unsigned_abs();
    Score { matches, excess_sq: excess * excess }
}

fn sha_hex(bytes: &[u8]) -> String { sha256_impl::sha256(bytes).iter().map(|x| format!("{x:02x}")).collect() }
fn file_hash(path: &Path) -> Result<String,String> { fs::read(path).map(|x|sha_hex(&x)).map_err(|e|e.to_string()) }

fn parse_point(text: &str) -> Result<Point, String> {
    if text == "O" { return Ok(Point::Zero); }
    let v: Vec<u64> = text.split(',').map(|x|x.parse::<u64>().map_err(|_|"bad point".to_string())).collect::<Result<_,_>>()?;
    if v.len()!=4 { return Err("bad point width".to_string()); }
    Ok(Point::Finite(Quad(v[0],v[1]),Quad(v[2],v[3])))
}

fn parse_ledger(text: &str) -> Result<Vec<Row>, String> {
    let mut lines = text.lines();
    if lines.next() != Some("slug\td\tqx\tqy\trx\try\tsx0\tsx1\tsy0\tsy1\th\tbit\tscaled_bit\tssx0\tssx1\tssy0\tssy1\tselected_rational\tspectrum_sha256") {
        return Err("ledger header mismatch".to_string());
    }
    let mut out=Vec::new();
    for line in lines {
        let f:Vec<&str>=line.split('\t').collect();
        if f.len()!=19 { return Err("ledger field count mismatch".to_string()); }
        let n=|i:usize| f[i].parse::<u64>().map_err(|_|format!("bad number field {i}"));
        out.push(Row{slug:f[0].to_string(),d:n(1)?,qx:n(2)?,qy:n(3)?,rx:n(4)?,ry:n(5)?,selected:[n(6)?,n(7)?,n(8)?,n(9)?],h:parse_point(f[10])?,bit:n(11)? as u8,scaled_bit:n(12)? as u8,selected_scaled:[n(13)?,n(14)?,n(15)?,n(16)?],selected_rational:n(17)?==1,spectrum:f[18].to_string()});
    }
    Ok(out)
}

fn least_nonsquare(p:u64)->Result<u64,String>{
    let m=Model{p,a:0,b:0,nonsquare:1};
    (2..p).find(|x|m.legendre(*x)==-1).ok_or("no nonsquare".to_string())
}

fn point_text(p:Point)->String{match p{Point::Zero=>"O".to_string(),Point::Finite(Quad(x0,x1),Quad(y0,y1))=>format!("{x0},{x1},{y0},{y1}")}}

fn bit(model:Model,h:Point)->Result<u8,String>{match h{Point::Zero=>Ok(0),Point::Finite(Quad(x,b),_)=>{if b!=0{Err("holonomy x not rational".to_string())}else{Ok(u8::from(x!=0&&model.legendre(x)==-1))}}}}

fn select(model:Model,q:Point,r:u64,anti:&[Point],steps:&mut u64)->Result<(Point,Point,bool,String),String>{
    let rational=model.repeated((r+1)/2,q,steps)?;
    let mut best:Option<([u64;4],Point)>=None;
    let mut spectrum=Vec::new();
    let mut seen=BTreeSet::new();
    let mut rational_count=0;
    for &t in anti {
        let p=model.add(rational,t)?;
        if !seen.insert(p)||model.add(p,model.frob(p))?!=q{return Err("verifier trace fiber mismatch".to_string())}
        if model.frob(p)==p {rational_count+=1;if p!=rational{return Err("verifier unexpected rational point".to_string())}}
        let h=model.sub(model.frob(p),p)?;
        let Point::Finite(Quad(x0,x1),Quad(y0,y1))=p else{return Err("verifier selected infinity".to_string())};
        let key=[x0,x1,y0,y1];
        if best.as_ref().map(|x|key<x.0).unwrap_or(true){best=Some((key,p));}
        spectrum.push(point_text(h));
    }
    if rational_count!=1{return Err("verifier rational section count mismatch".to_string())}
    spectrum.sort();
    let selected=best.ok_or("verifier empty fiber")?.1;
    let h=model.sub(model.frob(selected),selected)?;
    Ok((selected,h,selected==rational,sha_hex(spectrum.join("\n").as_bytes())))
}

fn master()->Result<[u8;32],String>{let mut out=[0;32];for(i,x)in out.iter_mut().enumerate(){*x=u8::from_str_radix(&MASTER_HEX[2*i..2*i+2],16).map_err(|e|e.to_string())?;}Ok(out)}
fn child(domain:&str,master:&[u8;32],rep:Option<u32>,slug:&str)->u64{let mut b=Vec::new();b.extend_from_slice(domain.as_bytes());b.push(0);b.extend_from_slice(master);if let Some(r)=rep{b.extend_from_slice(&r.to_be_bytes())};b.extend_from_slice(&(slug.len()as u16).to_be_bytes());b.extend_from_slice(slug.as_bytes());u64::from_be_bytes(sha256_impl::sha256(&b)[..8].try_into().unwrap())}
fn splitmix(s:&mut u64)->u64{*s=s.wrapping_add(0x9e3779b97f4a7c15);let mut z=*s;z=(z^(z>>30)).wrapping_mul(0xbf58476d1ce4e5b9);z=(z^(z>>27)).wrapping_mul(0x94d049bb133111eb);z^(z>>31)}
fn shuffle(v:&[u8],seed:u64)->Vec<u8>{let mut x=v.to_vec();let mut s=seed;for i in(1..x.len()).rev(){let j=splitmix(&mut s)as usize%(i+1);x.swap(i,j)}x}

fn json_u64(text:&str,key:&str)->Result<u64,String>{let needle=format!("\"{key}\":");let at=text.find(&needle).ok_or_else(||format!("missing result key {key}"))?+needle.len();let digits:String=text[at..].chars().take_while(|c|c.is_ascii_digit()).collect();digits.parse().map_err(|_|format!("bad result number {key}"))}
fn json_string(text:&str,key:&str)->Result<String,String>{let needle=format!("\"{key}\":\"");let at=text.find(&needle).ok_or_else(||format!("missing result key {key}"))?+needle.len();Ok(text[at..].split('"').next().unwrap_or("").to_string())}

fn verify(cohort:&Path,oos:&Path,seeds:&Path,result:&Path,ledger:&Path,receipt:&Path)->Result<(),String>{
    if file_hash(cohort)?!=COHORT_SHA256||file_hash(oos)?!=OOS_SHA256{return Err("verifier predecessor hash mismatch".to_string())}
    if SEEDS_SHA256!="TO_BE_FROZEN"&&file_hash(seeds)?!=SEEDS_SHA256{return Err("verifier seed manifest mismatch".to_string())}
    let result_text=fs::read_to_string(result).map_err(|e|e.to_string())?;
    let ledger_text=fs::read_to_string(ledger).map_err(|e|e.to_string())?;
    let receipt_text=fs::read_to_string(receipt).map_err(|e|e.to_string())?;
    if json_string(&result_text,"protocol_id")?!=PROTOCOL{return Err("protocol mismatch".to_string())}
    if json_u64(&result_text,"targets")?!=1394||json_u64(&result_text,"curves")?!=4{return Err("result population mismatch".to_string())}
    if json_string(&result_text,"ledger_sha256")?!=sha_hex(ledger_text.as_bytes()){return Err("ledger hash mismatch".to_string())}
    if json_string(&result_text,"seed_streams_sha256")?!=sha_hex(receipt_text.as_bytes()){return Err("seed receipt hash mismatch".to_string())}
    let rows=parse_ledger(&ledger_text)?;
    if rows.len()!=1394{return Err("ledger row count mismatch".to_string())}
    let master=master()?;
    let mut expected_receipt=String::from("kind\treplicate\tslug\tseed\toffset\n");
    let mut placebo_tail=String::new();
    let mut steps=0_u64;
    let mut primary_all=Vec::new();let mut scaled_all=Vec::new();let mut placebo_all=Vec::new();let mut labels_all=Vec::new();
    let mut by_curve:Vec<(Spec,Vec<u8>,Vec<u8>,Vec<u8>)>=Vec::new();
    let mut row_at=0;
    for spec in PANEL{
        let nu=least_nonsquare(spec.p)?;let model=Model{p:spec.p,a:spec.a,b:spec.b,nonsquare:nu};
        let base=model.base_points();if base.len()as u64!=spec.r{return Err("verifier curve order mismatch".to_string())}
        let generator=*base.iter().filter(|x|**x!=Point::Zero).min().ok_or("verifier no generator")?;
        let anti=model.anti_fixed_reverse()?;if anti.len()!=(spec.p as i64+1+spec.trace)as usize{return Err("verifier anti-fixed order mismatch".to_string())}
        let l2=4%spec.p;let l3=8%spec.p;let l4=model.fmul(l2,l2);let l6=model.fmul(l3,l3);
        let scaled=Model{p:spec.p,a:model.fmul(l4,spec.a),b:model.fmul(l6,spec.b),nonsquare:nu};let anti_scaled=scaled.anti_fixed_reverse()?;
        let scale=|p:Point|match p{Point::Zero=>Point::Zero,Point::Finite(Quad(x0,x1),Quad(y0,y1))=>Point::Finite(Quad(model.fmul(x0,l2),model.fmul(x1,l2)),Quad(model.fmul(y0,l3),model.fmul(y1,l3)))};
        let mut q=Point::Zero;let mut primary=Vec::new();let mut scaled_bits=Vec::new();let mut labels=Vec::new();
        for d in 1..spec.r{
            q=model.add(q,generator)?;steps+=1;
            let row=rows.get(row_at).ok_or("verifier missing row")?;row_at+=1;
            if row.slug!=spec.slug||row.d!=d{return Err("ledger order mismatch".to_string())}
            let Point::Finite(Quad(qx,0),Quad(qy,0))=q else{return Err("verifier target form mismatch".to_string())};
            if row.qx!=qx||row.qy!=qy{return Err("target coordinate mismatch".to_string())}
            let (selected,h,is_rat,digest)=select(model,q,spec.r,&anti,&mut steps)?;
            let Point::Finite(Quad(sx0,sx1),Quad(sy0,sy1))=selected else{return Err("verifier selected form".to_string())};
            let rational=model.repeated((spec.r+1)/2,q,&mut steps)?;let Point::Finite(Quad(rx,0),Quad(ry,0))=rational else{return Err("verifier rational form".to_string())};
            if row.rx!=rx||row.ry!=ry{return Err("rational section mismatch".to_string())}
            if row.selected!=[sx0,sx1,sy0,sy1]{return Err("selected tuple mismatch".to_string())}
            if row.h!=h{return Err("stored holonomy mismatch".to_string())}
            let expected_bit=bit(model,h)?;if row.bit!=expected_bit{return Err("candidate bit mismatch".to_string())}
            if row.selected_rational!=is_rat{return Err("selected rational flag mismatch".to_string())}
            if row.spectrum!=digest{return Err("complete-fiber digest mismatch".to_string())}
            let(ss,hs,_,_)=select(scaled,scale(q),spec.r,&anti_scaled,&mut steps)?;let sb=bit(scaled,hs)?;if row.scaled_bit!=sb{return Err("scaled bit mismatch".to_string())}
            let Point::Finite(Quad(ssx0,ssx1),Quad(ssy0,ssy1))=ss else{return Err("verifier scaled selected form".to_string())};if row.selected_scaled!=[ssx0,ssx1,ssy0,ssy1]{return Err("scaled selected tuple mismatch".to_string())}
            primary.push(expected_bit);scaled_bits.push(sb);labels.push((d&1)as u8);
        }
        let ps=child("h117-quadratic-trace-fiber/placebo/v1",&master,None,spec.slug);let off=1+ps as usize%(primary.len()-1);placebo_tail.push_str(&format!("placebo\t-\t{}\t{}\t{}\n",spec.slug,ps,off));
        let placebo:Vec<u8>=(0..primary.len()).map(|i|primary[(i+off)%primary.len()]).collect();
        primary_all.extend_from_slice(&primary);scaled_all.extend_from_slice(&scaled_bits);placebo_all.extend_from_slice(&placebo);labels_all.extend_from_slice(&labels);
        by_curve.push((spec,primary,scaled_bits,placebo));
    }
    let pscore=score(&primary_all,&labels_all);if pscore.matches!=json_u64(&result_text,"primary_matches")?{return Err("primary score mismatch".to_string())}
    let sscore=score(&scaled_all,&labels_all);if sscore.matches!=json_u64(&result_text,"scaled_matches")?{return Err("scaled score mismatch".to_string())}
    let cscore=score(&placebo_all,&labels_all);if cscore.matches!=json_u64(&result_text,"placebo_matches")?{return Err("placebo score mismatch".to_string())}
    let mut pe=0;let mut se=0;let mut ce=0;
    for rep in 0..SHUFFLES{
        let mut pl=Vec::new();let mut pb=Vec::new();let mut sb=Vec::new();let mut cb=Vec::new();
        for(spec,p,s,c)in&by_curve{let seed=child("h117-quadratic-trace-fiber/shuffle/v1",&master,Some(rep),spec.slug);expected_receipt.push_str(&format!("shuffle\t{}\t{}\t{}\t-\n",rep,spec.slug,seed));let labels:Vec<u8>=(1..spec.r).map(|d|(d&1)as u8).collect();pl.extend(shuffle(&labels,seed));pb.extend_from_slice(p);sb.extend_from_slice(s);cb.extend_from_slice(c);}
        if score(&pb,&pl).excess_sq>=pscore.excess_sq{pe+=1}if score(&sb,&pl).excess_sq>=sscore.excess_sq{se+=1}if score(&cb,&pl).excess_sq>=cscore.excess_sq{ce+=1}
    }
    expected_receipt.push_str(&placebo_tail);if expected_receipt!=receipt_text{return Err("seed receipt content mismatch".to_string())}
    if pe!=json_u64(&result_text,"primary_shuffle_exceedances")?||se!=json_u64(&result_text,"scaled_shuffle_exceedances")?||ce!=json_u64(&result_text,"placebo_shuffle_exceedances")?{return Err("shuffle calibration mismatch".to_string())}
    if json_u64(&result_text,"rational_control_matches0")?!=697||json_u64(&result_text,"rational_control_matches1")?!=697||json_u64(&result_text,"planted_matches")?!=1394{return Err("frozen scorer controls mismatch".to_string())}
    println!("h117 quadratic trace-holonomy verifier: pass targets=1394 repeated_add_steps={steps} result_sha256={}",sha_hex(result_text.as_bytes()));Ok(())
}

fn selftest()->Result<(),String>{if sha_hex(b"abc")!="ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"{return Err("sha selftest".to_string())}let p=11;let nu=least_nonsquare(p)?;let m=Model{p,a:1,b:6,nonsquare:nu};let anti=m.anti_fixed_reverse()?;if anti.len()!=11{return Err("anti-fixed selftest".to_string())}println!("h117 quadratic trace-holonomy verifier selftest: pass anti_fixed={} nu={}",anti.len(),nu);Ok(())}

fn real_main()->Result<(),String>{let a:Vec<String>=std::env::args().collect();match a.as_slice(){[_,f]if f=="--selftest"=>selftest(),[_,cmd,cohort,oos,seeds,result,ledger,receipt]if cmd=="verify"=>verify(Path::new(cohort),Path::new(oos),Path::new(seeds),Path::new(result),Path::new(ledger),Path::new(receipt)),_=>Err("usage: h117_quadratic_trace_holonomy_verify --selftest | verify COHORT OOS SEEDS RESULT LEDGER RECEIPT".to_string())}}
fn main(){if let Err(e)=real_main(){eprintln!("h117 quadratic trace-holonomy verifier error: {e}");std::process::exit(1)}}
