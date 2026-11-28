// Independent arithmetic and combinatorial receipt check for run.rs output.
use std::fs;
const P:i64=1009;
#[derive(Clone,Copy,Debug,Eq,PartialEq)]enum Point{Inf,XY(i64,i64)}
fn modulo(a:i64)->i64{a.rem_euclid(P)}
fn inverse(a:i64)->i64{for b in 1..P{if modulo(a*b)==1{return b}}panic!("nonunit")}
fn plus(a:Point,b:Point)->Point{match(a,b){(Point::Inf,t)|(t,Point::Inf)=>t,(Point::XY(x,y),Point::XY(u,v))=>{if x==u&&modulo(y+v)==0{return Point::Inf}let s=if x==u{modulo((3*x*x+1)*inverse(2*y))}else{modulo((v-y)*inverse(u-x))};let xx=modulo(s*s-x-u);Point::XY(xx,modulo(s*(x-xx)-y))}}}
fn minus(p:Point)->Point{match p{Point::Inf=>p,Point::XY(x,y)=>Point::XY(x,modulo(-y))}}
fn field_points()->Vec<Point>{let mut pts=vec![Point::Inf];for x in 0..P{let rhs=modulo(x*x*x+x+14);for y in 0..P{if modulo(y*y)==rhs{pts.push(Point::XY(x,y))}}}assert_eq!(pts.len(),1013);pts}
fn val(line:&str,key:&str)->u64{line.split_whitespace().find_map(|word|word.strip_prefix(key)).unwrap().parse().unwrap()}
fn gate_formula()->u64{(1u16..1013).map(|code|2*code.count_ones()as u64-1).sum()}
fn main(){let raw=fs::read_to_string("research/prime_field_100_ideas_20261123/EC_REVERSIBLE_040/run.stdout").unwrap();assert_eq!(raw.lines().last(),Some("RUN_OK=1"));let pts=field_points();let triples=[
 [Point::XY(4,456),Point::XY(10,32),Point::XY(29,35)],
 [Point::XY(5,12),Point::XY(10,32),Point::XY(25,23)]];
 let target=Point::XY(0,425);let target_code=pts.iter().position(|&p|p==target).unwrap();let gates=gate_formula();let mut modules=0;let mut sum_gates=0;
 for line in raw.lines().filter(|l|l.starts_with("module=")){let i=val(line,"module=")as usize;assert_eq!(i,modules);let triple=val(line,"triple=")as usize;let bit=val(line,"sign_bit=")as usize;let sign=val(line,"sign=")as usize;assert_eq!((triple,bit,sign),(i/6,(i%6)/2,i%2));let point=if sign==0{triples[triple][bit]}else{minus(triples[triple][bit])};
  // Nonzero translation on a prime-order group is one 1013-cycle.
  let mut cur=Point::Inf;for j in 1..=1013{cur=plus(cur,point);if j<1013{assert_ne!(cur,Point::Inf)}}assert_eq!(cur,Point::Inf);
  assert_eq!(val(line,"cycle_length="),1013);assert_eq!(val(line,"adjacent_mcx="),gates);assert_eq!(val(line,"toffoli="),19*gates);sum_gates+=gates;modules+=1;
 }
 assert_eq!(modules,12);
 let mut masks=Vec::new();let mut basis=0;for line in raw.lines().filter(|l|l.starts_with("basis ")){let m=val(line,"mask=")as usize;assert_eq!(m,basis);let mut point=Point::Inf;for bit in 0..3{let t=triples[(m>>3)&1][bit];point=plus(point,if (m>>bit)&1==0{t}else{minus(t)})}let marked=point==target;assert!(line.contains(&format!("marked={marked} ")));assert!(line.ends_with("ancilla_cleared=true"));if marked{masks.push(m)}basis+=1}assert_eq!(basis,16);assert_eq!(masks,vec![5,14]);
 let line=raw.lines().find(|l|l.starts_with("SUMMARY ")).unwrap();assert_eq!(val(line,"group_order="),1013);assert_eq!(val(line,"point_register_bits="),10);assert_eq!(val(line,"logical_qubits="),24);assert_eq!(val(line,"translation_ec_adds="),12156);assert_eq!(val(line,"adjacent_mcx_forward="),sum_gates);assert_eq!(val(line,"toffoli_forward="),19*sum_gates);assert_eq!(val(line,"oracle_mcx="),2*sum_gates+2);assert_eq!(val(line,"oracle_toffoli="),38*sum_gates+34);assert_eq!(val(line,"comparator_calls="),2);assert_eq!(val(line,"comparator_target_code="),target_code as u64);assert!(line.contains("marks=[5, 14]"));
 println!("VERIFY_OK=1 points={} modules={modules} gates_per_translation={gates} oracle_toffoli={} exact_marks={masks:?} coordinate_encoding=true",pts.len(),38*sum_gates+34);
}
