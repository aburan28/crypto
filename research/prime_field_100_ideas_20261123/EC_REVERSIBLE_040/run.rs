// Exact classical synthesis and basis-state replay of a reversible EC predicate.
// Every point register code is an index in coordinate order, never a discrete log.
use std::collections::HashMap;
const P:i64=1009;
const ORDER:usize=1013;
const WIDTH:usize=10;
const TARGET:Pt=Pt::A(0,425);
const TRIPLES:[[Pt;3];2]=[
 [Pt::A(4,456),Pt::A(10,32),Pt::A(29,35)],
 [Pt::A(5,12),Pt::A(10,32),Pt::A(25,23)]
];
#[derive(Clone,Copy,Debug,Eq,PartialEq,Hash)]enum Pt{O,A(i64,i64)}
fn rem(x:i64)->i64{x.rem_euclid(P)}
fn inv(x:i64)->i64{let(mut a,mut b,mut u,mut v)=(rem(x),P,1,0);while b!=0{let q=a/b;(a,b)=(b,a-q*b);(u,v)=(v,u-q*v)}assert_eq!(a,1);rem(u)}
fn neg(x:Pt)->Pt{match x{Pt::O=>Pt::O,Pt::A(a,b)=>Pt::A(a,rem(-b))}}
fn add(x:Pt,y:Pt)->Pt{match(x,y){(Pt::O,z)|(z,Pt::O)=>z,(Pt::A(a,b),Pt::A(c,d))=>{if a==c&&rem(b+d)==0{return Pt::O}let s=if a==c{rem((3*a*a+1)*inv(2*b))}else{rem((d-b)*inv(c-a))};let u=rem(s*s-a-c);Pt::A(u,rem(s*(a-u)-b))}}}
fn valid(x:Pt)->bool{match x{Pt::O=>true,Pt::A(a,b)=>rem(b*b-a*a*a-a-14)==0}}
fn points()->(Vec<Pt>,u64){let mut out=vec![Pt::O];let mut tests=0;for x in 0..P{for y in 0..P{tests+=1;let pt=Pt::A(x,y);if valid(pt){out.push(pt)}}}assert_eq!(out.len(),ORDER);(out,tests)}
#[derive(Clone,Copy)]struct Edge{u:u16,v:u16,bit:u8,zeros:u8}
struct Module{triple:usize,sign_bit:usize,sign:usize,pt:Pt,edges:Vec<Edge>,negative_x:u64}
fn push_swap(u:u16,v:u16,edges:&mut Vec<Edge>,zero_count:&mut u64,external_zeros:u32){
 let mut path=vec![u];let mut cur=u;
 for bit in 0..WIDTH{if ((u^v)>>bit)&1!=0{cur^=1<<bit;path.push(cur)}}
 assert_eq!(cur,v);let distance=path.len()-1;assert!(distance>0);
 for k in 0..(2*distance-1){let j=if k<distance{k}else{2*distance-2-k};let a=path[j];let b=path[j+1];let bit=(a^b).trailing_zeros()as u8;assert_eq!((a^b).count_ones(),1);
  let mask=((1u16<<WIDTH)-1)^(1u16<<bit);let zeros=((!a)&mask).count_ones()+external_zeros;
  edges.push(Edge{u:a,v:b,bit,zeros:zeros as u8});*zero_count+=2*zeros as u64;
 }
}
fn compile(triple:usize,sign_bit:usize,sign:usize,points:&[Pt],index:&HashMap<Pt,u16>)->Module{
 let pt=if sign==0{TRIPLES[triple][sign_bit]}else{neg(TRIPLES[triple][sign_bit])};assert!(valid(pt)&&pt!=Pt::O);
 let perm:Vec<u16>=points.iter().map(|&x|*index.get(&add(x,pt)).unwrap()).collect();
 let mut cycle=vec![0u16];let mut seen=vec![false;ORDER];seen[0]=true;
 while cycle.len()<ORDER{let next=perm[*cycle.last().unwrap()as usize];assert!(!seen[next as usize]);seen[next as usize]=true;cycle.push(next)}
 assert_eq!(perm[*cycle.last().unwrap()as usize],0);assert!(seen.iter().all(|&v|v));
 let mut edges=Vec::new();let mut negative_x=0;
 let external_zeros=(triple==0)as u32+(sign==0)as u32;
 for &v in cycle.iter().skip(1){push_swap(0,v,&mut edges,&mut negative_x,external_zeros)}
 // Independently replay the actual adjacent-code transposition circuit on all
 // 1024 register states. Invalid point codes must remain fixed.
 let mut map:Vec<u16>=(0..1<<WIDTH).map(|v|v as u16).collect();let mut inverse=map.clone();
 for e in &edges{let i=inverse[e.u as usize]as usize;let j=inverse[e.v as usize]as usize;
  map[i]=e.v;map[j]=e.u;inverse[e.u as usize]=j as u16;inverse[e.v as usize]=i as u16;}
 for i in 0..ORDER{assert_eq!(map[i],perm[i])}for i in ORDER..1<<WIDTH{assert_eq!(map[i],i as u16)}
 Module{triple,sign_bit,sign,pt,edges,negative_x}
}
fn apply(mut code:u16,m:&Module,mask:usize,inverse:bool)->u16{
 if ((mask>>3)&1)!=m.triple || ((mask>>m.sign_bit)&1)!=m.sign{return code}
 if inverse{for e in m.edges.iter().rev(){if code==e.u{code=e.v}else if code==e.v{code=e.u}}}
 else{for e in &m.edges{if code==e.u{code=e.v}else if code==e.v{code=e.u}}}code
}
fn signed_sum(mask:usize)->Pt{let mut out=Pt::O;for j in 0..3{let pt=TRIPLES[(mask>>3)&1][j];out=add(out,if (mask>>j)&1==0{pt}else{neg(pt)})}out}
fn main(){let(points,tests)=points();let mut index=HashMap::new();for(i,&pt)in points.iter().enumerate(){assert!(index.insert(pt,i as u16).is_none())}
 let mut modules=Vec::new();for triple in 0..2{for j in 0..3{for sign in 0..2{modules.push(compile(triple,j,sign,&points,&index))}}}
 let mut primitive=0u64;let mut negative_x=0u64;
 for (i,m) in modules.iter().enumerate(){let gates=m.edges.len()as u64;primitive+=gates;negative_x+=m.negative_x;
  println!("module={i} triple={} sign_bit={} sign={} point={:?} cycle_length={ORDER} adjacent_mcx={gates} toffoli={} negative_control_x={} full_state_permutation_checked=true",m.triple,m.sign_bit,m.sign,m.pt,19*gates,m.negative_x)}
 let target_code=*index.get(&TARGET).unwrap();let mut marks=Vec::new();
 for mask in 0..16{let mut code=0u16;for m in &modules{code=apply(code,m,mask,false)}let mut flag=false;flag^=code==target_code;let mark=flag;flag^=code==target_code;assert!(!flag);
  assert_eq!(points[code as usize],signed_sum(mask));if mark{marks.push(mask)}
  for m in modules.iter().rev(){code=apply(code,m,mask,true)}assert_eq!(code,0);
  println!("basis mask={mask} ec_point={:?} marked={} ancilla_cleared=true",signed_sum(mask),mark);
 }
 assert_eq!(marks,vec![5,14]);let oracle_mcx=2*primitive+2;let oracle_toffoli=38*primitive+34;
 let oracle_negative_x=2*negative_x+4*((WIDTH as u32-target_code.count_ones())as u64);
 println!("SUMMARY curve_p={P} group_order={ORDER} enumeration_field_tests={tests} translation_ec_adds={} point_register_bits={WIDTH} input_bits=4 phase_flag_bits=1 clean_ancillas=9 logical_qubits=24 modules={} adjacent_mcx_forward={primitive} toffoli_forward={} negative_control_x_forward={negative_x} comparator_target_code={target_code} comparator_toffoli_each=17 comparator_calls=2 oracle_mcx={oracle_mcx} oracle_toffoli={oracle_toffoli} oracle_negative_control_x={oracle_negative_x} marks={marks:?} all_1024_states_each_module_checked=true all_16_basis_oracles_checked=true",12*ORDER,modules.len(),19*primitive);
 println!("RUN_OK=1");}
