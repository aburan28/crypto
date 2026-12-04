use std::{collections::{HashMap,BTreeMap},env,time::Instant};
const P:i64=1009;const R:i64=1013;const L:usize=32;const CAP:usize=512;
const SEEDS:[u64;4]=[11400714819323198485,128737889095973,4242424242,8675309];
#[derive(Clone,Copy,Debug,Eq,PartialEq,Hash,Ord,PartialOrd)]enum Pt{O,A(i64,i64)}
fn m(x:i64,n:i64)->i64{x.rem_euclid(n)}
fn inv(x:i64,n:i64)->i64{let(mut a,mut b,mut u,mut v)=(m(x,n),n,1,0);while b!=0{let q=a/b;(a,b)=(b,a-q*b);(u,v)=(v,u-q*v)}assert_eq!(a,1);m(u,n)}
fn neg(p:Pt)->Pt{match p{Pt::O=>p,Pt::A(x,y)=>Pt::A(x,m(-y,P))}}
fn add(a:Pt,b:Pt,c:&mut u64)->Pt{*c+=1;match(a,b){(Pt::O,t)|(t,Pt::O)=>t,(Pt::A(x,y),Pt::A(u,v))=>{if x==u&&m(y+v,P)==0{return Pt::O}let s=if x==u{m((3*x*x+1)*inv(2*y,P),P)}else{m((v-y)*inv(u-x,P),P)};let xx=m(s*s-x-u,P);Pt::A(xx,m(s*(x-xx)-y,P))}}}
fn mul(mut k:i64,mut p:Pt,c:&mut u64)->Pt{if k<0{k=-k;p=neg(p)}let mut o=Pt::O;while k>0{if k&1!=0{o=add(o,p,c)}p=add(p,p,c);k>>=1}o}
fn next(s:&mut u64)->u64{*s^=*s<<13;*s^=*s>>7;*s^=*s<<17;*s}
fn scan()->(Vec<Pt>,u64){let mut out=Vec::new();let mut tests=0;for x in 0..P{for y in 0..P{tests+=1;if m(y*y-x*x*x-x-14,P)==0{out.push(Pt::A(x,y));break}}if out.len()==L+2{break}}(out,tests)}
fn card()->i64{let mut n=1;for x in 0..P{for y in 0..P{if m(y*y-x*x*x-x-14,P)==0{n+=1}}}n}
fn canon(p:Pt)->(Pt,i64){match p{Pt::O=>(p,1),Pt::A(_,y)=>{if y<=m(-y,P){(p,1)}else{(neg(p),-1)}}}}
#[derive(Clone)]struct Edge{v:Vec<i64>,a:i64,b:i64,i:usize,j:usize,cand:usize}
#[derive(Clone)]struct Pivot{v:Vec<i64>,a:i64,b:i64,w:BTreeMap<usize,i64>}
fn absorb(row:&Edge,id:usize,piv:&mut[Option<Pivot>],ops:&mut[u64;3])->Option<(i64,i64,BTreeMap<usize,i64>)>{
 let mut v=row.v.clone();let(mut a,mut b)=(row.a,row.b);let mut w=BTreeMap::new();w.insert(id,1);
 for col in 0..L{if v[col]==0{continue}if let Some(p)=&piv[col]{let f=v[col];for j in col..L{ops[0]+=1;ops[1]+=1;v[j]=m(v[j]-f*p.v[j],R)}ops[0]+=2;ops[1]+=2;a=m(a-f*p.a,R);b=m(b-f*p.b,R);for(&k,&z)in &p.w{ops[0]+=1;ops[1]+=1;let nv=m(w.get(&k).copied().unwrap_or(0)-f*z,R);if nv==0{w.remove(&k);}else{w.insert(k,nv);}}}
 else{let z=inv(v[col],R);ops[2]+=1;for j in col..L{ops[1]+=1;v[j]=m(v[j]*z,R)}ops[1]+=2;a=m(a*z,R);b=m(b*z,R);for x in w.values_mut(){ops[1]+=1;*x=m(*x*z,R)}piv[col]=Some(Pivot{v,a,b,w});return None}}
 assert!(v.iter().all(|&x|x==0));Some((a,b,w))
}
fn check_witness(w:&BTreeMap<usize,i64>,edges:&[Edge],g:Pt,q:Pt,checks:&mut u64)->(i64,i64){
 let mut v=vec![0;L];let(mut a,mut b)=(0,0);let mut lhs=Pt::O;
 for(&id,&z)in w{let e=&edges[id];for j in 0..L{v[j]=m(v[j]+z*e.v[j],R)}a=m(a+z*e.a,R);b=m(b+z*e.b,R);let mut ept=Pt::O;for j in 0..L{if e.v[j]!=0{ept=add(ept,mul(e.v[j],edges_point(j,g,q),checks),checks)}}let _=ept;}
 assert!(v.iter().all(|&x|x==0));let rhs=add(mul(a,g,checks),mul(b,q,checks),checks);assert_eq!(rhs,Pt::O);let _=lhs;(a,b)
}
fn edges_point(_j:usize,_g:Pt,_q:Pt)->Pt{Pt::O}
fn rho(g:Pt,q:Pt)->(u64,i64,u64){fn step(s:(Pt,i64,i64),g:Pt,q:Pt,c:&mut u64)->(Pt,i64,i64){let bucket=match s.0{Pt::O=>0,Pt::A(x,_)=>x%3};match bucket{0=>(add(s.0,g,c),m(s.1+1,R),s.2),1=>(add(s.0,q,c),s.1,m(s.2+1,R)),_=>(add(s.0,s.0,c),m(2*s.1,R),m(2*s.2,R))}}let mut c=0;let start=(add(g,q,&mut c),1,1);let(mut s,mut h)=(start,start);for it in 1..=10000{s=step(s,g,q,&mut c);h=step(step(h,g,q,&mut c),g,q,&mut c);if s.0==h.0{let den=m(s.2-h.2,R);if den==0{continue}let d=m((h.1-s.1)*inv(den,R),R);let mut checks=0;assert_eq!(mul(d,g,&mut checks),q);return(it,d,c)}}panic!("rho cap")}
fn main(){let case:usize=env::args().nth(1).expect("case 0..3").parse().unwrap();assert!(case<4);let t=Instant::now();assert_eq!(card(),R);let (pts,ytests)=scan();assert_eq!(pts.len(),L+2);let g=pts[0];let q=pts[L+1];let mut guard=0;assert_eq!(mul(R,g,&mut guard),Pt::O);assert_eq!(mul(R,q,&mut guard),Pt::O);let mut pair_adds=0;let mut table:HashMap<Pt,Vec<(usize,usize)>>=HashMap::new();for i in 0..=L{for j in i..=L{let s=add(pts[i],pts[j],&mut pair_adds);table.entry(s).or_default().push((i,j));}}assert_eq!(pair_adds,561);
 println!("header case={case} seed={} p={P} order={R} G={g:?} Q={q:?} base={:?} y_tests={ytests} order_check_adds={guard} pair_setup_adds={pair_adds} pair_keys={}",SEEDS[case],&pts[1..=L],table.len());
 let mut state=SEEDS[case];let mut candidate_adds=0;let mut point_checks=0;let mut edge_ops=[0;3];let mut edges:Vec<Edge>=Vec::new();let mut piv:Vec<Option<Pivot>>=vec![None;L];let mut graph_pin=None;let mut first_dep=None;let mut hash_pin=None;let mut hash:HashMap<Pt,(i64,i64,usize)>=HashMap::new();let mut hash_lookups=0;for (pt,a,b,id) in [(Pt::O,0,0,usize::MAX),(g,1,0,usize::MAX),(q,0,1,usize::MAX)]{let(key,sign)=canon(pt);hash.entry(key).or_insert((m(sign*a,R),m(sign*b,R),id));}
 for cand in 0..CAP{let a=(next(&mut state)%R as u64)as i64;let b=(next(&mut state)%R as u64)as i64;let pt=add(mul(a,g,&mut candidate_adds),mul(b,q,&mut candidate_adds),&mut candidate_adds);println!("candidate index={cand} a={a} b={b} point={pt:?}");let(key,sign)=canon(pt);hash_lookups+=1;let aa=m(sign*a,R);let bb=m(sign*b,R);if let Some(&(old_a,old_b,old_idx))=hash.get(&key){if hash_pin.is_none(){let da=m(aa-old_a,R);let db=m(bb-old_b,R);if db!=0{let d=m(-da*inv(db,R),R);if mul(d,g,&mut point_checks)==q{hash_pin=Some(cand);println!("hash_pin index={cand} prior={old_idx} scalar={d} verified=true")}}}}else{hash.insert(key,(aa,bb,cand));}
 if let Some(matches)=table.get(&pt){for &(i,j)in matches{let mut v=vec![0;L];let small=usize::from(i==0)+usize::from(j==0);if i>0{v[i-1]+=1}if j>0{v[j-1]+=1}let eid=edges.len();let edge=Edge{v,a:m(a-small as i64,R),b,i,j,cand};let mut pc=0;assert_eq!(add(pts[i],pts[j],&mut pc),pt);point_checks+=pc;let rank_before=piv.iter().filter(|x|x.is_some()).count();let dep=absorb(&edge,eid,&mut piv,&mut edge_ops);edges.push(edge);let rank_after=piv.iter().filter(|x|x.is_some()).count();println!("edge id={eid} cand={cand} i={i} j={j} rank_before={rank_before} rank_after={rank_after} dep={}",dep.is_some());if let Some((da,db,w))=dep{if first_dep.is_none(){first_dep=Some(cand)}if db!=0&&graph_pin.is_none(){let d=m(-da*inv(db,R),R);if mul(d,g,&mut point_checks)==q{graph_pin=Some(cand);println!("graph_pin index={cand} edge={eid} scalar={d} A={da} B={db} witness={w:?} verified=true")}}}}}
 }
 let (rho_it,rho_d,rho_adds)=rho(g,q);let gp=graph_pin.map(|x|x as i64).unwrap_or(-1);let hp=hash_pin.map(|x|x as i64).unwrap_or(-1);let fd=first_dep.map(|x|x as i64).unwrap_or(-1);println!("summary case={case} cap={CAP} edges={} first_graph_dependency={fd} graph_pin={gp} hash_pin={hp} graph_rank={} pair_setup_adds={pair_adds} candidate_adds={candidate_adds} point_check_adds={point_checks} elimination_adds={} elimination_muls={} elimination_invs={} hash_lookups={hash_lookups} rho_iterations={rho_it} rho_adds={rho_adds} rho_scalar={rho_d} wall_us={} RUN_OK=1",edges.len(),piv.iter().filter(|x|x.is_some()).count(),edge_ops[0],edge_ops[1],edge_ops[2],t.elapsed().as_micros());
}
