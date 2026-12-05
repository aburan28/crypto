// #68 exact finite-field Tanner peeling and left-dependency certificates on natural EC rows.
use std::fs;use std::time::Instant;
const P:i64=1009;const MOD:i64=1013;const S:usize=8;const L:usize=16;const Q:usize=24;const RHS:usize=25;const N:usize=9;
#[derive(Clone,Copy,Debug,Eq,PartialEq)]enum Pt{O,A(i64,i64)}
fn m(x:i64,n:i64)->i64{x.rem_euclid(n)}
fn inv(x:i64,n:i64)->i64{let(mut a,mut b,mut u,mut v)=(m(x,n),n,1,0);while b!=0{let q=a/b;(a,b)=(b,a-q*b);(u,v)=(v,u-q*v)}assert_eq!(a,1);m(u,n)}
fn neg(p:Pt)->Pt{match p{Pt::O=>p,Pt::A(x,y)=>Pt::A(x,m(-y,P))}}
fn add(a:Pt,b:Pt)->Pt{match(a,b){(Pt::O,t)|(t,Pt::O)=>t,(Pt::A(x,y),Pt::A(u,v))=>{if x==u&&m(y+v,P)==0{return Pt::O}let s=if x==u{m((3*x*x+1)*inv(2*y,P),P)}else{m((v-y)*inv(u-x,P),P)};let xx=m(s*s-x-u,P);Pt::A(xx,m(s*(x-xx)-y,P))}}}
fn mul(mut k:i64,mut p:Pt)->Pt{if k<0{k=-k;p=neg(p)}let mut o=Pt::O;while k>0{if k&1!=0{o=add(o,p)}p=add(p,p);k>>=1}o}
fn base()->Vec<Pt>{let mut v=Vec::new();for x in 0..P{for y in 0..P{if m(y*y-x*x*x-x-14,P)==0{v.push(Pt::A(x,y));break}}if v.len()==S+L{break}}v}
#[derive(Default,Clone,Copy)]struct Ops{adds:u64,muls:u64,invs:u64,matvec:u64,nonzeros:u64}
fn plus(x:i64,y:i64,o:&mut Ops)->i64{o.adds+=1;m(x+y,MOD)}
fn prod(x:i64,y:i64,o:&mut Ops)->i64{o.muls+=1;m(x*y,MOD)}
fn inverse(x:i64,o:&mut Ops)->i64{o.invs+=1;inv(x,MOD)}
#[derive(Clone)]struct Row{v:Vec<i64>,w:Vec<i64>}
fn rank(a:&[Vec<i64>],width:usize,o:&mut Ops)->usize{let mut z=a.to_vec();let mut h=0;for c in 0..width{if let Some(k)=(h..z.len()).find(|&i|z[i][c]!=0){z.swap(h,k);let p=inverse(z[h][c],o);for j in c..width{z[h][j]=prod(z[h][j],p,o)}let pivot=z[h].clone();for i in 0..z.len(){if i!=h{let q=z[i][c];if q!=0{for j in c..width{z[i][j]=plus(z[i][j],-prod(q,pivot[j],o),o)}}}}h+=1}}h}
fn solve(a:&[Vec<i64>],b:&[i64],o:&mut Ops)->Option<Vec<i64>>{let n=b.len();let mut z=vec![vec![0;n+1];n];for i in 0..n{z[i][..n].copy_from_slice(&a[i]);z[i][n]=b[i]}for c in 0..n{let k=(c..n).find(|&i|z[i][c]!=0)?;z.swap(c,k);let p=inverse(z[c][c],o);for j in c..=n{z[c][j]=prod(z[c][j],p,o)}let pivot=z[c].clone();for i in 0..n{if i!=c{let q=z[i][c];if q!=0{for j in c..=n{z[i][j]=plus(z[i][j],-prod(q,pivot[j],o),o)}}}}}Some(z.iter().map(|r|r[n]).collect())}
fn matvec(a:&[Vec<i64>],x:&[i64],o:&mut Ops)->Vec<i64>{o.matvec+=1;let n=x.len();let mut y=vec![0;n];for i in 0..n{for j in 0..n{if a[i][j]!=0{o.nonzeros+=1;y[i]=plus(y[i],prod(a[i][j],x[j],o),o)}}}y}
fn parse()->Vec<Row>{let raw=fs::read_to_string("input.stdout").unwrap();let base=base();let g=base[0];let q=Pt::A(779,357);let mut sources=Vec::new();let mut block=0;let mut seen_first=false;for line in raw.lines(){if !line.starts_with("source "){continue}let t:Vec<&str>=line.split_whitespace().collect();assert_eq!(t.len(),10);let id:usize=t[1][3..].parse().unwrap();if id==0{if seen_first{block+=1;sources.clear()}else{seen_first=true}}if block==0{continue}assert_eq!(block,1);assert_eq!(id,sources.len());let a:i64=t[3][2..].parse().unwrap();let b:i64=t[4][2..].parse().unwrap();let x:i64=t[5][4..].trim_end_matches(',').parse().unwrap();let y:i64=t[6].trim_end_matches(')').parse().unwrap();let r=Pt::A(x,y);let i:usize=t[8][2..].parse().unwrap();let j:usize=t[9][2..].parse().unwrap();assert_eq!(add(base[i],base[j]),r);assert_eq!(add(mul(a,g),mul(b,q)),r);let mut v=vec![0;RHS+1];v[i]+=1;v[j]+=1;v[Q]=m(-b,MOD);v[RHS]=a;sources.push(v)}assert_eq!(sources.len(),152);let mut pivots:Vec<Option<Row>>=vec![None;L];let mut out=Vec::new();let mut op=Ops::default();for (id,src) in sources.iter().enumerate(){let mut w=vec![0;sources.len()];w[id]=1;let mut row=Row{v:src.clone(),w};let mut pivoted=false;for j in 0..L{let col=S+j;if row.v[col]==0{continue}if let Some(p)=&pivots[j]{let z=row.v[col];for k in 0..=RHS{row.v[k]=plus(row.v[k],-prod(z,p.v[k],&mut op),&mut op)}for k in 0..row.w.len(){row.w[k]=plus(row.w[k],-prod(z,p.w[k],&mut op),&mut op)}}else{let z=inverse(row.v[col],&mut op);for v in &mut row.v{*v=prod(*v,z,&mut op)}for v in &mut row.w{*v=prod(*v,z,&mut op)}pivots[j]=Some(row.clone());pivoted=true;break}}if !pivoted{assert!(row.v[S..Q].iter().all(|&v|v==0));out.push(row)}}assert_eq!(out.len(),136);for row in &out{let mut replay=vec![0;RHS+1];for(i,&z)in row.w.iter().enumerate(){if z!=0{for j in 0..=RHS{replay[j]=m(replay[j]+z*sources[i][j],MOD)}}}assert_eq!(replay,row.v);let mut lhs=Pt::O;for j in 0..S+L{if row.v[j]!=0{lhs=add(lhs,mul(row.v[j],base[j]))}}lhs=add(lhs,mul(row.v[Q],q));assert_eq!(lhs,mul(row.v[RHS],g))}println!("source_rows={} complete_rows={} witness_and_group_replays={} large_pivots={} filter_mod_adds={} filter_mod_muls={} filter_mod_invs={}",sources.len(),out.len(),out.len(),pivots.iter().filter(|p|p.is_some()).count(),op.adds,op.muls,op.invs);out}
fn vector(row:&[i64])->Vec<i64>{row[..S].iter().copied().chain([row[Q]]).collect()}
fn rows_for(completed:&[Row])->Vec<Vec<i64>>{
 let mut rows=Vec::with_capacity(completed.len()+1);
 let mut anchor=vec![0;RHS+1];anchor[0]=1;anchor[RHS]=1;rows.push(anchor);
 rows.extend(completed.iter().map(|r|r.v.clone()));rows
}
#[derive(Default,Clone,Copy)]struct DepCost{scan:u64,edges:u64,removed:u64,pivots:u64,rows:u64,ops:Ops}
fn peel_core(rows:&[Vec<i64>])->(Vec<usize>,DepCost){
 let mut active=vec![true;rows.len()];let mut cost=DepCost::default();
 loop{
  let mut degree=[0usize;N];let mut owner=[0usize;N];
  for (i,row) in rows.iter().enumerate(){if active[i]{for j in 0..N{cost.scan+=1;let c=if j<S{row[j]}else{row[Q]};if c!=0{degree[j]+=1;owner[j]=i;cost.edges+=1}}}}
  let mut remove=vec![false;rows.len()];for j in 0..N{if degree[j]==1{remove[owner[j]]=true}}
  let n=remove.iter().filter(|&&v|v).count();if n==0{break}
  for i in 0..rows.len(){if remove[i]{active[i]=false;cost.removed+=1}}
 }
 (active.iter().enumerate().filter_map(|(i,&v)|if v{Some(i)}else{None}).collect(),cost)
}
fn dependency(rows:&[Vec<i64>],indices:&[usize],cost:&mut DepCost)->Option<Vec<i64>>{
 let mut pivots:Vec<Option<(Vec<i64>,Vec<i64>)>>=vec![None;N];
 for &idx in indices{
  cost.rows+=1;let mut v=vector(&rows[idx]);let mut w=vec![0;rows.len()];w[idx]=1;
  for col in 0..N{if v[col]==0{continue}
   if let Some((pv,pw))=&pivots[col]{let f=v[col];for j in col..N{v[j]=plus(v[j],-prod(f,pv[j],&mut cost.ops),&mut cost.ops)}for j in 0..rows.len(){if pw[j]!=0{w[j]=plus(w[j],-prod(f,pw[j],&mut cost.ops),&mut cost.ops)}}}
   else{let z=inverse(v[col],&mut cost.ops);for j in col..N{v[j]=prod(v[j],z,&mut cost.ops)}for j in 0..rows.len(){if w[j]!=0{w[j]=prod(w[j],z,&mut cost.ops)}}pivots[col]=Some((v.clone(),w.clone()));cost.pivots+=1;break}
  }
  if v.iter().all(|&x|x==0){return Some(w)}
 }
 None
}
fn check_dep(rows:&[Vec<i64>],w:&[i64],g:Pt,q:Pt)->(usize,i64){
 let mut lhs=[0i64;N];let mut rhs=0;
 for (i,&z) in w.iter().enumerate(){if z!=0{for j in 0..N{let c=if j<S{rows[i][j]}else{rows[i][Q]};lhs[j]=m(lhs[j]+z*c,MOD)}rhs=m(rhs+z*rows[i][RHS],MOD)}}
 assert!(lhs.iter().all(|&v|v==0));assert_eq!(rhs,0);
 let base=base();let mut pt=Pt::O;for j in 0..S{pt=add(pt,mul(lhs[j],base[j]))}pt=add(pt,mul(lhs[S],q));assert_eq!(pt,mul(rhs,g));
 (w.iter().filter(|&&v|v!=0).count(),rhs)
}
fn target_solve(rows:&[Vec<i64>],g:Pt,q:Pt)->(usize,usize,i64){
 let mut o=Ops::default();let rb=rank(&rows.iter().map(|r|r[..S].to_vec()).collect::<Vec<_>>(),S,&mut o);
 let ra=rank(&rows.iter().map(|r|vector(r)).collect::<Vec<_>>(),N,&mut o);
 let mut selected=Vec::new();let mut rhs=Vec::new();
 for row in rows{let v=vector(row);let old=rank(&selected,N,&mut o);let mut next=selected.clone();next.push(v.clone());if rank(&next,N,&mut o)>old{selected.push(v);rhs.push(row[RHS])}if selected.len()==N{break}}
 assert_eq!(selected.len(),N);let x=solve(&selected,&rhs,&mut o).unwrap();assert_eq!(mul(x[S],g),q);
 for row in rows{let mut z=0;for j in 0..N{z=m(z+vector(row)[j]*x[j],MOD)}assert_eq!(z,m(row[RHS],MOD))}
 (rb,ra,x[S])
}
fn rho(g:Pt,q:Pt)->(u64,i64){
 fn step(s:(Pt,i64,i64),g:Pt,q:Pt)->(Pt,i64,i64){let bucket=match s.0{Pt::O=>0,Pt::A(x,_)=>x%3};match bucket{0=>(add(s.0,g),m(s.1+1,MOD),s.2),1=>(add(s.0,q),s.1,m(s.2+1,MOD)),_=>(add(s.0,s.0),m(2*s.1,MOD),m(2*s.2,MOD))}}
 let start=(add(g,q),1,1);let (mut slow,mut fast)=(start,start);
 for it in 1..=10000{slow=step(slow,g,q);fast=step(step(fast,g,q),g,q);if slow.0==fast.0{let den=m(slow.2-fast.2,MOD);if den==0{continue}let d=m((fast.1-slow.1)*inv(den,MOD),MOD);assert_eq!(mul(d,g),q);return(it,d)}}panic!("rho cap")
}
fn arm(label:&str,rows:&[Vec<i64>],g:Pt,q:Pt){
 let start=Instant::now();let (core,mut pc)=peel_core(rows);let peel_us=start.elapsed().as_micros();
 let mut core_edges=0;for &i in &core{for j in 0..N{if vector(&rows[i])[j]!=0{core_edges+=1}}}
 let start=Instant::now();let dep=dependency(rows,&core,&mut pc).expect("core dependency");let core_us=start.elapsed().as_micros();let (weight,_)=check_dep(rows,&dep,g,q);
 let mut dc=DepCost::default();let all:Vec<usize>=(0..rows.len()).collect();let start=Instant::now();let direct=dependency(rows,&all,&mut dc).expect("direct dependency");let direct_us=start.elapsed().as_micros();let (dweight,_)=check_dep(rows,&direct,g,q);
 let (rb,ra,target)=target_solve(rows,g,q);
 println!("arm={label} rows={} core_rows={} core_edges={core_edges} degree_scans={} edge_visits={} removed_rows={} core_pivots={} core_rows_processed={} core_dep_weight={weight} core_adds={} core_muls={} core_invs={} peel_wall_us={peel_us} core_wall_us={core_us} direct_pivots={} direct_rows_processed={} direct_dep_weight={dweight} direct_adds={} direct_muls={} direct_invs={} direct_wall_us={direct_us} rank_base={rb} rank_aug={ra} target={target} dependency_checks=true",rows.len(),core.len(),pc.scan,pc.edges,pc.removed,pc.pivots,pc.rows,pc.ops.adds,pc.ops.muls,pc.ops.invs,dc.pivots,dc.rows,dc.ops.adds,dc.ops.muls,dc.ops.invs);
 println!("dep_core arm={label} coeffs={dep:?}");println!("dep_direct arm={label} coeffs={direct:?}");
}
fn main(){let all=parse();assert_eq!(all.len(),136);for (id,row) in all.iter().enumerate(){let witness:Vec<(usize,i64)>=row.w.iter().enumerate().filter_map(|(i,&v)|if v!=0{Some((i,v))}else{None}).collect();println!("complete id={id} v={:?} witness={:?}",row.v,witness);}let full:Vec<Row>=all.iter().filter(|r|r.w.iter().filter(|&&x|x!=0).count()==1).cloned().collect();assert_eq!(full.len(),17);let b=base();let g=b[0];let q=Pt::A(779,357);let (it,d)=rho(g,q);println!("rho target={d} iterations={it} group_adds={}",3*it+1);arm("full_only",&rows_for(&full),g,q);arm("partial_filter",&rows_for(&all),g,q);println!("RUN_OK=1")}
