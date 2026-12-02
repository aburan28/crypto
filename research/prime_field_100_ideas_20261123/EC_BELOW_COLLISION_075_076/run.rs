// Frozen bounded natural partial-relation collector for #75/#76/#84.
// Public E/F_1009; the collector receives Q as a point and never its log.
// Source rows arise from a seeded aG+bQ stream and exact F+F, F+L, L+L
// membership. Every output row is replayed against original source IDs.
use std::collections::{HashMap,HashSet};
use std::time::Instant;
const P:i64=4001;const R:i64=4019;const SMALL:usize=8;const LARGE:usize=16;
const COLS:usize=SMALL+LARGE+2;const QCOL:usize=SMALL+LARGE;const RHS:usize=QCOL+1;
const CAP:usize=32;const SEEDS:[u64;3]=[0x7520_2026_1128_0001,0x7520_2026_1128_0002,0x7520_2026_1128_0003];
#[derive(Clone,Copy,Debug,Eq,PartialEq,Hash)]enum Pt{O,A(i64,i64)}
fn m(x:i64,n:i64)->i64{x.rem_euclid(n)}
fn inv(x:i64,n:i64)->i64{let(mut a,mut b,mut u,mut v)=(m(x,n),n,1,0);while b!=0{let q=a/b;(a,b)=(b,a-q*b);(u,v)=(v,u-q*v)}assert_eq!(a,1);m(u,n)}
fn neg(q:Pt)->Pt{match q{Pt::O=>q,Pt::A(x,y)=>Pt::A(x,m(-y,P))}}
fn add(q:Pt,t:Pt)->Pt{match(q,t){(Pt::O,v)|(v,Pt::O)=>v,(Pt::A(x,y),Pt::A(u,v))=>{if x==u&&m(y+v,P)==0{return Pt::O}let s=if x==u{m((3*x*x+1)*inv(2*y,P),P)}else{m((v-y)*inv(u-x,P),P)};let xx=m(s*s-x-u,P);Pt::A(xx,m(s*(x-xx)-y,P))}}}
#[derive(Default,Clone,Copy)]struct Cost{group_adds:u64,mod_adds:u64,mod_muls:u64,mod_invs:u64,lookups:u64,rank_checks:u64}
fn ca(a:Pt,b:Pt,c:&mut Cost)->Pt{c.group_adds+=1;add(a,b)}
fn cm(mut k:i64,mut q:Pt,c:&mut Cost)->Pt{if k<0{k=-k;q=neg(q)}let mut out=Pt::O;while k>0{if k&1!=0{out=ca(out,q,c)}q=ca(q,q,c);k>>=1}out}
fn valid(q:Pt)->bool{match q{Pt::O=>true,Pt::A(x,y)=>m(y*y-x*x*x-x-27,P)==0}}
fn ma(a:i64,b:i64,c:&mut Cost)->i64{c.mod_adds+=1;m(a+b,R)}
fn mm(a:i64,b:i64,c:&mut Cost)->i64{c.mod_muls+=1;m(a*b,R)}
fn mi(a:i64,c:&mut Cost)->i64{c.mod_invs+=1;inv(a,R)}
#[derive(Clone,Copy,Debug)]enum Kind{Full,One,Two}
#[derive(Clone,Copy,Debug)]struct Decomp{kind:Kind,i:usize,j:usize}
#[derive(Clone)]struct Source{id:usize,a:i64,b:i64,r:Pt,row:[i64;COLS],kind:Kind}
#[derive(Clone)]struct Combined{row:[i64;COLS],w:Vec<i64>}
fn base()->(Vec<Pt>,u64,i64){let mut out=Vec::new();let mut tests=0;let mut xmax=0;for x in 0..P{for y in 0..P{tests+=1;let q=Pt::A(x,y);if valid(q){out.push(q);xmax=x;break}}if out.len()==SMALL+LARGE{break}}(out,tests,xmax+1)}
fn tables(base:&[Pt],c:&mut Cost)->(HashMap<Pt,Decomp>,HashMap<Pt,Decomp>,[usize;3]){
 let mut full=HashMap::new();let mut all=HashMap::new();let mut counts=[0;3];
 for i in 0..SMALL{for j in i..SMALL{let p=ca(base[i],base[j],c);let d=Decomp{kind:Kind::Full,i,j};full.entry(p).or_insert(d);all.entry(p).or_insert(d);counts[0]+=1}}
 for i in 0..SMALL{for j in SMALL..SMALL+LARGE{let p=ca(base[i],base[j],c);all.entry(p).or_insert(Decomp{kind:Kind::One,i,j});counts[1]+=1}}
 for i in SMALL..SMALL+LARGE{for j in i..SMALL+LARGE{let p=ca(base[i],base[j],c);all.entry(p).or_insert(Decomp{kind:Kind::Two,i,j});counts[2]+=1}}
 (full,all,counts)
}
fn next(state:&mut u64)->u64{*state^=*state<<13;*state^=*state>>7;*state^=*state<<17;*state}
struct Stream{rows:Vec<(i64,i64,Pt)>,candidate:Cost,table:Cost,duplicates:usize,steps:Vec<(i64,i64,Pt)>}
fn stream(g:Pt,q:Pt,seed:u64,kind:&str)->Stream{
 let mut state=seed;let mut rows=Vec::new();let mut candidate=Cost::default();let mut table=Cost::default();let mut steps=Vec::new();
 if kind=="walk"{for _ in 0..8{let da=(next(&mut state)%R as u64)as i64;let db=1+(next(&mut state)%(R-1)as u64)as i64;let dp=ca(cm(da,g,&mut table),cm(db,q,&mut table),&mut table);assert!(valid(dp));steps.push((da,db,dp))}
  let(mut a,mut b,mut p)=(0,0,Pt::O);for _ in 0..CAP{let k=(next(&mut state)%8)as usize;let(da,db,dp)=steps[k];a=m(a+da,R);b=m(b+db,R);p=ca(p,dp,&mut candidate);rows.push((a,b,p))}
  assert_eq!(candidate.group_adds,CAP as u64);
 }else{assert_eq!(kind,"independent");for _ in 0..CAP{let a=(next(&mut state)%R as u64)as i64;let b=1+(next(&mut state)%(R-1)as u64)as i64;let p=ca(cm(a,g,&mut candidate),cm(b,q,&mut candidate),&mut candidate);rows.push((a,b,p))}}
 let mut seen=HashSet::new();let duplicates=rows.iter().filter(|r|!seen.insert(r.2)).count();
 Stream{rows,candidate,table,duplicates,steps}
}
fn collect(s:&[(i64,i64,Pt)],table:&HashMap<Pt,Decomp>,base:&[Pt],q:Pt,g:Pt,c:&mut Cost,verify:&mut Cost)->Vec<Source>{let mut out=Vec::new();for (trial,&(a,b,r)) in s.iter().enumerate(){c.lookups+=1;if let Some(&d)=table.get(&r){let mut row=[0;COLS];row[d.i]+=1;row[d.j]+=1;row[QCOL]=m(-b,R);row[RHS]=a;assert_eq!(ca(base[d.i],base[d.j],verify),r);let ag=cm(a,g,verify);let bq=cm(b,q,verify);assert_eq!(ca(ag,bq,verify),r);let id=out.len();out.push(Source{id,a,b,r,row,kind:d.kind});println!("source id={id} trial={trial} a={a} b={b} r={r:?} kind={:?} i={} j={}",d.kind,d.i,d.j)}}out}
fn combine(x:&mut Combined,p:&Combined,z:i64,c:&mut Cost){for j in 0..COLS{x.row[j]=ma(x.row[j],-mm(z,p.row[j],c),c)}for j in 0..x.w.len(){x.w[j]=ma(x.w[j],-mm(z,p.w[j],c),c)}}
fn filtered(src:&[Source],c:&mut Cost)->(Vec<Combined>,usize){let mut pivots:Vec<Option<Combined>>=vec![None;LARGE];let mut complete=Vec::new();let mut merges=0;for s in src{let mut w=vec![0;src.len()];w[s.id]=1;let mut x=Combined{row:s.row,w};let mut placed=false;for j in 0..LARGE{let col=SMALL+j;if x.row[col]==0{continue}if let Some(p)=&pivots[j]{let z=x.row[col];combine(&mut x,p,z,c);merges+=1}else{let z=mi(x.row[col],c);for v in &mut x.row{*v=mm(*v,z,c)}for v in &mut x.w{*v=mm(*v,z,c)}pivots[j]=Some(x.clone());placed=true;break}}if !placed{assert!(x.row[SMALL..QCOL].iter().all(|&v|v==0));complete.push(x)}}(complete,merges)}
fn replay(x:&Combined,src:&[Source],base:&[Pt],q:Pt,g:Pt,c:&mut Cost){let mut row=[0;COLS];for (i,&z) in x.w.iter().enumerate(){if z!=0{for j in 0..COLS{row[j]=ma(row[j],mm(z,src[i].row[j],c),c)}}}assert_eq!(row,x.row);let mut point=Pt::O;for j in 0..SMALL+LARGE{if row[j]!=0{point=ca(point,cm(row[j],base[j],c),c)}}if row[QCOL]!=0{point=ca(point,cm(row[QCOL],q,c),c)}assert_eq!(point,cm(row[RHS],g,c))}
fn rank(rows:&[[i64;COLS]],with_target:bool,c:&mut Cost)->(usize,Option<i64>){c.rank_checks+=1;let cols=if with_target{SMALL+1}else{SMALL};let mut z:Vec<[i64;SMALL+2]>=rows.iter().map(|r|{let mut v=[0;SMALL+2];v[..SMALL].copy_from_slice(&r[..SMALL]);if with_target{v[SMALL]=r[QCOL]}v[SMALL+1]=r[RHS];v}).collect();let mut h=0;for col in 0..cols{if let Some(k)=(h..z.len()).find(|&i|z[i][col]!=0){z.swap(h,k);let p=mi(z[h][col],c);for j in col..SMALL+2{z[h][j]=mm(z[h][j],p,c)}let pivot=z[h];for i in 0..z.len(){if i!=h{let a=z[i][col];if a!=0{for j in col..SMALL+2{z[i][j]=ma(z[i][j],-mm(a,pivot[j],c),c)}}}}h+=1}}let mut answer=None;if with_target{for row in z{if row[..SMALL].iter().all(|&v|v==0)&&row[SMALL]!=0{answer=Some(mm(row[SMALL+1],mi(row[SMALL],c),c));break}}}(h,answer)}
fn analyse(label:&str,src:&[Source],base:&[Pt],q:Pt,g:Pt,setup:Cost,collect_cost:Cost,source_verify:Cost){let mut filter_cost=Cost::default();let mut replay_cost=Cost::default();let mut rank_cost=Cost::default();let start=Instant::now();let (complete,merges)=filtered(src,&mut filter_cost);let filter_wall=start.elapsed().as_micros();let replay_start=Instant::now();for (i,x) in complete.iter().enumerate(){replay(x,src,base,q,g,&mut replay_cost);let support=x.w.iter().filter(|&&v|v!=0).count();println!("complete arm={label} id={i} sources={support} target_coeff={} rhs={}",x.row[QCOL],x.row[RHS])}let replay_wall=replay_start.elapsed().as_micros();let solve_start=Instant::now();let mut rows:Vec<[i64;COLS]>=complete.iter().map(|x|x.row).collect();let mut anchor=[0;COLS];anchor[0]=1;anchor[RHS]=1;rows.insert(0,anchor);let (rank_base,_)=rank(&rows,false,&mut rank_cost);let(rank_aug,answer)=rank(&rows,true,&mut rank_cost);if let Some(d)=answer{let mut check=Cost::default();assert_eq!(cm(d,g,&mut check),q)}let mut keep=Vec::new();for r in &rows{let old=rank(&keep,true,&mut rank_cost).0;let mut next=keep.clone();next.push(*r);if rank(&next,true,&mut rank_cost).0>old{keep.push(*r)}}let (keep_rank,keep_answer)=rank(&keep,true,&mut rank_cost);assert_eq!(keep_rank,rank_aug);assert_eq!(keep_answer,answer);let solve_wall=solve_start.elapsed().as_micros();let ms=start.elapsed().as_micros();println!("arm={label} trials={CAP} source_rows={} complete_rows={} independent_rows={} rank_base={rank_base} rank_aug={rank_aug} target_pinned={} recovered={} merges={merges} setup_group_adds={} candidate_group_adds={} source_verify_group_adds={} filter_mod_adds={} filter_mod_muls={} filter_mod_invs={} replay_group_adds={} replay_mod_adds={} replay_mod_muls={} rank_mod_adds={} rank_mod_muls={} rank_mod_invs={} relation_lookups={} filter_wall_us={filter_wall} replay_wall_us={replay_wall} rank_solve_wall_us={solve_wall} filter_replay_rank_wall_us={ms}",src.len(),complete.len(),keep.len(),answer.is_some(),answer.unwrap_or(-1),setup.group_adds,collect_cost.group_adds,source_verify.group_adds,filter_cost.mod_adds,filter_cost.mod_muls,filter_cost.mod_invs,replay_cost.group_adds,replay_cost.mod_adds,replay_cost.mod_muls,rank_cost.mod_adds,rank_cost.mod_muls,rank_cost.mod_invs,collect_cost.lookups)}
fn rho_step(s:(Pt,i64,i64),g:Pt,q:Pt,c:&mut Cost)->(Pt,i64,i64){
 let z=match s.0{Pt::O=>0,Pt::A(x,_)=>x%3};
 match z{0=>(ca(s.0,g,c),m(s.1+1,R),s.2),1=>(ca(s.0,q,c),s.1,m(s.2+1,R)),_=>(ca(s.0,s.0,c),m(2*s.1,R),m(2*s.2,R))}
}
fn rho(g:Pt,q:Pt){
 let start=Instant::now();let mut c=Cost::default();let mut transitions=0usize;let mut degenerates=0usize;
 for seed in 1..=4{
  let mut slow=(cm(seed,g,&mut c),seed,0);let mut fast=slow;
  for step in 1..=256{
   slow=rho_step(slow,g,q,&mut c);fast=rho_step(rho_step(fast,g,q,&mut c),g,q,&mut c);transitions+=3;
   if slow.0==fast.0{
    let den=m(fast.2-slow.2,R);
    if den==0{degenerates+=1;println!("rho seed={seed} step={step} denominator_zero=1");break}
    let x=m((slow.1-fast.1)*inv(den,R),R);assert_eq!(cm(x,g,&mut c),q);
    println!("rho target_pinned=true scalar={x} seed={seed} step={step} transitions={transitions} degenerates={degenerates} group_adds={} modular_inversions=1 wall_us={}",c.group_adds,start.elapsed().as_micros());return
   }
  }
 }
 println!("rho target_pinned=false scalar=-1 transitions={transitions} degenerates={degenerates} group_adds={} wall_us={} censored=true",c.group_adds,start.elapsed().as_micros());
}
fn main(){
 let targets=[Pt::A(3280,1514),Pt::A(1419,683),Pt::A(3957,905),Pt::A(1671,799)];
 let index:usize=std::env::args().nth(1).expect("target index 0..3").parse().unwrap();assert!(index<targets.len());
 let seed_index:usize=std::env::args().nth(2).expect("seed index 0..2").parse().unwrap();assert!(seed_index<3);
 let kind=std::env::args().nth(3).expect("producer walk|independent");assert!(kind=="walk"||kind=="independent");let seed=SEEDS[seed_index];
 let g=Pt::A(1,921);let q=targets[index];assert!(valid(g)&&valid(q));
 let setup_start=Instant::now();let count=1+(0..P).flat_map(|x|(0..P).map(move|y|Pt::A(x,y))).filter(|&pt|valid(pt)).count();assert_eq!(count,R as usize);
 let (base,y_tests,x_scans)=base();assert_eq!(base[0],g);assert_eq!(cm(R,g,&mut Cost::default()),Pt::O);let base_wall=setup_start.elapsed().as_micros();
 let fstart=Instant::now();let mut fcost=Cost::default();let mut full=HashMap::new();for i in 0..SMALL{for j in i..SMALL{let p=ca(base[i],base[j],&mut fcost);full.entry(p).or_insert(Decomp{kind:Kind::Full,i,j});}}let full_setup_wall=fstart.elapsed().as_micros();
 let astart=Instant::now();let mut acost=Cost::default();let (_check,all,pair_counts)=tables(&base,&mut acost);let all_setup_wall=astart.elapsed().as_micros();
 assert_eq!(full.len(),_check.len());assert_eq!(acost.group_adds,300);assert_eq!(fcost.group_adds,36);
 let sstart=Instant::now();let candidate=stream(g,q,seed,&kind);let candidate_wall=sstart.elapsed().as_micros();
 println!("input target_index={index} seed_index={seed_index} producer={kind} curve_p={P} order={R} group_count={count} seed={seed} cap={CAP} target_point={q:?} base_y_tests={y_tests} base_x_scans={x_scans} base_wall_us={base_wall} full_setup_group_adds={} full_setup_wall_us={full_setup_wall} all_setup_group_adds={} all_setup_wall_us={all_setup_wall} step_table_group_adds={} step_count={} steps={:?} candidate_group_adds={} duplicate_probes={} unique_points={} candidate_wall_us={candidate_wall} full_keys={} all_keys={} pair_work={pair_counts:?}",fcost.group_adds,acost.group_adds,candidate.table.group_adds,candidate.steps.len(),candidate.steps,candidate.candidate.group_adds,candidate.duplicates,CAP-candidate.duplicates,full.len(),all.len());
 let mut seen:HashMap<Pt,(usize,i64,i64)>=HashMap::new();let mut direct=None;let mut direct_cost=Cost::default();
 for(trial,&(a,b,p))in candidate.rows.iter().enumerate(){direct_cost.lookups+=1;if let Some(&(first,aa,bb))=seen.get(&p){let den=m(b-bb,R);if den!=0&&direct.is_none(){let d=m((aa-a)*inv(den,R),R);direct_cost.mod_invs+=1;assert_eq!(cm(d,g,&mut direct_cost),q);direct=Some((first,trial,d))}}else{seen.insert(p,(trial,a,b));}}
 println!("direct_collision first_usable={direct:?} hash_lookups={} unique_points={} inversions={} verify_group_adds={} censored={}",direct_cost.lookups,seen.len(),direct_cost.mod_invs,direct_cost.group_adds,direct.is_none());
 println!("begin_arm=full_only");let cfstart=Instant::now();let mut flookup=Cost::default();let mut fverify=Cost::default();let full_src=collect(&candidate.rows,&full,&base,q,g,&mut flookup,&mut fverify);let full_collect_wall=cfstart.elapsed().as_micros();
 println!("begin_arm=partial_filter");let castart=Instant::now();let mut alookup=Cost::default();let mut averify=Cost::default();let all_src=collect(&candidate.rows,&all,&base,q,g,&mut alookup,&mut averify);let all_collect_wall=castart.elapsed().as_micros();
 let mut kinds=[0;3];for s in &all_src{match s.kind{Kind::Full=>kinds[0]+=1,Kind::One=>kinds[1]+=1,Kind::Two=>kinds[2]+=1}}assert_eq!(full_src.len(),kinds[0]);
 for(i,s)in full_src.iter().enumerate(){assert_eq!(s.row,all_src.iter().filter(|r|matches!(r.kind,Kind::Full)).nth(i).unwrap().row)}
 println!("collection full_source_rows={} all_source_rows={} kind_counts={kinds:?} full_lookups={} all_lookups={} full_collect_wall_us={full_collect_wall} all_collect_wall_us={all_collect_wall} same_stream=true",full_src.len(),all_src.len(),flookup.lookups,alookup.lookups);
 let mut fcharged=flookup;fcharged.group_adds=candidate.candidate.group_adds;let mut acharged=alookup;acharged.group_adds=candidate.candidate.group_adds;
 analyse("full_only",&full_src,&base,q,g,fcost,fcharged,fverify);
 analyse("partial_filter",&all_src,&base,q,g,acost,acharged,averify);
 rho(g,q);
 println!("RUN_OK=1");
}
