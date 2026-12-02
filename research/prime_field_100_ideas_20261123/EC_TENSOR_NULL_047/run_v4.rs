// #47 V4 full-support natural-matrix selection, on exact WS68 EC rows. Rust std only.
use std::collections::VecDeque;
const P:i64=1009; const N:i64=1013; const SMALL:usize=8; const LARGE:usize=16; const Q:usize=24; const RHS:usize=25; const C:usize=26; const HUB:usize=16;
#[derive(Clone,Copy,Debug,PartialEq,Eq)] enum Pt{O,A(i64,i64)}
fn m(x:i64,n:i64)->i64{x.rem_euclid(n)}
fn inv(x:i64,n:i64)->i64{let(mut a,mut b,mut u,mut v)=(m(x,n),n,1,0);while b!=0{let t=a/b;(a,b)=(b,a-t*b);(u,v)=(v,u-t*v)}assert_eq!(a,1);m(u,n)}
fn add(a:Pt,b:Pt)->Pt{match(a,b){(Pt::O,x)|(x,Pt::O)=>x,(Pt::A(x,y),Pt::A(u,v))=>{if x==u&&m(y+v,P)==0{return Pt::O}let s=if x==u{m((3*x*x+1)*inv(2*y,P),P)}else{m((v-y)*inv(u-x,P),P)};let xx=m(s*s-x-u,P);Pt::A(xx,m(s*(x-xx)-y,P))}}}
fn mul(mut k:i64,mut p:Pt)->Pt{if k<0{k=-k;p=match p{Pt::O=>p,Pt::A(x,y)=>Pt::A(x,m(-y,P))}}let mut out=Pt::O;while k>0{if k&1!=0{out=add(out,p)}p=add(p,p);k>>=1}out}
fn base()->Vec<Pt>{let mut v=Vec::new();for x in 0..P{for y in 0..P{if m(y*y-x*x*x-x-14,P)==0{v.push(Pt::A(x,y));break}}if v.len()==24{break}}v}
#[derive(Clone)]struct Source{id:usize,a:i64,b:i64,p:Pt,kind:String,i:usize,j:usize,row:[i64;C]}
fn val(line:&str,key:&str)->i64{line.split_whitespace().find_map(|t|t.strip_prefix(key)).unwrap().trim_end_matches(',').parse().unwrap()}
fn sources()->Vec<Source>{let s=include_str!("../WS68_NATURAL_PARTIAL.stdout");let lines:Vec<_>=s.lines().filter(|l|l.starts_with("source id=")).collect();assert_eq!(lines.len(),169);let mut out=Vec::new();for l in lines.into_iter().skip(17){let id=val(l,"id=") as usize;let a=val(l,"a=");let b=val(l,"b=");let r=l.split("r=A(").nth(1).unwrap().split(')').next().unwrap();let mut xy=r.split(',');let x=xy.next().unwrap().trim().parse().unwrap();let y=xy.next().unwrap().trim().parse().unwrap();let kind=l.split("kind=").nth(1).unwrap().split_whitespace().next().unwrap().to_string();let i=val(l,"i=") as usize;let j=val(l,"j=") as usize;let mut row=[0;C];row[i]+=1;row[j]+=1;row[Q]=m(-b,N);row[RHS]=a;out.push(Source{id,a,b,p:Pt::A(x,y),kind,i,j,row})}assert_eq!(out.len(),152);out}
#[derive(Default,Clone,Copy)]struct Cost{adds:u64,muls:u64,invs:u64,cell_scans:u64,path_scans:u64,edge_visits:u64}
fn reduce(row:&mut[i64;C],pivot:&[i64;C],col:usize,c:&mut Cost){let z=row[col];if z==0{return}for k in 0..C{row[k]=m(row[k]-z*pivot[k],N);c.adds+=1;c.muls+=1}}
fn normalize(row:&mut[i64;C],col:usize,c:&mut Cost){let z=inv(row[col],N);c.invs+=1;for k in 0..C{row[k]=m(row[k]*z,N);c.muls+=1}}
fn generic(rows:&[Source],c:&mut Cost)->Vec<[i64;C]>{let mut pivots:[Option<[i64;C]>;LARGE]=[None;LARGE];let mut done=Vec::new();for s in rows{let mut x=s.row;let mut placed=false;for j in 0..LARGE{let col=SMALL+j;c.cell_scans+=1;if x[col]==0{continue}if let Some(p)=pivots[j]{reduce(&mut x,&p,col,c)}else{normalize(&mut x,col,c);pivots[j]=Some(x);placed=true;break}}if !placed{assert!(x[SMALL..Q].iter().all(|&v|v==0));done.push(x)}}done}
fn path(u:usize,v:usize,tree:&[Vec<(usize,usize)>],c:&mut Cost)->Option<Vec<usize>>{let mut parent:[Option<(usize,usize)>;17]=[None;17];let mut q=VecDeque::from([u]);parent[u]=Some((u,usize::MAX));while let Some(x)=q.pop_front(){if x==v{break}for &(y,e) in &tree[x]{c.path_scans+=1;if parent[y].is_none(){parent[y]=Some((x,e));q.push_back(y)}}}parent[v]?;let mut edges=Vec::new();let mut x=v;while x!=u{let (prev,e)=parent[x].unwrap();edges.push(e);x=prev}edges.reverse();Some(edges)}
fn endpoints(s:&Source)->Option<(usize,usize)>{match s.kind.as_str(){"Full"=>None,"One"=>Some((HUB,s.j-SMALL)),"Two"=>Some((s.i-SMALL,s.j-SMALL)),_=>panic!("kind")}}
fn cycle(rows:&[Source],c:&mut Cost)->(Vec<[i64;C]>,usize,usize,usize,usize){let mut tree:Vec<Vec<(usize,usize)>>=vec![Vec::new();17];let mut done=Vec::new();let(mut forest,mut closed,mut failed,mut path_edges)=(0,0,0,0);for (id,s) in rows.iter().enumerate(){let Some((u,v))=endpoints(s)else{done.push(s.row);continue};if let Some(edges)=path(u,v,&tree,c){path_edges+=edges.len();let mut pivots:[Option<[i64;C]>;LARGE]=[None;LARGE];for &e in &edges{let mut x=rows[e].row;for j in 0..LARGE{let col=SMALL+j;c.cell_scans+=1;if x[col]==0{continue}if let Some(p)=pivots[j]{reduce(&mut x,&p,col,c)}else{normalize(&mut x,col,c);pivots[j]=Some(x);break}}}let mut x=s.row;for j in 0..LARGE{let col=SMALL+j;c.cell_scans+=1;if x[col]==0{continue}if let Some(p)=pivots[j]{reduce(&mut x,&p,col,c)}}if x[SMALL..Q].iter().all(|&z|z==0){done.push(x);closed+=1}else{failed+=1}}else{tree[u].push((v,id));tree[v].push((u,id));forest+=1}}(done,forest,closed,failed,path_edges)}
fn component(rows:&[Source],c:&mut Cost)->(Vec<[i64;C]>,usize){let mut adj=vec![Vec::new();17];for s in rows{if let Some((u,v))=endpoints(s){adj[u].push(v);adj[v].push(u)}}let mut comp=[usize::MAX;17];let mut groups=0;for start in 0..17{if comp[start]!=usize::MAX{continue}comp[start]=groups;let mut queue=VecDeque::from([start]);while let Some(x)=queue.pop_front(){for &y in &adj[x]{c.edge_visits+=1;if comp[y]==usize::MAX{comp[y]=groups;queue.push_back(y)}}}groups+=1}let mut out:Vec<[i64;C]>=rows.iter().filter(|s|s.kind=="Full").map(|s|s.row).collect();for k in 0..groups{let sub:Vec<Source>=rows.iter().filter(|s|endpoints(s).is_some_and(|(u,_)|comp[u]==k)).cloned().collect();out.extend(generic(&sub,c))}(out,groups)}
fn ranks(rows:&[[i64;C]],c:&mut Cost)->(usize,usize,Option<i64>){let mut a=rows.to_vec();let mut anchor=[0;C];anchor[0]=1;anchor[RHS]=1;a.push(anchor);let mut base=Vec::new();let mut aug=Vec::new();for x in &a{let mut b=[0;C];b[..SMALL].copy_from_slice(&x[..SMALL]);b[RHS]=x[RHS];base.push(b);let mut d=b;d[SMALL]=x[Q];aug.push(d)}let rb=rank(&mut base,SMALL,c);let ra=rank(&mut aug,SMALL+1,c);let mut answer=None;for x in aug{if x[..SMALL].iter().all(|&v|v==0)&&x[SMALL]!=0{let z=m(x[RHS]*inv(x[SMALL],N),N);if let Some(old)=answer{assert_eq!(old,z)}answer=Some(z)}}(rb,ra,answer)}
fn rank(rows:&mut[[i64;C]],cols:usize,c:&mut Cost)->usize{let mut h=0;for col in 0..cols{if h>=rows.len(){break}let mut found=None;for i in h..rows.len(){c.cell_scans+=1;if rows[i][col]!=0{found=Some(i);break}}if let Some(k)=found{rows.swap(h,k);normalize(&mut rows[h],col,c);let p=rows[h];for i in 0..rows.len(){if i!=h{reduce(&mut rows[i],&p,col,c)}}h+=1}}h}
fn check(rows:&[Source],base:&[Pt],g:Pt,q:Pt){let mut kinds=[0;3];for (id,s) in rows.iter().enumerate(){assert_eq!(id,s.id);assert_eq!(add(base[s.i],base[s.j]),s.p);assert_eq!(add(mul(s.a,g),mul(s.b,q)),s.p);assert_eq!(s.row[s.i],if s.i==s.j{2}else{1});match s.kind.as_str(){"Full"=>kinds[0]+=1,"One"=>kinds[1]+=1,"Two"=>kinds[2]+=1,_=>panic!("kind")}}assert_eq!(kinds,[17,68,67]);println!("source_witnesses={} kinds={:?} input_bytes={} curve=F1009:y2=x3+x+14 order=1013",rows.len(),kinds,include_str!("../WS68_NATURAL_PARTIAL.stdout").len())}
fn check_complete(label:&str,rows:&[[i64;C]],base:&[Pt],g:Pt,q:Pt){for (i,r) in rows.iter().enumerate(){assert!(r[SMALL..Q].iter().all(|&v|v==0));let mut left=Pt::O;for j in 0..SMALL{left=add(left,mul(r[j],base[j]))}left=add(left,mul(r[Q],q));assert_eq!(left,mul(r[RHS],g),"{label} row {i}")}println!("{label} complete_witnesses={}",rows.len())}
fn old_main(){let base=base();let g=Pt::A(0,425);let q=Pt::A(779,357);assert_eq!(base[0],g);assert_eq!(mul(N,g),Pt::O);let src=sources();check(&src,&base,g,q);let mut cg=Cost::default();let generic=generic(&src,&mut cg);check_complete("generic",&generic,&base,g,q);let mut cc=Cost::default();let(comp,groups)=component(&src,&mut cc);check_complete("component",&comp,&base,g,q);let mut cr=Cost::default();let(ring,forest,closed,failed,path_edges)=cycle(&src,&mut cr);check_complete("cycle",&ring,&base,g,q);let mut rg=Cost::default();let mut rc=Cost::default();let mut rr=Cost::default();let (gb,ga,gd)=ranks(&generic,&mut rg);let(cb,ca,cd)=ranks(&comp,&mut rc);let(rb,ra,rd)=ranks(&ring,&mut rr);for d in [gd,cd,rd].into_iter().flatten(){assert_eq!(mul(d,g),q)}println!("generic complete={} rank_base={} rank_aug={} target={:?} filter_cost=adds:{} muls:{} invs:{} cells:{} rank_cost=adds:{} muls:{} invs:{} cells:{}",generic.len(),gb,ga,gd,cg.adds,cg.muls,cg.invs,cg.cell_scans,rg.adds,rg.muls,rg.invs,rg.cell_scans);println!("component groups={} complete={} rank_base={} rank_aug={} target={:?} filter_cost=adds:{} muls:{} invs:{} cells:{} edge_visits:{} rank_cost=adds:{} muls:{} invs:{} cells:{}",groups,comp.len(),cb,ca,cd,cc.adds,cc.muls,cc.invs,cc.cell_scans,cc.edge_visits,rc.adds,rc.muls,rc.invs,rc.cell_scans);println!("cycle complete={} rank_base={} rank_aug={} target={:?} tree_edges={} closures={} nonclosing={} path_edges={} filter_cost=adds:{} muls:{} invs:{} cells:{} path_scans:{} rank_cost=adds:{} muls:{} invs:{} cells:{}",ring.len(),rb,ra,rd,forest,closed,failed,path_edges,cr.adds,cr.muls,cr.invs,cr.cell_scans,cr.path_scans,rr.adds,rr.muls,rr.invs,rr.cell_scans);assert_eq!(forest+closed+failed+17,src.len());println!("scope=source_replay_and_filter_only setup_and_candidate_cost_from_WS68_required=true modular_costs_include_dense_row_ops=true point_arithmetic_unpriced=true");}

// Exact finite-field rank factorization A = U V, with U original pivot columns
// and V the top rows of reduced row-echelon form. No rank truncation.
fn factor(a:&Vec<Vec<i64>>,c:&mut Cost)->(Vec<Vec<i64>>,Vec<Vec<i64>>){let rows=a.len();let cols=a[0].len();let mut t=a.clone();let mut piv=Vec::new();let mut h=0;for col in 0..cols{if h==rows{break}let mut found=None;for i in h..rows{c.cell_scans+=1;if t[i][col]!=0{found=Some(i);break}}if let Some(k)=found{t.swap(h,k);let z=inv(t[h][col],N);c.invs+=1;for j in 0..cols{t[h][j]=m(t[h][j]*z,N);c.muls+=1}let p=t[h].clone();for i in 0..rows{if i==h{continue}let x=t[i][col];if x!=0{for j in 0..cols{t[i][j]=m(t[i][j]-x*p[j],N);c.adds+=1;c.muls+=1}}}piv.push(col);h+=1}}let r=h;let u:(Vec<Vec<i64>>)=a.iter().map(|row|piv.iter().map(|&j|row[j]).collect()).collect();let v=t[..r].to_vec();for i in 0..rows{for j in 0..cols{let mut z=0;for k in 0..r{z=m(z+u[i][k]*v[k][j],N)}assert_eq!(z,a[i][j],"factor reconstruction {i},{j}")}}(u,v)}
fn ma(a:i64,b:i64,c:&mut Cost)->i64{c.adds+=1;m(a+b,N)}
fn mm(a:i64,b:i64,c:&mut Cost)->i64{c.muls+=1;m(a*b,N)}
fn prior_main(){let b=base();let g=Pt::A(0,425);let q=Pt::A(779,357);assert_eq!(b[0],g);assert_eq!(mul(N,g),Pt::O);let src=sources();check(&src,&b,g,q);let mut cf=Cost::default();let full=generic(&src,&mut cf);check_complete("all_full",&full,&b,g,q);let mut choose=Cost::default();let mut chosen:Vec<[i64;C]>=Vec::new();for row in &full{let mut test=chosen.clone();test.push(*row);for r in &mut test{r[SMALL]=r[Q];r[SMALL+1..C].fill(0)}let rank=rank(&mut test,SMALL+1,&mut choose);if rank>chosen.len(){chosen.push(*row);if chosen.len()==9{break}}}assert_eq!(chosen.len(),9);check_complete("selected",&chosen,&b,g,q);let mut rs=Cost::default();let(rb,ra,target)=ranks(&chosen,&mut rs);assert_eq!((rb,ra,target),(8,9,Some(701)));assert_eq!(mul(target.unwrap(),g),q);
 let mut a=vec![vec![0i64;16];16];for i in 0..9{for j in 0..8{a[i][j]=chosen[i][j]}a[i][8]=chosen[i][Q]}let mut fcost=Cost::default();let a1:Vec<Vec<i64>>=(0..4).map(|p0|(0..64).map(|tail|a[p0*4+tail/16][tail%16]).collect()).collect();let (u1,v1)=factor(&a1,&mut fcost);let r1=v1.len();let a2:Vec<Vec<i64>>=(0..r1*4).map(|r|(0..16).map(|tail|v1[r/4][(r%4)*16+tail]).collect()).collect();let (u2,v2)=factor(&a2,&mut fcost);let r2=v2.len();let a3:Vec<Vec<i64>>=(0..r2*4).map(|r|(0..4).map(|tail|v2[r/4][(r%4)*4+tail]).collect()).collect();let (u3,v3)=factor(&a3,&mut fcost);let r3=v3.len();let storage=u1.len()*r1+u2.len()*r2+u3.len()*r3+v3.len()*4;
 let x:Vec<i64>=(0..16).map(|i|if i<9{((17*i+3)%1013) as i64}else{0}).collect();let mut direct=vec![0;16];let mut dc=Cost::default();for i in 0..9{for j in 0..9{direct[i]=ma(direct[i],mm(a[i][j],x[j],&mut dc),&mut dc)}}
 let mut tc=Cost::default();let mut w3=vec![vec![0;4];r3];for k in 0..r3{for p2 in 0..4{for p3 in 0..4{w3[k][p2]=ma(w3[k][p2],mm(v3[k][p3],x[p2*4+p3],&mut tc),&mut tc)}}}let mut w2=vec![0;r2];for k in 0..r2{for p2 in 0..4{for j in 0..r3{w2[k]=ma(w2[k],mm(u3[k*4+p2][j],w3[j][p2],&mut tc),&mut tc)}}}let mut w1=vec![vec![0;4];r1];for k in 0..r1{for p1 in 0..4{for j in 0..r2{w1[k][p1]=ma(w1[k][p1],mm(u2[k*4+p1][j],w2[j],&mut tc),&mut tc)}}}let mut out=vec![0;16];for p0 in 0..4{for p1 in 0..4{for k in 0..r1{out[p0*4+p1]=ma(out[p0*4+p1],mm(u1[p0][k],w1[k][p1],&mut tc),&mut tc)}}}assert_eq!(out,direct);
 let mut reconstructed=0;for i in 0..16{for j in 0..16{let(mut z,p0,p1,p2,p3)=(0,i/4,i%4,j/4,j%4);for k1 in 0..r1{for k2 in 0..r2{for k3 in 0..r3{z=m(z+u1[p0][k1]*u2[k1*4+p1][k2]*u3[k2*4+p2][k3]*v3[k3][p3],N)}}}assert_eq!(z,a[i][j],"TT entry {i},{j}");reconstructed+=1}}
 println!("input source_rows={} complete_rows={} chosen_rows={} rank_base={} rank_aug={} target={:?} chosen_rank_cost=adds:{} muls:{} invs:{}",src.len(),full.len(),chosen.len(),rb,ra,target,choose.adds,choose.muls,choose.invs);println!("tensor dims=[4,4,4,4] padded_matrix=16x16 original_matrix=9x9 ranks=[1,{r1},{r2},{r3},1] storage_entries={} dense_padded_entries=256 exact_entries_checked={} factor_cost=adds:{} muls:{} invs:{} scans:{}",storage,reconstructed,fcost.adds,fcost.muls,fcost.invs,fcost.cell_scans);println!("matvec_input={:?} direct_output={:?} contracted_output={:?} direct_cost=adds:{} muls:{} contraction_cost=adds:{} muls:{}",&x[..9],&direct[..9],&out[..9],dc.adds,dc.muls,tc.adds,tc.muls);println!("scope=exact_finite_field_tensor_train_selected_independent_EC_rows no_rank_truncation=true producer_and_filter_cost_external=true no_kernel_solver_benefit_claim=true");}

// A tensor-train Krylov solve on the same selected EC coefficient matrix.
// This is a genuine black-box linear solve: nine repeated TT matvecs build
// A[b,Ab,...,A^8 b] c=b, then x=[b,Ab,...,A^8 b]c is checked on all rows.
struct TT{u1:Vec<Vec<i64>>,u2:Vec<Vec<i64>>,u3:Vec<Vec<i64>>,v3:Vec<Vec<i64>>,r1:usize,r2:usize,r3:usize}
fn tt_matvec(tt:&TT,x:&[i64],c:&mut Cost)->Vec<i64>{
 assert_eq!(x.len(),9);let mut xx=[0i64;16];xx[..9].copy_from_slice(x);
 let mut w3=vec![vec![0;4];tt.r3];
 for k in 0..tt.r3{for p2 in 0..4{for p3 in 0..4{w3[k][p2]=ma(w3[k][p2],mm(tt.v3[k][p3],xx[p2*4+p3],c),c)}}}
 let mut w2=vec![0;tt.r2];
 for k in 0..tt.r2{for p2 in 0..4{for j in 0..tt.r3{w2[k]=ma(w2[k],mm(tt.u3[k*4+p2][j],w3[j][p2],c),c)}}}
 let mut w1=vec![vec![0;4];tt.r1];
 for k in 0..tt.r1{for p1 in 0..4{for j in 0..tt.r2{w1[k][p1]=ma(w1[k][p1],mm(tt.u2[k*4+p1][j],w2[j],c),c)}}}
 let mut out=vec![0;16];
 for p0 in 0..4{for p1 in 0..4{for j in 0..tt.r1{out[p0*4+p1]=ma(out[p0*4+p1],mm(tt.u1[p0][j],w1[j][p1],c),c)}}}
 assert!(out[9..].iter().all(|&z|z==0));out[..9].to_vec()
}
fn dense_matvec(a:&[Vec<i64>],x:&[i64],c:&mut Cost)->Vec<i64>{let mut out=vec![0;a.len()];for i in 0..a.len(){for j in 0..x.len(){out[i]=ma(out[i],mm(a[i][j],x[j],c),c)}}out}
fn gauss(a:&[Vec<i64>],b:&[i64],c:&mut Cost)->Option<Vec<i64>>{
 let n=b.len();let mut t=vec![vec![0;n+1];n];for i in 0..n{t[i][..n].copy_from_slice(&a[i]);t[i][n]=b[i]}
 for col in 0..n{let mut found=None;for i in col..n{c.cell_scans+=1;if t[i][col]!=0{found=Some(i);break}}
  let i=found?;t.swap(col,i);let z=inv(t[col][col],N);c.invs+=1;
  for j in 0..=n{t[col][j]=mm(t[col][j],z,c)}
  let pivot=t[col].clone();for i in 0..n{if i!=col{let f=t[i][col];if f!=0{for j in 0..=n{t[i][j]=m(t[i][j]-mm(f,pivot[j],c),N);c.adds+=1}}}}}
 Some((0..n).map(|i|t[i][n]).collect())
}
fn krylov_closure(v:&[Vec<i64>],b:&[i64],c:&mut Cost)->Option<(usize,Vec<i64>)>{
 let n=b.len();for d in 1..=n{let mut t=vec![vec![0;d+1];n];for i in 0..n{for j in 0..d{t[i][j]=v[j+1][i]}t[i][d]=b[i]}
  let mut h=0;let mut pivot=Vec::new();for col in 0..d{let mut found=None;for i in h..n{c.cell_scans+=1;if t[i][col]!=0{found=Some(i);break}}if let Some(i)=found{t.swap(h,i);let z=inv(t[h][col],N);c.invs+=1;for j in 0..=d{t[h][j]=mm(t[h][j],z,c)}let r=t[h].clone();for i in 0..n{if i!=h{let f=t[i][col];if f!=0{for j in 0..=d{t[i][j]=m(t[i][j]-mm(f,r[j],c),N);c.adds+=1}}}}pivot.push(col);h+=1}}
  if (h..n).any(|i|t[i][d]!=0){continue}let mut coeff=vec![0;d];for (i,&col) in pivot.iter().enumerate(){coeff[col]=t[i][d]}return Some((d,coeff))}
 None
}
fn first_dependency(v:&[Vec<i64>],c:&mut Cost)->Option<(usize,Vec<i64>)>{
 let n=9;for d in 1..=n{let mut t=vec![vec![0;d+1];n];for i in 0..n{for j in 0..d{t[i][j]=v[j][i]}t[i][d]=v[d][i]}
  let(mut h,mut piv)=(0,Vec::new());for col in 0..d{let mut found=None;for i in h..n{c.cell_scans+=1;if t[i][col]!=0{found=Some(i);break}}if let Some(k)=found{t.swap(h,k);let z=inv(t[h][col],N);c.invs+=1;for j in col..=d{t[h][j]=mm(t[h][j],z,c)}let p=t[h].clone();for i in 0..n{if i!=h&&t[i][col]!=0{let z=t[i][col];for j in col..=d{t[i][j]=m(t[i][j]-mm(z,p[j],c),N);c.adds+=1}}}piv.push(col);h+=1}}
  if (h..n).any(|i|t[i][d]!=0){continue}let mut coeff=vec![0;d];for (i,&col)in piv.iter().enumerate(){coeff[col]=t[i][d]}return Some((d,coeff))}None
}
fn direct_null(a:&[Vec<i64>],c:&mut Cost)->(usize,Vec<i64>){let mut t=a.to_vec();let mut piv=Vec::new();let mut h=0;for col in 0..9{let k=(h..9).find(|&i|t[i][col]!=0);if let Some(k)=k{t.swap(h,k);let z=inv(t[h][col],N);c.invs+=1;for j in 0..9{t[h][j]=mm(t[h][j],z,c)}let p=t[h].clone();for i in 0..9{if i!=h&&t[i][col]!=0{let z=t[i][col];for j in 0..9{t[i][j]=m(t[i][j]-mm(z,p[j],c),N);c.adds+=1}}}piv.push(col);h+=1}}let free=(0..9).find(|j|!piv.contains(j)).expect("singular");let mut x=vec![0;9];x[free]=1;for(i,&col)in piv.iter().enumerate(){x[col]=m(-t[i][free],N)}(h,x)}
fn normalize_kernel(x:&mut[i64]){let j=x.iter().rposition(|&z|z!=0).unwrap();let scale=inv(x[j],N);for z in x{*z=m(*z*scale,N)}}
fn main(){let pts=base();let g=Pt::A(0,425);let q=Pt::A(779,357);assert_eq!(pts[0],g);assert_eq!(mul(N,g),Pt::O);let src=sources();check(&src,&pts,g,q);let mut filter=Cost::default();let full=generic(&src,&mut filter);check_complete("all_full",&full,&pts,g,q);assert_eq!(full.len(),136);
 let(mut chosen,mut ids)=(Vec::<[i64;C]>::new(),Vec::<usize>::new());
 let mut select=Cost::default();
 let mut support_scans=0_u64;
 let mut covered=[false;9];
 while chosen.len()<8 {
   let mut best:Option<(usize,usize)>=None;
   for (i,row) in full.iter().enumerate() {
     if ids.contains(&i) {continue}
     let mut trial=chosen.clone();trial.push(*row);
     for r in &mut trial {r[SMALL]=r[Q];r[SMALL+1..C].fill(0)}
     if rank(&mut trial,9,&mut select)!=chosen.len()+1 {continue}
     let mut gain=0;
     for j in 0..9 {
       support_scans+=1;
       let z=if j<8 {row[j]} else {row[Q]};
       if z!=0&&!covered[j] {gain+=1}
     }
     if best.is_none_or(|(_,old)|gain>old) {best=Some((i,gain))}
   }
   let Some((i,_))=best else {println!("CENSORED=1 no_rank_eight_selection");return};
   let row=full[i];ids.push(i);chosen.push(row);
   for j in 0..9 {covered[j]|=if j<8 {row[j]!=0} else {row[Q]!=0}}
 }
 if covered.iter().any(|&z|!z) {println!("CENSORED=1 zero_column_after_coverage_selection selected_ids={ids:?} covered={covered:?} selection_add={} selection_mul={} selection_inv={} support_scans={support_scans}",select.adds,select.muls,select.invs);return}
 let mut dep=None;
 for (i,row) in full.iter().enumerate() {
   if ids.contains(&i) {continue}
   let mut trial=chosen.clone();trial.push(*row);
   for r in &mut trial {r[SMALL]=r[Q];r[SMALL+1..C].fill(0)}
   if rank(&mut trial,9,&mut select)==8 {dep=Some(i);break}
 }
 let Some(i)=dep else {println!("CENSORED=1 no_natural_dependent_ninth selected_ids={ids:?} selection_add={} selection_mul={} selection_inv={} support_scans={support_scans}",select.adds,select.muls,select.invs);return};
 ids.push(i);chosen.push(full[i]);check_complete("selected",&chosen,&pts,g,q);
 let mut a=vec![vec![0;9];9];for i in 0..9{for j in 0..8{a[i][j]=chosen[i][j]}a[i][8]=chosen[i][Q]}let mut ga=Cost::default();let(rank_a,mut direct)=direct_null(&a,&mut ga);assert_eq!(rank_a,8);
 let mut ap=vec![vec![0;16];16];for i in 0..9{ap[i][..9].copy_from_slice(&a[i])}let mut fc=Cost::default();let a1:Vec<Vec<i64>>=(0..4).map(|p|(0..64).map(|t|ap[p*4+t/16][t%16]).collect()).collect();let(u1,v1)=factor(&a1,&mut fc);let r1=v1.len();let a2:Vec<Vec<i64>>=(0..r1*4).map(|r|(0..16).map(|t|v1[r/4][(r%4)*16+t]).collect()).collect();let(u2,v2)=factor(&a2,&mut fc);let r2=v2.len();let a3:Vec<Vec<i64>>=(0..r2*4).map(|r|(0..4).map(|t|v2[r/4][(r%4)*4+t]).collect()).collect();let(u3,v3)=factor(&a3,&mut fc);let r3=v3.len();let storage=u1.len()*r1+u2.len()*r2+u3.len()*r3+v3.len()*4;let tt=TT{u1,u2,u3,v3,r1,r2,r3};
 for i in 0..16{for j in 0..16{let(p0,p1,p2,p3)=(i/4,i%4,j/4,j%4);let mut z=0;for k1 in 0..r1{for k2 in 0..r2{for k3 in 0..r3{z=m(z+tt.u1[p0][k1]*tt.u2[k1*4+p1][k2]*tt.u3[k2*4+p2][k3]*tt.v3[k3][p3],N)}}}assert_eq!(z,ap[i][j])}}
 let starts=[{let mut v=vec![0;9];v[0]=1;v},{let mut v=vec![0;9];v[8]=1;v},vec![1;9]];let(mut contractions,mut closure,mut selected_start)=(Cost::default(),Cost::default(),None);let mut found=None;
 for(sid,start)in starts.iter().enumerate(){let mut v=vec![start.clone()];for _ in 0..9{v.push(tt_matvec(&tt,v.last().unwrap(),&mut contractions))}let dep=first_dependency(&v,&mut closure);if let Some((d,c))=dep{let mut candidate=vec![0;9];if c[0]==0{let mut recover=Cost::default();for i in 0..9{candidate[i]=v[d-1][i];for j in 1..d{candidate[i]=ma(candidate[i],-mm(c[j],v[j-1][i],&mut recover),&mut recover)}}if candidate.iter().any(|&z|z!=0){let out=tt_matvec(&tt,&candidate,&mut contractions);if out.iter().all(|&z|z==0){selected_start=Some(sid);found=Some((d,c,candidate,recover));println!("attempt={sid} dependency_degree={d} constant_zero=true nonzero_kernel=true recovery_add={} recovery_mul={}",recover.adds,recover.muls);break}}}println!("attempt={sid} dependency_degree={d} constant_zero={} nonzero_kernel=false",c[0]==0)}else{println!("attempt={sid} censored=no_dependency")}}
 let(sid,d,c,mut kernel,recover)=match found{Some((d,c,x,rc))=>(selected_start.unwrap(),d,c,x,rc),None=>{println!("CENSORED=1 no_nonzero_tensor_kernel_within_frozen_starts");return}};normalize_kernel(&mut kernel);normalize_kernel(&mut direct);assert_eq!(kernel,direct);let mut dense=Cost::default();assert_eq!(dense_matvec(&a,&kernel,&mut dense),vec![0;9]);for (i,row)in chosen.iter().enumerate(){let mut lhs=Pt::O;for j in 0..8{lhs=add(lhs,mul(row[j],pts[j]))}lhs=add(lhs,mul(row[Q],q));assert_eq!(lhs,mul(row[RHS],g),"row {i}")}
 println!("input source_rows=152 complete_rows=136 selected_ids={ids:?} selected_rank=8 full_aug_rank=9 start={sid} dependency_degree={d} coeff={c:?} kernel={kernel:?} direct_kernel={direct:?}");for(i,row)in a.iter().enumerate(){println!("matrix_row={i} coeff={row:?} rhs={}",chosen[i][RHS])}
 println!("cost factor_add={} factor_mul={} factor_inv={} factor_scans={} tt_storage={storage} tt_ranks=[1,{r1},{r2},{r3},1] padded_dense=256 original_dense=81 contractions_add={} contractions_mul={} closure_add={} closure_mul={} closure_inv={} closure_scans={} recovery_add={} recovery_mul={} gaussian_add={} gaussian_mul={} gaussian_inv={} dense_check_add={} dense_check_mul={} filter_add={} filter_mul={} filter_inv={} selection_add={} selection_mul={} selection_inv={} selection_support_scans={support_scans}",fc.adds,fc.muls,fc.invs,fc.cell_scans,contractions.adds,contractions.muls,closure.adds,closure.muls,closure.invs,closure.cell_scans,recover.adds,recover.muls,ga.adds,ga.muls,ga.invs,dense.adds,dense.muls,filter.adds,filter.muls,filter.invs,select.adds,select.muls,select.invs);println!("RUN_OK=1")}
