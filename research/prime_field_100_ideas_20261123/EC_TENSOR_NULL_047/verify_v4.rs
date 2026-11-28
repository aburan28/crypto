// Independent EC source/filter replay and exact byte-limb block-product check.
use std::fs;
const P:i64=1009;const R:i64=1013;const F:usize=8;const Q:usize=24;const B:usize=25;const C:usize=26;
const RAW:&str=include_str!("../WS68_NATURAL_PARTIAL.stdout");
#[derive(Clone,Copy,Debug,Eq,PartialEq)]enum Point{Inf,XY(i64,i64)}
fn m(x:i64,n:i64)->i64{x.rem_euclid(n)}
fn power(mut a:i64,mut k:i64,n:i64)->i64{let mut v=1;while k>0{if k&1!=0{v=m(v*a,n)}a=m(a*a,n);k>>=1}v}
fn inverse(x:i64,n:i64)->i64{let z=power(m(x,n),n-2,n);assert_eq!(m(z*x,n),1);z}
fn minus(p:Point)->Point{match p{Point::Inf=>p,Point::XY(x,y)=>Point::XY(x,m(-y,P))}}
fn plus(p:Point,q:Point)->Point{match(p,q){(Point::Inf,t)|(t,Point::Inf)=>t,(Point::XY(x,y),Point::XY(u,v))=>{if x==u&&m(y+v,P)==0{return Point::Inf}let slope=if x==u{m((3*x*x+1)*inverse(2*y,P),P)}else{m((v-y)*inverse(u-x,P),P)};let xx=m(slope*slope-x-u,P);Point::XY(xx,m(slope*(x-xx)-y,P))}}}
fn times(mut n:i64,mut p:Point)->Point{if n<0{n=-n;p=minus(p)}let mut z=Point::Inf;while n>0{if n&1!=0{z=plus(z,p)}p=plus(p,p);n>>=1}z}
fn base()->Vec<Point>{let mut v=Vec::new();for x in 0..P{for y in 0..P{if m(y*y-x*x*x-x-14,P)==0{v.push(Point::XY(x,y));break}}if v.len()==24{break}}v}
fn get(line:&str,key:&str)->i64{line.split_whitespace().find_map(|z|z.strip_prefix(key)).unwrap().parse().unwrap()}
fn sources(base:&[Point],g:Point,q:Point)->Vec<[i64;C]>{let mut out=Vec::new();for line in RAW.lines().filter(|x|x.starts_with("source id=")).skip(17){let id=get(line,"id=")as usize;assert_eq!(id,out.len());let a=get(line,"a=");let b=get(line,"b=");let i=get(line,"i=")as usize;let j=get(line,"j=")as usize;let text=line.split("r=A(").nth(1).unwrap().split(')').next().unwrap();let mut xy=text.split(',');let x:i64=xy.next().unwrap().trim().parse().unwrap();let y:i64=xy.next().unwrap().trim().parse().unwrap();let p=Point::XY(x,y);assert_eq!(plus(base[i],base[j]),p);assert_eq!(plus(times(a,g),times(b,q)),p);let mut row=[0;C];row[i]+=1;row[j]+=1;row[Q]=m(-b,R);row[B]=a;out.push(row)}assert_eq!(out.len(),152);out}
fn completed(src:&[[i64;C]])->Vec<[i64;C]>{let mut pivots:Vec<Option<[i64;C]>>=vec![None;16];let mut done=Vec::new();for s in src{let mut row=*s;let mut retained=false;for col in F..Q{if row[col]==0{continue}match pivots[col-F]{Some(p)=>{let factor=row[col];for k in 0..C{row[k]=m(row[k]-factor*p[k],R)}},None=>{let scale=inverse(row[col],R);for x in &mut row{*x=m(*x*scale,R)}pivots[col-F]=Some(row);retained=true;break}}}if !retained{assert!(row[F..Q].iter().all(|&x|x==0));done.push(row)}}assert_eq!(done.len(),136);done}
fn log(g:Point,p:Point)->i64{let mut z=Point::Inf;for k in 0..R{if z==p{return k}z=plus(z,g)}panic!("point not in group")}
fn value(line:&str,k:&str)->i64{line.split_whitespace().find_map(|w|w.strip_prefix(k)).unwrap().parse().unwrap()}
fn list(line:&str,start:&str,end:&str)->Vec<i64>{let tail=line.split_once(start).unwrap_or_else(||panic!("missing start {start}: {line}")).1;let cells=tail.split_once(end).unwrap_or_else(||panic!("missing end {end}: {tail}")).0;cells.split(',').map(|z|z.trim().parse().unwrap_or_else(|_|panic!("bad integer from {start}: {z}"))).collect()}
fn rank(a:&[Vec<i64>])->usize{let mut t=a.to_vec();let(mut h,cols)=(0,9);for col in 0..cols{if h==t.len(){break}if let Some(k)=(h..t.len()).find(|&i|t[i][col]!=0){t.swap(h,k);let z=inverse(t[h][col],R);for j in col..cols{t[h][j]=m(t[h][j]*z,R)}let p=t[h].clone();for i in 0..t.len(){if i!=h&&t[i][col]!=0{let f=t[i][col];for j in col..cols{t[i][j]=m(t[i][j]-f*p[j],R)}}}h+=1}}h}
fn coeff(r:&[i64;C])->Vec<i64>{let mut v=r[..8].to_vec();v.push(r[Q]);v}
fn select(rows:&[[i64;C]])->Vec<usize>{
 let mut ids=Vec::new();let mut covered=[false;9];
 while ids.len()<8{
  let mut best:Option<(usize,usize)>=None;
  for(i,r)in rows.iter().enumerate(){
   if ids.contains(&i){continue}
   let mut a:Vec<Vec<i64>>=ids.iter().map(|&j|coeff(&rows[j])).collect();a.push(coeff(r));
   if rank(&a)!=ids.len()+1{continue}
   let cr=coeff(r);let gain=(0..9).filter(|&j|!covered[j]&&cr[j]!=0).count();
   if best.is_none_or(|(_,old)|gain>old){best=Some((i,gain))}
  }
  let i=best.expect("rank-eight selection").0;let cr=coeff(&rows[i]);
  for j in 0..9{covered[j]|=cr[j]!=0}ids.push(i);
 }
 assert!(covered.iter().all(|&z|z));
 for(i,r)in rows.iter().enumerate(){
  if ids.contains(&i){continue}
  let mut a:Vec<Vec<i64>>=ids.iter().map(|&j|coeff(&rows[j])).collect();a.push(coeff(r));
  if rank(&a)==8{ids.push(i);return ids}
 }
 panic!("natural ninth row absent")
}
fn main(){let g=Point::XY(0,425);let q=Point::XY(779,357);let b=base();assert_eq!(b[0],g);let src=sources(&b,g,q);let rows=completed(&src);let raw=fs::read_to_string("research/prime_field_100_ideas_20261123/EC_TENSOR_NULL_047/v4_run.stdout").unwrap();assert_eq!(raw.lines().last(),Some("RUN_OK=1"));let input=raw.lines().find(|s|s.starts_with("input ")).unwrap();let ids:Vec<usize>=list(input,"selected_ids=[","] selected_rank").into_iter().map(|x|x as usize).collect();assert_eq!(ids.len(),9);assert_eq!(ids,select(&rows));assert_eq!(value(input,"selected_rank="),8);let kernel=list(input,"kernel=[","] direct_kernel");assert_eq!(kernel.len(),9);assert!(kernel.iter().any(|&z|z!=0));let printed:Vec<_>=raw.lines().filter(|s|s.starts_with("matrix_row=")).collect();assert_eq!(printed.len(),9);let mut matrix=Vec::new();for(i,line)in printed.iter().enumerate(){assert_eq!(value(line,"matrix_row="),i as i64);let a=list(line,"coeff=[","] rhs=");assert_eq!(a.len(),9);for j in 0..8{assert_eq!(a[j],rows[ids[i]][j])}assert_eq!(a[8],rows[ids[i]][Q]);assert_eq!(value(line,"rhs="),rows[ids[i]][B]);matrix.push(a)}assert_eq!(rank(&matrix),8);for j in 0..9{assert!(matrix.iter().any(|r|r[j]!=0),"unsupported column {j}")}let full:Vec<Vec<i64>>=rows.iter().map(|r|{let mut v=r[..8].to_vec();v.push(r[Q]);v}).collect();assert_eq!(rank(&full),9);
 for(i,row)in rows.iter().enumerate(){let mut left=Point::Inf;for j in 0..8{left=plus(left,times(row[j],b[j]))}left=plus(left,times(row[Q],q));assert_eq!(left,times(row[B],g),"complete {i}")}
 for row in &matrix{let mut z=0;for j in 0..9{z=m(z+row[j]*kernel[j],R)}assert_eq!(z,0)}assert!(kernel.iter().filter(|&&z|z!=0).count()>=2);let last=kernel.iter().rposition(|&z|z!=0).unwrap();assert_eq!(kernel[last],1);let mut outside=0;for row in &full{let mut z=0;for j in 0..9{z=m(z+row[j]*kernel[j],R)}if z!=0{outside+=1}}assert!(outside>0);println!("VERIFY_V4_OK=1 full_support=9 source_rows=152 complete_rows=136 selected_ids={ids:?} selected_rank=8 full_rank=9 kernel={kernel:?} nonzero_outside_selected={outside} ec_rows_checked=136")}
