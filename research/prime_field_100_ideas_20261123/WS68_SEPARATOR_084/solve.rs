// Exact four-lane finite-field block conjugate-direction Lanczos on frozen EC rows.
include!("../WS68_LP_INDEPENDENT_075_076_084/verify.rs");
use std::time::Instant;
const N:usize=12;const K:usize=4;const MASTER:u64=0x42e8455b0361ade4;
#[derive(Default,Clone,Copy,Debug)]struct Work{adds:u64,muls:u64,invs:u64,products:u64,visits:u64}
fn a(x:i64,y:i64,w:&mut Work)->i64{w.adds+=1;red(x+y,R)}
fn m(x:i64,y:i64,w:&mut Work)->i64{w.muls+=1;red(x*y,R)}
fn v(x:i64,w:&mut Work)->i64{w.invs+=1;inv(x,R)}
fn rank_rows(rows:&[[i64;N+1]],w:&mut Work)->usize{let mut z=rows.to_vec();let mut h=0;for j in 0..N{if let Some(k)=(h..z.len()).find(|&k|z[k][j]!=0){z.swap(h,k);let x=v(z[h][j],w);for c in j..=N{z[h][c]=m(z[h][c],x,w)}let pivot=z[h];for k in 0..z.len(){if k!=h{let t=z[k][j];if t!=0{for c in j..=N{z[k][c]=a(z[k][c],-m(t,pivot[c],w),w)}}}}h+=1}}h}
fn gaussian(rows:&[[i64;N+1]],w:&mut Work)->Option<[i64;N]>{let mut z=rows.to_vec();for j in 0..N{let k=(j..N).find(|&k|z[k][j]!=0)?;z.swap(j,k);let iv=v(z[j][j],w);for c in j..=N{z[j][c]=m(z[j][c],iv,w)}let pivot=z[j];for k in 0..N{if k!=j{let t=z[k][j];if t!=0{for c in j..=N{z[k][c]=a(z[k][c],-m(t,pivot[c],w),w)}}}}}let mut out=[0;N];for j in 0..N{out[j]=z[j][N]}Some(out)}
fn mm_small(x:&[i64;K*K],y:&[i64;K*K],w:&mut Work)->[i64;K*K]{let mut z=[0;K*K];for i in 0..K{for j in 0..K{for k in 0..K{z[i*K+j]=a(z[i*K+j],m(x[i*K+k],y[k*K+j],w),w)}}}z}
fn gram(x:&[[i64;K];N],y:&[[i64;K];N],w:&mut Work)->[i64;K*K]{let mut z=[0;K*K];for h in 0..N{for i in 0..K{for j in 0..K{z[i*K+j]=a(z[i*K+j],m(x[h][i],y[h][j],w),w)}}}z}
fn invert4(x:&[i64;K*K],w:&mut Work)->Option<[i64;K*K]>{let mut z=[[0;2*K];K];for i in 0..K{for j in 0..K{z[i][j]=x[i*K+j]}z[i][K+i]=1}for j in 0..K{let h=(j..K).find(|&h|z[h][j]!=0)?;z.swap(j,h);let t=v(z[j][j],w);for c in 0..2*K{z[j][c]=m(z[j][c],t,w)}let pivot=z[j];for h in 0..K{if h!=j{let t=z[h][j];for c in 0..2*K{z[h][c]=a(z[h][c],-m(t,pivot[c],w),w)}}}}let mut out=[0;K*K];for i in 0..K{for j in 0..K{out[i*K+j]=z[i][K+j]}}Some(out)}
fn axpy(dst:&mut [[i64;K];N],x:&[[i64;K];N],q:&[i64;K*K],neg:bool,w:&mut Work){for h in 0..N{for j in 0..K{let mut t=0;for i in 0..K{t=a(t,m(x[h][i],q[i*K+j],w),w)}dst[h][j]=a(dst[h][j],if neg{-t}else{t},w)}}}
fn normal(mat:&[[i64;N+1];N],diag:&[i64;N],x:&[[i64;K];N],w:&mut Work)->[[i64;K];N]{let mut scratch=[[0;K];N];for h in 0..N{for j in 0..N{if mat[h][j]!=0{for lane in 0..K{scratch[h][lane]=a(scratch[h][lane],m(mat[h][j],x[j][lane],w),w);w.visits+=1}}}}w.products+=1;for h in 0..N{for lane in 0..K{scratch[h][lane]=m(scratch[h][lane],diag[h],w)}}let mut out=[[0;K];N];for h in 0..N{for j in 0..N{if mat[h][j]!=0{for lane in 0..K{out[j][lane]=a(out[j][lane],m(mat[h][j],scratch[h][lane],w),w);w.visits+=1}}}}w.products+=1;out}
fn original(mat:&[[i64;N+1];N],x:&[i64;N])->bool{mat.iter().all(|r|red((0..N).map(|j|r[j]*x[j]).sum::<i64>(),R)==r[N])}
fn block(mat:&[[i64;N+1];N],seed:u64,w:&mut Work)->(Option<[i64;N]>,usize,&'static str){let mut state=seed;let mut diag=[0;N];for h in 0..N{diag[h]=1+(next(&mut state)%(R-1)as u64)as i64}let mut right=[[0;K];N];for h in 0..N{right[h][0]=mat[h][N];for lane in 1..K{right[h][lane]=(next(&mut state)%R as u64)as i64}}let mut residual=[[0;K];N];for h in 0..N{for lane in 0..K{let t=m(right[h][lane],diag[h],w);for j in 0..N{if mat[h][j]!=0{residual[j][lane]=a(residual[j][lane],m(mat[h][j],t,w),w);w.visits+=1}}}}w.products+=1;let mut direction=residual;let mut solution=[[0;K];N];for it in 0..11{let image=normal(mat,&diag,&direction,w);let h=gram(&direction,&image,w);let hi=match invert4(&h,w){Some(x)=>x,None=>return(None,it+1,"singular_block_gram")};let projected=gram(&direction,&residual,w);let alpha=mm_small(&hi,&projected,w);axpy(&mut solution,&direction,&alpha,false,w);axpy(&mut residual,&image,&alpha,true,w);if residual.iter().all(|v|v[0]==0){let mut answer=[0;N];for j in 0..N{answer[j]=solution[j][0]}if original(mat,&answer){return(Some(answer),it+1,"success")}return(None,it+1,"original_equations_failed")};let cross=gram(&image,&residual,w);let beta=mm_small(&hi,&cross,w);let mut nd=residual;axpy(&mut nd,&direction,&beta,true,w);direction=nd} (None,11,"iteration_cap")}
#[derive(Default,Debug)]struct SepReport{local_rows:usize,residual_rows:usize,interface_rows:usize,traffic:u64,fill:u64}
fn schur(mat:&[[i64;N+1];N],comps:&[Vec<usize>],sep:&[usize],w:&mut Work)->Option<([i64;N],SepReport)>{
 let mut groups:Vec<Vec<Vec<i64>>>=vec![Vec::new();comps.len()];
 let mut interface:Vec<Vec<i64>>=Vec::new();let mut out=SepReport::default();
 for row in mat{
  let hits:Vec<_>=comps.iter().enumerate().filter(|(_,c)|c.iter().any(|&j|row[j]!=0)).map(|(i,_)|i).collect();
  assert!(hits.len()<=1,"row crosses components outside separator");
  if let Some(&i)=hits.first(){let mut r=Vec::new();for &j in &comps[i]{r.push(row[j])}for &j in sep{r.push(row[j])}r.push(row[N]);groups[i].push(r)}
  else{let mut r:Vec<i64>=sep.iter().map(|&j|row[j]).collect();r.push(row[N]);interface.push(r)}
 }
 let mut pivots=Vec::new();
 for (i,comp) in comps.iter().enumerate(){
  let nc=comp.len();let ns=sep.len();let mut z=groups[i].clone();out.local_rows+=z.len();if z.len()<nc{return None}
  for j in 0..nc{
   let k=(j..z.len()).find(|&k|z[k][j]!=0)?;z.swap(j,k);let iv=v(z[j][j],w);
   for c in j..nc+ns+1{z[j][c]=m(z[j][c],iv,w)}
   let p=z[j].clone();
   for k in 0..z.len(){if k!=j{let t=z[k][j];if t!=0{for c in j..nc+ns+1{let was=z[k][c];z[k][c]=a(was,-m(t,p[c],w),w);if was==0&&z[k][c]!=0{out.fill+=1}}}}}
  }
  for r in z.iter().skip(nc){assert!(r[..nc].iter().all(|&x|x==0));interface.push(r[nc..].to_vec());out.residual_rows+=1;out.traffic+=(ns+1)as u64}
  pivots.push(z[..nc].to_vec());
 }
 out.interface_rows=interface.len();out.traffic+=(sep.len()*comps.len())as u64;
 let ns=sep.len();let mut h=0;
 for j in 0..ns{let k=(h..interface.len()).find(|&k|interface[k][j]!=0)?;interface.swap(h,k);let iv=v(interface[h][j],w);for c in j..=ns{interface[h][c]=m(interface[h][c],iv,w)}let p=interface[h].clone();for k in 0..interface.len(){if k!=h{let t=interface[k][j];if t!=0{for c in j..=ns{let was=interface[k][c];interface[k][c]=a(was,-m(t,p[c],w),w);if was==0&&interface[k][c]!=0{out.fill+=1}}}}}h+=1}
 let mut s=vec![0;ns];for j in 0..ns{s[j]=interface[j][ns]};for r in &interface{assert_eq!(red((0..ns).map(|j|r[j]*s[j]).sum::<i64>(),R),r[ns])}
 let mut x=[0;N];for j in 0..ns{x[sep[j]]=s[j]}
 for (i,comp)in comps.iter().enumerate(){let nc=comp.len();for k in 0..nc{let r=&pivots[i][k];let mut value=r[nc+ns];for j in 0..ns{value=a(value,-m(r[nc+j],s[j],w),w)}x[comp[k]]=value}}
 if !original(mat,&x){return None}Some((x,out))
}
fn main(){
 let start=Instant::now();let base=base();let g=base[0];let q=Pt::A(9088,3651);assert_eq!(g,Pt::A(2,4582));
 let(_,src,sums)=read("WS68_LP_INDEPENDENT_075_076_084/case0.stdout");let complete=filter(&src,&base,q,g);assert_eq!(complete.len(),sums[1].0);
 let mut prep=Work::default();let mut chosen:Vec<[i64;N+1]>=Vec::new();for row in &complete{let mut sq=[0;N+1];for j in 1..F{sq[j-1]=row[j]}sq[N-1]=row[T];sq[N]=red(row[B]-row[0],R);let old=rank_rows(&chosen,&mut prep);let mut next=chosen.clone();next.push(sq);if rank_rows(&next,&mut prep)>old{chosen.push(sq);if chosen.len()==N{break}}}assert_eq!(chosen.len(),N);let mat:[[i64;N+1];N]=chosen.try_into().unwrap();
 let previous=fs::read_to_string("WS68_BLOCK_LANCZOS_084/block.stdout").unwrap();let oldrows:Vec<_>=previous.lines().filter(|l|l.starts_with("MATRIX ")).collect();assert_eq!(oldrows.len(),N);
 for(i,row)in mat.iter().enumerate(){let mut line=format!("MATRIX row={i}");for x in row{line.push_str(&format!(" {x}"))}assert_eq!(line,oldrows[i]);println!("{line}")}
 let sep=[1usize,11];let comps=vec![vec![0,4,9],vec![2,3,5,6,8],vec![7,10]];
 for row in &complete{let mut count=0;for c in &comps{if c.iter().any(|&j|{let col=if j==11{T}else{j+1};row[col]!=0}){count+=1}}assert!(count<=1)}
 let mut sc=Work::default();let ss=Instant::now();let(x,report)=schur(&mat,&comps,&sep,&mut sc).expect("eligible Schur solve");let sw=ss.elapsed().as_micros();
 let mut gc=Work::default();let gs=Instant::now();let gx=gaussian(&mat,&mut gc).unwrap();let gw=gs.elapsed().as_micros();assert_eq!(x,gx);
 let mut all=[0;F+1];all[0]=1;for j in 1..F{all[j]=x[j-1]}all[F]=x[11];for row in &complete{let lhs=(0..F).map(|j|row[j]*all[j]).sum::<i64>()+row[T]*all[F];assert_eq!(red(lhs,R),red(row[B],R))}assert_eq!(mul(x[11],g),q);
 println!("SEPARATOR mask=2050 columns={sep:?} components={comps:?} local_rows={} residual_rows={} interface_rows={} traffic_field_elements={} new_fill={} adds={} muls={} invs={} wall_us={sw} target={}",report.local_rows,report.residual_rows,report.interface_rows,report.traffic,report.fill,sc.adds,sc.muls,sc.invs,x[11]);
 println!("GAUSS adds={} muls={} invs={} wall_us={gw} target={}",gc.adds,gc.muls,gc.invs,gx[11]);
 println!("PREP adds={} muls={} invs={}",prep.adds,prep.muls,prep.invs);
 let mut success=false;for attempt in 0..4{let seed=MASTER.wrapping_add(attempt);let mut bc=Work::default();let now=Instant::now();let(ans,it,status)=block(&mat,seed,&mut bc);let wall=now.elapsed().as_micros();println!("BLOCK attempt={attempt} status={status} iterations={it} products={} visits={} adds={} muls={} invs={} wall_us={wall}",bc.products,bc.visits,bc.adds,bc.muls,bc.invs);if let Some(ans)=ans{assert_eq!(ans,x);success=true;break}}assert!(success);
 println!("ANSWER target={} original_rows={} point_checked=true",x[11],complete.len());println!("RUN_OK=1 total_wall_us={}",start.elapsed().as_micros());
}
