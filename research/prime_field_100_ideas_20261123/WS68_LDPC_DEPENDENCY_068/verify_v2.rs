// Independent reader of the frozen collector's accepted source records.
// It neither imports the producer nor uses its witness/filter implementation.
use std::fs;
const P:i64=1009;const N:i64=1013;const SMALL:usize=8;const LARGE:usize=16;const QCOL:usize=24;const RHS:usize=25;
#[derive(Clone,Copy,Eq,PartialEq,Debug)]enum Pt{O,A(i64,i64)}
fn m(x:i64,n:i64)->i64{x.rem_euclid(n)}
fn inv(x:i64,n:i64)->i64{let(mut a,mut b,mut u,mut v)=(m(x,n),n,1,0);while b!=0{let q=a/b;(a,b)=(b,a-q*b);(u,v)=(v,u-q*v)}assert_eq!(a,1);m(u,n)}
fn plus(a:Pt,b:Pt)->Pt{match(a,b){(Pt::O,v)|(v,Pt::O)=>v,(Pt::A(x,y),Pt::A(u,v))=>{if x==u&&m(y+v,P)==0{return Pt::O}let s=if x==u{m((3*x*x+1)*inv(2*y,P),P)}else{m((v-y)*inv(u-x,P),P)};let xx=m(s*s-x-u,P);Pt::A(xx,m(s*(x-xx)-y,P))}}}
fn mul(mut k:i64,mut q:Pt)->Pt{if k<0{k=-k;q=match q{Pt::O=>Pt::O,Pt::A(x,y)=>Pt::A(x,m(-y,P))}}let mut out=Pt::O;while k>0{if k&1!=0{out=plus(out,q)}q=plus(q,q);k>>=1}out}
fn val(t:&str,p:&str)->i64{t.strip_prefix(p).unwrap().parse().unwrap()}
fn base()->Vec<Pt>{let mut out=Vec::new();for x in 0..P{for y in 0..P{if m(y*y-x*x*x-x-14,P)==0{out.push(Pt::A(x,y));break}}if out.len()==SMALL+LARGE{break}}out}
fn rref(rows:&[Vec<i64>])->(usize,Option<i64>){let mut z=rows.to_vec();let mut h=0;for col in 0..=QCOL{if let Some(k)=(h..z.len()).find(|&i|z[i][col]!=0){z.swap(h,k);let p=inv(z[h][col],N);for j in col..=RHS{z[h][j]=m(z[h][j]*p,N)}let pivot=z[h].clone();for i in 0..z.len(){if i!=h{let q=z[i][col];for j in col..=RHS{z[i][j]=m(z[i][j]-q*pivot[j],N)}}}h+=1}}let ans=z.iter().find(|r|(0..QCOL).all(|j|r[j]==0)&&r[QCOL]!=0).map(|r|m(r[RHS]*inv(r[QCOL],N),N));(h,ans)}
fn nums(s:&str)->Vec<i64>{if s.trim().is_empty(){return Vec::new()}s.split(',').map(|x|x.trim().parse().unwrap()).collect()}
fn vec_after<'a>(line:&'a str,tag:&str)->&'a str{line.split(tag).nth(1).unwrap().split(']').next().unwrap()}
fn coeff(row:&[i64])->Vec<i64>{row[..SMALL].iter().copied().chain([row[QCOL]]).map(|v|m(v,N)).collect()}
fn rank9(rows:&[Vec<i64>],width:usize)->usize{let mut z:Vec<Vec<i64>>=rows.iter().map(|r|coeff(r)).collect();let mut h=0;for c in 0..width{if h==z.len(){break}if let Some(k)=(h..z.len()).find(|&i|z[i][c]!=0){z.swap(h,k);let p=inv(z[h][c],N);for j in c..9{z[h][j]=m(z[h][j]*p,N)}let v=z[h].clone();for i in 0..z.len(){if i!=h{let t=z[i][c];for j in c..9{z[i][j]=m(z[i][j]-t*v[j],N)}}}h+=1}}h}
fn dep_check(line:&str,rows:&[Vec<i64>],base:&[Pt],g:Pt,q:Pt)->usize{
 let w=nums(vec_after(line,"coeffs=["));assert_eq!(w.len(),rows.len());
 let mut z=vec![0;26];let mut weight=0;for(i,&v)in w.iter().enumerate(){if v!=0{weight+=1;for j in 0..26{z[j]=m(z[j]+v*rows[i][j],N)}}}
 assert!(z.iter().all(|&v|v==0));let mut pt=Pt::O;for j in 0..SMALL{pt=plus(pt,mul(z[j],base[j]))}pt=plus(pt,mul(z[QCOL],q));assert_eq!(pt,mul(z[RHS],g));weight
}
fn core_count(rows:&[Vec<i64>])->(usize,usize,u64){let mut live=vec![true;rows.len()];let mut removed=0;let mut scans=0;loop{let mut degree=[0usize;9];let mut owner=[0usize;9];for(i,row)in rows.iter().enumerate(){if live[i]{for j in 0..9{scans+=1;let v=if j<8{row[j]}else{row[QCOL]};if v!=0{degree[j]+=1;owner[j]=i}}}}let mut drop=vec![false;rows.len()];for j in 0..9{if degree[j]==1{drop[owner[j]]=true}}let n=drop.iter().filter(|&&x|x).count();if n==0{break}for i in 0..rows.len(){if drop[i]{live[i]=false;removed+=1}}}(live.iter().filter(|&&x|x).count(),removed,scans)}
fn rho(g:Pt,q:Pt)->(i64,i64){fn step(s:(Pt,i64,i64),g:Pt,q:Pt)->(Pt,i64,i64){let bucket=match s.0{Pt::O=>0,Pt::A(x,_)=>x%3};match bucket{0=>(plus(s.0,g),m(s.1+1,N),s.2),1=>(plus(s.0,q),s.1,m(s.2+1,N)),_=>(plus(s.0,s.0),m(2*s.1,N),m(2*s.2,N))}}let start=(plus(g,q),1,1);let(mut s,mut h)=(start,start);for it in 1..=10000{s=step(s,g,q);h=step(step(h,g,q),g,q);if s.0==h.0{let den=m(s.2-h.2,N);if den==0{continue}let d=m((h.1-s.1)*inv(den,N),N);assert_eq!(mul(d,g),q);return(it,d)}}panic!("rho cap")}
fn main(){
 let raw=fs::read_to_string("input.stdout").unwrap();let b=base();let g=b[0];assert_eq!(g,Pt::A(0,425));let q=Pt::A(779,357);assert_eq!(mul(1013,g),Pt::O);assert_eq!(mul(701,g),q);assert_eq!(rho(g,q),(46,701));
 let mut card=1;for x in 0..P{let v=m(x*x*x+x+14,P);card+=if v==0{1}else if (1..P).any(|y|m(y*y,P)==v){2}else{0}}assert_eq!(card,N);
 let mut src:Vec<Vec<i64>>=Vec::new();let mut block=0;let mut seen=false;for line in raw.lines(){if !line.starts_with("source "){continue}let t:Vec<&str>=line.split_whitespace().collect();let id=val(t[1],"id=")as usize;if id==0{if seen{block+=1;src.clear()}else{seen=true}}if block==0{continue}assert_eq!(block,1);assert_eq!(id,src.len());let aa=val(t[3],"a=");let bb=val(t[4],"b=");let x:i64=t[5].strip_prefix("r=A(").unwrap().trim_end_matches(',').parse().unwrap();let y:i64=t[6].trim_end_matches(')').parse().unwrap();let i=val(t[8],"i=")as usize;let j=val(t[9],"j=")as usize;let r=Pt::A(x,y);assert_eq!(plus(b[i],b[j]),r);assert_eq!(plus(mul(aa,g),mul(bb,q)),r);let mut row=vec![0;26];row[i]+=1;row[j]+=1;row[QCOL]=m(-bb,N);row[RHS]=aa;src.push(row)}assert_eq!(src.len(),152);
 let out=fs::read_to_string("run_v2.stdout").unwrap();let mut complete=Vec::new();let mut witness_count=0;
 for line in out.lines(){if !line.starts_with("complete id="){continue}let id:usize=line.split_whitespace().nth(1).unwrap().strip_prefix("id=").unwrap().parse().unwrap();assert_eq!(id,complete.len());let v=nums(vec_after(line," v=["));assert_eq!(v.len(),26);let raww=vec_after(line," witness=[");let mut combo=vec![0;26];let mut count=0;
 if !raww.trim().is_empty(){for term in raww.split("), ("){let s=term.trim_matches(|c|c=='('||c==')');let x=nums(s);assert_eq!(x.len(),2);let (idx,z)=(x[0] as usize,x[1]);assert!(idx<src.len()&&z!=0);for j in 0..26{combo[j]=m(combo[j]+z*src[idx][j],N)}count+=1}}
 for j in 0..26{assert_eq!(combo[j],m(v[j],N))}assert!(v[SMALL..QCOL].iter().all(|&z|z==0));let mut pt=Pt::O;for j in 0..SMALL{pt=plus(pt,mul(v[j],b[j]))}pt=plus(pt,mul(v[QCOL],q));assert_eq!(pt,mul(v[RHS],g));witness_count+=count;complete.push((v,count))}
 assert_eq!(complete.len(),136);let mut anchor=vec![0;26];anchor[0]=1;anchor[RHS]=1;
 let full:Vec<Vec<i64>>=std::iter::once(anchor.clone()).chain(complete.iter().filter(|(_,n)|*n==1).map(|(v,_)|v.clone())).collect();
 let part:Vec<Vec<i64>>=std::iter::once(anchor).chain(complete.iter().map(|(v,_)|v.clone())).collect();
 assert_eq!((full.len(),part.len()),(18,137));
 for(label,rows)in [("full_only",&full),("partial_filter",&part)]{let(rb,ra)=(rank9(rows,8),rank9(rows,9));assert_eq!((rb,ra),(8,9));let(core,removed,scans)=core_count(rows);let summary=out.lines().find(|l|l.starts_with(&format!("arm={label} "))).unwrap();for(tag,value)in [("core_rows=",core as i64),("removed_rows=",removed as i64),("degree_scans=",scans as i64),("target=",701)]{let got:i64=summary.split_whitespace().find_map(|x|x.strip_prefix(tag)).unwrap().parse().unwrap();assert_eq!(got,value)}let core_line=out.lines().find(|l|l.starts_with(&format!("dep_core arm={label} "))).unwrap();let direct_line=out.lines().find(|l|l.starts_with(&format!("dep_direct arm={label} "))).unwrap();let w1=dep_check(core_line,rows,&b,g,q);let w2=dep_check(direct_line,rows,&b,g,q);println!("verified arm={label} rows={} core={core} removed={removed} rank_base={rb} rank_aug={ra} core_weight={w1} direct_weight={w2} target=701",rows.len())}
 println!("VERIFY_OK source_rows={} complete_rows={} witness_terms={witness_count} group_and_field_replay=true",src.len(),complete.len());
}
