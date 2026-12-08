// Frozen 12-case exact EC relation primal graph separator screen.
include!("../WS68_LP_INDEPENDENT_075_076_084/verify.rs");
use std::sync::atomic::{AtomicU64,Ordering};static RA:AtomicU64=AtomicU64::new(0);static RM:AtomicU64=AtomicU64::new(0);static RI:AtomicU64=AtomicU64::new(0);const N:usize=12;
fn coefficient(row:&[i64])->[i64;N]{let mut r=[0;N];for j in 1..F{r[j-1]=row[j]}r[11]=row[T];r}
fn rank_of(rows:&[[i64;N]],cols:&[usize])->usize{let mut z:Vec<Vec<i64>>=rows.iter().map(|r|cols.iter().map(|&j|r[j]).collect()).collect();let mut h=0;for j in 0..cols.len(){if let Some(k)=(h..z.len()).find(|&k|z[k][j]!=0){z.swap(h,k);RI.fetch_add(1,Ordering::Relaxed);let iv=inv(z[h][j],R);for c in j..cols.len(){{RM.fetch_add(1,Ordering::Relaxed);z[h][c]=red(z[h][c]*iv,R)}}let p=z[h].clone();for k in 0..z.len(){if k!=h{let t=z[k][j];for c in j..cols.len(){{RM.fetch_add(1,Ordering::Relaxed);RA.fetch_add(1,Ordering::Relaxed);z[k][c]=red(z[k][c]-t*p[c],R)}}}}h+=1}}h}
fn components(adj:&[u16;N],sep:u16)->Vec<Vec<usize>>{let mut seen=sep;let mut out=Vec::new();for start in 0..N{if seen&(1<<start)!=0{continue}let mut stack=vec![start];seen|=1<<start;let mut comp=Vec::new();while let Some(j)=stack.pop(){comp.push(j);for k in 0..N{if adj[j]&(1<<k)!=0&&seen&(1<<k)==0{seen|=1<<k;stack.push(k)}}}comp.sort();out.push(comp)}out}
fn main() {
    let targets=[Pt::A(9088,3651),Pt::A(1581,4757),Pt::A(2671,3036),Pt::A(9634,3237)];
    let base=base(); let g=base[0]; assert_eq!(g,Pt::A(2,4582));
    let allcols:Vec<_>=(0..N).collect(); let mut first=None;
    let mut separators=vec![1u16<<11];
    for a in 0..11 {separators.push((1<<11)|(1<<a))}
    for a in 0..11 {for b in a+1..11 {separators.push((1<<11)|(1<<a)|(1<<b))}}
    assert_eq!(separators.len(),67);
    for case in 0..12 {let before=(RA.load(Ordering::Relaxed),RM.load(Ordering::Relaxed),RI.load(Ordering::Relaxed));
        let q=targets[case/3];
        let path=format!("WS68_LP_INDEPENDENT_075_076_084/case{case}.stdout");
        let (_,src,sums)=read(&path);
        let mut state=SEEDS[case%3];let table=entries(&base,1);
        let mut bytes=String::new();let mut expected=Vec::new();
        for t in 0..768 {
            let a=(next(&mut state)%R as u64)as i64;
            let b=1+(next(&mut state)%(R-1)as u64)as i64;
            let p=add(mul(a,g),mul(b,q));
            bytes.push_str(&format!("trial={t} a={a} b={b} r={p:?}\n"));
            if let Some(&(kind,i,j))=table.get(&p){expected.push((t,a,b,p,kind,i,j))}
        }
        assert_eq!(bytes,fs::read_to_string(format!("WS68_LP_INDEPENDENT_075_076_084/candidate{case}.stdout")).unwrap());
        assert_eq!(expected.len(),src.len());
        for(i,s)in src.iter().enumerate(){
            let &(t,a,b,p,kind,j,k)=&expected[i];
            assert_eq!((s.trial,s.a,s.b,s.r,s.kind,s.i,s.j),(t,a,b,p,kind,j,k));
            assert_eq!(add(base[j],base[k]),p);
        }
        let complete=filter(&src,&base,q,g);
        assert_eq!(complete.len(),sums[1].0);
        let rows:Vec<[i64;N]>=complete.iter().map(|r|coefficient(r)).collect();
        let fullrank=rank_of(&rows,&allcols);
        let mut adj=[0u16;N];let mut pairs=0u64;
        for r in &rows {
            let support:Vec<_>=(0..N).filter(|&j|r[j]!=0).collect();
            for i in 0..support.len(){for j in i+1..support.len(){
                let a=support[i];let b=support[j];
                adj[a]|=1<<b;adj[b]|=1<<a;pairs+=1;
            }}
        }
        let edges=(0..N).map(|i|adj[i].count_ones()as usize).sum::<usize>()/2;
        let initial=components(&adj,1<<11).len();
        let mut tested=0;let mut chosen=None;
        for &sep in &separators {
            tested+=1;
            let comps=components(&adj,sep);
            if comps.len()<2||fullrank!=N{continue}
            if comps.iter().all(|c|rank_of(&rows,c)==c.len()){
                chosen=Some((sep,comps));break
            }
        }
        println!("GRAPH_COST case={case} rank_adds={} rank_muls={} rank_invs={}",RA.load(Ordering::Relaxed)-before.0,RM.load(Ordering::Relaxed)-before.1,RI.load(Ordering::Relaxed)-before.2);if let Some((sep,comps))=&chosen {
            if first.is_none(){first=Some(case)}
            println!("GRAPH case={case} source={} complete={} rank={fullrank} edges={edges} pair_visits={pairs} target_removed_components={initial} tested={tested} eligible=true separator={sep} components={comps:?}",src.len(),complete.len());
        } else {
            println!("GRAPH case={case} source={} complete={} rank={fullrank} edges={edges} pair_visits={pairs} target_removed_components={initial} tested={tested} eligible=false",src.len(),complete.len());
        }
    }
    println!("FIRST_ELIGIBLE={}",first.map(|v|v as i64).unwrap_or(-1));
    println!("SCREEN_OK=1");
}
