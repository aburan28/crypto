type Mat=[[i64;3];3];
type V=[i64;6];
const A:Mat=[[1,0,0],[0,0,0],[0,0,0]];
const C:Mat=[[0,0,0],[0,1,0],[0,0,0]];
const D:Mat=[[0,0,0],[0,0,0],[0,0,1]];
const SUM:Mat=[[1,1,0],[1,1,0],[0,0,0]];
const PUSH:Mat=[[1,0,1],[0,0,0],[1,0,0]];
fn rank(mut m:Mat,q:i64)->usize {
    let mut k=0;
    for j in 0..3 {
        let Some(i)=(k..3).find(|&i|m[i][j]%q!=0) else {continue;};
        m.swap(i,k);let v=m[k];
        for u in &mut m[k+1..]{
            let t=u[j];
            for h in 0..3 {u[h]=(u[h]*v[j]-t*v[h]).rem_euclid(q);}
        }
        k+=1;
    }
    k
}
fn burnside(g:&[Mat],q:i64,e:u32)->(i64,[i64;4]){
    let order=q.pow(g.len() as u32);
    let mut ranks=[0;4];
    let mut sum=0;
    for mut a in 0..order{
        let mut m=[[0;3];3];
        for z in g {
            for i in 0..3 {for j in 0..3 {m[i][j]+=a%q*z[i][j];}}
            a/=q;
        }
        let r=rank(m,q);
        ranks[r]+=1;
        sum+=((q.pow(6-r as u32)-1)/(q-1)).pow(e);
    }
    assert_eq!(ranks[0],1);assert_eq!(sum%order,0);
    (sum/order,ranks)
}
fn graph(g:&[Mat],q:i64,e:u32)->i64 {
    let key=|v:V|v.iter().fold(0,|i,&x|i*q+x) as usize;
    let mut pts=vec![];
    let mut ids=vec![usize::MAX;q.pow(6) as usize];
    for mut i in 1..q.pow(6){
        let v:V=std::array::from_fn(|_|{let x=i%q;i/=q;x});
        if v.iter().find(|&&x|x!=0)==Some(&1){
            ids[key(v)]=pts.len();pts.push(v);
        }
    }
    let n=pts.len();
    let maps:Vec<Vec<_>>=g.iter().map(|m|pts.iter().map(|&v|{
        let mut u=v;
        for i in 0..3 {for j in 0..3 {u[i]=(u[i]+2*m[i][j]*v[j+3])%q;}}
        let lead=u.iter().copied().find(|&x|x!=0).unwrap();
        let inv=(1..q).find(|&x|x*lead%q==1).unwrap();
        ids[key(u.map(|x|x*inv%q))]
    }).collect()).collect();
    let mut seen=vec![false;n.pow(e)];
    let mut count=0;
    for i in 0..seen.len(){
        if seen[i]{continue;}
        let mut stack=vec![i];count+=1;
        while let Some(j)=stack.pop(){
            if seen[j]{continue;}
            seen[j]=true;
            for m in &maps {stack.push(if e==1 {m[j]} else {n*m[j/n]+m[j%n]});}
        }
    }
    count
}
fn half(mut v:V,j:usize,sign:i64)->V {
    let left=if j>0 {v[j-1]} else {0};
    let right=if j<5 {v[j+1]} else {0};
    v[j]+=sign*(left-right);v
}
fn main(){
    for j in 0..6 {
        let mut v=[0;6];v[j]=1;
        let mut w=half(half(v,2,-1),2,-1);
        for _ in 0..4 {for i in (0..3).rev(){w=half(w,i,1);}}
        let a=-v[1];
        let b=v[1]-v[3];
        v[0]+=2*(a+b);v[2]+=2*a;
        assert_eq!(v,w);
    }
    println!("four_minus_two columns=6");
    for q in [3i64,5] {
        for e in 1..=if q==3 {2} else {1} {
            let base=graph(&[A,C],q,e);
            assert_eq!(base,burnside(&[A,C],q,e).0);
            println!("q={q} e={e} omitted={base}");
            for (name,m) in [("diagonal",D),("plane",SUM),("motion",PUSH)]{
                let g=[A,C,m];
                let (x,r)=burnside(&g,q,e);
                assert_eq!(x,graph(&g,q,e));
                assert!(x<base);
                println!("{name} orbits={x} ranks={r:?}");
            }
        }
    }
}
