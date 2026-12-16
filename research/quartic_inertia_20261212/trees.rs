use std::collections::BTreeMap;
type Table=BTreeMap<(usize,usize,&'static str),u64>;
fn compatible(a:u8,b:u8)->bool {a&b==0 || a&b==a || a&b==b}
fn labelled(v:&mut Vec<u8>,next:u8,tab:&mut Table,regions:&mut [usize;2]){
    let d=5-v.len();
    let even:Vec<_>=v.iter().copied().filter(|a|a.count_ones()%2==0).collect();
    let mut kind="-";
    if even.len()==2 && d<=2 {
        let mut vertices=vec![];
        for &x in v.iter().chain([127].iter()){
            let mut leaves=x;
            let mut e=usize::from(even.contains(&x));
            let mut edges=usize::from(x!=127);
            for &y in v.iter(){
                if y==x || x&y!=y {continue;}
                if v.iter().any(|&z|z!=x && z!=y && z&y==y && z&x==z){continue;}
                leaves &= !y;edges+=1;
                e+=usize::from(even.contains(&y));
            }
            let s=leaves.count_ones() as usize+usize::from(x==127);
            vertices.push((edges+s,e,s));
        }
        if d==1 {
            assert!(vertices.iter().any(|&(w,e,_)|w==4 && e==0));
            kind="elliptic";
        }else if vertices.iter().any(|&(_,e,_)|e==2){
            assert!(vertices.iter().any(|&(w,e,_)|w==4 && e==2));
            assert!(vertices.iter().any(|&(w,e,_)|w==4 && e==0));
            kind="adjacent";
        }else{
            let &(_,e,s)=vertices.iter().find(|&&(w,_,_)|w==5).unwrap();
            assert_eq!(e,1);
            kind=match s {3=>"middle",4=>"end",_=>panic!()};
        }
    }
    if d<=1 {assert!(even.len()>=2);}
    if d==2 {assert!(!even.is_empty());}
    *tab.entry((d,even.len(),kind)).or_default()+=1;
    for i in 0..even.len(){for j in 0..i {for k in 0..j {
        let cuts=[even[i],even[j],even[k]];
        let mut pieces=[0;8];
        for mark in 0..8 {
            let id=cuts.iter().fold(0,|s,&a|2*s+((a>>mark)&1) as usize);
            pieces[id]+=1;
        }
        assert!(pieces.iter().all(|n|n%2==0));
        let empty=4-pieces.iter().filter(|&&x|x>0).count();
        regions[empty]+=1;
    }}}
    if d==1 {return;}
    for s in next..127 {
        if s.count_ones()<2 || !v.iter().all(|&x|compatible(s,x)){continue;}
        v.push(s);labelled(v,s+1,tab,regions);v.pop();
    }
}
fn fac(n:usize)->u64 {(1..=n as u64).product()}
fn side(i:usize,p:usize,g:&[Vec<usize>],l:&[usize])->usize {
    l[i]+g[i].iter().filter(|&&j|j!=p).map(|&j|side(j,i,g,l)).sum::<usize>()
}
fn assign(g:&[Vec<usize>],l:&mut Vec<usize>,left:usize,tab:&mut Table){
    let i=l.len();
    if i<g.len(){
        for s in 3usize.saturating_sub(g[i].len())..=left {
            l.push(s);assign(g,l,left-s,tab);l.pop();
        }
        return;
    }
    if left!=0 {return;}
    let d=6-i;
    let counts:Vec<_>=(0..i).map(|a|g[a].iter().filter(|&&b|side(b,a,g,l)%2==0).count()).collect();
    let e=counts.iter().sum::<usize>()/2;
    let kind=match (d,e){
        (1,2)=>"elliptic",
        (2,2) if counts.contains(&2)=>"adjacent",
        (2,2) if l.contains(&4)=>"end",
        (2,2)=>"middle",
        _=>"-"
    };
    *tab.entry((d,e,kind)).or_default()+=fac(8)/l.iter().map(|&x|fac(x)).product::<u64>();
}
fn main(){
    let mut a=Table::new();
    let mut r=[0;2];
    labelled(&mut vec![],1,&mut a,&mut r);
    let mut b=Table::new();
    for n in 1..=5 {
        let edges:Vec<_>=(0..n).flat_map(|i|(0..i).map(move |j|(i,j))).collect();
        for m in 0usize..1<<edges.len() {
            if m.count_ones() as usize!=n-1 {continue;}
            let mut g=vec![vec![];n];
            for (k,&(i,j)) in edges.iter().enumerate(){
                if (m>>k)&1==1 {g[i].push(j);g[j].push(i);}
            }
            let mut seen=vec![false;n];seen[0]=true;
            for _ in 0..n {for i in 0..n {if seen[i]{for &j in &g[i]{seen[j]=true;}}}}
            if seen.iter().all(|&x|x){assign(&g,&mut vec![],8,&mut b);}
        }
    }
    for (&(d,_,_),v) in &mut b {assert_eq!(*v%fac(6-d),0);*v/=fac(6-d);}
    assert_eq!(a,b);
    for ((d,e,t),n) in a {println!("dimension={d} even={e} type={t} count={n}");}
    assert!(r.iter().all(|&x|x>0));
    println!("triple_cuts independent={} empty_center={}",r[0],r[1]);
}
