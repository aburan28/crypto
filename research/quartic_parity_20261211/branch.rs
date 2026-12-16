//! Exhaustive action of S8 on the deleted permutation module.
use std::collections::BTreeMap;
type Matrix = [u8;6];
const ID:Matrix = [1,2,4,8,16,32];

fn action(p:&[usize;8])->Matrix {
    let mut m = [0;6];
    for i in 0..6 {
        let mut v:u8 = (1<<p[i])|(1<<p[7]);
        if v&64!=0 { v=!v; } // add the all-ones vector
        m[i]=v&63;
    }
    m
}
fn product(x:&Matrix,y:&Matrix)->Matrix {
    let mut m = [0;6];
    for (j,col) in y.iter().enumerate() {
        for (k,v) in x.iter().enumerate() {
            if col&(1<<k)!=0 { m[j]^=v; }
        }
    }
    m
}
fn det_poly(m:&Matrix)->u16 {
    // Subset expansion of det(TI+M), polynomial coefficients stored low bit first.
    let mut dp = [0_u16;64];
    dp[0]=1;
    for mask in 0_usize..63 {
        let i = mask.count_ones() as usize;
        for j in 0..6 {
            if mask&(1<<j)!=0 { continue; }
            let to = mask|(1<<j);
            if i==j { dp[to]^=dp[mask]<<1; }
            if m[i]&(1<<j)!=0 { dp[to]^=dp[mask]; }
        }
    }
    dp[63]
}
fn minimal(m:&Matrix)->u16 {
    let mut pow = ID;
    let mut span = [0_u64;128];
    for i in 0..=6 {
        let v = pow.iter().fold(0_u64,|x,&y| (x<<6)|y as u64);
        for mask in 0..(1<<i) {
            let z = span[mask]^v;
            if z==0 { return ((1<<i)+mask) as u16; }
            span[(1<<i)+mask]=z;
        }
        pow=product(m,&pow);
    }
    unreachable!()
}
fn cycles(p:&[usize;8])->Vec<usize> {
    let mut seen = [false;8];
    let mut shape = Vec::new();
    for i in 0..8 {
        let (mut j,mut k) = (i,0);
        while !seen[j] { seen[j]=true; k+=1; j=p[j]; }
        if k!=0 { shape.push(k); }
    }
    shape.sort_unstable();
    shape
}
type Table = BTreeMap<Vec<usize>,(u16,u16,usize,usize)>;
fn walk(p:&mut [usize;8],i:usize,table:&mut Table) {
    if i<8 {
        for j in i..8 {
            p.swap(i,j);
            walk(p,i+1,table);
            p.swap(i,j);
        }
        return;
    }
    let m = action(p);
    let cp = det_poly(&m);
    let mp = minimal(&m);
    let shape = cycles(p);
    let mut f = 1_u16;
    for &l in &shape { f^=f<<l; }
    assert_eq!(cp^(cp<<2),f);
    let order = (1..=40320).find(|n| shape.iter().all(|l| n%l==0)).unwrap();
    let mut power = ID;
    for j in 1..=order {
        power=product(&m,&power);
        assert_eq!(power==ID,j==order);
    }
    let row=table.entry(shape).or_insert((cp,mp,order,0));
    assert_eq!((row.0,row.1,row.2),(cp,mp,order));
    row.3+=1;
}
fn main() {
    let mut table = Table::new();
    walk(&mut [0,1,2,3,4,5,6,7],0,&mut table);
    assert_eq!(table.len(),22);
    assert_eq!(table.values().map(|v|v.3).sum::<usize>(),40320);
    for (s,(c,m,o,n)) in &table {
        println!("cycles={s:?} char={c:07b} min={m:07b} order={o} semisimple={} count={n}",o%2!=0);
    }
    for a in 0..=1_u16 {
        for b in 0..=1_u16 {
            let c = 0b1001001^(a*0b0100010)^(b*0b0010100);
            let types:Vec<_> = table.iter().filter(|(_,r)| r.0==c).map(|(s,_)|s.clone()).collect();
            let expected = match (a,b) {
                (0,1)=>vec![vec![3,5]],
                (1,1)=>vec![vec![1,7]],
                _=>vec![]
            };
            assert_eq!(types,expected);
            println!("{a}{b} char={c:07b} compatible={types:?}");
        }
    }
}
