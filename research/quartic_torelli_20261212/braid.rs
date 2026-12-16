type Z=i128;
type Mat<const N:usize>=[[Z;N];N];

fn id<const N:usize>() -> Mat<N> {
    std::array::from_fn(|i| std::array::from_fn(|j| Z::from(i==j)))
}
fn mul<const N:usize>(a:Mat<N>,b:Mat<N>) -> Mat<N> {
    a.map(|r| std::array::from_fn(|j| (0..N).map(|i|r[i]*b[i][j]).sum()))
}
fn power<const N:usize>(a:Mat<N>,n:usize) -> Mat<N> {
    (0..n).fold(id(),|x,_|mul(x,a))
}
fn gcd(mut a:Z,mut b:Z)->Z {
    while b!=0 {(a,b)=(b,a%b);}
    a.abs()
}
fn rank(mut a:Vec<Vec<Z>>,p:Z)->usize {
    let reduce=|x:Z| if p==0 {x} else {x.rem_euclid(p)};
    let mut k=0;
    for j in 0..a[0].len() {
        let Some(i)=(k..a.len()).find(|&i|reduce(a[i][j])!=0) else {continue};
        a.swap(i,k);
        let pivot=a[k].clone();
        for row in &mut a[k+1..] {
            let m=row[j];
            for (x,&y) in row.iter_mut().zip(&pivot) { *x=reduce(*x*pivot[j]-m*y); }
            if p==0 {
                let g=row.iter().copied().fold(0,gcd).max(1);
                for x in row { *x/=g; }
            }
        }
        k+=1;
    }
    k
}
fn ranks(a:&[Vec<Z>])->[usize;3] {
    [0,101,2].map(|p|rank(a.to_vec(),p))
}
fn check_matrix(a:Mat<6>,b:Mat<7>) {
    // Column j of the embedding is e_j + e_(j+1).
    for j in 0..6 {
        for i in 0..7 {
            let x=if i==0 {0} else {a[i-1][j]};
            let y=if i==6 {0} else {a[i][j]};
            assert_eq!(b[i][j]+b[i][j+1],x+y);
        }
    }
}
fn deviation(mut a:Mat<6>)->usize {
    for (i,row) in a.iter_mut().enumerate() {row[i]-=1;}
    let r=ranks(&a.map(|row|row.to_vec()));
    assert_eq!(r[0],r[1]);
    r[0]
}
fn main() {
    let mut form=[[0;6];6];
    for i in 0..5 {form[i][i+1]=1;form[i+1][i]=-1;}
    assert_eq!(ranks(&form.map(|r|r.to_vec())),[6;3]);
    let mut chain=vec![];
    let mut burau=vec![];
    for i in 0..6 {
        let mut a=id::<6>();
        for j in 0..6 {a[i][j]+=form[j][i];}
        let at=std::array::from_fn(|j|a.map(|r|r[j]));
        assert_eq!(mul(mul(at,form),a),form);
        let mut b=id::<7>();
        b[i][i]=2;b[i][i+1]=-1;b[i+1][i]=1;b[i+1][i+1]=0;
        check_matrix(a,b);
        chain.push(a);burau.push(b);
    }
    for (i,&a) in chain.iter().enumerate() {
        for (j,&b) in chain.iter().enumerate() {
            if i.abs_diff(j)==1 {assert_eq!(mul(mul(a,b),a),mul(mul(b,a),b));}
            else {assert_eq!(mul(a,b),mul(b,a));}
        }
    }
    for r in 2..=7 {
        let mut checks=0;
        for start in 0..=7-r {
            let slice=start..start+r-1;
            let t=power(chain[slice.clone()].iter().copied().fold(id(),mul),r);
            let u=power(burau[slice].iter().copied().fold(id(),mul),r);
            check_matrix(t,u);
            check_matrix(mul(t,t),mul(u,u));
            assert_eq!(deviation(t),if r%2==1 {r-1} else {1});
            assert_eq!(deviation(mul(t,t)),usize::from(r%2==0));
            if r==7 {assert_eq!(t,id().map(|row| row.map(|x| -x)));}
            checks+=1;
        }
        println!("cluster={r} intervals={checks} twist_rank={} square_rank={}",
                 if r%2==1 {r-1} else {1},usize::from(r%2==0));
    }
    let mut rows=vec![];
    for s in 0u32..128 {
        if ![3,5,7].contains(&s.count_ones()) {continue;}
        let mut v=vec![];
        for i in 0..7 {for j in i+1..7 {v.push(2*Z::from((s>>i)&(s>>j)&1));}}
        rows.push(v);
    }
    let full=ranks(&rows);
    let quotient=|a:&[Vec<Z>]| ranks(&a.iter().map(|r|r[1..].iter().map(|x|x-r[0]).collect()).collect::<Vec<_>>());
    let center=&rows[rows.len()-1..];
    assert_eq!(full,[21,21,0]);
    assert_eq!(quotient(&rows),[20,20,0]);
    assert_eq!(ranks(center),[1,1,0]);
    assert_eq!(quotient(center),[0;3]);
    println!("linking={} ranks_Q_101_2={full:?} quotient={:?} center={:?} center_quotient={:?}",
        rows.len(),quotient(&rows),ranks(center),quotient(center));
}
