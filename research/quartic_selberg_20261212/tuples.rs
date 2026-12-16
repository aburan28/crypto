type Z=i128;
fn prod(mask:usize,v:&[Z;7])->Z {(0..7).filter(|i|mask>>i&1!=0).map(|i|v[i]).product()}
fn score(tuples:&[usize],x:[Z;14])->[Z;6] {
    let y=std::array::from_fn(|i|x[2*i]+x[2*i+1]);
    let s=y.map(|v|2-v);
    let v=std::array::from_fn(|i|x[2*i].pow(2)+x[2*i+1].pow(2));
    let mut sums=[0;128];
    for &t in tuples {
        let mut j=t;
        loop {
            sums[j]+=prod(t^j,&s);
            if j==0 {break}
            j=(j-1)&t;
        }
    }
    let mut restored=0;
    let mut z=[0;6];
    for (j,u) in sums.into_iter().enumerate() {
        if u==0 {continue}
        restored+=u*prod(j,&y);
        z[j.count_ones() as usize]+=u*u*prod(j,&v);
    }
    assert_eq!(restored,32*tuples.len() as Z);
    z
}
fn sparse(tuples:&[usize]) {
    let target=32*tuples.len() as Z;
    let mut tested=0;
    let mut zero=0;
    let mut test=|x:[Z;14]| {
        let s=score(tuples,x);
        let k=x.iter().filter(|&&v|v!=0).count();
        // At most 2^k contributing subsets and product conversion <= 2^k.
        assert!(target.pow(2)<=4_i128.pow(k as u32)*s.iter().sum::<Z>());
        zero+=usize::from(s[0]==0);
        tested+=1;
    };
    test([0;14]);
    for i in 0..14 {for a in [1,2,4,8,16] {
        let mut x=[0;14];x[i]=a;
        test(x);
        for j in i+1..14 {for b in [1,2,4,8,16] {
            let mut w=x;w[j]=b;test(w);
        }}
    }}
    assert_eq!(tested,1+14*5+91*25);
    assert!(zero>0);
    println!("sparse={tested} centered_zero={zero}");
}
fn indices(n:i32) {
    let range=|j:i32|((j-1)*n+999)/1000..=((j+1)*n)/1000;
    let mut count=0;
    let (mut lo,mut hi)=(n,0);
    for a in range(188) {for b in range(194) {for c in range(200) {for d in range(206) {
        let e=n-a-b-c-d;
        assert!(a<b && b<c && c<d && d<e);
        assert!(100*a>=18*n && 100*e<22*n);
        lo=lo.min(a);hi=hi.max(e);count+=1;
    }}}}
    assert_eq!(count,[188,194,200,206].iter().map(|&v|range(v).count()).product::<usize>());
    println!("index_sum={n} tuples={count} min={lo} max={hi}");
}
fn main() {
    let tuples:Vec<_>=(0usize..128).filter(|&t|t.count_ones()==5 &&
        (0..7).filter(|i| t>>i&1==1).sum::<usize>()==15).collect();
    let mut totals=[0;6];
    for mask in 0..16384 {
        let row=score(&tuples,std::array::from_fn(|i|2*((mask>>i)&1) as Z));
        for i in 0..6 {totals[i]+=row[i];}
    }
    for (i,x) in totals.iter().enumerate() {
        let expected=tuples.len() as Z*[1,5,10,10,5,1][i]*2_i128.pow(5-i as u32)*4_i128.pow(i as u32);
        assert_eq!(*x,16384*expected);
    }
    println!("tuples={} assignments=16384 means={:?}",tuples.len(),totals.map(|x|x/16384));
    sparse(&tuples);
    for n in [1100,2200,4400] {indices(n);}
}
