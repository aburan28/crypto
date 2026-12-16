type Z=i128;
const D:Z=9*7*11*1_000_000_000_000;
fn div(n:Z,d:Z)->Z {assert_eq!(n%d,0);n/d}
fn choose(n:usize,k:usize)->Z {
    if n<k {return 0;}
    (1..=k).fold(1,|v,i|div(v*(n-i+1) as Z,i as Z))
}
fn convolve(a:&[Z],b:&[Z])->Vec<Z>{
    let mut c=vec![0;a.len()+b.len()-1];
    for (i,x) in a.iter().enumerate(){for (j,y) in b.iter().enumerate(){c[i+j]+=x*y;}}
    c
}
fn kernel(){
    for n in 2usize..=32 {
        let v=vec![1;n];
        let t=convolve(&v,&v);
        let k=convolve(&t,&t);
        let norm=k[2*(n-1)];
        assert_eq!(3*norm,(2*n*n*n+n) as Z);
        let cube=convolve(&k,&convolve(&k,&k));
        assert_eq!(cube.len(),12*(n-1)+1);
        for (i,&x) in cube.iter().enumerate(){
            let y:Z=(0..=i/n).map(|j|(-1i128).pow(j as u32)*choose(12,j)*choose(i-n*j+11,11)).sum();
            assert_eq!(x,y);
        }
        assert_eq!(cube.iter().sum::<Z>(),(n as Z).pow(12));
        assert!(cube[0]>0 && cube[12*(n-1)]>0);
        if n==32 {println!("order={n} bandwidth={} cube_mass={}/{}",6*(n-1),cube[6*(n-1)],norm.pow(3));}
    }
    assert!(2*1591i128.pow(3)>1600i128.pow(3));
}
fn gcd(mut a:Z,mut b:Z)->Z {while b!=0 {(a,b)=(b,a%b);}a}
fn pairs(){
    let p=[7i128,11,13,17,19,23,29,31];
    let set:Vec<_>=(0usize..256).filter(|m|m.count_ones()==3).collect();
    let prod=|m:usize,k:Z|p.iter().enumerate().filter(|(i,_)|m>>i&1!=0)
        .map(|(_,q)|q-k).product::<Z>();
    let (mut same,mut other)=(0,0);
    for &a in &set {for &b in &set {
        let (u,v)=(prod(a,0),prod(b,0));
        let g=gcd(u,v);
        let cost:Z=p.iter().enumerate().map(|(i,q)|{
            let e=((a>>i)&1)+((b>>i)&1);
            q.pow([0,3,7][e])
        }).product();
        assert_eq!(cost,(u*v).pow(3)*g);
        if a==b {same+=g;} else {other+=g;}
    }}
    let (mut s,mut t)=(0,0);
    for d in 0..256 {
        let n=set.iter().filter(|&&x|x&d==d).count() as Z;
        s+=prod(d,1)*n;t+=prod(d,1)*n*(n-1);
    }
    assert_eq!((s,t),(same,other));
    println!("gcd diagonal={s} off_diagonal={t}");
}
fn main(){
    pairs();kernel();
    let f=div(3*D,22);
    let g=D/8;
    let b=div(2*D,231);
    let gain=f-b;
    let alpha=18*D/125;
    let beta=173*D/200;
    let eta=D/10000;
    let short=D/100;
    let long=div(D,22);
    let delta=D/10000;
    assert!(div(D,14)-13*delta>69*D/1000 && div(D,14)+13*delta<73*D/1000);
    assert!(div(f*73,1000)<short && short<long && 13*short<f);
    assert!(4*D+6*f<5*D-f && 4*D+7*f>5*D-f);
    assert_eq!(7*D/2+10*f,5*D-f);
    let strip=7*D/10;
    let h=D/2;
    let mean=21*D/10;
    let cost=21*D/5;
    assert!(mean-2*D<31*D/100);
    assert_eq!(3*strip,mean);
    assert_eq!(2*D+3*h-2*strip,mean);
    assert!(5*h>=mean && 6*h>5*h && 4*h<mean);
    assert_eq!(div(15*strip-mean,2),cost);
    assert!(div(21*h-mean,2)==cost);
    assert_eq!(gain,div(59*D,462));
    for (m,c,s,split) in [(mean,cost,63*D/80,b),(2*D,17*D/4,25*D/32,D/120)] {
        let y=g-div(s*alpha,D);
        assert!(y>0 && div(g*795,10000)<short);
        let surplus=m-s-D;
        assert_eq!(surplus,7*s-c-D);
        assert!(10*s-c-D>surplus && 7*D/2+10*g<5*D-g);
        let best=(f-split).min(g+div(split*surplus,D));
        assert!(best>g+D/1000);
        if split==b {assert_eq!(best,gain);assert_eq!(g+div(split*surplus,D),gain);}
        println!("den={D} split={split} min_Y={y} surplus={surplus} gain={best}");
    }
    let target=2*D-gain;
    let margins=[target-(3*D-div(beta*131,100)),
        target-(5*D/2-div(beta*277,250)),target-(2*D-beta/2),target-3*D/2,
        target-(D+7*eta+beta),target-(D+7*short+alpha),target-(D+7*long+alpha),
        div(8*alpha,9)-gain,D-4*alpha-41*D/100,D/2-2*alpha,D-6*alpha];
    assert!(margins.iter().all(|&x|x>0));
    assert!(D-4*alpha<49*D/100);
    println!("margins={margins:?}");
}
