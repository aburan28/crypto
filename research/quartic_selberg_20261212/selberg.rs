type Z=i128;
const Q:[Z;4]=[7,11,13,17];
fn prod(mask:usize,v:[Z;4])->Z {(0..4).filter(|i|mask>>i&1==1).map(|i|v[i]).product()}
fn gcd(a:Z,b:Z)->Z {if b==0 {a.abs()} else {gcd(b,a%b)}}
fn frac(a:Z,b:Z)->String {let g=gcd(a,b);format!("{}/{}",a/g,b/g)}
struct Weights {lambda:[Z;16], norm:Z}
fn weights(level:Z)->Weights {
    let mut norm=0;
    let mut lambda=[0;16];
    for u in 0..16 {
        if prod(u,Q)>level {continue}
        let complement=prod(15^u,Q.map(|q|q-3));
        norm+=complement*prod(u,[3;4]);
        for d in 0..16 {
            if d&u==d {
                lambda[d]+=prod(d,Q)*prod(u^d,[3;4])*complement*(-1i128).pow(d.count_ones());
            }
        }
    }
    assert_eq!(lambda[0],norm);
    for d in 0..16 {
        assert_eq!(lambda[d]!=0,prod(d,Q)<=level);
        assert!(lambda[d].abs()<=norm);
        if d>0 && lambda[d]!=0 {
            let mut derivative=0;
            for j in 0..16 {derivative+=lambda[j]*prod(j|d,[3;4])*prod(15^(j|d),Q);}
            assert_eq!(derivative,0);
        }
    }
    Weights{lambda,norm}
}
fn probability(w:&Weights,num:[Z;4],den:[Z;4])->(Z,Z,Z) {
    let mut direct=0;
    let mut lcm=0;
    let other=std::array::from_fn(|i|den[i]-num[i]);
    for u in 0..16 {
        let coeff:Z=(0..16).filter(|&i|i&u==i).map(|i|w.lambda[i]).sum();
        direct+=coeff*coeff*prod(u,num)*prod(15^u,other);
    }
    for i in 0..16 {for j in 0..16 {
        lcm+=w.lambda[i]*w.lambda[j]*prod(i|j,num)*prod(15^(i|j),den);
    }}
    assert_eq!(direct,lcm);
    let survive=w.norm.pow(2)*prod(15,other);
    assert!(direct>=survive);
    (direct,survive,w.norm.pow(2)*prod(15,den))
}
fn sieve() {
    for level in [16,100,1000,17017] {
        let w=weights(level);
        let (v,_,base)=probability(&w,[3;4],Q);
        assert_eq!(v*w.norm,base*prod(15,Q.map(|q|q-3)));
        let mut equal=0;
        for mut k in 0..256 {
            let mut num=[0;4];let mut den=[1;4];
            for i in 0..4 {
                (num[i],den[i])=[(0,1),(3,Q[i]),(1,2),(1,1)][k%4];
                k/=4;
            }
            let (direct,survive,_)=probability(&w,num,den);
            equal+=usize::from(direct==survive);
        }
        if level==17017 {assert_eq!(equal,256)} else {assert!(equal<256)}
        println!("level={level} terms={} tests=256 equal={equal} minimum={}",
                 w.lambda.iter().filter(|&&l|l!=0).count(),frac(v,base));
    }
    let prob=[1,0,1,0];
    let first=1-prob.iter().sum::<i32>();
    assert!(first<prob.iter().map(|p|1-p).product());
    println!("first_order_control={first}");
}
fn mixed() {
    let (mut line,mut reuse,mut split)=(0,0,0);
    for mask in 0u32..256 {
        let ones=Z::from(mask.count_ones());
        let score=(ones-8).pow(2)+ones;
        line+=score;
        reuse+=score*score;
    }
    for mask in 0u32..16 {
        let ones=Z::from(mask.count_ones());
        split+=(2*ones-4).pow(2);
    }
    // Fair Bernoulli moments from diagonal and distinct terms.
    let line_mean=8*1/2+8*7/4-16*(8/2)+64+8/2;
    let split_mean=4*(4/2+4*3/4)-16*(4/2)+16;
    assert_eq!(line,256*line_mean);
    assert_eq!(split,16*split_mean);
    assert!(256*reuse>line*line);
    let sparse=[8_i128,0,0,0,0,0,0,0];
    assert_eq!(sparse.iter().sum::<Z>(),8);
    let sq:Z=sparse.iter().map(|x|x*x).sum();
    assert_eq!(sq,64);
    let w=weights(100);
    let (v,_,den)=probability(&w,[3;4],Q);
    let g=gcd(v,den);
    for bands in [1,5] {
        let a=line.pow(bands)*split*(v/g);
        let b=256_i128.pow(bands)*16*(den/g);
        assert_eq!(a*w.norm,b*line_mean.pow(bands)*split_mean*prod(15,Q.map(|q|q-3)));
        println!("bands={bands} line={line_mean} split={split_mean} sieve={} joint={}",frac(v,den),frac(a,b));
    }
    println!("reused={} disjoint={} sparse_individual={sq}",frac(reuse,256),line_mean.pow(2));
}
fn ledger() {
    let d=22_i64*100*5*11*23*10000*80;
    let goal=d/22;
    let a=6*goal/5;
    assert!(12*a<d && 8*a>9*goal);
    assert!(3*d-277*(19*d/20)/250<2*d-goal);
    assert!(d+7*d/2000+19*d/20<2*d-goal);
    assert!(16*(d/10000/16)==d/10000);
    for (bands,cutoff) in [(1,22),(5,100)] {
        assert!(d+7*d/cutoff+a<2*d-goal);
        for u in [0,a] {
            let y=goal-8*u/11;
            assert_eq!(y%bands,0);
            assert!(y>0 && y/bands<=d/cutoff);
            assert_eq!(d/2-10*y-6*u,2*u+y);
            assert!(d-goal>14*u/11);
            println!("d={d} bands={bands} u={u} band_exp={} cutoff_slack={} bad_slack={} boundary_slack_x9={}",
                     y/bands,d/cutoff-y/bands,d-goal-14*u/11,8*a-9*goal);
        }
    }
    // Two Selberg divisor indices, lcm <= D^2, auxiliary cost D^21.
    let power=23*d/10000;
    let gain=d/23;
    let slack=d-gain-21*gain-power;
    assert!(slack>0);
    assert_eq!(d-d/22-21*(d/22),0);
    assert!(d-gain-21*gain-23*d/100<0);
    assert!(d-gain-42*gain<0);
    println!("sieve_exp={power} split_exp={gain} log_slack={slack} fallback_slack=0 oversized_failures=2");
}
fn main(){sieve();mixed();ledger();}
