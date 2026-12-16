type Z=i128;
const D:Z=9*7*121*1_000_000_000_000;

fn bins(j:i64,depth:i64,sum:i64,prev:i64,count:&mut i64,range:&mut (i64,i64)) {
    if depth==9 {
        let last=j-sum;
        assert!(last>prev && last*10000>=1081*j && last*10000<=1099*j);
        range.0=range.0.min(last);
        range.1=range.1.max(last);
        *count+=1;
        return;
    }
    let center=(91+2*depth)*j/1000;
    for a in center-j/10000..=center+j/10000 {
        assert!(a>prev && a*10000>=909*j);
        bins(j,depth+1,sum+a,a,count,range);
    }
}
fn main() {
    for j in [10000,20000] {
        let mut n=0;
        let mut range=(j,0);
        bins(j,0,0,0,&mut n,&mut range);
        assert_eq!(n,(2*j/10000+1).pow(9));
        println!("index={j} tuples={n} final={range:?}");
    }
    let gain=D/11;
    let old=D/22;
    let eta=D/10000;
    let aux=D/100000;
    let extra=D/10000+9*aux/10;
    let shift=D/22;
    assert_eq!(D/2-shift,10*shift);
    assert_eq!(10*gain,D-gain);
    assert!(D/2+10*gain>D-gain);
    assert_eq!(2*D-8*D/11,80*D/11-6*D);
    assert_eq!(2*D-8*D/11-D,3*D/11);
    let lo=11*D/100;
    let nine_margin=9*D/100-gain;
    assert!(nine_margin<0);
    let prime_min=9*((gain-8*lo/11)-extra)/100;
    let prime_max=1099*gain/10000;
    assert!(prime_min>aux && prime_max<D/100 && prime_max<old);
    let rho=23*D/100;
    let radial=3*11*rho/4;
    let endpoint=11*(D+rho)/14;
    let singular=3*endpoint-2*D;
    assert!(radial<2*D && endpoint<D && singular>0 && singular<D);
    let split=D/28;
    assert_eq!(gain-split,old+3*split/11);
    assert!(gain-split>D/20);
    assert!(18*(old-8*(3*D/50)/11-extra)/100>aux);
    println!("den={D} split_gain={} full_gain={gain} min_slack={} max_slack={} nine_slack={nine_margin}",
        gain-split,prime_min-aux,D/100-prime_max);
    println!("radial={radial} endpoint={endpoint} convolution={singular} holder_convolution={}",7*singular/11);
    for (target,a,b,moment) in [(2*D-D/20,3*D/50,949*D/1000,277*D/250),
                                (2*D-gain,lo,89*D/100,D+rho)] {
        let slacks=[
            target-(3*D-b*moment/D),
            target-(5*D/2-b*277/250),
            target-(2*D-b/2),target-3*D/2,
            target-(D+7*eta+b),target-(D+7*old+a),
            target-(2*D-8*a/9),
            D/2-4*a,D/2-2*a,D-6*a
        ];
        assert!(slacks.iter().all(|&s|s>0));
        println!("target={target} margins={slacks:?}");
        if a==lo {assert!(3*D-b*277/250>target);}
    }
}
