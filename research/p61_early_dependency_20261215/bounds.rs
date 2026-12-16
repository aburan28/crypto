// Directed intervals from the finite ledgers. Require the sibling PR data.
const R:u128=2_305_843_010_027_268_529;
const UNIT:u128=1_000_000_000_000;
fn read(s:&str)->Vec<u128> {
    s.split(',').map(|part|match part {
        "-1"=>u128::MAX,
        s if s.contains('/')=>{assert!(s.split('/').all(|p|p.parse::<u128>().is_ok())); u128::MAX}
        s=>s.parse().unwrap()
    }).collect()
}
fn main(){
    let index=read(include_str!("../p61_exact_replay_20261215/space.csv").lines().nth(2).unwrap());
    let prefix=read(include_str!("../p61_bounded_replay_20261215/deadline.csv").lines().last().unwrap());
    let cost=read(include_str!("../p61_exact_replay_20261215/cost.csv").lines().nth(2).unwrap());
    assert_eq!((index[0],prefix[0],prefix[1],cost[0]),(3,10_700_000_000,1<<27,42));
    let mut missing=include_str!("absent.csv").lines().skip(1).map(read);
    let mut parity=include_str!("parity.csv").lines().skip(1).map(read);
    let mut dual=include_str!("dual.csv").lines().skip(1).map(read);
    println!("b,classes,online_hits_down12,hindsight_hits_down12,save_hits_up12,no_dependency_at_b_down12,draws_down,setup_draws_down,with_replay_down,first_probes_down,second_probes_down,third_probes_down,extra_price_millionths_up");
    for b in [42u128,43,47] {
        let mut h=[0u128;2];
        let mut at_b=0;
        let mut m=0;
        for k in 0..=b {
            let a=parity.next().unwrap();
            let d=dual.next().unwrap();
            assert_eq!((a.len(),d.len()),(15,6));
            if k==0 {m=a[1]}
            assert_eq!(a[..3],[b,m,k]);
            assert_eq!(a[..3],d[..3]);
            assert!(a.iter().enumerate().all(|(i,x)|i==4 || *x<u128::MAX));
            assert!(d.iter().all(|x|*x<u128::MAX));
            let bad=a[3].min(d[3]).min(d[4]).min(d[5]);
            let size=a[5].min(a[9]);
            for i in 0..=1 {
                let loss=((1+i as u128)*k*m*UNIT).div_ceil(R-2*b+1);
                assert_eq!(loss,if i==0 {a[6]} else {a[10]});
                let p=UNIT.saturating_sub(bad+size+loss);
                h[i]+=p;
                if k==b && i==1 {at_b=p;}
            }
        }
        assert!(h[0]>=h[1] && h[0]<=(b+1)*UNIT);
        let missing_row=missing.next().unwrap();
        assert_eq!(missing_row[..2],[b,m]);
        assert!(missing_row[4]>0 && missing_row[4]+h[1]<=(b+1)*UNIT);
        assert!(missing_row[3]+at_b<=UNIT && missing_row[5]>=h[1]);
        let factor=2*m*UNIT;
        let draws=h[1]*R/factor;
        let mut probes=[0u128;3];
        let mut price=0;
        if b==42 {
            assert_eq!(m,cost[2]);
            let mut earlier=0;
            for i in 0..3 {
                probes[i]=h[1]*(R-1-2*earlier)/factor;
                earlier+=index[2+i];
            }
            assert_eq!(earlier,m);
            let excess=probes.iter().sum::<u128>()-prefix[10];
            let saving=prefix[14]-(2*m+draws);
            price=(saving*1_000_000).div_ceil(excess);
            assert!(price*excess>=saving*1_000_000);
            assert!((price-1)*excess<saving*1_000_000);
            assert!(2*m+draws<=cost[13]);
        }
        println!("{b},{m},{},{},{},{at_b},{draws},{},{},{},{},{},{price}",
            h[0],h[1],(b+1)*UNIT-h[1],draws+m,draws+2*m,
            probes[0],probes[1],probes[2]);
    }
    assert!(parity.next().is_none() && dual.next().is_none() && missing.next().is_none());
}
