// Check the two-resource comparison with integer products. All intervals
// are outward. The parent deadlines are an input, not a timing baseline.
fn values(text:&str,key:&str)->Vec<String> {
    text.lines().find(|l|l.starts_with(key)).unwrap()
        .split(',').map(str::to_owned).collect()
}
fn main(){
    let costs=values(include_str!("cost.csv"),"42,");
    let old=values(include_str!("../p61_bounded_replay_20261215/deadline.csv"),
                   "10700000000,134217728,");
    let number=|s:&String|s.parse::<u128>().unwrap();
    let x=|i|number(&costs[i]);
    let y=|i|number(&old[i]);
    let r=2_305_843_010_027_268_529u128;
    let t=x(1);
    let m=x(2);
    let a=t*r/(2*m);
    assert_eq!((t,m,a),(43,2_974_096_502,16_669_137_898));
    assert!(t*r<(t+1)*(r-1));
    let exact=[x(12),x(13),3*a-2*(t+1),3*x(10)];
    // Round the shortfall down by one extra trillionth for two early caps.
    let unit=1_000_000_000_000u128;
    assert!(2*unit<1<<75 && y(2)>0 && y(2)<unit && 2*y(0)<r);
    // Test the sharper floor by exact cancellation without a rounded product.
    let numer=y(0)*(unit+y(2)-1);
    let prefix_floor=numer/unit;
    assert!((numer%unit)*r>=numer);
    let prefix=[y(13),y(14),prefix_floor,y(10)];
    assert_eq!(&exact[2..],&[50_007_413_606,50_007_413_763]);
    assert_eq!(&prefix[2..],&[11_166_280_602,11_166_282_078]);
    let low_num=prefix[0]-exact[1];
    let low_den=exact[3]-prefix[2];
    let high_num=prefix[1]-exact[0];
    let high_den=exact[2]-prefix[3];
    assert!(low_num*high_den<=high_num*low_den);
    assert!(low_num*1_000_000>47_963*low_den && high_num*1_000_000<47_965*high_den);
    assert!(low_num*21>low_den && high_num*20<high_den);
    println!("policy,items_down,items_up,probes_down,probes_up");
    for (label,[a,b,c,d]) in [("exact",exact),("prefix",prefix)] {
        println!("{label},{a},{b},{c},{d}");
    }
}
