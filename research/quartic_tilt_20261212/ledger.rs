fn main() {
    // Every exponent is represented as an integer over d.
    let d=3*17_i64*22*100*20_000;
    let loss=d/20_000;
    let beta=233*d/250;
    let short=3*d/500;
    for (cutoff,target) in [(22,47),(100,215)] {
        let theta=d/cutoff;
        let alpha=9*theta/17;
        let balance=8*alpha/9;
        assert_eq!(theta-alpha,balance);
        assert_eq!(balance*17*cutoff,8*d);
        assert!(alpha*12<d);
        assert!(d/2+10*theta<=d-theta);
        let costs=[3*d-11*beta/10,2*d-beta/2,3*d/2,
                   d+7*short+beta+loss,d+7*theta+alpha+loss,
                   2*d-balance,2*d-theta+alpha+loss];
        let max=costs.iter().max().unwrap();
        let margin=target*(2*d-max)-d;
        assert!(margin>0);
        assert_eq!(*max,2*d-balance+loss);
        let old=theta/3;
        assert_eq!(3*old,theta);
        assert!(old*target<d);
        let single=d+7*theta+beta+loss;
        assert!(single>2*d);
        println!("cutoff=1/{cutoff} denominator={d} costs={costs:?} target=1/{target} margin={margin}/{} old={old} single={single}",target*d);
    }
}
