use prime31_aux_matched::cryptanalysis::ic_boundary::{
    rho_walk_v3, CountedGroup, GroupOps, NegationClasses, PrimeCurve, PrimePoint, RhoV3,
};
use serde_json::json;
use std::time::Instant;

const ORDER: u64 = 2_147_446_831;

fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 4, "expected seed (hex), x, y");
    let seed = u64::from_str_radix(&args[1], 16).unwrap();
    let x = args[2].parse().unwrap();
    let y = args[3].parse().unwrap();
    let curve = PrimeCurve { p: 2_147_483_647, a: 847_514_846, b: 2_087_444_724 };
    let generator = PrimePoint::affine(625_037_715, 2_100_627_251);
    let target = PrimePoint::affine(x, y);
    let mut policies = [(5, RhoV3::v5(true)), (6, RhoV3::v6(true))];
    if seed % 2 == 1 {
        policies.reverse();
    }
    for (policy, cfg) in policies {
        let start = Instant::now();
        let result = rho_walk_v3(
            &curve, &NegationClasses { r: ORDER }, generator, target,
            ORDER, seed, 2_000_000, cfg,
        );
        let elapsed_ns = start.elapsed().as_nanos();
        let replay = result.recovered.is_some_and(|scalar| {
            curve.mul(&mut GroupOps::default(), generator, scalar) == target
        });
        println!("{}", json!({
            "policy": policy, "seed": args[1], "target": [x, y],
            "elapsed_ns": elapsed_ns, "result": result, "replay": replay,
        }));
    }
}
