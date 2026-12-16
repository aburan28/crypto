// Optimize a proved lower bound on M + charged positions, or M + keys.
// No costs in seconds. All divisions affecting ceilings are outward.
use std::fs;
const A: u128 = 153_056_304;
const D: u128 = 2_305_843_010_027_268_528;
const S: u128 = 1_000_000_000;
const P: u128 = (1 << 61) - 1;
fn ceil(x: u128, den: u128) -> u128 {
    (x + den - 1) / den
}
// Smallest minimizer in positive integers of m+c/m, subject to m>=lo.
// Forward differences have the sign of m(m+1)-c.
fn minimum(num: u128, den: u128, lo: u128) -> (u128, u128) {
    let m = (num / den).isqrt();
    let best = lo.max(if m * (m + 1) * den < num { m + 1 } else { m });
    assert!(best * (best + 1) * den >= num && (best == lo || best * (best - 1) * den <= num));
    (best, best + num / (best * den))
}
// Bound the fraction of positions where a key could cover four or more.
// 2 A N / D rounded up in units of 10^-12.
fn exceptional(n: u128) -> u128 {
    let q = ceil(2 * A * n * S * 1000, D);
    ceil(A * q.pow(3), 6 * 10u128.pow(27))
}
#[derive(Clone, Copy, Default)]
struct Record {
    cost: u128,
    n: u128,
    lambda: u128,
    k: usize,
    clipped: u128,
    eps: u128,
    budget: u128,
    threshold: u128,
    small: u128,
    large: u128,
    minimizing: u128,
}
fn cache(f: u128, sums: &[u128]) -> Record {
    let mut best = Record::default();
    for lambda in 190u128..=340 {
        let (net, k) = (1..lambda as usize)
            .map(|k| {
                let delta = ceil(lambda * S, 4 * (lambda - k as u128));
                (sums[k].saturating_sub(delta), k)
            })
            .max()
            .unwrap();
        for step in 10..=100 {
            let n = step * 100_000;
            let eps = exceptional(n);
            let budget = net.saturating_sub((lambda + 1) * eps);
            if budget == 0 {
                continue;
            }
            let threshold = ceil(lambda * D, n * f * A);
            let small = 1 + budget * n / (3 * lambda * S);
            let (minimizing, large) = minimum(budget * D, 3 * f * A * S, threshold);
            let cost = small.min(large);
            if cost > best.cost {
                best = Record {
                    cost,
                    n,
                    lambda,
                    k,
                    clipped: sums[k],
                    eps,
                    budget,
                    threshold,
                    small,
                    large,
                    minimizing,
                };
            }
        }
    }
    best
}
// w_k is a uniform upper bound on P[Bin(N,q)>=k] obtained from
// falling factorial moments and Nq <= f A C^2/(4D).
fn cap_probability(cdf: &[u128], f: u128, c: u128) -> (u128, u128) {
    let mean = ceil(f * A * c * c * S, 4 * D);
    let mut weight = S * S;
    let mut prob = 0;
    for k in 1..cdf.len() {
        weight = ceil(weight * mean, S * k as u128).min(S * S);
        prob += (cdf[k] - cdf[k - 1]) * weight;
    }
    (mean, ceil(prob, S * S))
}
fn main() {
    let contents = fs::read_to_string("chain.csv").unwrap();
    let mut sum = vec![0u128];
    let mut cdf = vec![0];
    let mut survival = S * S;
    let mut total = 0;
    for (i, l) in contents.lines().skip(1).enumerate() {
        let row: Vec<u128> = l.split(',').map(|x| x.parse().unwrap()).collect();
        assert_eq!(row[0], i as u128 + 1);
        total += survival;
        sum.push(total / S);
        assert!(S * S - row[2] <= survival);
        survival = S * S - row[2];
        cdf.push(row[2]);
    }
    assert_eq!(sum.len(), 488);
    assert_eq!(survival, 0);
    let mu = sum[487];
    let cube = 1_321_122u128;
    assert!(cube.pow(3) <= P && (cube + 1).pow(3) > P);
    println!("f,mean_tokens_floor_e9,table_min,draw_cold_floor,cap,lambda,k,clipped_e9,exception_e9,budget_e9,cutoff,small_floor,large_min,large_floor,cache_floor,max_mean_e9,cap_cdf_upper_e18");
    for f in [1, 2, 4, 8, 16] {
        let (m, draws) = minimum(D * mu, f * A * S, 1);
        let rec = cache(f, &sum);
        let (mean, prob) = cap_probability(&cdf, f, cube);
        // Beyond q=1 the table alone suffices.
        assert!(D / (A * f) > draws.max(rec.cost));
        println!(
            "{f},{mu},{m},{draws},{},{},{},{},{},{},{},{},{},{},{},{mean},{prob}",
            rec.n,
            rec.lambda,
            rec.k,
            rec.clipped,
            rec.eps,
            rec.budget,
            rec.threshold,
            rec.small,
            rec.minimizing,
            rec.large,
            rec.cost
        );
    }
}
