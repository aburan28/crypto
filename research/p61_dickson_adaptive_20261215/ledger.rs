// Finite Bellman inequalities, solved over all possible rank jumps.
// Outward rounding at every step. No point or group computations.
use std::fs;
use std::io::{BufWriter, Write};
const B: usize = 486;
const S: u128 = 1_000_000_000_000_000;
const A: u128 = 153_056_304;
const D: u128 = 2_305_843_010_027_268_528;
const C: u128 = 1_321_122;
fn ceil(x: u128, y: u128) -> u128 {
    (x + y - 1) / y
}
fn input(path: &str, key: &str) -> u128 {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .find_map(|line| {
            let (k, v) = line.split_once(',')?;
            (k == key).then(|| v.split(',').next().unwrap().parse().unwrap())
        })
        .unwrap()
}
// pi/4 = atan(1/2) + atan(1/3), with the two alternating sums
// enclosed by the partial sums after 28 and 29 terms.
fn pi() -> (u128, u128) {
    let (mut lo, mut hi) = (0, 0);
    for x in [2u128, 3] {
        for i in 0..=28 {
            let j = 2 * i + 1;
            let den = x.pow(j) * u128::from(j);
            if i % 2 == 0 {
                if i != 28 {
                    lo += S / den;
                }
                hi += ceil(S, den);
            } else {
                lo -= ceil(S, den);
                hi -= S / den;
            }
        }
    }
    assert!(4 * hi - 4 * lo < 256);
    (4 * lo, 4 * hi)
}
fn ball(d: usize) -> u128 {
    let x = d as u128;
    (2 * x + 1) * (2 * x * x + 2 * x + 3) / 3
}
fn main() {
    let p = (1u128 << 61) - 1;
    assert!(C.pow(3) <= p && p < (C + 1).pow(3));
    assert_eq!(A, input("bounds.csv", "three_sum_size"));
    assert_eq!(D, input("ledger.csv", "domain"));
    let mut lo = [S; B + 1];
    let mut hi = [S; B + 1];
    let mut jumps = BufWriter::new(fs::File::create("jumps.csv").unwrap());
    writeln!(jumps, "rank,cap_count,jumps,lower_e15,upper_e15").unwrap();
    for d in (0..B).rev() {
        let a = if d == 0 { 0 } else { A.min(ball(d)) };
        let (mut l, mut h) = (u128::MAX, u128::MAX);
        for k in 1..=B - d {
            let step = k as u128;
            let den = A + (step - 1) * a;
            let term = step * A * S;
            l = l.min((term + (A - a) * lo[d + k]) / den);
            h = h.min(ceil(term + (A - a) * hi[d + k], den));
        }
        lo[d] = l;
        hi[d] = h;
        assert!(h >= l && h - l <= (B - d) as u128 && l >= S);
        let sequential = ceil((A - a) * hi[d + 1], A) + S;
        assert!(l <= sequential && h <= sequential && sequential - l <= (B - d) as u128);
        writeln!(jumps, "{d},{a},{},{l},{h}", B - d).unwrap();
    }
    jumps.flush().unwrap();
    let mean = lo[0] / 1_000_000;
    assert_eq!(mean, hi[0] / 1_000_000);
    assert_eq!(mean, input("prior.csv", "span"));
    let (left, right) = pi();
    println!("f,mean_e9,random_floor,fixed_floor,cap_upper_e12");
    for f in [1, 2, 4, 8, 16] {
        let low = D * lo[0] / (A * f * 1_000_000_000);
        let high = ceil(D * hi[0], A * f * 1_000_000_000);
        let adaptive = (low * left / (S * 1_000_000)).isqrt();
        let fixed = (4 * low / 1_000_000).isqrt();
        let c = C * C * 1_000_000_000_000_000_000;
        let upper = ceil(c, 4 * low);
        assert_eq!(adaptive, (high * right / (S * 1_000_000)).isqrt());
        assert_eq!(fixed, (4 * high / 1_000_000).isqrt());
        assert_eq!(upper, ceil(c, 4 * high));
        println!(
            "{f},{mean},{adaptive},{fixed},{}",
            upper.min(1_000_000_000_000)
        );
    }
}
