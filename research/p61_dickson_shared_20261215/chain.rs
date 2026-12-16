// Stochastic lower bounds on the rank and on the first possible dependence.
// No coordinates, no group operations and no simulated observations.
use std::fs;
const A: u128 = 153_056_304;
const D: u128 = 2_305_843_010_027_268_528;
const B: usize = 243;
const K: usize = 2 * B + 1;
const S: u128 = 1_000_000_000_000_000_000;

fn ceil(x: u128, den: u128) -> u128 {
    (x + den - 1) / den
}
fn ball(d: usize, h: usize) -> u128 {
    let d = d as u128;
    match h {
        2 => 1 + 2 * d + 2 * d * d,
        3 => (4 * d * d * d + 6 * d * d + 8 * d + 3) / 3,
        _ => unreachable!(),
    }
}
fn input(path: &str, key: &str) -> u128 {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter_map(|s| s.split_once(','))
        .find(|(k, _)| *k == key)
        .unwrap()
        .1
        .parse()
        .unwrap()
}
fn main() {
    assert_eq!(A, input("bounds.csv", "three_sum_size"));
    assert_eq!(D, input("ledger.csv", "domain"));
    let b = 2 * B as u128;
    assert_eq!(A, (4 * b * b * b + 8 * b) / 3);
    // Verify ball polynomials against a signed composition count.
    for j in 0..=4 * B {
        let mut choose = 1;
        let mut total = [1, 1];
        for i in 1..=j.min(3) {
            choose = choose * (j + 1 - i) as u128 / i as u128;
            total[0] += choose * [0, 4, 4, 0][i];
            total[1] += choose * [0, 6, 12, 8][i];
        }
        assert_eq!([ball(j, 2), ball(j, 3)], total);
    }
    let mut mass = vec![0u128; B + 1];
    mass[0] = S;
    let mut span = 0;
    let mut split = 0;
    println!("tokens,span_upper_e18,split_upper_e18,loss_upper_e18");
    for d in 0..K {
        let a = if d == 0 { 0 } else { ball(d, 3).min(A) };
        let mut loss = S * ball(d, 2);
        for (j, &x) in mass.iter().enumerate().take(d + 1) {
            loss += x * ball(2 * (d - j), 3);
        }
        let loss = ceil(loss, A);
        let hazard = |u| u + ceil((S - u) * a, A);
        let next = if d + 1 == K {
            S
        } else {
            (split + loss).min(hazard(split))
        };
        span = hazard(span);
        assert!(split <= next && next <= span && span <= S);
        split = next;
        println!("{},{span},{split},{loss}", d + 1);
        for j in (0..=B).rev() {
            let stay = mass[j] * ball(B + j, 3).min(A);
            let rise = if j == 0 {
                0
            } else {
                mass[j - 1] * A.saturating_sub(ball(B + j - 1, 3))
            };
            mass[j] = ceil(stay + rise, A);
        }
        assert!((S..=S + ((d + 1) * (B + 1)) as u128).contains(&mass.iter().sum()));
    }
    assert_eq!((span, split), (S, S));
}
