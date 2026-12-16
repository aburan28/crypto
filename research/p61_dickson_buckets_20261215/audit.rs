// Second pass. Work backwards from fallback cost, without an initial
// common denominator. Check both result tables and the older endpoint counts.
type N = u128;
const S: N = 1_000_000;
fn parse(s: &str) -> Vec<N> {
    s.split(',').map(|v| v.parse().unwrap()).collect()
}
fn rows(path: &str) -> Vec<Vec<N>> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(parse)
        .collect()
}
fn main() {
    let table = rows("search.csv");
    let env = rows("envelope.csv");
    assert_eq!(table.len(), 256);
    assert_eq!(env.len(), 106);
    let mut winner = 0;
    for (mask, line) in table.iter().enumerate() {
        assert_eq!(line[0], mask as N);
        let mut hi = (0, 1, 0);
        for k in 1..=106u128 {
            let (mut n, mut d, mut p) = (1190, 1, 1);
            for (i, m) in [105, 63, 35, 21, 15, 9, 5, 3].into_iter().enumerate() {
                if mask & (128 >> i) == 0 {
                    continue;
                }
                let z = m.min(k - 1);
                n = 8 * (m - 1) * m * d + z * n;
                d *= m;
                p *= z;
            }
            if k == 1 {
                n = 0;
                p = 0;
            }
            n += 7 * d;
            if mask == 234 {
                let t = &env[k as usize - 1];
                assert_eq!(t[0], k);
                assert_eq!(t[1] * d, t[2] * n);
                assert_eq!(t[3], (S * n).div_ceil(k * d));
                assert_eq!(t[4], (S * p).div_ceil(d));
            }
            if n * hi.1 > hi.0 * k * d {
                hi = (n, k * d, k);
            }
            if k == 106 {
                assert_eq!(line[5] * d, n);
            }
        }
        assert_eq!(line[1], hi.2);
        assert_eq!(line[2] * hi.1, line[3] * hi.0);
        assert_eq!(line[4], (S * hi.0).div_ceil(hi.1));
        if line[2] * table[winner][3] < line[3] * table[winner][2] {
            winner = mask;
        }
    }
    assert_eq!(winner, 234);
    let old = std::fs::read_to_string("../p61_dickson_moments_20261215/toy.csv").unwrap();
    let new = std::fs::read_to_string("toy.csv").unwrap();
    assert_eq!(new.lines().count(), 9);
    assert_eq!(old.lines().count(), 9);
    let mut total = [0u128; 15];
    for (a, b) in old.lines().zip(new.lines()).skip(1) {
        let (name, rest) = a.split_once(',').unwrap();
        let (label, tail) = b.split_once(',').unwrap();
        assert_eq!(name, label);
        let (x, y) = (parse(rest), parse(tail));
        assert_eq!(x[0], y[0]);
        assert_eq!(x[2], y[1]);
        assert_eq!(y[2], y[6..=12].iter().sum());
        assert_eq!(y[13], y[2] - y[6]);
        assert_eq!(
            y[5],
            y[2] * 8 * (1 + 5 + 15 + 35 + 63 + 105 + 15 + 29 + 43 + 99 + 113)
        );
        assert!(y[14] <= 3 * 119 * y[13]);
        for (a, b) in total.iter_mut().zip(y) {
            *a += b;
        }
    }
    println!("quantity,value");
    for (key, v) in [
        "orders",
        "hits",
        "passed",
        "nets",
        "nonzero_sweep_losses",
        "cells",
        "at_one",
        "at_5",
        "at_15",
        "at_35",
        "at_63",
        "at_105",
        "stalled",
        "forced",
        "mask_calls",
    ]
    .into_iter()
    .zip(total)
    {
        println!("{key},{v}");
    }
    println!("nonzero_sweep_cases,{}", total[1] * 630);
    let d = 2_305_843_010_027_268_528u128;
    let v = 162_661_510_119_210_228u128;
    let l = table[winner][4];
    let cost = S * d + l * v;
    let cap = table[winner][5];
    println!(
        "materialized_input_bits_per_draw_up_e6,{}",
        (9720 * cost).div_ceil(d)
    );
    for (key, h) in [
        ("base", 390_292_604),
        ("statistical", 3_000_000_000_001u128),
    ] {
        let x = 487 * (d * 631 + h * 624 * cap);
        println!("{key}_input_bits_up,{}", (9720 * x).div_ceil(h * 624));
        println!("{key}_calls_up,{}", x.div_ceil(h * 624));
    }
}
