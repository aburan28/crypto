//! Derive the six grid counts without executing either solver or instrumenter.
//! For interpolation, check the reported updates against the row geometry.
use std::{collections::BTreeSet, env, fs};

#[allow(dead_code)]
mod generator;

fn grid(p: u64, width: u64) -> [u64; 6] {
    let (_, _, poly) = generator::fixture(p, width as usize);
    let terms = poly.len() as u64;
    let mut slices = BTreeSet::new();
    for (&[a, b, c], &value) in &poly {
        assert!(a < 5 && b < 5 && c < 5 && value != 0);
        assert_eq!(poly.get(&[b, a, c]), Some(&value));
        assert_eq!(poly.get(&[a, c, b]), Some(&value));
        slices.insert((a, b));
    }
    assert!(terms >= 100);

    // After each contraction one dimension of length five becomes width.
    // The baseline advances the power even after the last exponent.
    let outputs = 25 * width + 5 * width.pow(2) + width.pow(3);
    let products = 5 * outputs;
    let powers = 15 * width;
    let reductions = if 5 * u128::from(p - 1).pow(2) <= u128::from(u64::MAX) {
        outputs
    } else {
        products
    };

    // The symmetric path forms one xy per populated (a,b) slice per
    // index pair. Each triple then needs four Horner iterations.
    let pairs = width * (width + 1) / 2;
    let triples = pairs * (width + 2) / 3;
    let mul = 4 * width + pairs * (slices.len() as u64 + terms) + 4 * triples;
    let add = terms + pairs * terms + 4 * triples;
    [
        powers + products,
        terms + products,
        terms + powers + reductions,
        mul,
        add,
        mul + add,
    ]
}

fn main() {
    let csv = fs::read_to_string(env::args_os().nth(1).expect("count.csv path")).unwrap();
    let mut lines = csv.lines().skip(1);
    for p in [65_519u64, 4_294_967_291] {
        for w in [64u64, 128, 160] {
            let row: Vec<u64> = lines
                .next()
                .expect("missing count row")
                .split(',')
                .map(|v| v.parse().unwrap())
                .collect();
            assert_eq!(row.len(), 16);
            assert_eq!(row[..3], [p, w, w.pow(3)]);
            assert_eq!(row[5..11], grid(p, w), "grid p={p} width={w}");

            let (n, leads) = (row[3], row[4]);
            assert!((1..=600).contains(&n));
            let norm: u64 = (1..=n).map(|remaining| remaining + leads).sum();
            let (base, scaled, skips) = (row[11], row[12], row[13]);
            assert_eq!(base, (n - 1) * norm);
            // Each omitted row would have updated between L+1 and L+n cells.
            let saved = base.checked_sub(scaled).expect("extra cell updates");
            assert!((skips * (leads + 1)..=skips * (leads + n)).contains(&saved));
            assert_eq!(row[14], 2 * norm + 4 * base);
            assert_eq!(row[15], 2 * norm + 4 * scaled);
            let before: u64 = row[5..8].iter().sum();
            let after: u64 = row[8..11].iter().sum();
            println!(
                "p={p} width={w} grid {before} -> {after}, interpolation {} -> {}",
                row[14], row[15]
            );
        }
    }
    assert!(lines.next().is_none(), "extra count row");
}
