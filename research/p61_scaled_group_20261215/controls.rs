// Exhaustive affine coordinate checks in small prime fields. Replay here with
// rustc --edition=2021 -D warnings -C overflow-checks=yes controls.rs -o /tmp/controls
// /tmp/controls | cmp - controls.csv
use std::collections::{BTreeMap, BTreeSet};

type Root = (u64, u64);

fn roots(p: u64, a: u64, b: u64) -> BTreeSet<Root> {
    let mut points = BTreeSet::new();
    for x in 0..p {
        for y in 0..p {
            if y * y % p == (x * x * x + a * x + b) % p {
                points.insert((x, y));
            }
        }
    }
    points
}

fn inverse(p: u64, d: u64) -> u64 {
    (1..p).find(|v| d * v % p == 1).unwrap()
}

fn check(p: u64, a: u64, b: u64, expected_branches: usize) {
    assert!(p > 3 && p < 50 && (2..p).all(|d| p % d != 0));
    assert!(a < p && b < p && (4 * a * a * a + 27 * b * b) % p != 0);
    let base = roots(p, a, b);
    let branches = base.iter().filter(|&&(_, y)| y == 0).count();
    assert_eq!(branches, expected_branches);
    let mut letters = BTreeMap::new();
    let mut checked = 0;
    let mut fixed = 0;
    let mut rejected = 0;
    for u in 1..p {
        let square = u * u % p;
        let t = inverse(p, square);
        let cube = square * u % p;
        let other = p - u;
        assert_eq!(t, inverse(p, other * other % p));
        let scaled = roots(p, a * square * square % p, b * square * square * square % p);
        let image: BTreeSet<_> = base
            .iter()
            .map(|&(x, y)| (square * x % p, cube * y % p))
            .collect();
        assert_eq!(scaled, image);
        assert_eq!(scaled.len(), base.len());
        for (big_x, big_y) in scaled {
            let x = big_x * t % p;
            let y = big_y * inverse(p, cube) % p;
            assert!(base.contains(&(x, y)));
            assert_eq!((x * square % p, y * cube % p), (big_x, big_y));
            // With t fixed, the normalized root recovers the scaled
            // abscissa and normalized ordinate even across the two lifts.
            let letter = (big_x, y);
            if let Some(prior) = letters.insert((t, x, y), letter) {
                assert_eq!(prior, letter);
            }
            let opposite = big_y * inverse(p, other * other * other % p) % p;
            assert_eq!((opposite + y) % p, 0);
            assert_eq!(opposite == y, y == 0);
            fixed += usize::from(opposite == y);
            // Y / u^2 = u*y lands off the base cubic iff y != 0 and t != 1.
            let wrong = big_y * t % p;
            let off_curve = !base.contains(&(x, wrong));
            assert_eq!(off_curve, y != 0 && t != 1);
            rejected += usize::from(off_curve);
            checked += 1;
        }
    }
    assert_eq!(checked, (p as usize - 1) * base.len());
    assert_eq!(letters.len() * 2, checked);
    assert_eq!(fixed, (p as usize - 1) * branches);
    assert_eq!(rejected, (p as usize - 3) * (base.len() - branches));
    println!(
        "{p},{a},{b},{},{branches},{},{checked},{},{fixed},{rejected}",
        base.len(),
        p - 1,
        letters.len()
    );
}

fn main() {
    println!("p,a,b,base_affine,base_y_zero,scales,scaled_roots,distinct_t_letters,sign_fixed,wrong_exponent_off_curve");
    check(7, 1, 1, 0);
    check(13, 1, 1, 1);
    check(13, 6, 6, 3);
}
