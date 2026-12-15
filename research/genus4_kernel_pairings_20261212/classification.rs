//! All possible images of two module generators, then an independent
//! image-size test and comparison with the closed parameter formula.
use crate::module::*;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Default, PartialEq, Eq)]
struct Counts {
    all: usize,
    symmetric: usize,
    skew: usize,
    alternating: usize,
}
pub fn properties(m: &[[u8; 5]; 5]) -> [bool; 3] {
    let mut sym = true;
    let mut skew = true;
    for i in 0..5 {
        for j in 0..5 {
            sym &= m[i][j] == m[j][i];
            skew &= (m[i][j] + m[j][i]).is_multiple_of(4);
        }
    }
    [sym, skew, skew && (0..5).all(|i| m[i][i] == 0)]
}
pub fn run() {
    let mut counts = BTreeMap::<usize, Counts>::new();
    let mut accepted = BTreeSet::new();
    let mut parameterized = BTreeSet::new();
    let mut tested = 0;
    for v in 0..=255u8 {
        for a in 0..2 {
            for b in 0..2 {
                assert!(parameterized.insert(parameter(v, a, b)));
            }
        }
        for w in (0..=255u8).filter(|&x| order(x) <= 2) {
            tested += 1;
            let map = Map::candidate(v, w);
            if !map.valid() {
                continue;
            }
            assert!(accepted.insert(map));
            let images: [u8; 256] = std::array::from_fn(|i| map.apply(i as u8));
            let size = images.iter().copied().collect::<BTreeSet<_>>().len();
            let [sym, skew, alt] = properties(&map.matrix());
            let row = counts.entry(size).or_default();
            row.all += 1;
            row.symmetric += usize::from(sym);
            row.skew += usize::from(skew);
            row.alternating += usize::from(alt);
            // Closed tests derived by substituting the five columns.
            let [p, q, r, s, t] = digits(v);
            let [alpha, _, _, beta, _] = digits(w);
            let common = alpha == 2 * s;
            assert_eq!(sym, common && r == 2 * ((p + t) % 2));
            assert_eq!(skew, common && p % 2 == 0 && r == 2 * ((q + t) % 2));
            assert_eq!(alt, skew && p == 0 && beta == 0);
            assert_eq!(size == 256, r % 2 == 1);
            if r % 2 == 1 {
                assert!(!sym && !skew && !alt);
            }
            let image = |x: u8| images[usize::from(x)];
            let mut diagonal_zero = true;
            for x in 0..=255u8 {
                assert_eq!(image(source(x)), target(image(x)));
                diagonal_zero &= pairing(x, image(x)) == 0;
                for b in BASIS {
                    assert_eq!(image(add(x, b)), add(image(x), image(b)))
                }
            }
            assert_eq!(diagonal_zero, alt);
        }
    }
    assert_eq!(tested, 8192);
    assert_eq!(accepted, parameterized);
    assert_eq!(accepted.len(), 1024);
    assert_eq!(counts[&256].all, 512);
    println!(
        "pairs={tested} equivariant={} perfect={}",
        accepted.len(),
        counts[&256].all
    );
    println!("image all symmetric skew alternating");
    let mut totals = [0; 3];
    for (k, c) in counts {
        totals[0] += c.symmetric;
        totals[1] += c.skew;
        totals[2] += c.alternating;
        println!("{k} {} {} {} {}", c.all, c.symmetric, c.skew, c.alternating);
    }
    assert_eq!(totals, [128, 64, 16]);
    println!(
        "symmetric={} skew={} alternating={} (overlapping tests)",
        totals[0], totals[1], totals[2]
    );
    let m = Map(BASIS.map(phi));
    assert!(accepted.contains(&m));
    println!("phi={:02x?} inverse={:02x?}", m.0, BASIS.map(inverse));
    for row in m.matrix() {
        println!("{row:?}")
    }
    for x in 0..=255u8 {
        assert_eq!(inverse(phi(x)), x);
        assert_eq!(phi(inverse(x)), x);
        assert_eq!(m.apply(x), phi(x));
        for y in 0..=255u8 {
            assert_eq!(phi(add(x, y)), add(phi(x), phi(y)));
            assert_eq!(
                pairing(source(x), phi(source(y))),
                (3 * pairing(x, phi(y))) % 4
            );
        }
    }
}
