//! Deterministic equivalence and boundary checks. Run via check.sh.
use crypto_lib::cryptanalysis::f4_fp::{normalise, Ordering, Poly};
pub use crypto_lib::{cryptanalysis, gcd};
mod certificate;
mod fiber;
#[allow(dead_code, clippy::all)]
#[path = "../summation_split_scaling_20261208/generator.rs"]
mod generator;
#[allow(dead_code, clippy::all)]
#[path = "../../src/cryptanalysis/f4_fp/split_domain_scaled/mod.rs"]
mod reference;
type Point = [u64; 3];

fn compare(points: &[Point], input: &Poly, domains: &[Vec<u64>], p: u64) -> Vec<Poly> {
    let expected = reference::basis_with_limits(input, domains, p, reference::Limits::scaled());
    let got = fiber::basis(points, p).unwrap();
    assert!(certificate::check(points, &got, p));
    fiber::schedule::check(points, p, &got);
    if points.len() > 600 {
        assert_eq!(expected, Err("too many points for interpolation"));
    } else {
        assert_eq!(
            expected,
            Ok((got.clone(), points.len())),
            "p={p}, points={}",
            points.len()
        );
    }
    got
}

fn exhaustive() {
    let d = vec![vec![0, 1], vec![0, 1, 2], vec![0, 1]];
    let mut nodes = Vec::new();
    let mut indicators = Vec::new();
    // Tensor products of elementary Lagrange polynomials for 0,1 and 0,1,2.
    let bit = [[1u64, 4], [0, 1]];
    let trit = [[1u64, 1, 3], [0, 2, 4], [0, 2, 3]];
    for (x, xrow) in bit.iter().enumerate() {
        for (y, yrow) in trit.iter().enumerate() {
            for (z, zrow) in bit.iter().enumerate() {
                nodes.push([x as u64, y as u64, z as u64]);
                let mut poly = Vec::new();
                for (i, &a) in xrow.iter().enumerate() {
                    for (j, &b) in yrow.iter().enumerate() {
                        for (k, &c) in zrow.iter().enumerate() {
                            let v = a * b * c % 5;
                            if v != 0 {
                                poly.push((vec![i as u32, j as u32, k as u32], v));
                            }
                        }
                    }
                }
                indicators.push(poly);
            }
        }
    }
    for mask in 0..1usize << nodes.len() {
        let mut points = Vec::new();
        let mut input = Vec::new();
        for (i, pt) in nodes.iter().enumerate() {
            if mask & (1 << i) == 0 {
                input.extend(indicators[i].clone());
            } else {
                points.push(*pt);
            }
        }
        compare(&points, &input, &d, 5);
    }
    println!("All 4096 subsets of the 2 x 3 x 2 box over F5 matched.");
}

// Independent tensor contraction. Accumulate unreduced products in u128,
// unlike the reference grid, and keep only the roots.
fn s4(p: u64, domain: Vec<u64>, target: u64, dense: bool) {
    let poly = generator::polynomial(target, p);
    let input: Poly = poly.iter().map(|(e, c)| (e.to_vec(), *c)).collect();
    let m = u128::from(p);
    let powers: Vec<_> = domain
        .iter()
        .map(|&x| {
            let mut row = [1u128; 5];
            for j in 1..5 {
                row[j] = row[j - 1] * u128::from(x) % m;
            }
            row
        })
        .collect();
    let mut points = Vec::new();
    for (y, &b) in domain.iter().enumerate() {
        for (z, &c) in domain.iter().enumerate() {
            let mut coeff = [0u128; 5];
            for (&[i, j, k], &v) in &poly {
                coeff[i as usize] += u128::from(v) * powers[y][j as usize] * powers[z][k as usize];
            }
            // Each sum has at most 25 products of three 32-bit factors.
            for v in &mut coeff {
                *v %= m;
            }
            let start = points.len();
            for &a in &domain {
                let sum = coeff
                    .iter()
                    .rev()
                    .fold(0u128, |s, &t| (s * u128::from(a) + t) % m);
                if sum == 0 {
                    points.push([a, b, c]);
                }
            }
            assert!(points.len() - start <= 4);
        }
    }
    let w = domain.len();
    if dense {
        assert!(points.len() >= w * w - w);
    }
    let count = points.len();
    let status = if count > 600 {
        "certificate, reference refused"
    } else {
        "certificate and full match"
    };
    let domains = vec![domain; 3];
    let result = compare(&points, &input, &domains, p);
    points.reverse();
    assert_eq!(fiber::basis(&points, p).unwrap(), result);
    assert!(result.len() <= 4 * (w + 1) + 1);
    println!(
        "S4 p={p} w={w} t={target} roots={count} basis={} {status}",
        result.len()
    );
}

fn main() {
    // A short fiber must subtract x times the coefficient learned on
    // the long one. The relation x*y - 2*y is a reduced basis element.
    let ragged = [[0, 0, 0], [1, 0, 0], [2, 1, 0]];
    let got = fiber::basis(&ragged, 5).unwrap();
    assert!(
        got.contains(&vec![
            (vec![2, 0, 0], 1),
            (vec![1, 0, 0], 4),
            (vec![0, 1, 0], 3)
        ]),
        "ragged correction"
    );
    assert!(
        got.contains(&vec![(vec![1, 1, 0], 1), (vec![0, 1, 0], 3)]),
        "ragged correction"
    );
    assert!(fiber::basis(&[[0, 0, 0]; 2], 5).is_err());
    assert!(fiber::basis(&[[0, 0, 0]], 9).is_err());
    assert!(fiber::basis(&[[1, 7, 2]], 7).is_err());
    assert!(fiber::basis(&[[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0], [4, 0, 0]], 5).is_err());
    assert!(fiber::basis(&[], 1u64 << 32).is_err());
    assert!(certificate::check(&ragged, &got, 5));
    let mut bad = got.clone();
    let g = bad.iter_mut().find(|g| g[0].0 == [2, 0, 0]).unwrap();
    g[2].1 = 2;
    assert!(!certificate::check(&ragged, &bad, 5));
    assert!(!certificate::check(&ragged, &got[1..], 5));
    exhaustive();
    // Select the larger Frobenius sign class for the dense family.
    for p in [5u64, 7, 11, 13, 17, 19, 23, 29, 37] {
        let (positive, negative): (Vec<_>, Vec<_>) =
            (0..p).partition(|&x| (0..p).any(|y| y * y % p == (x * x * x + x + 1) % p));
        let domain = if positive.len() >= negative.len() {
            positive
        } else {
            negative
        };
        let t = domain[0];
        s4(p, domain, t, true);
    }
    for p in [65519u64, 4294967291] {
        for w in [11, 32, 64, 96, 128, 160] {
            let (t, domain, _) = generator::fixture(p, w);
            s4(p, domain, t, false);
        }
    }
    println!("Batched recursion matched every nonempty case, term for term.");
    println!("All certificates passed. Reversing S4 input preserved the full output.");
}
