//! Independent counts for four smooth odd-degree examples from PR #8447.
//! The optional comparison uses the original module copied beside this file.

struct Case {
    name: char,
    p: usize,
    nonsquare: usize,
    f: [usize; 6],                   // constant coefficient first
    expected: (usize, usize, usize), // N1, N2, |J|
}

const CASES: [Case; 4] = [
    Case {
        name: 'A',
        p: 5,
        nonsquare: 2,
        f: [1, 1, 0, 0, 0, 1],
        expected: (6, 46, 36),
    },
    Case {
        name: 'B',
        p: 7,
        nonsquare: 3,
        f: [1, 0, 1, 0, 0, 1],
        expected: (11, 61, 84),
    },
    Case {
        name: 'C',
        p: 7,
        nonsquare: 3,
        f: [1, 2, 0, 1, 0, 1],
        expected: (7, 43, 39),
    },
    Case {
        name: 'D',
        p: 11,
        nonsquare: 2,
        f: [1, 1, 0, 0, 1, 1],
        expected: (18, 138, 220),
    },
];

// Use pairs a + b*t, t^2 = nonsquare. Restrict b to zero in the prime field.
fn points(c: &Case, extension: bool) -> usize {
    let p = c.p;
    let width = if extension { p } else { 1 };
    let elements = (0..p).flat_map(|a| (0..width).map(move |b| (a, b)));
    let mul = |(a, b): (usize, usize), (u, v): (usize, usize)| {
        ((a * u + c.nonsquare * b * v) % p, (a * v + b * u) % p)
    };
    let mut roots = vec![0; p * p];
    for y in elements.clone() {
        let (a, b) = mul(y, y);
        roots[a + p * b] += 1;
    }
    let mut total = 1; // unique point at infinity
    for x in elements {
        let (a, b) = c.f.iter().rev().fold((0, 0), |z, &coeff| {
            let (a, b) = mul(z, x);
            ((a + coeff) % p, b)
        });
        total += roots[a + p * b];
    }
    total
}

#[test]
fn symmetric_square_counts() {
    for c in CASES {
        assert!(!(0..c.p).any(|x| x * x % c.p == c.nonsquare));
        let n1 = points(&c, false);
        let n2 = points(&c, true);
        let pairs = n1 * n1 + n2;
        assert_eq!(pairs % 2, 0);
        assert_eq!((n1, n2, pairs / 2 - c.p), c.expected, "curve {}", c.name);
    }
}

// A polynomial over F_p is represented here by reduced coefficients.
// Ignore high-degree zeros without dropping internal zeros.
fn coefficients(a: &[u64]) -> &[u64] {
    let len = a.iter().rposition(|&x| x != 0).map_or(0, |i| i + 1);
    &a[..len]
}

#[test]
fn equality_is_independent_of_padding() {
    assert_eq!(coefficients(&[1, 0]), coefficients(&[1]));
    assert_eq!(coefficients(&[0, 0]), coefficients(&[0]));
    assert_ne!(coefficients(&[0, 1]), coefficients(&[1]));
    assert_ne!(coefficients(&[1, 0, 1]), coefficients(&[1, 1]));
}

#[cfg(pinned)]
#[allow(dead_code)]
mod subject;

#[cfg(pinned)]
#[test]
fn pinned_representations_and_theta_counts() {
    use std::collections::BTreeMap;
    for c in CASES {
        let curve = subject::Genus2::new(c.p as u64, c.f.map(|x| x as u64).to_vec());
        assert!(curve.is_squarefree());
        let elements = curve.enumerate_jacobian();
        assert_eq!(elements.len(), c.expected.2);
        assert_eq!(
            elements.iter().filter(|d| curve.is_theta(d)).count(),
            c.expected.0
        );

        let mut changed = 0;
        let mut distribution = BTreeMap::new();
        for d in &elements {
            let sum = curve.add(d, &curve.identity());
            if &sum != d {
                changed += 1;
            }
            assert_eq!(coefficients(&d.0), coefficients(&sum.0));
            assert_eq!(coefficients(&d.1), coefficients(&sum.1));

            if curve.is_theta(d) {
                continue;
            }
            let (order, hits) = curve.order_and_theta_hits(d, elements.len());
            if order as usize * 2 >= elements.len() {
                *distribution.entry((order, hits.len())).or_insert(0usize) += 1;
            }
        }
        // Counts of inputs outside theta, indexed by (order, nonidentity hits).
        let expected = match c.name {
            'A' => BTreeMap::new(),
            'B' => BTreeMap::from([((42, 4), 12), ((84, 10), 22)]),
            'C' => BTreeMap::from([((39, 6), 18)]),
            'D' => BTreeMap::from([((110, 6), 38), ((110, 7), 38), ((110, 8), 36)]),
            _ => unreachable!(),
        };
        assert_eq!(distribution, expected, "curve {}", c.name);
        // Snapshot observation only. A canonical enumerator would have zero here.
        let raw = match c.name {
            'A' => 10,
            'B' => 19,
            'C' => 8,
            'D' => 12,
            _ => unreachable!(),
        };
        assert_eq!(changed, raw, "curve {}", c.name);
        println!(
            "{}: raw identity mismatches = {changed}, histogram = {distribution:?}",
            c.name
        );
    }
}
