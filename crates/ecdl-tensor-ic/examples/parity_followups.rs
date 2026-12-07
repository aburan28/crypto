//! Bounded regression for three order-free parity collection changes.
use ecdl_tensor_ic::curve::{Curve, Point, INFINITY};
use ecdl_tensor_ic::field::{add_mod, inv_mod, is_prime, mul_mod, sub_mod};
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::collections::HashMap;

const XOR_WITNESS: u8 = 1;
const THREE_GENERATORS: u8 = 2;
const ONLINE: u8 = 4;
const BATCH_COMPLEMENTS: u8 = 8;

type Base = [Vec<Point>; 4];

fn label(point: Point) -> u64 {
    2 * point.x + (point.y & 1)
}

fn bases(curve: &Curve, all: &[Point], rng: &mut StdRng) -> Base {
    let sigma = (2 * curve.p..).find(|&x| is_prime(x)).unwrap();
    let n = u128::from(curve.order - 1);
    let threshold = (1..sigma)
        .find(|&t| 2 * n.pow(3) * u128::from(t).pow(4) >= u128::from(sigma).pow(4))
        .unwrap();
    std::array::from_fn(|_| {
        let a = rng.gen_range(1..sigma);
        let b = rng.gen_range(0..sigma);
        let mut slot: Vec<_> = all
            .iter()
            .copied()
            .filter(|p| !p.inf && (a * label(*p) + b) % sigma < threshold)
            .collect();
        slot.sort_unstable_by_key(|&p| label(p));
        slot
    })
}

#[derive(Default)]
struct Bucket {
    words: Vec<u64>,
    xor: u64,
}

struct Pairs {
    width: usize,
    left: Vec<(u64, Point)>,
    right: HashMap<Point, Bucket>,
}

// One scratch buffer per solver round. Reuse its storage across trial residuals.
#[derive(Default)]
struct Complements {
    points: Vec<Point>,
    slopes: Vec<PendingSlope>,
}

struct PendingSlope {
    index: usize,
    x: u64,
    numerator: u64,
    denominator: u64,
    prefix: u64,
}

impl Complements {
    fn prepare(&mut self, c: &Curve, residual: Point, left: &[(u64, Point)]) -> usize {
        self.points.clear();
        self.slopes.clear();
        let p = c.p;
        let mut product = 1;
        for (index, &(_, point)) in left.iter().enumerate() {
            let negative = c.neg(point);
            if residual.inf || negative.inf {
                self.points.push(c.add(residual, negative));
                continue;
            }
            let (numerator, denominator) = if negative.x == residual.x {
                if point.y == residual.y {
                    self.points.push(INFINITY);
                    continue;
                }
                (
                    add_mod(
                        mul_mod(3, mul_mod(residual.x, residual.x, p), p),
                        c.a % p,
                        p,
                    ),
                    add_mod(residual.y, residual.y, p),
                )
            } else {
                (
                    sub_mod(negative.y, residual.y, p),
                    sub_mod(negative.x, residual.x, p),
                )
            };
            self.slopes.push(PendingSlope {
                index,
                x: negative.x,
                numerator,
                denominator,
                prefix: product,
            });
            product = mul_mod(product, denominator, p);
            self.points.push(INFINITY);
        }
        if self.slopes.is_empty() {
            return 0;
        }
        let mut inverse = inv_mod(product, p);
        for slope in self.slopes.iter().rev() {
            let reciprocal = mul_mod(inverse, slope.prefix, p);
            inverse = mul_mod(inverse, slope.denominator, p);
            let lambda = mul_mod(slope.numerator, reciprocal, p);
            let x = sub_mod(
                sub_mod(mul_mod(lambda, lambda, p), residual.x, p),
                slope.x,
                p,
            );
            let y = sub_mod(mul_mod(lambda, sub_mod(residual.x, x, p), p), residual.y, p);
            self.points[slope.index] = Point { x, y, inf: false };
        }
        1
    }
}

impl Pairs {
    fn new(c: &Curve, base: &Base) -> Self {
        let width = c.field_bits() + 1;
        assert!(4 * width < 64);
        let mut left = Vec::new();
        let mut right: HashMap<_, Bucket> = HashMap::new();
        let word = |p, q| (label(p) << width) | label(q);
        for &p in &base[0] {
            for &q in &base[1] {
                left.push((word(p, q), c.add(p, q)));
            }
        }
        for &p in &base[2] {
            for &q in &base[3] {
                let bucket = right.entry(c.add(p, q)).or_default();
                let key = word(p, q);
                bucket.words.push(key);
                bucket.xor ^= key;
            }
        }
        Self { width, left, right }
    }

    fn query(
        &self,
        c: &Curve,
        residual: Point,
        prefix: u64,
        len: usize,
        complements: Option<&[Point]>,
    ) -> (usize, u64) {
        let half = 2 * self.width;
        let left_len = len.min(half);
        let right_len = len - left_len;
        let right_prefix = prefix & ((1 << right_len) - 1);
        let mut count = 0;
        let mut xor = 0;
        let left_prefix = prefix >> right_len;
        let low = left_prefix << (half - left_len);
        let high = (left_prefix + 1) << (half - left_len);
        let first = self.left.partition_point(|&(word, _)| word < low);
        let end = self.left.partition_point(|&(word, _)| word < high);
        for (offset, &(word, point)) in self.left[first..end].iter().enumerate() {
            let complement = complements.map_or_else(
                || c.add(residual, c.neg(point)),
                |points| points[first + offset],
            );
            let Some(bucket) = self.right.get(&complement) else {
                continue;
            };
            if right_len == 0 {
                count += bucket.words.len();
                xor ^= bucket.xor;
                if bucket.words.len() % 2 == 1 {
                    xor ^= word << half;
                }
            } else {
                let low = right_prefix << (half - right_len);
                let high = (right_prefix + 1) << (half - right_len);
                count += bucket.words.partition_point(|&x| x < high)
                    - bucket.words.partition_point(|&x| x < low);
            }
        }
        (count, xor)
    }

    fn verify_word(
        &self,
        c: &Curve,
        base: &Base,
        residual: Point,
        word: u64,
    ) -> Option<[usize; 4]> {
        let mut ids = [0; 4];
        let mut sum = INFINITY;
        for i in 0..4 {
            let code = (word >> ((3 - i) * self.width)) & ((1 << self.width) - 1);
            ids[i] = base[i].binary_search_by_key(&code, |&p| label(p)).ok()?;
            sum = c.add(sum, base[i][ids[i]]);
        }
        (sum == residual).then_some(ids)
    }
}

fn bezout(mut a: i64, mut b: i64) -> (i64, i64, i64) {
    let (mut s, mut t, mut u, mut v) = (1, 0, 0, 1);
    while b != 0 {
        let q = a / b;
        (a, b) = (b, a - q * b);
        (s, u) = (u, s - q * u);
        (t, v) = (v, t - q * v);
    }
    (a, s, t)
}

struct Echelon {
    modulus: i64,
    pivots: Vec<Option<Vec<i64>>>,
}

impl Echelon {
    fn new(modulus: u64, columns: usize) -> Self {
        assert!(modulus <= 1_000_000);
        Self {
            modulus: modulus as i64,
            pivots: vec![None; columns],
        }
    }

    /// The last two entries carry the original u and v coefficients.
    fn insert(&mut self, mut row: Vec<i64>) -> Option<(i64, i64)> {
        for (col, pivot) in self.pivots.iter_mut().enumerate() {
            let b = row[col];
            if b == 0 {
                continue;
            }
            let Some(pivot) = pivot else {
                *pivot = Some(row);
                return None;
            };
            let a = pivot[col];
            let (g, s, t) = bezout(a, b);
            let (u, v) = (-b / g, a / g);
            assert_eq!(s * v - t * u, 1);
            for (x, y) in pivot[col..].iter_mut().zip(&mut row[col..]) {
                let (old_x, old_y) = (*x, *y);
                *x = (s * old_x + t * old_y).rem_euclid(self.modulus);
                *y = (u * old_x + v * old_y).rem_euclid(self.modulus);
            }
        }
        Some((row[row.len() - 2], row[row.len() - 1]))
    }
}

#[derive(Default, Debug, PartialEq, Eq)]
struct Counts {
    rounds: usize,
    attempts: usize,
    queries: usize,
    accepted: usize,
    xor_fallbacks: usize,
    nonunit: usize,
}

fn resolve(c: &Curve, target: Point, dependency: (i64, i64), counts: &mut Counts) -> Option<u64> {
    let modulus = c.order as i64;
    let (u, v) = dependency;
    let (gcd, inverse, _) = bezout(v, modulus);
    if gcd != 1 {
        counts.nonunit += 1;
        return None;
    }
    let result = (-u * inverse).rem_euclid(modulus) as u64;
    assert_eq!(c.mul(result, c.g), target);
    Some(result)
}

fn solve(c: &Curve, target: Point, seed: u64, mode: u8, counts: &mut Counts) -> Option<u64> {
    let mut points = c.points();
    points.push(INFINITY);
    assert_eq!(points.len(), c.order as usize);
    let generators = if mode & THREE_GENERATORS != 0 {
        3
    } else {
        4 * (64 - (c.order - 1).leading_zeros() as usize)
    };
    let scalar = |rng: &mut StdRng| rng.gen_range(0..c.order);
    for round in 0..24 {
        counts.rounds += 1;
        let round_seed = seed + 1031 * round;
        let base = bases(c, &points, &mut StdRng::seed_from_u64(round_seed));
        let mut aux_rng = StdRng::seed_from_u64(round_seed + 49157);
        let mut rng = StdRng::seed_from_u64(round_seed + 26681);
        let aux: Vec<_> = (0..generators)
            .map(|_| points[scalar(&mut aux_rng) as usize])
            .collect();
        let mut columns = generators;
        let offsets: [usize; 4] = std::array::from_fn(|slot| {
            let old = columns;
            columns += base[slot].len();
            old
        });
        let mut echelon = Echelon::new(c.order, columns);
        let mut pending = Vec::new();
        let pairs = Pairs::new(c, &base);
        let mut workspace = Complements::default();
        for _ in 0..12 * (columns + 1) {
            counts.attempts += 1;
            let u = scalar(&mut rng);
            let v = scalar(&mut rng);
            let mut residual = c.add(c.mul(u, c.g), c.mul(v, target));
            let mut row = vec![0; columns + 2];
            for (entry, &point) in row.iter_mut().zip(&aux) {
                let z = scalar(&mut rng);
                *entry = z as i64;
                residual = c.add(residual, c.mul(z, point));
            }
            let complements = (mode & BATCH_COMPLEMENTS != 0).then(|| {
                workspace.prepare(c, residual, &pairs.left);
                workspace.points.as_slice()
            });
            counts.queries += 1;
            let (count, xor) = pairs.query(c, residual, 0, 0, complements);
            if count % 2 == 0 {
                continue;
            }
            let mut witness = None;
            if mode & XOR_WITNESS != 0 {
                witness = pairs.verify_word(c, &base, residual, xor);
                counts.xor_fallbacks += usize::from(witness.is_none());
            }
            let ids = witness.unwrap_or_else(|| {
                let mut prefix = 0;
                for len in 1..=4 * pairs.width {
                    prefix <<= 1;
                    counts.queries += 1;
                    let (count, _) = pairs.query(c, residual, prefix, len, complements);
                    if count & 1 == 0 {
                        prefix |= 1;
                    }
                }
                pairs
                    .verify_word(c, &base, residual, prefix)
                    .expect("odd-prefix witness")
            });
            for i in 0..4 {
                row[offsets[i] + ids[i]] = c.order as i64 - 1;
            }
            row[columns] = u as i64;
            row[columns + 1] = v as i64;
            counts.accepted += 1;
            if mode & ONLINE != 0 {
                if let Some(dep) = echelon.insert(row) {
                    if let Some(answer) = resolve(c, target, dep, counts) {
                        return Some(answer);
                    }
                }
            } else {
                pending.push(row);
                if pending.len() <= columns {
                    continue;
                }
                for row in pending.drain(..) {
                    if let Some(dep) = echelon.insert(row) {
                        if let Some(answer) = resolve(c, target, dep, counts) {
                            return Some(answer);
                        }
                    }
                }
                break;
            }
        }
    }
    None
}

fn main() {
    run_controls();
}

fn run_controls() {
    let fixtures = [
        (17, 1, 8, 25, 5, 3, 2),
        (101, 59, 6, 107, 107, 78, 4),
        (211, 166, 158, 227, 227, 155, 121),
    ];
    let combined = XOR_WITNESS | THREE_GENERATORS | ONLINE;
    let mut combined_counts = None;
    for mode in [
        0,
        XOR_WITNESS,
        THREE_GENERATORS,
        ONLINE,
        combined,
        combined | BATCH_COMPLEMENTS,
    ] {
        let mut counts = Counts::default();
        let mut verified = 0;
        for (p, a, b, n, r, x, y) in fixtures {
            let c = Curve {
                p,
                a,
                b,
                order: n,
                g: Point { x, y, inf: false },
            };
            assert!(c.on_curve(c.g) && c.mul(r, c.g) == INFINITY);
            let mut secrets = vec![1, 2, r / 2, r - 1];
            secrets.dedup();
            for (i, d) in secrets.into_iter().enumerate() {
                let got = solve(
                    &c,
                    c.mul(d, c.g),
                    20261204 + p * 100 + i as u64,
                    mode,
                    &mut counts,
                )
                .expect("within the public fixture cap");
                assert_eq!(got % r, d);
                verified += 1;
            }
        }
        assert_eq!(verified, 11);
        println!("mode={mode} verified={verified} {counts:?}");
        if mode == combined {
            combined_counts = Some(counts);
        } else if mode == combined | BATCH_COMPLEMENTS {
            assert_eq!(combined_counts, Some(counts));
        }
    }
}

#[test]
fn public_prime_field_recovery() {
    run_controls();
}

#[test]
fn composite_no_unit_pivot() {
    let mut a = Echelon::new(6, 1);
    assert!(a.insert(vec![2, 0, 1]).is_none());
    let dep = a.insert(vec![3, 1, 0]).unwrap();
    // The combination comes from a determinant-one row operation.
    assert_eq!((2 * dep.1 + 3 * dep.0) % 6, 0);
    assert_ne!(dep, (0, 0));
}

#[test]
fn parity_and_xor_match_direct_enumeration() {
    let c = Curve {
        p: 17,
        a: 1,
        b: 8,
        order: 25,
        g: Point {
            x: 3,
            y: 2,
            inf: false,
        },
    };
    let mut residuals = c.points();
    residuals.push(INFINITY);
    for seed in 0..32 {
        let base = bases(&c, &residuals, &mut StdRng::seed_from_u64(seed));
        let pairs = Pairs::new(&c, &base);
        let mut direct = HashMap::<Point, (usize, u64)>::new();
        for &a in &base[0] {
            for &b in &base[1] {
                for &d in &base[2] {
                    for &e in &base[3] {
                        let points = [a, b, d, e];
                        let sum = points.iter().fold(INFINITY, |sum, &p| c.add(sum, p));
                        let word = points
                            .iter()
                            .fold(0, |word, &p| (word << pairs.width) | label(p));
                        let (count, xor) = direct.entry(sum).or_default();
                        *count += 1;
                        *xor ^= word;
                    }
                }
            }
        }
        let mut workspace = Complements::default();
        for &residual in &residuals {
            let expected = direct.get(&residual).copied().unwrap_or_default();
            workspace.prepare(&c, residual, &pairs.left);
            let cached = Some(workspace.points.as_slice());
            assert_eq!(pairs.query(&c, residual, 0, 0, None), expected);
            assert_eq!(pairs.query(&c, residual, 0, 0, cached), expected);
            let bits = 4 * pairs.width;
            for len in 1..=bits {
                let prefix = expected.1 >> (bits - len);
                for prefix in [prefix, prefix ^ 1] {
                    assert_eq!(
                        pairs.query(&c, residual, prefix, len, cached),
                        pairs.query(&c, residual, prefix, len, None)
                    );
                }
            }
            if expected.0 == 1 {
                assert!(pairs.verify_word(&c, &base, residual, expected.1).is_some());
            }
        }
    }
}

#[test]
fn composite_streaming_can_miss_earliest_usable_prefix() {
    let rows = [[5, 1, 1, 0, 2, 0], [0, 5, 0, 0, 0, 1], [0, 0, 5, 0, 3, 0]];
    let mut a = Echelon::new(25, 4);
    for row in rows {
        assert!(a.insert(row.to_vec()).is_none());
    }
    let actual: [i64; 6] =
        std::array::from_fn(|j| (5 * rows[0][j] + 4 * rows[1][j] + 4 * rows[2][j]) % 25);
    assert_eq!(actual, [0, 0, 0, 0, 22, 4]);
    assert_eq!(bezout(actual[5], 25).0, 1);
}

#[test]
fn batched_complements_match_scalar_group_law() {
    // The curve has rational 2-torsion. The Cartesian check also exercises
    // infinity, repeated input, inverses, and nontrivial tangent additions.
    let c = Curve {
        p: 17,
        a: 1,
        b: 0,
        ..Curve::default()
    };
    let mut points = c.points();
    points.push(INFINITY);
    assert!(points.iter().any(|p| !p.inf && p.y == 0));
    let mut left: Vec<_> = points.iter().copied().map(|p| (0, p)).collect();
    left.extend(left.clone());
    let mut complements = Complements::default();
    for &residual in &points {
        let inversions = complements.prepare(&c, residual, &left);
        assert_eq!(inversions, usize::from(!residual.inf));
        let expected: Vec<_> = left
            .iter()
            .map(|&(_, p)| c.add(residual, c.neg(p)))
            .collect();
        assert_eq!(complements.points, expected);
    }
    assert_eq!(complements.prepare(&c, points[0], &[]), 0);
    assert!(complements.points.is_empty());
    assert_eq!(
        complements.prepare(&c, points[0], &[(0, INFINITY), (1, points[0])]),
        0
    );
    assert_eq!(complements.points, [points[0], INFINITY]);
}
