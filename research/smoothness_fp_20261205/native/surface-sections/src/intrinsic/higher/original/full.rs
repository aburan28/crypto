//! Certificates for the first #7004 fixture. See smoothness_k3_full_20261211/REPORT.pdf.
use super::*;
use crate::intrinsic::gcd_degree;
use crate::{Curve, INF};
use std::collections::{HashMap, HashSet};

type Integral = ([u64; 5], [u64; 7]);
const ROOTS: [([u64; 3], [u64; 4]); 8] = [
    ([838, 759, 138], [144, 869, 146, 73]),
    ([357, 314, 838], [672, 927, 928, 484]),
    ([781, 76, 610], [610, 835, 575, 841]),
    ([13, 139, 38], [969, 737, 807, 544]),
    ([541, 295, 625], [558, 649, 438, 646]),
    ([254, 342, 688], [540, 590, 381, 919]),
    ([141, 574, 52], [47, 33, 143, 717]),
    ([353, 94, 257], [568, 340, 918, 736]),
];
// N, its conjugate, S, its conjugate, and the priority target's lift. All Z=1.
const SECTIONS: [Integral; 5] = [
    (
        [768, 158, 588, 567, 600],
        [529, 143, 728, 359, 682, 60, 684],
    ),
    (
        [823, 634, 254, 260, 714],
        [731, 930, 965, 327, 414, 691, 536],
    ),
    ([201, 386, 716, 716, 7], [359, 129, 833, 47, 351, 870, 195]),
    (
        [10, 669, 951, 351, 704],
        [843, 360, 669, 340, 585, 645, 132],
    ),
    ([0, 626, 924, 569, 976], [370, 969, 576, 29, 56, 26, 323]),
];
const AN: [i32; 8] = [-1, -2, -2, -2, -2, -2, -2, -2];
const AS: [i32; 8] = [-1, -1, -1, -1, -1, -1, -1, 1];
const ALPHA: [u64; 3] = [810, 439, 110];
const NEG_BETA: [u64; 3] = [0, 1009, 1];

fn value(f: Fp, section: &Integral, s: u64) -> Pt {
    Pt {
        inf: false,
        x: eval(f, &section.0, s),
        y: eval(f, &section.1, s),
    }
}

fn pullback(f: Fp, coeffs: &[u64]) -> Poly {
    let mut sum = vec![coeffs[0]];
    let mut power = vec![1];
    for &c in &coeffs[1..] {
        power = product(f, &power, &NEG_BETA);
        sum = add_terms(
            f,
            &[(1, product(f, &sum, &ALPHA)), (c as i64, power.clone())],
        );
    }
    sum
}

fn pairing(f: Fp, left: &Integral, right: &Integral) -> i32 {
    let difference = |a: &[u64], b: &[u64]| {
        a.iter()
            .zip(b)
            .map(|(&x, &y)| f.sub(x, y))
            .collect::<Vec<_>>()
    };
    let x = difference(&left.0, &right.0);
    let y = difference(&left.1, &right.1);
    let order = |v: &[u64]| v.iter().rev().take_while(|&&x| x == 0).count();
    let infinity = order(&x).min(order(&y));
    2 - (infinity + gcd_degree(f, x, y)) as i32
}

fn check_construction(base: &Short, model: &Short) {
    let f = model.f;
    let x = [543, 832, 101, 270, 330];
    let y = [565, 417, 940, 456, 402, 906, 246];
    // Linear Taylor polynomial of Y/X at the pole z=t+302.
    let root = f.neg(302);
    let derivative = |a: &[u64]| {
        let d: Vec<_> = a
            .iter()
            .enumerate()
            .skip(1)
            .map(|(i, &c)| f.mul(i as u64, c))
            .collect();
        eval(f, &d, root)
    };
    let inverse = f.inv(eval(f, &x, root));
    let c0 = f.mul(inverse, eval(f, &y, root));
    let c1 = f.mul(inverse, f.sub(derivative(&y), f.mul(c0, derivative(&x))));
    let slope_numerator = |z| f.sub(f.mul(977, f.pow(z, 2)), f.add(c0, f.mul(c1, z)));
    // The trace identity has degree <=12 and the cleared quartic degree <=8.
    for t in 0..13 {
        let z = f.add(t, 302);
        let u = slope_numerator(z);
        let (xx, yy) = (eval(f, &x, t), eval(f, &y, t));
        let fibre = base.fibre(t);
        let ax = f.mul(fibre.a, f.mul(xx, f.pow(z, 4)));
        assert_eq!(
            f.pow(yy, 2),
            f.add(f.pow(xx, 3), f.add(ax, f.mul(fibre.b, f.pow(z, 6))))
        );
        let d = f.mul(f.neg(319), f.mul(f.sub(t, 96), f.sub(t, 24)));
        let terms = [
            f.mul(6, f.mul(xx, f.pow(u, 2))),
            f.mul(8, f.mul(yy, u)),
            f.mul(3, f.pow(xx, 2)),
            f.mul(4, f.mul(fibre.a, f.pow(z, 4))),
        ];
        let disc = terms.into_iter().fold(f.pow(u, 4), |v, c| f.sub(v, c));
        assert_eq!(disc, f.mul(650, f.mul(f.pow(z, 6), d)));
    }
    let inherited = (
        pullback(f, &[987, 968, 114]).try_into().unwrap(),
        pullback(f, &[305, 231, 581, 290]).try_into().unwrap(),
    );
    for s in 0..25 {
        let h = eval(f, &ALPHA, s);
        let t = f.mul(eval(f, &NEG_BETA, s), f.inv(h));
        let z = f.add(t, 302);
        let scale = f.mul(h, f.inv(z));
        let slope = f.mul(scale, slope_numerator(z));
        let trace_x = f.mul(f.pow(scale, 2), eval(f, &x, t));
        let trace_y = f.mul(f.pow(scale, 3), eval(f, &y, t));
        let left = value(f, &SECTIONS[2], s);
        let right = value(f, &SECTIONS[3], s);
        assert_eq!(f.add(left.x, right.x), f.sub(f.pow(slope, 2), trace_x));
        for q in [left, right] {
            assert_eq!(f.add(q.y, trace_y), f.mul(slope, f.sub(q.x, trace_x)));
        }
        let fibre = model.fibre(s);
        let v = value(f, &inherited, s);
        assert_eq!(fibre.rhs(v.x), f.pow(v.y, 2));
        assert_eq!(fibre.add(v, fibre.neg(left)), value(f, &SECTIONS[4], s));
    }
}

fn geometry() -> (Curve, [Pt; 10]) {
    let line = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../smoothness_k3_20261206/fixtures.tsv"
    ))
    .lines()
    .next()
    .unwrap();
    let fixture = Fixture::parse(line);
    let cover = plant(&fixture);
    let pencil = Pencil::new(&fixture, &cover);
    let model = pencil.short();
    model.check_geometry();
    let f = model.f;
    assert_eq!((fixture.seed, f.p, cover.slope), (20261205, 1021, 3));
    assert_eq!(gcd_degree(f, ALPHA.to_vec(), NEG_BETA.to_vec()), 0);
    // Discriminant in s of beta(s) + t alpha(s), compared at three t.
    for t in 0..3 {
        let linear = f.add(12, f.mul(439, t));
        let leading = f.sub(f.mul(110, t), 1);
        let disc = f.sub(
            f.mul(linear, linear),
            f.mul(4, f.mul(leading, f.mul(810, t))),
        );
        assert_eq!(disc, f.mul(f.neg(319), f.mul(f.sub(t, 96), f.sub(t, 24))));
    }
    // Since the homogeneous pullback discriminant is squarefree of degree
    // 24, its degree-12 source has simple roots away from both branches.
    let base = Short {
        f,
        a: vec![280, 765, 958, 147, 634],
        b: vec![951, 46, 141, 990, 29, 418, 520],
    };
    assert_eq!(model.a, pullback(f, &base.a));
    assert_eq!(model.b, pullback(f, &base.b));
    check_construction(&base, &model);
    assert_ne!(base.discriminant()[12], 0);
    for t in [24, 96] {
        assert!(!base.fibre(t).is_singular());
    }
    let roots = ROOTS.map(|(x, y)| {
        (
            pullback(f, &x).try_into().unwrap(),
            pullback(f, &y).try_into().unwrap(),
        )
    });
    for pt in roots.iter().chain(SECTIONS.iter()) {
        // The residual degree is at most 12. A constant denominator also
        // certifies primitivity in the homogeneous chart at infinity.
        for s in 0..13 {
            let q = value(f, pt, s);
            assert_eq!(f.mul(q.y, q.y), model.fibre(s).rhs(q.x));
        }
    }
    let [n, np, s, sp, w] = SECTIONS;
    assert_eq!((w.0[0], w.1[0]), (0, 370));
    assert_eq!((s.0[0], s.1[0]), (201, 359));
    for (i, root) in roots.iter().enumerate() {
        for earlier in &roots[..i] {
            assert_eq!(pairing(f, root, earlier), 2);
        }
        assert_eq!(pairing(f, &n, root), AN[i]);
        assert_eq!(pairing(f, &s, root), AS[i]);
    }
    assert_eq!(
        [
            pairing(f, &n, &np),
            pairing(f, &s, &sp),
            pairing(f, &n, &s),
            pairing(f, &n, &sp),
            pairing(f, &np, &s),
            pairing(f, &np, &sp)
        ],
        [0, 0, 1, 0, 0, 1]
    );
    // Eight agreements suffice for height-four sections by the intersection
    // bound. The conjugate parameter is the other root of beta + t alpha.
    for u in 0..8 {
        let line_pt = Proj {
            x: 149 + u,
            y: 347 + 3 * u,
            z: 1,
        };
        assert_eq!(pencil.cubic(u).eval(&f, line_pt), 0);
        let fibre = model.fibre(u);
        assert!(!fibre.is_singular());
        assert_eq!(pencil.map(u, line_pt), Some(fibre.neg(value(f, &n, u))));
        let alpha = eval(f, &ALPHA, u);
        let t = f.mul(eval(f, &NEG_BETA, u), f.inv(alpha));
        let sum = f.mul(
            f.neg(f.add(12, f.mul(439, t))),
            f.inv(f.sub(f.mul(110, t), 1)),
        );
        let other = f.sub(sum, u);
        assert_ne!(other, u);
        let scale = f.mul(alpha, f.inv(eval(f, &ALPHA, other)));
        for (left, right) in [(&n, &np), (&s, &sp)] {
            let q = value(f, left, other);
            let r = value(f, right, u);
            assert_eq!(r.x, f.mul(q.x, f.pow(scale, 2)));
            assert_eq!(r.y, f.mul(q.y, f.pow(scale, 3)));
        }
    }
    let curve = model.fibre(0);
    assert_eq!(curve.count_points(), 1063);
    let generators = std::array::from_fn(|i| {
        value(
            f,
            if i < 8 {
                &roots[i]
            } else if i == 8 {
                &n
            } else {
                &s
            },
            0,
        )
    });
    (curve, generators)
}

type Label = [i32; 10];

fn height(v: &Label) -> i32 {
    let (r, s) = (v[8], v[9]);
    let k = &v[..8];
    let norm = k.iter().map(|x| x * x).sum::<i32>() + k.iter().sum::<i32>().pow(2);
    let cross = (0..8).map(|i| k[i] * (r * AN[i] + s * AS[i])).sum::<i32>();
    let numerator = 2 * norm + 6 * cross + 36 * (r * r + s * s) + 18 * r * s;
    assert_eq!(numerator % 9, 0);
    numerator / 9
}

fn extend(
    v: &mut Label,
    shift: &[i32; 8],
    residue: i32,
    i: usize,
    remaining: i32,
    total: i32,
    out: &mut Vec<Label>,
) {
    if i == 8 {
        if total * total <= remaining {
            out.push(*v);
        }
        return;
    }
    let bound = remaining.isqrt();
    let start = (2 * residue + shift[i] + bound).rem_euclid(6) - bound;
    for w in (start..=bound).step_by(6) {
        v[i] = (w - shift[i]) / 2;
        extend(v, shift, residue, i + 1, remaining - w * w, total + w, out);
    }
}

fn ball(expanded: bool, cap: i32) -> Vec<Label> {
    let mut out = Vec::new();
    for r in -2..=2 {
        for s in if expanded { -2..=2 } else { 0..=0 } {
            let floor = 2 * r * r + r * s + 2 * s * s;
            if floor > cap {
                continue;
            }
            let g: [i32; 8] = std::array::from_fn(|i| r * AN[i] + s * AS[i]);
            let sum = g.iter().sum::<i32>();
            assert_eq!(sum % 3, 0);
            let shift = g.map(|x| 3 * x - sum / 3);
            let mut v = [0; 10];
            v[8] = r;
            v[9] = s;
            for residue in 0..3 {
                extend(&mut v, &shift, residue, 0, 18 * (cap - floor), 0, &mut out);
            }
        }
    }
    assert!(out.iter().all(|v| height(v) <= cap));
    out
}

fn specialize_label(curve: Curve, points: &[Pt; 10], v: &Label) -> Pt {
    let mut q = INF;
    for i in 0..8 {
        q = curve.add(q, curve.mul(v[i] as i64, points[i]));
    }
    // 709*3 = 1 mod 1063.
    curve.add(
        curve.mul(709, q),
        curve.add(
            curve.mul(v[8] as i64, points[8]),
            curve.mul(v[9] as i64, points[9]),
        ),
    )
}

fn plus(a: &Label, b: &Label) -> Label {
    std::array::from_fn(|i| a[i] + b[i])
}

fn check_ball(curve: Curve, points: &[Pt; 10], expanded: bool) -> HashMap<Pt, i32> {
    let labels = ball(expanded, 8);
    let mut images: HashMap<Pt, i32> = HashMap::new();
    let mut counts = [0; 3];
    for v in &labels {
        let h = height(v);
        let q = specialize_label(curve, points, v);
        let best = images.entry(q).or_insert(h);
        *best = (*best).min(h);
        for (i, cap) in [4, 6, 8].iter().enumerate() {
            counts[i] += i32::from(h <= *cap);
        }
    }
    let coverage = [4, 6, 8].map(|cap| images.values().filter(|&&h| h <= cap).count());
    let mut atoms = ball(expanded, 4);
    atoms.retain(|v| *v != [0; 10]);
    let mut sums = HashSet::new();
    for (i, v) in atoms.iter().enumerate() {
        for w in &atoms[..=i] {
            let sum = plus(v, w);
            if height(&sum) <= 8 {
                sums.insert(sum);
            }
        }
    }
    assert_eq!(sums.len(), labels.len());
    assert_eq!(sums, labels.iter().copied().collect());
    // Group coincident labels in first-seen order to keep costs reproducible.
    let mut keys = Vec::new();
    let mut buckets: HashMap<Pt, Vec<Label>> = HashMap::new();
    let mut setup = 0;
    for v in &atoms {
        let q = specialize_label(curve, points, v);
        assert_ne!(q, INF);
        if !buckets.contains_key(&q) {
            keys.push(q);
        }
        buckets.entry(q).or_default().push(*v);
        // Count the same binary double-and-add schedule as Curve::mul.
        setup += 10;
        for k in v.iter().chain([709].iter()) {
            let n = k.unsigned_abs();
            setup += n.count_ones() + 32 - n.leading_zeros();
        }
    }
    let mut shifts = Vec::new();
    for q in &keys {
        for v in &buckets[q] {
            shifts.push((v, curve.neg(*q)));
        }
    }
    let (mut probes, mut pairs, mut direct) = (0, 0, 0);
    let mut minimum = |target: Pt| {
        if target.inf {
            return Some(0);
        }
        direct += 1;
        if buckets.contains_key(&target) {
            return Some(4);
        }
        let mut best = None;
        for (v, shift) in &shifts {
            probes += 1;
            if let Some(matches) = buckets.get(&curve.add(target, *shift)) {
                for w in matches {
                    pairs += 1;
                    match height(&plus(v, w)) {
                        6 => return Some(6),
                        8 => best = Some(8),
                        _ => {}
                    }
                }
            }
        }
        best
    };
    assert_eq!(minimum(INF), Some(0));
    for x in 0..curve.f.p {
        if let Some(y) = curve.f.sqrt(curve.rhs(x)) {
            assert_ne!(y, 0);
            for y in [y, curve.f.neg(y)] {
                let q = Pt { inf: false, x, y };
                assert_eq!(minimum(q), images.get(&q).copied());
            }
        }
    }
    let costs = [
        atoms.len(),
        keys.len(),
        setup as usize,
        direct,
        probes,
        pairs,
    ];
    println!("expanded={expanded} classes={counts:?} points={coverage:?} costs={costs:?}");
    assert_eq!(direct, 1062);
    if expanded {
        assert_eq!(counts, [309, 937, 5509]);
        assert_eq!(coverage, [287, 629, 1061]);
        assert_eq!(costs, [308, 286, 12260, 1062, 148154, 31364]);
        for y in [74, 947] {
            assert!(!images.contains_key(&Pt {
                inf: false,
                x: 173,
                y
            }));
        }
    } else {
        assert_eq!(counts, [273, 529, 3587]);
        assert_eq!(coverage, [257, 397, 1025]);
        assert_eq!(costs, [272, 256, 10854, 1062, 187553, 34377]);
    }
    images
}

#[test]
fn full_height_certificates() {
    let (curve, points) = geometry();
    let planted = check_ball(curve, &points, false);
    let full = check_ball(curve, &points, true);
    let priority = Pt {
        inf: false,
        x: 0,
        y: 370,
    };
    assert_eq!(planted[&priority], 8);
    assert_eq!(full[&priority], 4);
    assert!(!planted.contains_key(&points[9]));
    assert_eq!(full[&points[9]], 4);
    assert!(planted.iter().all(|(pt, h)| full[pt] <= *h));
}
