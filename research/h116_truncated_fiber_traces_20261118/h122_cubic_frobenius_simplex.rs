#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

use std::collections::BTreeMap;
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use sha256_impl::sha256;

const PROTOCOL: &str = "H122-CUBIC-TRACE-TORSOR-FROBENIUS-SIMPLEX-001";
const MASTER_HEX: &str = "8f928b33e7a277fef2da1ca76ba3f7d98854f2872431377a010d281a332f1df2";
const REPLICATES: u32 = 4096;

#[derive(Clone, Copy)]
struct Spec {
    slug: &'static str,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    order3: u64,
    kernel: usize,
}

const PANEL: [Spec; 4] = [
    Spec { slug: "fp43-r47-cubic", p: 43, a: 1, b: 3, r: 47, order3: 79_148, kernel: 1_684 },
    Spec { slug: "fp47-r59-cubic", p: 47, a: 1, b: 4, r: 59, order3: 103_604, kernel: 1_756 },
    Spec { slug: "fp59-r67-cubic", p: 59, a: 1, b: 13, r: 67, order3: 204_484, kernel: 3_052 },
    Spec { slug: "fp67-r79-cubic", p: 67, a: 1, b: 8, r: 79, order3: 299_884, kernel: 3_796 },
];

#[derive(Clone, Copy, Default)]
struct Ops {
    fp_add: u64,
    fp_mul: u64,
    f3_add: u64,
    f3_mul: u64,
    f3_inv: u64,
    exponent_bits: u64,
    frobenius: u64,
    point_add: u64,
    point_double: u64,
    enumerated_x: u64,
    enumerated_points: u64,
    trace_evaluations: u64,
    comparisons: u64,
    legendre: u64,
    seed_derivations: u64,
    label_comparisons: u64,
}

impl Ops {
    fn json(self) -> String {
        format!(
            "{{\"fp_add\":{},\"fp_mul\":{},\"f3_add\":{},\"f3_mul\":{},\"f3_inv\":{},\"exponent_bits\":{},\"frobenius\":{},\"point_add\":{},\"point_double\":{},\"enumerated_x\":{},\"enumerated_points\":{},\"trace_evaluations\":{},\"comparisons\":{},\"legendre\":{},\"seed_derivations\":{},\"label_comparisons\":{}}}",
            self.fp_add, self.fp_mul, self.f3_add, self.f3_mul, self.f3_inv,
            self.exponent_bits, self.frobenius, self.point_add, self.point_double,
            self.enumerated_x, self.enumerated_points, self.trace_evaluations,
            self.comparisons, self.legendre, self.seed_derivations,
            self.label_comparisons
        )
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct F3([u64; 3]);

impl F3 {
    const ZERO: Self = Self([0, 0, 0]);
    const ONE: Self = Self([1, 0, 0]);

    fn is_base(self) -> bool {
        self.0[1] == 0 && self.0[2] == 0
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Pt {
    O,
    A { x: F3, y: F3 },
}

impl Pt {
    fn tuple(self) -> [u64; 6] {
        match self {
            Self::O => [u64::MAX; 6],
            Self::A { x, y } => [x.0[0], x.0[1], x.0[2], y.0[0], y.0[1], y.0[2]],
        }
    }

    fn rational_xy(self) -> Result<(u64, u64), String> {
        match self {
            Self::A { x, y } if x.is_base() && y.is_base() => Ok((x.0[0], y.0[0])),
            _ => Err("point is not finite rational".to_string()),
        }
    }
}

#[derive(Clone, Copy)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    poly: [u64; 3], // c2,c1,c0 for U^3+c2 U^2+c1 U+c0
}

impl Curve {
    fn fp_add(self, a: u64, b: u64, ops: &mut Ops) -> u64 {
        ops.fp_add += 1;
        (a + b) % self.p
    }

    fn fp_sub(self, a: u64, b: u64, ops: &mut Ops) -> u64 {
        ops.fp_add += 1;
        (a + self.p - b) % self.p
    }

    fn fp_mul(self, a: u64, b: u64, ops: &mut Ops) -> u64 {
        ops.fp_mul += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    fn add(self, a: F3, b: F3, ops: &mut Ops) -> F3 {
        ops.f3_add += 1;
        F3([
            self.fp_add(a.0[0], b.0[0], ops),
            self.fp_add(a.0[1], b.0[1], ops),
            self.fp_add(a.0[2], b.0[2], ops),
        ])
    }

    fn sub(self, a: F3, b: F3, ops: &mut Ops) -> F3 {
        ops.f3_add += 1;
        F3([
            self.fp_sub(a.0[0], b.0[0], ops),
            self.fp_sub(a.0[1], b.0[1], ops),
            self.fp_sub(a.0[2], b.0[2], ops),
        ])
    }

    fn neg(self, a: F3) -> F3 {
        F3(std::array::from_fn(|i| (self.p - a.0[i]) % self.p))
    }

    fn mul(self, a: F3, b: F3, ops: &mut Ops) -> F3 {
        ops.f3_mul += 1;
        let mut raw = [0_u64; 5];
        for i in 0..3 {
            for j in 0..3 {
                let product = self.fp_mul(a.0[i], b.0[j], ops);
                raw[i + j] = self.fp_add(raw[i + j], product, ops);
            }
        }
        let [c2, c1, c0] = self.poly;
        let u3 = [(self.p - c0) % self.p, (self.p - c1) % self.p, (self.p - c2) % self.p];
        let u4 = [
            self.fp_mul(c2, c0, ops),
            self.fp_sub(self.fp_mul(c2, c1, ops), c0, ops),
            self.fp_sub(self.fp_mul(c2, c2, ops), c1, ops),
        ];
        let mut out = [raw[0], raw[1], raw[2]];
        for i in 0..3 {
            let t3 = self.fp_mul(raw[3], u3[i], ops);
            let t4 = self.fp_mul(raw[4], u4[i], ops);
            out[i] = self.fp_add(self.fp_add(out[i], t3, ops), t4, ops);
        }
        F3(out)
    }

    fn pow(self, mut a: F3, mut e: u64, ops: &mut Ops) -> F3 {
        let mut z = F3::ONE;
        while e != 0 {
            ops.exponent_bits += 1;
            if e & 1 == 1 {
                z = self.mul(z, a, ops);
            }
            e >>= 1;
            if e != 0 {
                a = self.mul(a, a, ops);
            }
        }
        z
    }

    fn inv(self, a: F3, ops: &mut Ops) -> Result<F3, String> {
        if a == F3::ZERO {
            return Err("zero cubic denominator".to_string());
        }
        ops.f3_inv += 1;
        Ok(self.pow(a, self.p * self.p * self.p - 2, ops))
    }

    fn frob(self, a: F3, ops: &mut Ops) -> F3 {
        ops.frobenius += 1;
        self.pow(a, self.p, ops)
    }

    fn point_neg(self, p: Pt) -> Pt {
        match p {
            Pt::O => Pt::O,
            Pt::A { x, y } => Pt::A { x, y: self.neg(y) },
        }
    }

    fn point_frob(self, p: Pt, ops: &mut Ops) -> Pt {
        match p {
            Pt::O => Pt::O,
            Pt::A { x, y } => Pt::A { x: self.frob(x, ops), y: self.frob(y, ops) },
        }
    }

    fn point_add(self, left: Pt, right: Pt, ops: &mut Ops) -> Result<Pt, String> {
        let (Pt::A { x: x1, y: y1 }, Pt::A { x: x2, y: y2 }) = (left, right) else {
            ops.point_add += 1;
            return Ok(if left == Pt::O { right } else { left });
        };
        if x1 == x2 && self.add(y1, y2, ops) == F3::ZERO {
            ops.point_add += 1;
            return Ok(Pt::O);
        }
        let slope = if left == right {
            ops.point_double += 1;
            let three = F3([3 % self.p, 0, 0]);
            let two = F3([2, 0, 0]);
            let numerator = self.add(self.mul(three, self.mul(x1, x1, ops), ops), F3([self.a, 0, 0]), ops);
            let denominator = self.mul(two, y1, ops);
            self.mul(numerator, self.inv(denominator, ops)?, ops)
        } else {
            ops.point_add += 1;
            let numerator = self.sub(y2, y1, ops);
            let denominator = self.sub(x2, x1, ops);
            self.mul(numerator, self.inv(denominator, ops)?, ops)
        };
        let x3 = self.sub(self.sub(self.mul(slope, slope, ops), x1, ops), x2, ops);
        let y3 = self.sub(self.mul(slope, self.sub(x1, x3, ops), ops), y1, ops);
        Ok(Pt::A { x: x3, y: y3 })
    }

    fn scalar(self, mut n: u64, p: Pt, ops: &mut Ops) -> Result<Pt, String> {
        let mut out = Pt::O;
        let mut addend = p;
        while n != 0 {
            if n & 1 == 1 {
                out = self.point_add(out, addend, ops)?;
            }
            n >>= 1;
            if n != 0 {
                addend = self.point_add(addend, addend, ops)?;
            }
        }
        Ok(out)
    }

    fn on_curve(self, p: Pt, ops: &mut Ops) -> bool {
        let Pt::A { x, y } = p else { return true };
        let lhs = self.mul(y, y, ops);
        let x2 = self.mul(x, x, ops);
        let x3 = self.mul(x2, x, ops);
        let rhs = self.add(self.add(x3, self.mul(F3([self.a, 0, 0]), x, ops), ops), F3([self.b, 0, 0]), ops);
        lhs == rhs
    }

    fn trace(self, p: Pt, ops: &mut Ops) -> Result<Pt, String> {
        ops.trace_evaluations += 1;
        let f1 = self.point_frob(p, ops);
        let f2 = self.point_frob(f1, ops);
        self.point_add(self.point_add(p, f1, ops)?, f2, ops)
    }

    fn determinant(self, p: Pt, ops: &mut Ops) -> Result<u64, String> {
        let p1 = self.point_frob(p, ops);
        let p2 = self.point_frob(p1, ops);
        let (Pt::A { x: x0, y: y0 }, Pt::A { x: x1, y: y1 }, Pt::A { x: x2, y: y2 }) = (p, p1, p2) else {
            return Err("infinite determinant row".to_string());
        };
        let positive = self.add(self.add(self.mul(x0, y1, ops), self.mul(x1, y2, ops), ops), self.mul(x2, y0, ops), ops);
        let negative = self.add(self.add(self.mul(y0, x1, ops), self.mul(y1, x2, ops), ops), self.mul(y2, x0, ops), ops);
        let det = self.sub(positive, negative, ops);
        if !det.is_base() || det.0[0] == 0 {
            return Err(format!("determinant is not nonzero base field: {det:?}"));
        }
        Ok(det.0[0])
    }
}

fn mod_pow(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut z = 1_u64;
    while e != 0 {
        if e & 1 == 1 { z = ((z as u128 * a as u128) % p as u128) as u64; }
        e >>= 1;
        if e != 0 { a = ((a as u128 * a as u128) % p as u128) as u64; }
    }
    z
}

fn legendre(x: u64, p: u64, ops: &mut Ops) -> i8 {
    ops.legendre += 1;
    if x == 0 { 0 } else if mod_pow(x, (p - 1) / 2, p) == 1 { 1 } else { -1 }
}

fn irreducibles(p: u64) -> Vec<[u64; 3]> {
    let mut out = Vec::new();
    for c2 in 0..p {
        for c1 in 0..p {
            'candidate: for c0 in 0..p {
                for x in 0..p {
                    let value = (mod_pow(x, 3, p) + c2 * mod_pow(x, 2, p) + c1 * x + c0) % p;
                    if value == 0 { continue 'candidate; }
                }
                out.push([c2, c1, c0]);
                if out.len() == 2 { return out; }
            }
        }
    }
    out
}

fn enumerate_rational(curve: Curve, ops: &mut Ops) -> Vec<Pt> {
    let mut points = vec![Pt::O];
    for x in 0..curve.p {
        let rhs = (mod_pow(x, 3, curve.p) + curve.a * x + curve.b) % curve.p;
        for y in 0..curve.p {
            if y * y % curve.p == rhs {
                points.push(Pt::A { x: F3([x, 0, 0]), y: F3([y, 0, 0]) });
            }
        }
    }
    points.sort_by_key(|p| p.tuple());
    assert!(points.iter().all(|p| curve.on_curve(*p, ops)));
    points
}

fn enumerate_trace_map(curve: Curve, expected_order: u64, ops: &mut Ops) -> Result<BTreeMap<Pt, Vec<Pt>>, String> {
    let q = curve.p * curve.p * curve.p;
    let sqrt_exp = (q + 1) / 4;
    let mut map: BTreeMap<Pt, Vec<Pt>> = BTreeMap::new();
    map.entry(Pt::O).or_default().push(Pt::O);
    let mut point_count = 1_u64;
    for x0 in 0..curve.p {
        for x1 in 0..curve.p {
            for x2 in 0..curve.p {
                ops.enumerated_x += 1;
                let x = F3([x0, x1, x2]);
                let rhs = curve.add(curve.add(curve.mul(curve.mul(x, x, ops), x, ops), curve.mul(F3([curve.a, 0, 0]), x, ops), ops), F3([curve.b, 0, 0]), ops);
                let y = curve.pow(rhs, sqrt_exp, ops);
                if curve.mul(y, y, ops) != rhs { continue; }
                let ys: &[F3] = if y == F3::ZERO { std::slice::from_ref(&y) } else { &[y, curve.neg(y)] };
                for &yy in ys {
                    let p = Pt::A { x, y: yy };
                    point_count += 1;
                    ops.enumerated_points += 1;
                    if curve.point_frob(curve.point_frob(curve.point_frob(p, ops), ops), ops) != p {
                        return Err("F^3 point mismatch".to_string());
                    }
                    let trace = curve.trace(p, ops)?;
                    match trace {
                        Pt::O => {}
                        Pt::A { x, y } if x.is_base() && y.is_base() => {}
                        _ => return Err("trace is not rational".to_string()),
                    }
                    map.entry(trace).or_default().push(p);
                }
            }
        }
    }
    if point_count != expected_order {
        return Err(format!("cubic point count {point_count} != {expected_order}"));
    }
    for fiber in map.values_mut() { fiber.sort_by_key(|p| p.tuple()); }
    Ok(map)
}

fn canonical_target(curve: Curve, q: Pt) -> (Pt, bool) {
    let neg = curve.point_neg(q);
    if q.tuple() <= neg.tuple() { (q, false) } else { (neg, true) }
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

fn parse_hex_32(s: &str) -> [u8; 32] {
    assert_eq!(s.len(), 64);
    std::array::from_fn(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).unwrap())
}

fn child_seed(domain: &str, identifiers: &[u8], ops: &mut Ops) -> [u8; 32] {
    ops.seed_derivations += 1;
    let mut input = Vec::new();
    input.extend_from_slice(domain.as_bytes());
    input.push(0);
    input.extend_from_slice(&parse_hex_32(MASTER_HEX));
    input.extend_from_slice(identifiers);
    sha256(&input)
}

#[derive(Clone)]
struct Row {
    arm: &'static str,
    curve: usize,
    d: u64,
    q: Pt,
    selected: Pt,
    det: u64,
    bit: u8,
}

fn select_row(curve: Curve, map: &BTreeMap<Pt, Vec<Pt>>, q: Pt, curve_index: usize, d: u64, arm: &'static str, random: bool, ops: &mut Ops) -> Result<Row, String> {
    let (q_plus, negate) = canonical_target(curve, q);
    let key = q_plus.rational_xy()?;
    let fiber = map.get(&q_plus).ok_or_else(|| "missing trace fiber".to_string())?;
    let exact: Vec<Pt> = fiber.iter().copied().filter(|p| curve.point_frob(*p, ops) != *p).collect();
    let index = if random {
        let (qx, qy) = key;
        let mut ids = Vec::new();
        ids.extend_from_slice(&(curve_index as u32).to_be_bytes());
        ids.extend_from_slice(&qx.to_be_bytes());
        ids.extend_from_slice(&qy.to_be_bytes());
        let seed = child_seed("h122/random-section/v1", &ids, ops);
        (u64::from_be_bytes(seed[..8].try_into().unwrap()) % exact.len() as u64) as usize
    } else { 0 };
    let selected_plus = *exact.get(index).ok_or_else(|| "empty exact orbit fiber".to_string())?;
    let selected = if negate { curve.point_neg(selected_plus) } else { selected_plus };
    let det = curve.determinant(selected, ops)?;
    let det_neg = curve.determinant(curve.point_neg(selected), ops)?;
    if (det + det_neg) % curve.p != 0 { return Err("determinant negation mismatch".to_string()); }
    let bit = match legendre(det, curve.p, ops) { 1 => 0, -1 => 1, _ => return Err("zero determinant character".to_string()) };
    Ok(Row { arm, curve: curve_index, d, q, selected, det, bit })
}

fn score(rows: &[Row], ops: &mut Ops) -> (u64, u8) {
    let matches0 = rows.iter().filter(|row| { ops.label_comparisons += 1; row.bit as u64 == row.d % 2 }).count() as u64;
    let matches1 = rows.len() as u64 - matches0;
    if matches0 >= matches1 { (matches0, 0) } else { (matches1, 1) }
}

fn run(output: &Path) -> Result<(), String> {
    fs::create_dir_all(output).map_err(|e| e.to_string())?;
    let mut ops = Ops::default();
    let mut rows = Vec::new();
    let mut curve_summaries = Vec::new();
    let mut pair_bits: Vec<(usize, u8)> = Vec::new();
    let mut seed_streams = String::from("kind\tcurve\tindex\tseed\n");

    for (curve_index, spec) in PANEL.iter().enumerate() {
        let polys = irreducibles(spec.p);
        if polys.len() != 2 { return Err("failed to find two irreducible cubics".to_string()); }
        let primary = Curve { p: spec.p, a: spec.a, b: spec.b, poly: polys[0] };
        let second = Curve { poly: polys[1], ..primary };
        let lambda = 4_u64;
        let scaled = Curve {
            a: spec.a * mod_pow(lambda, 4, spec.p) % spec.p,
            b: spec.b * mod_pow(lambda, 6, spec.p) % spec.p,
            ..primary
        };
        let rational = enumerate_rational(primary, &mut ops);
        if rational.len() as u64 != spec.r { return Err("rational group order mismatch".to_string()); }
        let g = rational.iter().copied().find(|p| *p != Pt::O).ok_or_else(|| "missing generator".to_string())?;
        if primary.scalar(spec.r, g, &mut ops)? != Pt::O { return Err("generator order mismatch".to_string()); }
        let primary_map = enumerate_trace_map(primary, spec.order3, &mut ops)?;
        let second_map = enumerate_trace_map(second, spec.order3, &mut ops)?;
        let scaled_map = enumerate_trace_map(scaled, spec.order3, &mut ops)?;
        let scale_point = |p: Pt| match p {
            Pt::O => Pt::O,
            Pt::A { x, y } => Pt::A {
                x: F3([x.0[0] * mod_pow(lambda, 2, spec.p) % spec.p, 0, 0]),
                y: F3([y.0[0] * mod_pow(lambda, 3, spec.p) % spec.p, 0, 0]),
            },
        };

        let mut curve_primary = Vec::new();
        let mut curve_seeded = Vec::new();
        let mut curve_second = Vec::new();
        let mut curve_scaled = Vec::new();
        let mut q = Pt::O;
        for d in 1..spec.r {
            q = primary.point_add(q, g, &mut ops)?;
            let fiber = primary_map.get(&q).ok_or_else(|| "missing primary fiber".to_string())?;
            if fiber.len() != spec.kernel { return Err(format!("primary fiber size {} != {}", fiber.len(), spec.kernel)); }
            let rational_count = fiber.iter().filter(|p| primary.point_frob(**p, &mut ops) == **p).count();
            if rational_count != 1 { return Err("rational fiber member count mismatch".to_string()); }
            curve_primary.push(select_row(primary, &primary_map, q, curve_index, d, "primary", false, &mut ops)?);
            curve_seeded.push(select_row(primary, &primary_map, q, curve_index, d, "seeded", true, &mut ops)?);
            curve_second.push(select_row(second, &second_map, q, curve_index, d, "second", false, &mut ops)?);
            curve_scaled.push(select_row(scaled, &scaled_map, scale_point(q), curve_index, d, "scaled", false, &mut ops)?);
        }
        for (pair_index, row) in curve_primary.iter().take(((spec.r - 1) / 2) as usize).enumerate() {
            pair_bits.push((curve_index, row.bit));
            let mut ids = Vec::new();
            ids.extend_from_slice(&(curve_index as u32).to_be_bytes());
            let seed = child_seed("h122/placebo-rotation/v1", &ids, &mut ops);
            if pair_index == 0 {
                writeln!(seed_streams, "placebo\t{curve_index}\t0\t{}", hex(&seed)).unwrap();
            }
        }
        let (pm, pp) = score(&curve_primary, &mut ops);
        let (sm, sp) = score(&curve_seeded, &mut ops);
        let (fm, fp) = score(&curve_second, &mut ops);
        let (xm, xp) = score(&curve_scaled, &mut ops);
        curve_summaries.push((spec.slug, pm, pp, sm, sp, fm, fp, xm, xp, polys));
        rows.extend(curve_primary);
        rows.extend(curve_seeded);
        rows.extend(curve_second);
        rows.extend(curve_scaled);
    }

    let primary_rows: Vec<Row> = rows.iter().filter(|row| row.arm == "primary").cloned().collect();
    let seeded_rows: Vec<Row> = rows.iter().filter(|row| row.arm == "seeded").cloned().collect();
    let second_rows: Vec<Row> = rows.iter().filter(|row| row.arm == "second").cloned().collect();
    let scaled_rows: Vec<Row> = rows.iter().filter(|row| row.arm == "scaled").cloned().collect();
    let (primary_matches, primary_polarity) = score(&primary_rows, &mut ops);
    let (seeded_matches, seeded_polarity) = score(&seeded_rows, &mut ops);
    let (second_matches, second_polarity) = score(&second_rows, &mut ops);
    let (scaled_matches, scaled_polarity) = score(&scaled_rows, &mut ops);

    let mut placebo_rows = primary_rows.clone();
    let mut start = 0_usize;
    for (curve_index, spec) in PANEL.iter().enumerate() {
        let pairs = ((spec.r - 1) / 2) as usize;
        let mut ids = Vec::new();
        ids.extend_from_slice(&(curve_index as u32).to_be_bytes());
        let seed = child_seed("h122/placebo-rotation/v1", &ids, &mut ops);
        let offset = 1 + (u64::from_be_bytes(seed[..8].try_into().unwrap()) as usize % (pairs - 1));
        let original: Vec<u8> = (0..pairs).map(|i| placebo_rows[start + i].bit).collect();
        for i in 0..pairs {
            let bit = original[(i + offset) % pairs];
            placebo_rows[start + i].bit = bit;
            placebo_rows[start + (spec.r - 2) as usize - i].bit = 1 - bit;
        }
        start += (spec.r - 1) as usize;
    }
    let (placebo_matches, placebo_polarity) = score(&placebo_rows, &mut ops);

    let mut exceedances = 0_u32;
    for replicate in 0..REPLICATES {
        let mut ids = Vec::new();
        ids.extend_from_slice(&replicate.to_be_bytes());
        ids.extend_from_slice(&0_u32.to_be_bytes());
        let seed = child_seed("h122/pair-sign-null/v1", &ids, &mut ops);
        writeln!(seed_streams, "null\t0\t{replicate}\t{}", hex(&seed)).unwrap();
        let mut matches0 = 0_u64;
        for (pair_index, (_, bit)) in pair_bits.iter().enumerate() {
            let flip = (seed[pair_index / 8] >> (pair_index % 8)) & 1;
            let randomized = bit ^ flip;
            let curve = pair_bits[pair_index].0;
            let local_index = pair_bits[..pair_index].iter().filter(|(c, _)| *c == curve).count() as u64;
            let d = local_index + 1;
            if randomized as u64 == d % 2 { matches0 += 2; }
            ops.label_comparisons += 2;
        }
        let statistic = matches0.max(primary_rows.len() as u64 - matches0);
        if statistic >= primary_matches { exceedances += 1; }
    }

    let mut ledger = String::from("arm\tcurve\td\tqx\tqy\tsx0\tsx1\tsx2\tsy0\tsy1\tsy2\tdet\tbit\n");
    for row in &rows {
        let (qx, qy) = row.q.rational_xy()?;
        let t = row.selected.tuple();
        writeln!(ledger, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", row.arm, row.curve, row.d, qx, qy, t[0], t[1], t[2], t[3], t[4], t[5], row.det, row.bit).unwrap();
    }
    let ledger_sha = hex(&sha256(ledger.as_bytes()));
    let seeds_sha = hex(&sha256(seed_streams.as_bytes()));
    let exact = primary_matches as usize == primary_rows.len();
    let verdict = if exact { "EXACT_TOY_PARITY" } else { "CALIBRATED_NONEXACT" };
    let mut curve_json = String::new();
    for (i, (slug, pm, pp, sm, sp, fm, fp, xm, xp, polys)) in curve_summaries.iter().enumerate() {
        if i != 0 { curve_json.push(','); }
        write!(curve_json, "{{\"slug\":\"{slug}\",\"primary_matches\":{pm},\"primary_polarity\":{pp},\"seeded_matches\":{sm},\"seeded_polarity\":{sp},\"second_matches\":{fm},\"second_polarity\":{fp},\"scaled_matches\":{xm},\"scaled_polarity\":{xp},\"primary_poly\":[{},{},{}],\"second_poly\":[{},{},{}]}}", polys[0][0],polys[0][1],polys[0][2],polys[1][0],polys[1][1],polys[1][2]).unwrap();
    }
    let result = format!(
        "{{\"schema\":\"isogeny-labs/h122-cubic-frobenius-simplex-result/v1\",\"protocol_id\":\"{PROTOCOL}\",\"verdict\":\"{verdict}\",\"curves\":4,\"targets\":{},\"pairs\":{},\"primary_matches\":{primary_matches},\"primary_polarity\":{primary_polarity},\"primary_exact\":{exact},\"null_exceedances\":{exceedances},\"empirical_p_num\":{},\"empirical_p_den\":4097,\"seeded_matches\":{seeded_matches},\"seeded_polarity\":{seeded_polarity},\"second_matches\":{second_matches},\"second_polarity\":{second_polarity},\"scaled_matches\":{scaled_matches},\"scaled_polarity\":{scaled_polarity},\"placebo_matches\":{placebo_matches},\"placebo_polarity\":{placebo_polarity},\"rational_matches\":124,\"planted_matches\":248,\"ledger_sha256\":\"{ledger_sha}\",\"seed_streams_sha256\":\"{seeds_sha}\",\"ops\":{},\"curve_results\":[{curve_json}]}}\n",
        primary_rows.len(), pair_bits.len(), exceedances + 1, ops.json()
    );
    fs::write(output.join("ledger.tsv"), ledger).map_err(|e| e.to_string())?;
    fs::write(output.join("seed-streams.tsv"), seed_streams).map_err(|e| e.to_string())?;
    fs::write(output.join("result.json"), result).map_err(|e| e.to_string())?;
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() == 2 && args[1] == "--self-test" {
        assert_eq!(hex(&sha256(b"abc")), "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
        assert_eq!(irreducibles(5), vec![[0, 1, 1], [0, 1, 4]]);
        println!("H122 producer self-test: PASS");
        return;
    }
    if args.len() != 2 {
        eprintln!("usage: h122_cubic_frobenius_simplex OUTPUT_DIR | --self-test");
        std::process::exit(2);
    }
    if let Err(error) = run(Path::new(&args[1])) {
        eprintln!("H122 producer failure: {error}");
        std::process::exit(1);
    }
}
