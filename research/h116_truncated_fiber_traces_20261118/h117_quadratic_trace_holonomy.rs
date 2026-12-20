#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

use std::collections::BTreeSet;
use std::fs;
use std::path::Path;

const PROTOCOL: &str = "H117-QUADRATIC-TRACE-FIBER-RELATIVE-HOLONOMY-OOS-001";
const COHORT_SHA256: &str = "29e2fd5596ce3ed8e93933161e05b92229cd3065a892bc8ee59d6265f6fa2d99";
const OOS_SHA256: &str = "bf89357661d122371585a008cede2c521063d238292ff5c6defd1f33d526134d";
const SEEDS_SHA256: &str = "24826ad6f07879bac8621ff5de4e1ea9c581625a2859afaa2eedc178ca524e55";
const MASTER_HEX: &str = "f70d7ce976f99423c7a7326bfad13b10e5d91bd110fff187c06d621ab28beac6";
const SHUFFLES: u32 = 4096;

#[derive(Clone, Copy)]
struct Spec {
    slug: &'static str,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    trace: i64,
}

const PANEL: [Spec; 4] = [
    Spec { slug: "fp211-r197-oos", p: 211, a: 2, b: 24, r: 197, trace: 15 },
    Spec { slug: "fp241-r257-oos", p: 241, a: 2, b: 4, r: 257, trace: -15 },
    Spec { slug: "fp431-r397-oos", p: 431, a: 1, b: 225, r: 397, trace: 35 },
    Spec { slug: "fp587-r547-oos", p: 587, a: 1, b: 342, r: 547, trace: 41 },
];

#[derive(Clone, Copy, Default)]
struct Ops {
    fp_add: u64,
    fp_mul: u64,
    fp_inv: u64,
    fp2_add: u64,
    fp2_mul: u64,
    fp2_inv: u64,
    point_add: u64,
    point_double: u64,
    scalar_bits: u64,
    enumerated_pairs: u64,
    comparisons: u64,
    legendre: u64,
}

impl Ops {
    fn plus(&mut self, other: Self) {
        self.fp_add += other.fp_add;
        self.fp_mul += other.fp_mul;
        self.fp_inv += other.fp_inv;
        self.fp2_add += other.fp2_add;
        self.fp2_mul += other.fp2_mul;
        self.fp2_inv += other.fp2_inv;
        self.point_add += other.point_add;
        self.point_double += other.point_double;
        self.scalar_bits += other.scalar_bits;
        self.enumerated_pairs += other.enumerated_pairs;
        self.comparisons += other.comparisons;
        self.legendre += other.legendre;
    }

    fn json(self) -> String {
        format!(
            "{{\"fp_add\":{},\"fp_mul\":{},\"fp_inv\":{},\"fp2_add\":{},\"fp2_mul\":{},\"fp2_inv\":{},\"point_add\":{},\"point_double\":{},\"scalar_bits\":{},\"enumerated_pairs\":{},\"comparisons\":{},\"legendre\":{}}}",
            self.fp_add, self.fp_mul, self.fp_inv, self.fp2_add, self.fp2_mul,
            self.fp2_inv, self.point_add, self.point_double, self.scalar_bits,
            self.enumerated_pairs, self.comparisons, self.legendre
        )
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct F2 {
    a: u64,
    b: u64,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Pt {
    O,
    A { x: F2, y: F2 },
}

#[derive(Clone, Copy)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    nu: u64,
}

impl Curve {
    fn fp_add(self, x: u64, y: u64, ops: &mut Ops) -> u64 {
        ops.fp_add += 1;
        (x + y) % self.p
    }

    fn fp_sub(self, x: u64, y: u64, ops: &mut Ops) -> u64 {
        ops.fp_add += 1;
        (x + self.p - y) % self.p
    }

    fn fp_mul(self, x: u64, y: u64, ops: &mut Ops) -> u64 {
        ops.fp_mul += 1;
        ((x as u128 * y as u128) % self.p as u128) as u64
    }

    fn fp_pow(self, mut x: u64, mut n: u64, ops: &mut Ops) -> u64 {
        let mut z = 1_u64;
        while n != 0 {
            if n & 1 == 1 {
                z = self.fp_mul(z, x, ops);
            }
            n >>= 1;
            if n != 0 {
                x = self.fp_mul(x, x, ops);
            }
        }
        z
    }

    fn fp_inv(self, x: u64, ops: &mut Ops) -> Result<u64, String> {
        if x == 0 {
            return Err("zero base-field denominator".to_string());
        }
        ops.fp_inv += 1;
        Ok(self.fp_pow(x, self.p - 2, ops))
    }

    fn legendre(self, x: u64, ops: &mut Ops) -> i8 {
        ops.legendre += 1;
        if x == 0 {
            0
        } else if self.fp_pow(x, (self.p - 1) / 2, ops) == 1 {
            1
        } else {
            -1
        }
    }

    fn f2_add(self, x: F2, y: F2, ops: &mut Ops) -> F2 {
        ops.fp2_add += 1;
        F2 { a: self.fp_add(x.a, y.a, ops), b: self.fp_add(x.b, y.b, ops) }
    }

    fn f2_sub(self, x: F2, y: F2, ops: &mut Ops) -> F2 {
        ops.fp2_add += 1;
        F2 { a: self.fp_sub(x.a, y.a, ops), b: self.fp_sub(x.b, y.b, ops) }
    }

    fn f2_neg(self, x: F2) -> F2 {
        F2 { a: (self.p - x.a) % self.p, b: (self.p - x.b) % self.p }
    }

    fn f2_mul(self, x: F2, y: F2, ops: &mut Ops) -> F2 {
        ops.fp2_mul += 1;
        let aa = self.fp_mul(x.a, y.a, ops);
        let bb = self.fp_mul(x.b, y.b, ops);
        let nbb = self.fp_mul(self.nu, bb, ops);
        let ab = self.fp_mul(x.a, y.b, ops);
        let ba = self.fp_mul(x.b, y.a, ops);
        F2 { a: self.fp_add(aa, nbb, ops), b: self.fp_add(ab, ba, ops) }
    }

    fn f2_inv(self, x: F2, ops: &mut Ops) -> Result<F2, String> {
        if x.a == 0 && x.b == 0 {
            return Err("zero quadratic-field denominator".to_string());
        }
        ops.fp2_inv += 1;
        let aa = self.fp_mul(x.a, x.a, ops);
        let bb = self.fp_mul(x.b, x.b, ops);
        let nbb = self.fp_mul(self.nu, bb, ops);
        let norm = self.fp_sub(aa, nbb, ops);
        let inv = self.fp_inv(norm, ops)?;
        Ok(F2 {
            a: self.fp_mul(x.a, inv, ops),
            b: self.fp_mul((self.p - x.b) % self.p, inv, ops),
        })
    }

    fn f2_frob(self, x: F2) -> F2 {
        F2 { a: x.a, b: (self.p - x.b) % self.p }
    }

    fn neg(self, p: Pt) -> Pt {
        match p {
            Pt::O => Pt::O,
            Pt::A { x, y } => Pt::A { x, y: self.f2_neg(y) },
        }
    }

    fn frob(self, p: Pt) -> Pt {
        match p {
            Pt::O => Pt::O,
            Pt::A { x, y } => Pt::A { x: self.f2_frob(x), y: self.f2_frob(y) },
        }
    }

    fn add(self, left: Pt, right: Pt, ops: &mut Ops) -> Result<Pt, String> {
        let (Pt::A { x: x1, y: y1 }, Pt::A { x: x2, y: y2 }) = (left, right) else {
            ops.point_add += 1;
            return Ok(if left == Pt::O { right } else { left });
        };
        if x1 == x2 && self.f2_add(y1, y2, ops) == (F2 { a: 0, b: 0 }) {
            ops.point_add += 1;
            return Ok(Pt::O);
        }
        let slope = if left == right {
            ops.point_double += 1;
            let x_sq = self.f2_mul(x1, x1, ops);
            let three_x_sq = self.f2_mul(F2 { a: 3 % self.p, b: 0 }, x_sq, ops);
            let num = self.f2_add(three_x_sq, F2 { a: self.a, b: 0 }, ops);
            let den = self.f2_mul(F2 { a: 2, b: 0 }, y1, ops);
            let inv = self.f2_inv(den, ops)?;
            self.f2_mul(num, inv, ops)
        } else {
            ops.point_add += 1;
            let num = self.f2_sub(y2, y1, ops);
            let den = self.f2_sub(x2, x1, ops);
            let inv = self.f2_inv(den, ops)?;
            self.f2_mul(num, inv, ops)
        };
        let slope_sq = self.f2_mul(slope, slope, ops);
        let x3 = self.f2_sub(self.f2_sub(slope_sq, x1, ops), x2, ops);
        let xdiff = self.f2_sub(x1, x3, ops);
        let y3 = self.f2_sub(self.f2_mul(slope, xdiff, ops), y1, ops);
        Ok(Pt::A { x: x3, y: y3 })
    }

    fn sub(self, left: Pt, right: Pt, ops: &mut Ops) -> Result<Pt, String> {
        self.add(left, self.neg(right), ops)
    }

    fn mul(self, mut n: u64, mut p: Pt, ops: &mut Ops) -> Result<Pt, String> {
        let mut out = Pt::O;
        while n != 0 {
            ops.scalar_bits += 1;
            if n & 1 == 1 {
                out = self.add(out, p, ops)?;
            }
            n >>= 1;
            if n != 0 {
                p = self.add(p, p, ops)?;
            }
        }
        Ok(out)
    }

    fn on_curve(self, p: Pt, ops: &mut Ops) -> bool {
        let Pt::A { x, y } = p else { return true };
        let y2 = self.f2_mul(y, y, ops);
        let x2 = self.f2_mul(x, x, ops);
        let x3 = self.f2_mul(x2, x, ops);
        let ax = self.f2_mul(F2 { a: self.a, b: 0 }, x, ops);
        let rhs = self.f2_add(self.f2_add(x3, ax, ops), F2 { a: self.b, b: 0 }, ops);
        y2 == rhs
    }

    fn base_points(self, ops: &mut Ops) -> Vec<Pt> {
        let mut out = vec![Pt::O];
        for x in 0..self.p {
            let x2 = self.fp_mul(x, x, ops);
            let x3 = self.fp_mul(x2, x, ops);
            let ax = self.fp_mul(self.a, x, ops);
            let rhs0 = self.fp_add(x3, ax, ops);
            let rhs = self.fp_add(rhs0, self.b, ops);
            for y in 0..self.p {
                ops.enumerated_pairs += 1;
                if self.fp_mul(y, y, ops) == rhs {
                    out.push(Pt::A { x: F2 { a: x, b: 0 }, y: F2 { a: y, b: 0 } });
                }
            }
        }
        out
    }

    fn anti_fixed(self, ops: &mut Ops) -> Result<Vec<Pt>, String> {
        let mut out = vec![Pt::O];
        for x in 0..self.p {
            let x2 = self.fp_mul(x, x, ops);
            let x3 = self.fp_mul(x2, x, ops);
            let ax = self.fp_mul(self.a, x, ops);
            let rhs0 = self.fp_add(x3, ax, ops);
            let rhs = self.fp_add(rhs0, self.b, ops);
            for beta in 0..self.p {
                ops.enumerated_pairs += 1;
                let beta2 = self.fp_mul(beta, beta, ops);
                if self.fp_mul(self.nu, beta2, ops) == rhs {
                    out.push(Pt::A {
                        x: F2 { a: x, b: 0 },
                        y: F2 { a: 0, b: beta },
                    });
                }
            }
        }
        let set: BTreeSet<Pt> = out.iter().copied().collect();
        if set.len() != out.len() {
            return Err("anti-fixed enumeration contains duplicates".to_string());
        }
        for &t in &out {
            if !self.on_curve(t, ops) || self.frob(t) != self.neg(t) {
                return Err("anti-fixed point semantic check failed".to_string());
            }
        }
        for &left in &out {
            for &right in &out {
                if !set.contains(&self.add(left, right, ops)?) {
                    return Err("anti-fixed subgroup is not closed".to_string());
                }
            }
        }
        Ok(out)
    }
}

#[derive(Clone)]
struct CurveBits {
    slug: &'static str,
    primary: Vec<u8>,
    scaled: Vec<u8>,
    placebo: Vec<u8>,
    labels: Vec<u8>,
}

#[derive(Clone, Copy, Default)]
struct Score {
    matches0: u64,
    matches1: u64,
    polarity: u8,
    matches: u64,
    excess_sq: u64,
    exact: bool,
}

#[derive(Clone, Copy, Default)]
struct StatisticsOps {
    label_comparisons: u64,
    polarity_comparisons: u64,
    shuffle_swaps: u64,
    seed_derivations: u64,
}

impl StatisticsOps {
    fn json(self) -> String {
        format!(
            "{{\"label_comparisons\":{},\"polarity_comparisons\":{},\"shuffle_swaps\":{},\"seed_derivations\":{}}}",
            self.label_comparisons,
            self.polarity_comparisons,
            self.shuffle_swaps,
            self.seed_derivations
        )
    }
}

fn score(bits: &[u8], labels: &[u8], stats: &mut StatisticsOps) -> Score {
    stats.label_comparisons += bits.len() as u64;
    let matches0 = bits.iter().zip(labels).filter(|(a, b)| a == b).count() as u64;
    let matches1 = bits.len() as u64 - matches0;
    stats.polarity_comparisons += 1;
    let (polarity, matches) = if matches0 >= matches1 { (0, matches0) } else { (1, matches1) };
    let excess = (2_i64 * matches as i64 - bits.len() as i64).unsigned_abs();
    Score { matches0, matches1, polarity, matches, excess_sq: excess * excess, exact: matches == bits.len() as u64 }
}

fn combine_score(
    curves: &[CurveBits],
    which: fn(&CurveBits) -> &[u8],
    labels: &[Vec<u8>],
    stats: &mut StatisticsOps,
) -> Score {
    let mut bits_all = Vec::new();
    let mut labels_all = Vec::new();
    for (curve, shuffled) in curves.iter().zip(labels) {
        bits_all.extend_from_slice(which(curve));
        labels_all.extend_from_slice(shuffled);
    }
    score(&bits_all, &labels_all, stats)
}

fn sha_hex(bytes: &[u8]) -> String {
    sha256_impl::sha256(bytes).iter().map(|b| format!("{b:02x}")).collect()
}

fn file_hash(path: &Path) -> Result<String, String> {
    fs::read(path).map(|x| sha_hex(&x)).map_err(|e| format!("{}: {e}", path.display()))
}

fn raw_master() -> Result<[u8; 32], String> {
    let mut out = [0_u8; 32];
    for (i, slot) in out.iter_mut().enumerate() {
        *slot = u8::from_str_radix(&MASTER_HEX[2 * i..2 * i + 2], 16).map_err(|e| e.to_string())?;
    }
    Ok(out)
}

fn child_seed(domain: &str, master: &[u8; 32], replicate: Option<u32>, slug: &str) -> u64 {
    let mut bytes = Vec::new();
    bytes.extend_from_slice(domain.as_bytes());
    bytes.push(0);
    bytes.extend_from_slice(master);
    if let Some(r) = replicate {
        bytes.extend_from_slice(&r.to_be_bytes());
    }
    bytes.extend_from_slice(&(slug.len() as u16).to_be_bytes());
    bytes.extend_from_slice(slug.as_bytes());
    let digest = sha256_impl::sha256(&bytes);
    u64::from_be_bytes(digest[..8].try_into().expect("eight bytes"))
}

fn splitmix(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

fn shuffled(values: &[u8], seed: u64) -> Vec<u8> {
    let mut out = values.to_vec();
    let mut state = seed;
    for i in (1..out.len()).rev() {
        let j = splitmix(&mut state) as usize % (i + 1);
        out.swap(i, j);
    }
    out
}

fn point_text(p: Pt) -> String {
    match p {
        Pt::O => "O".to_string(),
        Pt::A { x, y } => format!("{},{},{},{}", x.a, x.b, y.a, y.b),
    }
}

fn tuple(p: Pt) -> Result<[u64; 4], String> {
    match p {
        Pt::O => Err("unexpected infinity in nonzero trace fiber".to_string()),
        Pt::A { x, y } => Ok([x.a, x.b, y.a, y.b]),
    }
}

fn spectrum_digest(curve: Curve, anti: &[Pt], ops: &mut Ops) -> Result<(String, usize), String> {
    let mut encoded = Vec::new();
    let mut ones = 0_usize;
    for &t in anti {
        let h = curve.mul(2, curve.neg(t), ops)?;
        encoded.push(point_text(h));
        if holonomy_bit(curve, h, ops)? == 1 {
            ones += 1;
        }
    }
    encoded.sort();
    Ok((sha_hex(encoded.join("\n").as_bytes()), ones))
}

fn holonomy_bit(curve: Curve, h: Pt, ops: &mut Ops) -> Result<u8, String> {
    match h {
        Pt::O => Ok(0),
        Pt::A { x, .. } => {
            if x.b != 0 {
                return Err("anti-fixed holonomy x-coordinate escaped base field".to_string());
            }
            Ok(u8::from(x.a != 0 && curve.legendre(x.a, ops) == -1))
        }
    }
}

fn select(curve: Curve, q: Pt, r: u64, anti: &[Pt], ops: &mut Ops) -> Result<(Pt, Pt, bool, String), String> {
    let rational = curve.mul((r + 1) / 2, q, ops)?;
    if curve.add(rational, rational, ops)? != q || curve.frob(rational) != rational {
        return Err("rational section identity failed".to_string());
    }
    let mut best: Option<(Pt, [u64; 4])> = None;
    let mut seen = BTreeSet::new();
    let mut spectrum = Vec::new();
    let mut rational_points = 0_usize;
    for &t in anti {
        let p = curve.add(rational, t, ops)?;
        if !seen.insert(p) || curve.add(p, curve.frob(p), ops)? != q {
            return Err("trace-fiber translation check failed".to_string());
        }
        if curve.frob(p) == p {
            rational_points += 1;
            if p != rational {
                return Err("unexpected rational trace-fiber point".to_string());
            }
        }
        let h = curve.sub(curve.frob(p), p, ops)?;
        let expected = curve.mul(2, curve.neg(t), ops)?;
        if h != expected || curve.frob(h) != curve.neg(h) {
            return Err("relative holonomy identity failed".to_string());
        }
        spectrum.push(point_text(h));
        let key = tuple(p)?;
        ops.comparisons += 1;
        if best.as_ref().map(|(_, old)| key < *old).unwrap_or(true) {
            best = Some((p, key));
        }
    }
    if seen.len() != anti.len() || rational_points != 1 {
        return Err("trace-fiber cardinality/rational-section check failed".to_string());
    }
    spectrum.sort();
    let selected = best.ok_or("empty trace fiber")?.0;
    let h = curve.sub(curve.frob(selected), selected, ops)?;
    Ok((selected, h, selected == rational, sha_hex(spectrum.join("\n").as_bytes())))
}

fn least_nonsquare(p: u64) -> Result<u64, String> {
    let dummy = Curve { p, a: 0, b: 0, nu: 1 };
    for x in 2..p {
        let mut ops = Ops::default();
        if dummy.legendre(x, &mut ops) == -1 {
            return Ok(x);
        }
    }
    Err("no nonsquare found".to_string())
}

fn discriminant_nonzero(spec: Spec) -> bool {
    let p = spec.p as u128;
    let a3 = spec.a as u128 * spec.a as u128 % p * spec.a as u128 % p;
    let b2 = spec.b as u128 * spec.b as u128 % p;
    (4 * a3 + 27 * b2) % p != 0
}

struct RunOutput {
    result: String,
    ledger: String,
    seeds: String,
}

fn execute(cohort: &Path, oos: &Path, seeds_path: &Path) -> Result<RunOutput, String> {
    if file_hash(cohort)? != COHORT_SHA256 || file_hash(oos)? != OOS_SHA256 {
        return Err("frozen predecessor hash mismatch".to_string());
    }
    if SEEDS_SHA256 != "TO_BE_FROZEN" && file_hash(seeds_path)? != SEEDS_SHA256 {
        return Err("frozen seed-manifest hash mismatch".to_string());
    }
    let master = raw_master()?;
    let mut ledger = String::from("slug\td\tqx\tqy\trx\try\tsx0\tsx1\tsy0\tsy1\th\tbit\tscaled_bit\tssx0\tssx1\tssy0\tssy1\tselected_rational\tspectrum_sha256\n");
    let mut seed_receipt = String::from("kind\treplicate\tslug\tseed\toffset\n");
    let mut placebo_receipt = String::new();
    let mut curves = Vec::new();
    let mut setup_ops = Ops::default();
    let mut input_ops = Ops::default();
    let mut query_ops = Ops::default();
    let mut curve_json = Vec::new();
    let mut selected_rational = 0_u64;
    let mut selected_nonrational = 0_u64;
    let mut spectrum_checks = 0_u64;
    let mut statistics_ops = StatisticsOps::default();
    let mut selector_point_agreement = 0_u64;
    let mut candidate_bit_agreement = 0_u64;

    for spec in PANEL {
        if !discriminant_nonzero(spec) {
            return Err(format!("singular frozen curve {}", spec.slug));
        }
        let nu = least_nonsquare(spec.p)?;
        let curve = Curve { p: spec.p, a: spec.a, b: spec.b, nu };
        let mut local_setup = Ops::default();
        let base = curve.base_points(&mut local_setup);
        if base.len() as u64 != spec.r {
            return Err(format!("{} base order mismatch", spec.slug));
        }
        let generator = base.iter().copied().filter(|p| *p != Pt::O).min().ok_or("no affine generator")?;
        if curve.mul(spec.r, generator, &mut local_setup)? != Pt::O {
            return Err("least affine point does not have frozen prime order".to_string());
        }
        let anti = curve.anti_fixed(&mut local_setup)?;
        let expected_twist = (spec.p as i64 + 1 + spec.trace) as usize;
        if anti.len() != expected_twist {
            return Err(format!("{} anti-fixed order {} != {expected_twist}", spec.slug, anti.len()));
        }
        let (full_digest, full_ones) = spectrum_digest(curve, &anti, &mut local_setup)?;

        let lambda = 2_u64;
        let mut scale_ops = Ops::default();
        let l2 = curve.fp_mul(lambda, lambda, &mut scale_ops);
        let l3 = curve.fp_mul(l2, lambda, &mut scale_ops);
        let l4 = curve.fp_mul(l2, l2, &mut scale_ops);
        let l6 = curve.fp_mul(l3, l3, &mut scale_ops);
        let scaled_a = curve.fp_mul(l4, spec.a, &mut scale_ops);
        let scaled_b = curve.fp_mul(l6, spec.b, &mut scale_ops);
        let scaled = Curve { p: spec.p, a: scaled_a, b: scaled_b, nu };
        let anti_scaled = scaled.anti_fixed(&mut scale_ops)?;
        if anti_scaled.len() != anti.len() {
            return Err("rescaled anti-fixed order mismatch".to_string());
        }
        let scale_point = |p: Pt| match p {
            Pt::O => Pt::O,
            Pt::A { x, y } => Pt::A {
                x: F2 { a: x.a * l2 % spec.p, b: x.b * l2 % spec.p },
                y: F2 { a: y.a * l3 % spec.p, b: y.b * l3 % spec.p },
            },
        };

        let mut primary = Vec::new();
        let mut scaled_bits = Vec::new();
        let mut labels = Vec::new();
        let mut curve_rational = 0_usize;
        let mut curve_selector_agreement = 0_usize;
        for d in 1..spec.r {
            let q = curve.mul(d, generator, &mut input_ops)?;
            let Pt::A { x: qx, y: qy } = q else { return Err("nonzero target is infinity".to_string()) };
            let (selected, h, is_rational, digest) = select(curve, q, spec.r, &anti, &mut query_ops)?;
            if digest != full_digest {
                return Err("complete-fiber holonomy digest changed with target".to_string());
            }
            spectrum_checks += 1;
            let bit = holonomy_bit(curve, h, &mut query_ops)?;
            let q_scaled = scale_point(q);
            let (selected_scaled, h_scaled, _, _) = select(scaled, q_scaled, spec.r, &anti_scaled, &mut query_ops)?;
            if !scaled.on_curve(selected_scaled, &mut query_ops) {
                return Err("rescaled selector escaped curve".to_string());
            }
            let scaled_bit = holonomy_bit(scaled, h_scaled, &mut query_ops)?;
            if selected_scaled == scale_point(selected) {
                curve_selector_agreement += 1;
                selector_point_agreement += 1;
            }
            if bit == scaled_bit {
                candidate_bit_agreement += 1;
            }
            primary.push(bit);
            scaled_bits.push(scaled_bit);
            labels.push((d & 1) as u8);
            if is_rational {
                curve_rational += 1;
                selected_rational += 1;
            } else {
                selected_nonrational += 1;
            }
            let rational = curve.mul((spec.r + 1) / 2, q, &mut query_ops)?;
            let Pt::A { x: rx, y: ry } = rational else { return Err("rational section is infinity".to_string()) };
            let Pt::A { x: sx, y: sy } = selected else { return Err("selected infinity".to_string()) };
            let Pt::A { x: ssx, y: ssy } = selected_scaled else { return Err("scaled selected infinity".to_string()) };
            ledger.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                spec.slug, d, qx.a, qy.a, rx.a, ry.a, sx.a, sx.b, sy.a, sy.b,
                point_text(h), bit, scaled_bit, ssx.a, ssx.b, ssy.a, ssy.b,
                u8::from(is_rational), digest
            ));
        }
        setup_ops.plus(local_setup);
        setup_ops.plus(scale_ops);
        let placebo_seed = child_seed("h117-quadratic-trace-fiber/placebo/v1", &master, None, spec.slug);
        statistics_ops.seed_derivations += 1;
        let offset = 1 + placebo_seed as usize % (primary.len() - 1);
        placebo_receipt.push_str(&format!("placebo\t-\t{}\t{}\t{}\n", spec.slug, placebo_seed, offset));
        let placebo: Vec<u8> = (0..primary.len()).map(|i| primary[(i + offset) % primary.len()]).collect();
        let primary_score = score(&primary, &labels, &mut statistics_ops);
        let scaled_score = score(&scaled_bits, &labels, &mut statistics_ops);
        let agreement = primary.iter().zip(&scaled_bits).filter(|(a, b)| a == b).count();
        curve_json.push(format!(
            "{{\"slug\":\"{}\",\"p\":{},\"r\":{},\"nu\":{},\"anti_fixed\":{},\"spectrum_sha256\":\"{}\",\"spectrum_ones\":{},\"selected_rational\":{},\"primary_matches\":{},\"scaled_matches\":{},\"selector_point_agreement\":{},\"candidate_bit_agreement\":{}}}",
            spec.slug, spec.p, spec.r, nu, anti.len(), full_digest, full_ones,
            curve_rational, primary_score.matches, scaled_score.matches,
            curve_selector_agreement, agreement
        ));
        curves.push(CurveBits { slug: spec.slug, primary, scaled: scaled_bits, placebo, labels });
    }

    let labels_original: Vec<Vec<u8>> = curves.iter().map(|c| c.labels.clone()).collect();
    let primary_score = combine_score(&curves, |c| &c.primary, &labels_original, &mut statistics_ops);
    let scaled_score = combine_score(&curves, |c| &c.scaled, &labels_original, &mut statistics_ops);
    let placebo_score = combine_score(&curves, |c| &c.placebo, &labels_original, &mut statistics_ops);
    let flat_labels: Vec<u8> = labels_original.iter().flatten().copied().collect();
    let rational_bits = vec![0_u8; flat_labels.len()];
    let rational_score = score(&rational_bits, &flat_labels, &mut statistics_ops);
    let planted_score = score(&flat_labels, &flat_labels, &mut statistics_ops);
    let mut primary_exceed = 0_u64;
    let mut scaled_exceed = 0_u64;
    let mut placebo_exceed = 0_u64;
    for replicate in 0..SHUFFLES {
        let mut shuffled_labels = Vec::new();
        for curve in &curves {
            let seed = child_seed("h117-quadratic-trace-fiber/shuffle/v1", &master, Some(replicate), curve.slug);
            statistics_ops.seed_derivations += 1;
            seed_receipt.push_str(&format!("shuffle\t{}\t{}\t{}\t-\n", replicate, curve.slug, seed));
            statistics_ops.shuffle_swaps += curve.labels.len().saturating_sub(1) as u64;
            shuffled_labels.push(shuffled(&curve.labels, seed));
        }
        if combine_score(&curves, |c| &c.primary, &shuffled_labels, &mut statistics_ops).excess_sq >= primary_score.excess_sq {
            primary_exceed += 1;
        }
        if combine_score(&curves, |c| &c.scaled, &shuffled_labels, &mut statistics_ops).excess_sq >= scaled_score.excess_sq {
            scaled_exceed += 1;
        }
        if combine_score(&curves, |c| &c.placebo, &shuffled_labels, &mut statistics_ops).excess_sq >= placebo_score.excess_sq {
            placebo_exceed += 1;
        }
    }
    seed_receipt.push_str(&placebo_receipt);

    let targets: usize = curves.iter().map(|c| c.labels.len()).sum();
    if targets != 1394 || spectrum_checks != 1394 || selected_rational + selected_nonrational != 1394 {
        return Err("frozen target-count invariant failed".to_string());
    }
    let verdict = if primary_score.exact { "PRIMARY_EXACT" } else { "CALIBRATED_NONEXACT" };
    let ledger_sha = sha_hex(ledger.as_bytes());
    let seed_sha = sha_hex(seed_receipt.as_bytes());
    let result = format!(
        "{{\"schema\":\"isogeny-labs/h117-quadratic-trace-holonomy-result/v1\",\"protocol_id\":\"{}\",\"verdict\":\"{}\",\"targets\":{},\"curves\":{},\"spectrum_checks\":{},\"selected_rational\":{},\"selected_nonrational\":{},\"selector_point_agreement\":{},\"candidate_bit_agreement\":{},\"primary_matches0\":{},\"primary_matches1\":{},\"primary_polarity\":{},\"primary_matches\":{},\"primary_excess_sq\":{},\"primary_exact\":{},\"primary_shuffle_exceedances\":{},\"primary_empirical_p_num\":{},\"primary_empirical_p_den\":4097,\"scaled_matches\":{},\"scaled_polarity\":{},\"scaled_shuffle_exceedances\":{},\"placebo_matches\":{},\"placebo_polarity\":{},\"placebo_shuffle_exceedances\":{},\"rational_control_matches0\":{},\"rational_control_matches1\":{},\"planted_matches\":{},\"setup_ops\":{},\"input_ops\":{},\"query_ops\":{},\"statistics_ops\":{},\"ledger_sha256\":\"{}\",\"seed_streams_sha256\":\"{}\",\"curve_results\":[{}]}}\n",
        PROTOCOL, verdict, targets, curves.len(), spectrum_checks, selected_rational,
        selected_nonrational, selector_point_agreement, candidate_bit_agreement,
        primary_score.matches0, primary_score.matches1,
        primary_score.polarity, primary_score.matches, primary_score.excess_sq,
        primary_score.exact, primary_exceed, primary_exceed + 1, scaled_score.matches,
        scaled_score.polarity, scaled_exceed, placebo_score.matches,
        placebo_score.polarity, placebo_exceed, rational_score.matches0,
        rational_score.matches1, planted_score.matches, setup_ops.json(),
        input_ops.json(), query_ops.json(), statistics_ops.json(), ledger_sha,
        seed_sha, curve_json.join(",")
    );
    Ok(RunOutput { result, ledger, seeds: seed_receipt })
}

fn selftest() -> Result<(), String> {
    if sha_hex(b"abc") != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" {
        return Err("SHA-256 self-test failed".to_string());
    }
    let p = 11;
    let nu = least_nonsquare(p)?;
    if nu != 2 {
        return Err("least-nonsquare self-test failed".to_string());
    }
    let curve = Curve { p, a: 1, b: 6, nu };
    let mut ops = Ops::default();
    let base = curve.base_points(&mut ops);
    let anti = curve.anti_fixed(&mut ops)?;
    let generator = base.iter().copied().find(|x| *x != Pt::O).ok_or("no self-test generator")?;
    let q = curve.mul(3, generator, &mut ops)?;
    if q == Pt::O {
        return Err("self-test target is infinity".to_string());
    }
    let order = base.len() as u64;
    if order % 2 == 0 {
        return Err("self-test curve order must be odd".to_string());
    }
    let (_, h, _, digest) = select(curve, q, order, &anti, &mut ops)?;
    let (expected, _) = spectrum_digest(curve, &anti, &mut ops)?;
    if digest != expected || curve.frob(h) != curve.neg(h) {
        return Err("trace-fiber self-test failed".to_string());
    }
    let values = vec![0, 1, 0, 1, 1];
    if shuffled(&values, 7).len() != values.len() {
        return Err("shuffle self-test failed".to_string());
    }
    println!("h117 quadratic trace-holonomy selftest: pass base={} anti_fixed={} nu={}", base.len(), anti.len(), nu);
    Ok(())
}

fn real_main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, command, cohort, oos, seeds, result, ledger, seed_receipt] if command == "run" => {
            let output = execute(Path::new(cohort), Path::new(oos), Path::new(seeds))?;
            fs::write(result, output.result.as_bytes()).map_err(|e| e.to_string())?;
            fs::write(ledger, output.ledger.as_bytes()).map_err(|e| e.to_string())?;
            fs::write(seed_receipt, output.seeds.as_bytes()).map_err(|e| e.to_string())?;
            println!("h117 quadratic trace-holonomy: result={} ledger={} seeds={}", sha_hex(output.result.as_bytes()), sha_hex(output.ledger.as_bytes()), sha_hex(output.seeds.as_bytes()));
            Ok(())
        }
        _ => Err("usage: h117_quadratic_trace_holonomy --selftest | run COHORT OOS SEED_MANIFEST RESULT LEDGER SEED_STREAMS".to_string()),
    }
}

fn main() {
    if let Err(error) = real_main() {
        eprintln!("h117 quadratic trace-holonomy error: {error}");
        std::process::exit(1);
    }
}
