//! Toy-prime census of genus-2 Jacobian isogeny classes that split as `E1 × E2`.
//!
//! Standalone; no `crypto_lib`. Counts only. `[pcc:unverified]`.

use std::collections::BTreeMap;

pub const STUDY: &str = "hecdlp_bad_isogeny_class_20261209";
pub const MASTER_SEED_HEX: &str =
    "6b9b6f25492954c127dd55658085b6da3e1124deb424bf42b61e97d9e306226e";
pub const ARM_A_U64: u64 = 1_070_515_566_281_807_183;
pub const ARM_B_U64: u64 = 8_519_052_073_345_297_149;
pub const HOLDOUT_U64: u64 = 6_017_562_289_566_950_107;
pub const SPLITMIX_INC: u64 = 0x9E37_79B9_7F4A_7C15;

pub const EXHAUSTIVE_QUINTIC: [u64; 4] = [5, 7, 11, 13];
pub const EVEN_SEXTIC_PRIMES: [u64; 9] = [5, 7, 11, 13, 17, 19, 23, 29, 31];
pub const SAMPLED_PRIMES: [u64; 5] = [17, 19, 23, 29, 31];
pub const SAMPLE_N: u64 = 2000;
pub const HOLDOUT_N: u64 = 200;
pub const AA_MAX_RATE_GAP: f64 = 0.05;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SplitMix64(pub u64);

impl SplitMix64 {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(SPLITMIX_INC);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: u64) -> u64 {
        debug_assert!(n > 0);
        let zone = u64::MAX - (u64::MAX % n);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % n;
            }
        }
    }
}

pub fn isqrt(n: i128) -> i128 {
    if n <= 0 {
        return 0;
    }
    let mut x = n;
    loop {
        let y = (x + n / x) / 2;
        if y >= x {
            return x;
        }
        x = y;
    }
}

pub fn is_square_i128(n: i128) -> Option<i128> {
    if n < 0 {
        return None;
    }
    let s = isqrt(n);
    if s * s == n {
        Some(s)
    } else {
        None
    }
}

fn mul(p: u64, a: u64, b: u64) -> u64 {
    (a * b) % p
}
fn add(p: u64, a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

fn poly_mod(a: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    if m.len() <= 1 {
        return vec![];
    }
    let dm = m.len() - 1;
    let li = inv(p, m[dm]);
    while r.len() > dm {
        let d = r.len() - 1;
        let c = mul(p, r[d], li);
        for (i, &mi) in m.iter().take(dm + 1).enumerate() {
            let idx = d - dm + i;
            let t = mul(p, c, mi);
            r[idx] = (r[idx] + p - t) % p;
        }
        poly_trim(&mut r);
    }
    r
}

fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    poly_trim(&mut x);
    poly_trim(&mut y);
    while !y.is_empty() {
        let r = poly_mod(&x, &y, p);
        x = y;
        y = r;
    }
    if !x.is_empty() {
        let li = inv(p, *x.last().unwrap());
        for c in &mut x {
            *c = mul(p, *c, li);
        }
    }
    x
}

fn inv(p: u64, a: u64) -> u64 {
    pow(p, a, p - 2)
}

fn pow(p: u64, mut a: u64, mut e: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mul(p, r, a);
        }
        a = mul(p, a, a);
        e >>= 1;
    }
    r
}

fn deriv(a: &[u64], p: u64) -> Vec<u64> {
    let mut d: Vec<u64> = (1..a.len())
        .map(|i| mul(p, a[i], (i as u64) % p))
        .collect();
    poly_trim(&mut d);
    d
}

pub fn is_squarefree(f: &[u64], p: u64) -> bool {
    let d = deriv(f, p);
    let g = poly_gcd(f, &d, p);
    g.len() <= 1
}

pub fn squares_table(p: u64) -> Vec<bool> {
    let mut is_sq = vec![false; p as usize];
    is_sq[0] = true;
    for y in 1..=((p - 1) / 2) {
        is_sq[mul(p, y, y) as usize] = true;
    }
    is_sq
}

pub fn nonsquare(p: u64, is_sq: &[bool]) -> u64 {
    (2..p).find(|&a| !is_sq[a as usize]).expect("nonsquare")
}

fn eval_fp(f: &[u64], p: u64, x: u64) -> u64 {
    let mut v = 0u64;
    for &c in f.iter().rev() {
        v = add(p, mul(p, v, x), c);
    }
    v
}

/// Affine `#` of `y^2 = f(x)` over `F_p`, plus `n_inf` points at infinity.
pub fn count_hyp_fp(f: &[u64], p: u64, n_inf: u64, is_sq: &[bool]) -> u64 {
    let mut n = n_inf;
    for x in 0..p {
        let y2 = eval_fp(f, p, x);
        if y2 == 0 {
            n += 1;
        } else if is_sq[y2 as usize] {
            n += 2;
        }
    }
    n
}

/// Affine `#` of `y^2 = f(x)` over `F_{p^2} = F_p[sqrt(nu)]`, plus `n_inf`.
pub fn count_hyp_fp2(f: &[u64], p: u64, n_inf: u64, is_sq: &[bool], nu: u64) -> u64 {
    let half = (p - 1) / 2;
    let mut n = n_inf;
    for a in 0..p {
        for b in 0..=half {
            let mut ra = 0u64;
            let mut rb = 0u64;
            for &c in f.iter().rev() {
                let na = (ra * a + rb * ((nu * b) % p) + c) % p;
                let nb = (ra * b + rb * a) % p;
                ra = na;
                rb = nb;
            }
            let weight = if b == 0 { 1 } else { 2 };
            if ra == 0 && rb == 0 {
                n += weight;
            } else {
                let norm = (ra * ra + p - (nu * ((rb * rb) % p)) % p) % p;
                if is_sq[norm as usize] {
                    n += 2 * weight;
                }
            }
        }
    }
    n
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitKind {
    Simple,
    Split { t1: i64, t2: i64 },
    AlgebraicFactorNotWeil { t1: i64, t2: i64 },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Weil {
    pub n1: u64,
    pub n2: u64,
    pub t: i64,
    pub s: i64,
    pub jac: u64,
    pub kind: SplitKind,
}

pub fn weil_from_counts(p: u64, n1: u64, n2: u64) -> Option<Weil> {
    let p = p as i128;
    let n1i = n1 as i128;
    let n2i = n2 as i128;
    let a1 = n1i - (p + 1);
    let num_a2 = a1 * a1 + n2i - (p * p + 1);
    if num_a2 % 2 != 0 {
        return None;
    }
    let a2 = num_a2 / 2;
    let jac = 1 + p * p + (p + 1) * a1 + a2;
    let closed = (n1i * n1i + n2i) / 2 - p;
    if jac != closed || jac <= 0 {
        return None;
    }
    let t = -a1;
    let s = a2;
    let delta = t * t - 4 * (s - 2 * p);
    let kind = if let Some(d) = is_square_i128(delta) {
        if (t + d) % 2 != 0 {
            SplitKind::Simple
        } else {
            let t1 = ((t + d) / 2) as i64;
            let t2 = ((t - d) / 2) as i64;
            let (t1, t2) = if t1 >= t2 { (t1, t2) } else { (t2, t1) };
            let h1 = (t1 as i128) * (t1 as i128) <= 4 * p;
            let h2 = (t2 as i128) * (t2 as i128) <= 4 * p;
            if h1 && h2 {
                SplitKind::Split { t1, t2 }
            } else {
                SplitKind::AlgebraicFactorNotWeil { t1, t2 }
            }
        }
    } else {
        SplitKind::Simple
    };
    Some(Weil {
        n1,
        n2,
        t: t as i64,
        s: s as i64,
        jac: jac as u64,
        kind,
    })
}

pub fn elliptic_trace(cubic: &[u64], p: u64, is_sq: &[bool]) -> Option<i64> {
    if !is_squarefree(cubic, p) || cubic.len() < 4 {
        return None;
    }
    let n = count_hyp_fp(cubic, p, 1, is_sq);
    Some((p as i64) + 1 - (n as i64))
}

pub fn even_sextic_poly(p: u64, a: u64, b: u64, c: u64) -> Vec<u64> {
    let _ = p;
    vec![c, 0, b, 0, a, 0, 1]
}

pub fn quintic_poly(c: [u64; 5]) -> Vec<u64> {
    vec![c[0], c[1], c[2], c[3], c[4], 1]
}

#[derive(Clone, Debug, Default)]
pub struct ClassRow {
    pub models: u64,
    pub split: u64,
    pub simple: u64,
    pub alg: u64,
}

#[derive(Clone, Debug, Default)]
pub struct PrimeCensus {
    pub p: u64,
    pub tried: u64,
    pub singular: u64,
    pub newton_fail: u64,
    pub accepted: u64,
    pub split_models: u64,
    pub simple_models: u64,
    pub alg_models: u64,
    pub classes: BTreeMap<(i64, i64), ClassRow>,
    pub h1_mismatches: u64,
}

impl PrimeCensus {
    pub fn split_classes(&self) -> u64 {
        self.classes
            .values()
            .filter(|r| r.split > 0 && r.simple == 0 && r.alg == 0)
            .count() as u64
    }
    pub fn simple_classes(&self) -> u64 {
        self.classes
            .values()
            .filter(|r| r.simple > 0 && r.split == 0 && r.alg == 0)
            .count() as u64
    }
    pub fn mixed_classes(&self) -> u64 {
        self.classes
            .values()
            .filter(|r| {
                let kinds = (r.split > 0) as u8 + (r.simple > 0) as u8 + (r.alg > 0) as u8;
                kinds > 1
            })
            .count() as u64
    }
    pub fn split_rate(&self) -> f64 {
        if self.accepted == 0 {
            0.0
        } else {
            self.split_models as f64 / self.accepted as f64
        }
    }
}

fn record(c: &mut PrimeCensus, w: Weil) {
    c.accepted += 1;
    let row = c.classes.entry((w.t, w.s)).or_default();
    row.models += 1;
    match w.kind {
        SplitKind::Split { .. } => {
            c.split_models += 1;
            row.split += 1;
        }
        SplitKind::Simple => {
            c.simple_models += 1;
            row.simple += 1;
        }
        SplitKind::AlgebraicFactorNotWeil { .. } => {
            c.alg_models += 1;
            row.alg += 1;
        }
    }
}

pub fn census_even_sextic(p: u64) -> PrimeCensus {
    let is_sq = squares_table(p);
    let nu = nonsquare(p, &is_sq);
    let mut c = PrimeCensus {
        p,
        ..PrimeCensus::default()
    };
    for a in 0..p {
        for b in 0..p {
            for cc in 0..p {
                c.tried += 1;
                if cc == 0 {
                    c.singular += 1;
                    continue;
                }
                let f = even_sextic_poly(p, a, b, cc);
                if !is_squarefree(&f, p) {
                    c.singular += 1;
                    continue;
                }
                let e1 = vec![cc, b, a, 1];
                let e2 = vec![1, a, b, cc];
                let Some(t1) = elliptic_trace(&e1, p, &is_sq) else {
                    c.singular += 1;
                    continue;
                };
                let Some(t2) = elliptic_trace(&e2, p, &is_sq) else {
                    c.singular += 1;
                    continue;
                };
                let n1 = count_hyp_fp(&f, p, 2, &is_sq);
                let n2 = count_hyp_fp2(&f, p, 2, &is_sq, nu);
                let Some(w) = weil_from_counts(p, n1, n2) else {
                    c.newton_fail += 1;
                    continue;
                };
                let (u, v) = if t1 >= t2 { (t1, t2) } else { (t2, t1) };
                match w.kind {
                    SplitKind::Split { t1: w1, t2: w2 } if w1 == u && w2 == v => {}
                    _ => {
                        c.h1_mismatches += 1;
                    }
                }
                let n_e1 = (p as i64) + 1 - t1;
                let n_e2 = (p as i64) + 1 - t2;
                if (n_e1 as i128) * (n_e2 as i128) != w.jac as i128 {
                    c.h1_mismatches += 1;
                }
                record(&mut c, w);
            }
        }
    }
    c
}

pub fn census_quintic_exhaustive(p: u64) -> PrimeCensus {
    let is_sq = squares_table(p);
    let nu = nonsquare(p, &is_sq);
    let mut c = PrimeCensus {
        p,
        ..PrimeCensus::default()
    };
    for c0 in 0..p {
        for c1 in 0..p {
            for c2 in 0..p {
                for c3 in 0..p {
                    for c4 in 0..p {
                        c.tried += 1;
                        let f = quintic_poly([c0, c1, c2, c3, c4]);
                        if !is_squarefree(&f, p) {
                            c.singular += 1;
                            continue;
                        }
                        let n1 = count_hyp_fp(&f, p, 1, &is_sq);
                        let n2 = count_hyp_fp2(&f, p, 1, &is_sq, nu);
                        let Some(w) = weil_from_counts(p, n1, n2) else {
                            c.newton_fail += 1;
                            continue;
                        };
                        record(&mut c, w);
                    }
                }
            }
        }
    }
    c
}

pub fn census_quintic_sample(p: u64, seed: u64, n_accept: u64) -> PrimeCensus {
    let is_sq = squares_table(p);
    let nu = nonsquare(p, &is_sq);
    let mut rng = SplitMix64(seed ^ p.wrapping_mul(SPLITMIX_INC));
    let mut c = PrimeCensus {
        p,
        ..PrimeCensus::default()
    };
    while c.accepted < n_accept {
        c.tried += 1;
        let coeffs = [
            rng.below(p),
            rng.below(p),
            rng.below(p),
            rng.below(p),
            rng.below(p),
        ];
        let f = quintic_poly(coeffs);
        if !is_squarefree(&f, p) {
            c.singular += 1;
            continue;
        }
        let n1 = count_hyp_fp(&f, p, 1, &is_sq);
        let n2 = count_hyp_fp2(&f, p, 1, &is_sq, nu);
        let Some(w) = weil_from_counts(p, n1, n2) else {
            c.newton_fail += 1;
            continue;
        };
        record(&mut c, w);
    }
    c
}

pub fn split_class_keys(c: &PrimeCensus) -> Vec<(i64, i64)> {
    c.classes
        .iter()
        .filter(|(_, r)| r.split > 0 && r.simple == 0 && r.alg == 0)
        .map(|(k, _)| *k)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_pins() {
        assert_eq!(ARM_A_U64, 1_070_515_566_281_807_183);
        assert_eq!(ARM_B_U64, 8_519_052_073_345_297_149);
        assert_eq!(HOLDOUT_U64, 6_017_562_289_566_950_107);
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        let mut r = SplitMix64(ARM_A_U64);
        assert_ne!(r.next_u64(), ARM_A_U64);
    }

    #[test]
    fn squarefree_x5_plus_x() {
        // x(x^4+1) is not squarefree only if gcd with derivative is nontrivial.
        let p = 11u64;
        let f = vec![0, 1, 0, 0, 0, 1]; // x + x^5
        assert!(is_squarefree(&f, p));
        let g = vec![0, 0, 1, 0, 0, 1]; // x^2 + x^5 = x^2(1+x^3), not squarefree
        assert!(!is_squarefree(&g, p));
    }

    #[test]
    fn even_sextic_h1_at_p11() {
        let c = census_even_sextic(11);
        assert_eq!(c.h1_mismatches, 0, "H1 mismatch");
        assert!(c.split_models > 0);
        assert_eq!(c.mixed_classes(), 0);
        assert_eq!(c.simple_models, 0);
        assert_eq!(c.newton_fail, 0);
    }

    #[test]
    fn even_sextic_h1_at_p5_and_p7() {
        for p in [5u64, 7] {
            let c = census_even_sextic(p);
            assert_eq!(c.h1_mismatches, 0, "H1 mismatch at p={p}");
            assert!(c.accepted > 0);
            assert_eq!(c.mixed_classes(), 0);
        }
    }

    #[test]
    fn quintic_exhaustive_p5_invariant() {
        let c = census_quintic_exhaustive(5);
        assert_eq!(c.newton_fail, 0);
        assert_eq!(c.mixed_classes(), 0);
        assert!(c.accepted > 0);
        assert!(c.split_models + c.simple_models + c.alg_models == c.accepted);
        // Replay: second pass matches.
        let d = census_quintic_exhaustive(5);
        assert_eq!(c.accepted, d.accepted);
        assert_eq!(c.split_models, d.split_models);
        assert_eq!(c.classes.len(), d.classes.len());
    }

    #[test]
    fn sample_replay_p17_tiny() {
        let a = census_quintic_sample(17, ARM_A_U64, 8);
        let b = census_quintic_sample(17, ARM_A_U64, 8);
        assert_eq!(a.split_models, b.split_models);
        assert_eq!(a.simple_models, b.simple_models);
        assert_eq!(a.tried, b.tried);
        let other = census_quintic_sample(17, ARM_B_U64, 8);
        // Independent stream is allowed to differ; it must still be well-formed.
        assert_eq!(other.accepted, 8);
        assert_eq!(other.mixed_classes(), 0);
    }

    #[test]
    fn elliptic_known_count() {
        // y^2 = x^3 + 1 over F_7: N1 from enumeration.
        let p = 7u64;
        let is_sq = squares_table(p);
        let cubic = vec![1, 0, 0, 1];
        let t = elliptic_trace(&cubic, p, &is_sq).unwrap();
        let n = (p as i64) + 1 - t;
        assert!(n >= 1);
        assert!((t as i128) * (t as i128) <= 4 * (p as i128));
    }

    #[test]
    fn disc_split_matches_product() {
        let p = 11u64;
        let is_sq = squares_table(p);
        let nu = nonsquare(p, &is_sq);
        // A=0,B=1,C=1: y^2 = x^6 + x^2 + 1
        let f = even_sextic_poly(p, 0, 1, 1);
        assert!(is_squarefree(&f, p));
        let n1 = count_hyp_fp(&f, p, 2, &is_sq);
        let n2 = count_hyp_fp2(&f, p, 2, &is_sq, nu);
        let w = weil_from_counts(p, n1, n2).unwrap();
        let t1 = elliptic_trace(&[1, 1, 0, 1], p, &is_sq).unwrap();
        let t2 = elliptic_trace(&[1, 0, 1, 1], p, &is_sq).unwrap();
        match w.kind {
            SplitKind::Split {
                t1: w1,
                t2: w2,
            } => {
                let (u, v) = if t1 >= t2 { (t1, t2) } else { (t2, t1) };
                assert_eq!((w1, w2), (u, v));
            }
            other => panic!("expected split, got {other:?}"),
        }
    }
}
