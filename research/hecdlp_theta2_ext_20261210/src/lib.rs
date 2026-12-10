//! 2-torsion field of isotropic `Jac[3]` models from PR #7649.
//! `[pcc:unverified]`.

use hecdlp_33_rank2_20261210::{isotropy_of, mu3_in_fp};
use hecdlp_bad_isogeny_class_20261209 as census;
use hecdlp_bad_isogeny_class_20261209::squares_table;
use hecdlp_cosset_33_20261210::{isotropic_models_in_class, jac2_of, SYM_CONTROLS};
use hecdlp_odd_degree_20261210::jac3_of;
use hecdlp_richelot_split_walk_20261209::{quintic_split_models, weil_of};

pub const STUDY: &str = "hecdlp_theta2_ext_20261210";
pub const MASTER_SEED_HEX: &str =
    "d2cd5ca46098f8fb6a2e68591715b1a52170253ff3d69766a4545b1c45c5b0f0";
pub const ARM_A_U64: u64 = 4_382_116_671_630_037_014;
pub const ARM_B_U64: u64 = 7_435_606_320_195_576_984;
pub const HOLDOUT_U64: u64 = 10_736_286_754_068_064_052;

pub type Poly = Vec<u64>;

fn add(p: u64, a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}
fn sub(p: u64, a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}
fn mul(p: u64, a: u64, b: u64) -> u64 {
    a * b % p
}
fn inv(p: u64, a: u64) -> u64 {
    let mut r = 1u64;
    let mut b = a % p;
    let mut e = p - 2;
    while e > 0 {
        if e & 1 == 1 {
            r = mul(p, r, b);
        }
        b = mul(p, b, b);
        e >>= 1;
    }
    r
}

fn trim(mut a: Poly) -> Poly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}
fn deg(a: &[u64]) -> isize {
    if a.is_empty() {
        -1
    } else {
        a.len() as isize - 1
    }
}
fn eval(p: u64, f: &[u64], x: u64) -> u64 {
    let mut acc = 0u64;
    for &c in f.iter().rev() {
        acc = add(p, mul(p, acc, x), c);
    }
    acc
}
fn monic(p: u64, a: &[u64]) -> Poly {
    let a = trim(a.to_vec());
    if a.is_empty() {
        return a;
    }
    let s = inv(p, *a.last().unwrap());
    a.into_iter().map(|c| mul(p, c, s)).collect()
}
fn divrem(p: u64, a: &[u64], b: &[u64]) -> (Poly, Poly) {
    let b = trim(b.to_vec());
    assert!(!b.is_empty(), "div by zero poly");
    let mut r = trim(a.to_vec());
    let mut q = vec![0u64; a.len().saturating_add(1)];
    let db = deg(&b);
    let lead = *b.last().unwrap();
    let li = inv(p, lead);
    while deg(&r) >= db {
        let k = (deg(&r) - db) as usize;
        let t = mul(p, *r.last().unwrap(), li);
        q[k] = t;
        for (i, &c) in b.iter().enumerate() {
            let idx = i + k;
            if idx < r.len() {
                r[idx] = sub(p, r[idx], mul(p, c, t));
            }
        }
        r = trim(r);
    }
    (trim(q), r)
}

fn igcd(mut a: u32, mut b: u32) -> u32 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}
fn ilcm(a: u32, b: u32) -> u32 {
    if a == 0 || b == 0 {
        0
    } else {
        a / igcd(a, b) * b
    }
}

/// Irreducible factor degrees of squarefree odd quintic `f` over `F_p`.
pub fn factor_degrees(p: u64, f: &[u64]) -> Vec<u32> {
    let mut rem = trim(f.to_vec());
    let mut degs = Vec::new();
    for x in 0..p {
        while deg(&rem) >= 1 && eval(p, &rem, x) == 0 {
            let lin = vec![sub(p, 0, x), 1];
            let (q, r) = divrem(p, &rem, &lin);
            assert!(r.iter().all(|&c| c == 0), "missed linear factor");
            rem = monic(p, &q);
            degs.push(1);
        }
    }
    let d = deg(&rem);
    if d <= 0 {
        degs.sort_unstable();
        return degs;
    }
    if d == 1 {
        panic!("missed F_p-root of remainder");
    }
    if d == 2 {
        degs.push(2);
        degs.sort_unstable();
        return degs;
    }
    if d == 3 {
        degs.push(3);
        degs.sort_unstable();
        return degs;
    }
    if d == 4 {
        for a in 0..p {
            for b in 0..p {
                let q = vec![b, a, 1];
                let (_, r) = divrem(p, &rem, &q);
                if r.iter().all(|&c| c == 0) {
                    degs.push(2);
                    degs.push(2);
                    degs.sort_unstable();
                    return degs;
                }
            }
        }
        degs.push(4);
        degs.sort_unstable();
        return degs;
    }
    if d == 5 {
        for a in 0..p {
            for b in 0..p {
                let q = vec![b, a, 1];
                let (_, r) = divrem(p, &rem, &q);
                if r.iter().all(|&c| c == 0) {
                    degs.push(2);
                    degs.push(3);
                    degs.sort_unstable();
                    return degs;
                }
            }
        }
        degs.push(5);
        degs.sort_unstable();
        return degs;
    }
    panic!("unexpected remainder degree {d}");
}

pub fn t_at(degs: &[u32], d: u32) -> u32 {
    degs.iter().map(|&n| igcd(n, d)).sum()
}
pub fn jac2_pred(degs: &[u32], d: u32) -> u64 {
    let t = t_at(degs, d);
    assert!(t >= 1, "no factors");
    1u64 << (t - 1)
}
pub fn torsion_field_k(degs: &[u32]) -> u32 {
    degs.iter().copied().fold(1u32, ilcm)
}

#[derive(Clone, Debug)]
pub struct ModelField {
    pub p: u64,
    pub key: (i64, i64),
    pub role: &'static str,
    pub weil_jac: u64,
    pub jac_enum: u64,
    pub jac3: u64,
    pub rank3: u32,
    pub isotropic: bool,
    pub jac2: u64,
    pub degs: Vec<u32>,
    pub k: u32,
    pub jac2_d1: u64,
    pub jac2_d2: u64,
    pub jac2_d3: u64,
    pub jac2_dk: u64,
    pub formula_ok: bool,
    pub five_divides: bool,
}

impl ModelField {
    pub fn kernel_ok(&self) -> bool {
        self.rank3 == 2 && self.isotropic
    }
}

fn load_poly(p: u64, key: (i64, i64), want_isotropic: bool) -> Poly {
    let is_sq = squares_table(p);
    let cm = quintic_split_models(p);
    if let Some(poly) = cm.get(&key).and_then(|c| c.first.clone()) {
        if !want_isotropic {
            return poly;
        }
        let iso = isotropy_of(p, &poly, &is_sq);
        if iso.rank >= 2 && iso.isotropic {
            return poly;
        }
    }
    let models = isotropic_models_in_class(p, key);
    assert!(
        !models.is_empty(),
        "no rank-2 isotropic model in class p={p} {key:?}"
    );
    models.into_iter().next().unwrap()
}

fn measure(p: u64, key: (i64, i64), role: &'static str, poly: &Poly) -> ModelField {
    let is_sq = squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let w = weil_of(p, poly, &is_sq, nu).expect("weil");
    assert_eq!((w.t, w.s), key);
    let j3 = jac3_of(p, poly, &is_sq);
    assert_eq!(j3.jac_enum, w.jac, "H-enum failed");
    let iso = isotropy_of(p, poly, &is_sq);
    let j2 = jac2_of(p, poly, &is_sq);
    let degs = factor_degrees(p, poly);
    assert_eq!(degs.iter().sum::<u32>(), 5, "degrees must partition 5");
    let k = torsion_field_k(&degs);
    let jac2_d1 = jac2_pred(&degs, 1);
    let jac2_d2 = jac2_pred(&degs, 2);
    let jac2_d3 = jac2_pred(&degs, 3);
    let jac2_dk = jac2_pred(&degs, k);
    let formula_ok = jac2_d1 == j2.jac2;
    assert!(
        formula_ok,
        "H-formula failed p={p} {key:?} degs={degs:?} jac2={} pred={}",
        j2.jac2, jac2_d1
    );
    ModelField {
        p,
        key,
        role,
        weil_jac: w.jac,
        jac_enum: j3.jac_enum,
        jac3: iso.jac3,
        rank3: iso.rank,
        isotropic: iso.isotropic,
        jac2: j2.jac2,
        degs,
        k,
        jac2_d1,
        jac2_d2,
        jac2_d3,
        jac2_dk,
        formula_ok,
        five_divides: w.jac % 5 == 0,
    }
}

pub fn scan_target(p: u64, key: (i64, i64)) -> ModelField {
    let poly = load_poly(p, key, true);
    measure(p, key, "isotropic", &poly)
}
pub fn scan_control(p: u64, key: (i64, i64)) -> ModelField {
    let poly = load_poly(p, key, false);
    measure(p, key, "symplectic-control", &poly)
}

pub fn h_pos() -> bool {
    let g = scan_target(11, (-3, 4));
    g.kernel_ok() && g.jac3 == 9 && (!mu3_in_fp(g.p) || g.isotropic)
}
pub fn h_neg_symplectic() -> bool {
    SYM_CONTROLS.iter().all(|&(p, t, s)| {
        let g = scan_control(p, (t, s));
        g.rank3 == 2 && !g.isotropic && g.role == "symplectic-control"
    })
}
pub fn h_formula_all(rows: &[ModelField]) -> bool {
    rows.iter().all(|g| g.formula_ok)
}
pub fn h_fp2_all(targets: &[ModelField]) -> bool {
    targets.iter().all(|g| g.jac2_d2 == 16)
}
pub fn h_k_all(targets: &[ModelField]) -> bool {
    targets.iter().all(|g| g.k > 1 && g.jac2_dk == 16)
}
pub fn h_five_any(targets: &[ModelField]) -> bool {
    targets.iter().any(|g| g.five_divides)
}
pub fn h_kernel_all(targets: &[ModelField]) -> bool {
    targets.iter().all(|g| g.kernel_ok())
}

#[cfg(test)]
mod tests {
    use super::*;
    use hecdlp_cosset_33_20261210::ISO_TARGETS;

    #[test]
    fn seed_pins() {
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(ARM_A_U64, 4_382_116_671_630_037_014);
        assert_eq!(ARM_B_U64, 7_435_606_320_195_576_984);
        assert_eq!(HOLDOUT_U64, 10_736_286_754_068_064_052);
        assert_eq!(ISO_TARGETS[0], (11, -3, 4));
        assert_eq!(SYM_CONTROLS[1], (13, 5, 26));
    }

    #[test]
    fn factor_x5_minus_x() {
        let p = 5u64;
        // x^5 - x = x(x^4-1) splits completely over F_5
        let f = vec![0, p - 1, 0, 0, 0, 1];
        let d = factor_degrees(p, &f);
        assert_eq!(d, vec![1, 1, 1, 1, 1]);
        assert_eq!(torsion_field_k(&d), 1);
        assert_eq!(jac2_pred(&d, 1), 16);
    }

    #[test]
    fn h_pos_p11_kernel() {
        assert!(h_pos());
    }
}
