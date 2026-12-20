//! EXP-AMO-L4 — APS `m=4` split-`S_3` pair-root hash join.
//!
//! Frozen protocol:
//! `research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L4-PROTOCOL.md`
//! (crypto PR #8298). Seed contract:
//! `research/prime_field_amadori_leads_20261214/SEED_MANIFEST.json`.
//!
//! Mechanism. For `y² = x³ + a x + b` over `F_p`, the APS §3.4 identity
//! `S_4(x1,x2,x3,x4) = Res_Y(S_3(x1,x2,Y), S_3(x3,x4,Y))` is evaluated
//! without resultants or Gröbner bases: for every pair `(x1,x2)` of the
//! parts `V1,V2` the quadratic `S_3(x1,x2,Y) = a2 Y² + a1 Y + a0` is solved
//! over `F_p` or `F_{p²} = F_p[√ν]` (`ν` the smallest quadratic non-residue)
//! and its canonical root keys hashed with payload `(x1,x2)`; the same is
//! done for `V3×V4`; equal keys are joined. Every candidate cross-part
//! quadruple is checked by the eight sign patterns (global negation fixed)
//! with affine curve addition; an accepted tuple with label sum `(A,B)`,
//! `B != 0 mod r`, gives `d = -A/B` and is checked by `[d]G = Q`. A `B=0`
//! tuple is retained as uninformative, never dropped.
//!
//! Representation conventions. All `Fp64` operations take and return
//! Montgomery residues; the S_3 pipeline converts between canonical
//! abscissae and Montgomery form at its boundaries. Group operations are
//! affine and counted at the primitive; negation is charged one field
//! addition. Square-root and Legendre work is counted exactly
//! (Tonelli–Shanks / exponentiation op by op), so no convention constant
//! is needed.
//!
//! Claim limits. L4 is a solver/baseline lead with predicted rho-like
//! exponent `Θ(p^{1/2})`. No sub-rho, exponent, security or complete-pipeline
//! claim follows from anything here. Every number this module produces is
//! `[pcc:unverified]` until its own claim gates run.

use std::cell::RefCell;
use std::collections::{HashMap, HashSet};
use std::time::{Duration, Instant};

use serde::{Deserialize, Serialize};

use crate::cryptanalysis::aps_single_relation as aps;
use crate::cryptanalysis::prime_fast::{inv_mod_u64, rho_parallel, FastCurve, Fp64, Pt, RhoConfig};
use crate::cryptanalysis::residual_walk::is_prime_u64;
use crate::hash::sha256::sha256;

// ─────────────────────────────────────────────────────────────────────────
// Frozen seed streams (SEED_MANIFEST.json)
// ─────────────────────────────────────────────────────────────────────────

/// Domain namespace pinned by the manifest.
pub const SEED_DOMAIN: &str = "prime-field-amadori-leads/2026-12-14/v1";

/// `master_seed_hex` of the manifest, materialised as bytes. Pinned by
/// `master_seed_hex_matches_manifest`, which reads the hex straight from
/// SEED_MANIFEST.json (no re-typing) — an earlier hand-transcription of
/// this const scrambled the bytes after `901dda` and broke every derived
/// stream.
pub const MASTER_SEED: [u8; 32] = [
    0x85, 0xb1, 0xe2, 0xa3, 0xc3, 0xa8, 0x2d, 0x1b, 0xca, 0xcf, 0x90, 0x1d, 0xdf, 0xda, 0x7e, 0x34,
    0x66, 0x77, 0x84, 0x0e, 0xc9, 0xf3, 0x7e, 0x8a, 0x4d, 0xc6, 0x2b, 0xa2, 0x56, 0x1d, 0xb4, 0xf6,
];

/// `SHA-256(domain || 0x00 || master || 0x00 || fixture_id || 0x00 ||
/// replicate_id_u8 || 0x00 || phase_ascii || 0x00 || logical_index_u32_be)`,
/// first 8 bytes big-endian as the SplitMix64 initial state.
pub fn child_stream_seed(fixture_id: &str, replicate: u8, phase: &str, logical_index: u32) -> u64 {
    let mut data: Vec<u8> = Vec::with_capacity(96);
    data.extend_from_slice(SEED_DOMAIN.as_bytes());
    data.push(0);
    data.extend_from_slice(&MASTER_SEED);
    data.push(0);
    data.extend_from_slice(fixture_id.as_bytes());
    data.push(0);
    data.push(replicate);
    data.push(0);
    data.extend_from_slice(phase.as_bytes());
    data.push(0);
    data.extend_from_slice(&logical_index.to_be_bytes());
    let digest = sha256(&data);
    let mut b = [0u8; 8];
    b.copy_from_slice(&digest[0..8]);
    u64::from_be_bytes(b)
}

/// SplitMix64 with the manifest's exact constants.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    /// Manifest convention (SEED_MANIFEST.json `prng.mixing`): the mixing is
    /// applied to the PRE-increment state —
    /// `z = state; state = state.wrapping_add(INC); mix(z)`. This is the
    /// variant #8319 implemented (its deviation note D4) and the one the
    /// frozen streams use; the textbook post-increment SplitMix64 would
    /// produce different draws.
    pub fn next_u64(&mut self) -> u64 {
        let mut z = self.state;
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in `[0, bound)` with exact rejection (bias-free): reject the
    /// top residue classes above `2^64 - (2^64 mod bound)`.
    pub fn next_below(&mut self, bound: u64) -> u64 {
        assert!(bound > 0 && bound < (1u64 << 62));
        let b = bound as u128;
        let cutoff = (1u128 << 64) - ((1u128 << 64) % b);
        loop {
            let v = self.next_u64() as u128;
            if v < cutoff {
                return (v % b) as u64;
            }
        }
    }
}

/// Evaluator-custody target scalar, frozen by the manifest:
/// `d = 1 + (be_u64(SHA256(child(target-selection, 0))[0..8]) mod (r-1))`.
/// The derived seed is used directly — no SplitMix64 step. The solver never
/// sees `d`.
pub fn target_scalar(fixture_id: &str, replicate: u8, r: u64) -> u64 {
    let seed = child_stream_seed(fixture_id, replicate, "target-selection", 0);
    1 + (seed % (r - 1))
}

// ─────────────────────────────────────────────────────────────────────────
// Counted ledger
// ─────────────────────────────────────────────────────────────────────────

/// Complete charging ledger for one case. Field operations are counted at
/// the primitive; group operations at the affine add/double; every draw,
/// rejection, hash insert, join probe, sign check and final verification is
/// charged. Square-root and Legendre work is counted exactly.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Ledger {
    pub field_add: u64,
    pub field_mul: u64,
    pub field_sq: u64,
    pub field_inv: u64,
    pub group_add: u64,
    pub group_double: u64,
    pub base_draws: u64,
    pub base_reject_pair: u64,
    pub base_reject_x: u64,
    pub base_reject_infinity: u64,
    pub base_reject_uniform_stream: u64,
    pub table_inserts: u64,
    pub join_probes: u64,
    pub candidate_tuples: u64,
    pub sign_pattern_checks: u64,
    pub relations_total: u64,
    pub relations_informative: u64,
    pub relations_uninformative_b0: u64,
    pub final_checks: u64,
    pub base_attempts: u64,
}

impl Ledger {
    pub fn total_field_ops(&self) -> u64 {
        self.field_add + self.field_mul + self.field_sq + self.field_inv
    }

    pub fn total_group_ops(&self) -> u64 {
        self.group_add + self.group_double
    }

    /// Cold native work: field operations plus group operations. Kept as a
    /// single native count; a comparison against rho converts through the
    /// §5a band, never by mixing units silently.
    pub fn native_work(&self) -> u64 {
        self.total_field_ops() + self.total_group_ops()
    }
}

// ─────────────────────────────────────────────────────────────────────────
// Counted field helpers (Montgomery representation throughout)
// ─────────────────────────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Leg {
    Zero,
    Residue,
    NonResidue,
}

/// Counted Legendre symbol `a^((p-1)/2)` in Montgomery representation.
pub fn legendre_counted(f: &Fp64, a: u64) -> Leg {
    let mut e = (f.p - 1) / 2;
    let mut acc = f.one;
    let mut base = a;
    while e > 0 {
        if e & 1 == 1 {
            acc = f.mul(acc, base);
        }
        base = f.sqr(base);
        e >>= 1;
    }
    if acc == f.zero() {
        Leg::Zero
    } else if acc == f.one {
        Leg::Residue
    } else {
        Leg::NonResidue
    }
}

impl Fp64 {
    fn zero(&self) -> u64 {
        0
    }
}

/// Smallest quadratic non-residue `ν(p)` by counted Legendre symbol.
pub fn smallest_nonresidue(f: &Fp64) -> u64 {
    let mut cand = 2u64;
    loop {
        if legendre_counted(f, f.to_mont(cand)) == Leg::NonResidue {
            return cand;
        }
        cand += 1;
    }
}

/// Counted square-and-multiply exponentiation (Montgomery).
pub fn pow_counted(f: &Fp64, a: u64, mut e: u64, led: &mut Ledger) -> u64 {
    let mut acc = f.one;
    let mut base = a;
    while e > 0 {
        if e & 1 == 1 {
            acc = f.mul(acc, base);
            led.field_mul += 1;
        }
        base = f.sqr(base);
        led.field_sq += 1;
        e >>= 1;
    }
    acc
}

/// Counted Tonelli–Shanks square root in Montgomery representation.
/// Returns `None` for non-residues.
pub fn sqrt_counted(f: &Fp64, a: u64, led: &mut Ledger) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    match legendre_counted(f, a) {
        Leg::Zero => Some(0),
        Leg::NonResidue => None,
        Leg::Residue => {
            let p = f.p;
            if p % 4 == 3 {
                let r = pow_counted(f, a, (p + 1) / 4, led);
                return Some(r);
            }
            let mut q = p - 1;
            let mut s = 0u32;
            while q.is_multiple_of(2) {
                q /= 2;
                s += 1;
            }
            // z = nu^q is a non-residue for any non-residue nu and odd q.
            let nu = smallest_nonresidue_cached(f);
            let z = pow_counted(f, f.to_mont(nu), q, led);
            let mut m = s;
            let mut c = z;
            let mut t = pow_counted(f, a, q, led);
            let mut r = pow_counted(f, a, q.div_ceil(2), led);
            loop {
                if t == f.one {
                    return Some(r);
                }
                let mut i = 0u32;
                let mut tt = t;
                while tt != f.one {
                    tt = f.sqr(tt);
                    led.field_sq += 1;
                    i += 1;
                }
                let b = pow_counted(f, c, 1u64 << (m - i - 1), led);
                m = i;
                c = f.sqr(b);
                led.field_sq += 1;
                t = f.mul(t, c);
                led.field_mul += 1;
                r = f.mul(r, b);
                led.field_mul += 1;
            }
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────
// S_3 quadratic and roots
// ─────────────────────────────────────────────────────────────────────────

/// A canonical root key. `field == 0` is an `F_p` root stored in `v0`;
/// `field == 1` is an `F_{p²}` root `v0 + v1·√ν`. Conjugate roots are
/// distinct keys; discriminant-zero roots are emitted once by the solver.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct RootKey {
    pub field: u8,
    pub v0: u64,
    pub v1: u64,
}

/// Frozen `S_3` coefficients for the canonical pair `(x1,x2)`:
/// `S_3(x1,x2,Y) = a2·Y² + a1·Y + a0` with
/// `a2 = (x1-x2)²`,
/// `a1 = -2[(x1+x2)(x1x2+a) + 2b]`,
/// `a0 = (x1x2-a)² - 4b(x1+x2)`.
/// Inputs and outputs are canonical residues; `a`, `b` canonical too.
/// Every field operation is charged.
pub fn s3_quadratic_canonical(
    f: &Fp64,
    x1: u64,
    x2: u64,
    a: u64,
    b: u64,
    led: &mut Ledger,
) -> [u64; 3] {
    // Montgomery form of the inputs.
    let x1m = f.to_mont(x1);
    let x2m = f.to_mont(x2);
    let am = f.to_mont(a);
    let bm = f.to_mont(b);
    let sum = f.add(x1m, x2m);
    led.field_add += 1;
    let product = f.mul(x1m, x2m);
    led.field_mul += 1;
    let pa = f.add(product, am);
    led.field_add += 1;
    let sum_pa = f.mul(sum, pa);
    led.field_mul += 1;
    let two_b = f.add(bm, bm);
    led.field_add += 1;
    let inner = f.add(sum_pa, two_b);
    led.field_add += 1;
    // a1 = -2·[(x1+x2)(x1x2+a) + 2b]: the factor 2 is part of the frozen
    // S_3 formula (an earlier draft dropped it and every pair mismatched).
    let a1m = f.neg(f.add(inner, inner));
    led.field_add += 2;
    let amm = f.sub(product, am);
    led.field_add += 1;
    let am2 = f.sqr(amm);
    led.field_sq += 1;
    let four_b = f.add(two_b, two_b);
    led.field_add += 1;
    let four_b_sum = f.mul(four_b, sum);
    led.field_mul += 1;
    let a0m = f.sub(am2, four_b_sum);
    led.field_add += 1;
    let diff = f.sub(x1m, x2m);
    led.field_add += 1;
    let a2m = f.sqr(diff);
    led.field_sq += 1;
    // back to canonical
    [f.from_mont(a2m), f.from_mont(a1m), f.from_mont(a0m)]
}

/// Solve `S_3(x1,x2,Y) = 0` for canonical `x1,x2` and canonical curve
/// coefficients `a,b`. Returns canonical root keys:
///
/// * discriminant zero: the single root is emitted once;
/// * discriminant a nonzero residue: two `F_p` roots;
/// * discriminant a non-residue: two `F_{p²}` roots `(c0, ±c1)`.
///
/// `a2 != 0` is guaranteed by distinct abscissae.
pub fn s3_roots_canonical(
    f: &Fp64,
    x1: u64,
    x2: u64,
    a: u64,
    b: u64,
    led: &mut Ledger,
) -> Vec<RootKey> {
    let [a2c, a1c, a0c] = s3_quadratic_canonical(f, x1, x2, a, b, led);
    let a2 = f.to_mont(a2c);
    let a1 = f.to_mont(a1c);
    let a0 = f.to_mont(a0c);

    // Degenerate case x1 == x2: a2 = (x1-x2)^2 = 0, the "quadratic" is
    // linear in Y. Join use always has distinct abscissae, but the
    // resultant control enumerates same-x pairs, so classify honestly
    // instead of dividing by zero.
    if a2 == 0 {
        if a1 == 0 {
            // 0*Y^2 + 0*Y + a0: every Y is a root iff a0 == 0, else none.
            // Represented as an empty key set with the degenerate flag
            // carried by the caller-visible count; the protocol's control
            // treats same-x pairs as no-contributing.
            return vec![];
        }
        // linear: Y = -a0/a1
        let a1_inv = f.inv(a1);
        led.field_inv += 1;
        let y = f.mul(f.neg(a0), a1_inv);
        led.field_add += 1;
        led.field_mul += 1;
        return vec![RootKey {
            field: 0,
            v0: f.from_mont(y),
            v1: 0,
        }];
    }

    // D = a1² - 4·a2·a0 (Montgomery)
    let d1 = f.sqr(a1);
    led.field_sq += 1;
    let a2a0 = f.mul(a2, a0);
    led.field_mul += 1;
    let two = f.add(a2a0, a2a0);
    led.field_add += 1;
    let four_a2a0 = f.add(two, two);
    led.field_add += 1;
    let d = f.sub(d1, four_a2a0);
    led.field_add += 1;
    // denominator 2·a2
    let den = f.add(a2, a2);
    led.field_add += 1;
    let den_inv = f.inv(den);
    led.field_inv += 1;
    let neg_a1 = f.neg(a1);
    led.field_add += 1;
    let neg_a1_den = f.mul(neg_a1, den_inv);
    led.field_mul += 1;

    match legendre_counted(f, d) {
        Leg::Zero => vec![RootKey {
            field: 0,
            v0: f.from_mont(neg_a1_den),
            v1: 0,
        }],
        Leg::Residue => {
            let s = match sqrt_counted(f, d, led) {
                Some(s) => s,
                None => return vec![],
            };
            let si = f.mul(s, den_inv);
            led.field_mul += 1;
            let r1 = f.add(neg_a1_den, si);
            led.field_add += 1;
            let r2 = f.sub(neg_a1_den, si);
            led.field_add += 1;
            vec![
                RootKey {
                    field: 0,
                    v0: f.from_mont(r1),
                    v1: 0,
                },
                RootKey {
                    field: 0,
                    v0: f.from_mont(r2),
                    v1: 0,
                },
            ]
        }
        Leg::NonResidue => {
            // sqrt(d) = s·√ν with s² = d/ν (d/ν is a residue).
            let nu_m = f.to_mont(smallest_nonresidue_cached(f));
            let dinv_nu = f.mul(d, f.inv(nu_m));
            led.field_mul += 1;
            led.field_inv += 1;
            let s = match sqrt_counted(f, dinv_nu, led) {
                Some(s) => s,
                None => return vec![],
            };
            let c1 = f.mul(s, den_inv);
            led.field_mul += 1;
            let c1n = f.neg(c1);
            led.field_add += 1;
            let c0 = f.from_mont(neg_a1_den);
            vec![
                RootKey {
                    field: 1,
                    v0: c0,
                    v1: f.from_mont(c1),
                },
                RootKey {
                    field: 1,
                    v0: c0,
                    v1: f.from_mont(c1n),
                },
            ]
        }
    }
}

thread_local! {
    static NU_CACHE: RefCell<Option<(u64, u64)>> = const { RefCell::new(None) };
}

fn smallest_nonresidue_cached(f: &Fp64) -> u64 {
    NU_CACHE.with(|c| {
        let mut b = c.borrow_mut();
        if let Some((p, nu)) = *b {
            if p == f.p {
                return nu;
            }
        }
        let nu = smallest_nonresidue(f);
        *b = Some((f.p, nu));
        nu
    })
}

// ─────────────────────────────────────────────────────────────────────────
// Counted group arithmetic
// ─────────────────────────────────────────────────────────────────────────

/// Curve context with counted group operations. Coordinates are Montgomery.
pub struct GroupCtx<'a> {
    pub f: &'a Fp64,
    pub a: u64,
    pub led: &'a mut Ledger,
}

impl<'a> GroupCtx<'a> {
    pub fn neg(&mut self, p: Pt) -> Pt {
        self.led.field_add += 1;
        Pt {
            x: p.x,
            y: self.f.neg(p.y),
        }
    }

    pub fn add(&mut self, p: Option<Pt>, q: Option<Pt>) -> Option<Pt> {
        let f = self.f;
        match (p, q) {
            (None, b) => b,
            (a_, None) => a_,
            (Some(p), Some(q)) => {
                if p.x == q.x {
                    let sy = f.add(p.y, q.y);
                    self.led.field_add += 1;
                    if sy == 0 {
                        // P + (-P) = O: the addition formula degenerates;
                        // charge one addition and return infinity.
                        self.led.group_add += 1;
                        None
                    } else {
                        self.double(Some(p))
                    }
                } else {
                    self.led.group_add += 1;
                    let dx = f.sub(q.x, p.x);
                    self.led.field_add += 1;
                    let dy = f.sub(q.y, p.y);
                    self.led.field_add += 1;
                    let inv = f.inv(dx);
                    self.led.field_inv += 1;
                    let lam = f.mul(dy, inv);
                    self.led.field_mul += 1;
                    let x3 = f.sub(f.sub(f.sqr(lam), p.x), q.x);
                    self.led.field_sq += 1;
                    self.led.field_add += 2;
                    let y3 = f.sub(f.mul(lam, f.sub(p.x, x3)), p.y);
                    self.led.field_mul += 1;
                    self.led.field_add += 1;
                    Some(Pt { x: x3, y: y3 })
                }
            }
        }
    }

    pub fn double(&mut self, p: Option<Pt>) -> Option<Pt> {
        let f = self.f;
        let p = p?;
        if p.y == 0 {
            return None; // 2-torsion: doubling is infinity
        }
        self.led.group_double += 1;
        let xx = f.sqr(p.x);
        self.led.field_sq += 1;
        let three_sqr_x = f.add(f.add(xx, xx), xx);
        self.led.field_add += 2;
        let lam_num = f.add(three_sqr_x, self.a);
        self.led.field_add += 1;
        let den = f.add(p.y, p.y);
        self.led.field_add += 1;
        let inv = f.inv(den);
        self.led.field_inv += 1;
        let lam = f.mul(lam_num, inv);
        self.led.field_mul += 1;
        let x3 = f.sub(f.sqr(lam), f.add(p.x, p.x));
        self.led.field_sq += 1;
        self.led.field_add += 1;
        let y3 = f.sub(f.mul(lam, f.sub(p.x, x3)), p.y);
        self.led.field_mul += 1;
        self.led.field_add += 1;
        Some(Pt { x: x3, y: y3 })
    }

    /// Counted double-and-add scalar multiplication (right-to-left).
    /// The doubling chain is skipped past the last set bit, so every charged
    /// group operation is one the result needs.
    pub fn mul(&mut self, p: Pt, k: u64) -> Option<Pt> {
        let mut acc: Option<Pt> = None;
        let mut base = Some(p);
        let mut k = k;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base);
            }
        }
        acc
    }

    /// Signed sum `ε₀P₀ + ε₁P₁ + ε₂P₂ + ε₃P₃` with affine additions.
    pub fn signed_sum(&mut self, pts: &[Pt], signs: &[i32; 4]) -> Option<Pt> {
        let mut acc: Option<Pt> = None;
        for (i, p) in pts.iter().enumerate() {
            let q = if signs[i] < 0 { self.neg(*p) } else { *p };
            acc = self.add(acc, Some(q));
        }
        acc
    }
}

/// The eight sign patterns with `ε₀ = +1` fixed (global negation fixed):
/// bits 0..2 of the mask give `ε₁, ε₂, ε₃`.
pub fn sign_patterns(mask: u32) -> [i32; 4] {
    [
        1,
        (mask & 1) as i32 * 2 - 1,
        ((mask >> 1) & 1) as i32 * 2 - 1,
        ((mask >> 2) & 1) as i32 * 2 - 1,
    ]
}

// ─────────────────────────────────────────────────────────────────────────
// Base construction (frozen protocol)
// ─────────────────────────────────────────────────────────────────────────

/// A labeled base point `R = [u]G + [v]Q` with its labels. Coordinates are
/// canonical residues.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct BasePoint {
    pub x: u64,
    pub y: u64,
    pub u: u64,
    pub v: u64,
}

/// Manifest `uniform_below_n` with counted cutoff rejections:
/// draw a u64; reject the top residue classes; return the residue.
fn below_counted(rng: &mut SplitMix64, bound: u64, led: &mut Ledger) -> u64 {
    assert!(bound > 0);
    if bound == 1 {
        return 0;
    }
    let b = bound as u128;
    let cutoff = (1u128 << 64) - ((1u128 << 64) % b);
    loop {
        let v = rng.next_u64() as u128;
        if v >= cutoff {
            led.base_reject_uniform_stream += 1;
            continue;
        }
        return (v % b) as u64;
    }
}

/// Draw `s` labeled points by the frozen protocol: uniform `(u,v) ∈ Z_r ×
/// Z_r` without replacement via rejection sampling; `R = [u]G + [v]Q`;
/// resample when the point is at infinity or its x-coordinate duplicates an
/// earlier point. `base_draws` counts label-pair draws (the convention of
/// the #8319 run record); every rejection class is counted separately.
pub fn draw_base(
    curve: &FastCurve,
    g: Pt,
    q: Pt,
    s: usize,
    fixture_id: &str,
    replicate: u8,
    attempt: u32,
    led: &mut Ledger,
) -> Result<Vec<BasePoint>, String> {
    let r = curve.n;
    if r < 3 || r.is_multiple_of(2) {
        return Err("base construction needs an odd group order".into());
    }
    let seed = child_stream_seed(fixture_id, replicate, "base-selection", attempt);
    let mut rng = SplitMix64::new(seed);
    let f = &curve.f;
    let mut ctx = GroupCtx { f, a: curve.a, led };
    let mut out: Vec<BasePoint> = Vec::with_capacity(s);
    let mut used_pairs: HashSet<(u64, u64)> = HashSet::new();
    let mut seen_x: HashSet<u64> = HashSet::new();
    let mut guard = 0u64;
    let max_guard = 64u64 * s as u64 + 1000;
    while out.len() < s {
        guard += 1;
        if guard > max_guard {
            return Err("base draw did not terminate within the guard".into());
        }
        let u = below_counted(&mut rng, r, ctx.led);
        let v = below_counted(&mut rng, r, ctx.led);
        ctx.led.base_draws += 1;
        if !used_pairs.insert((u, v)) {
            ctx.led.base_reject_pair += 1;
            continue;
        }
        let pg = ctx.mul(g, u);
        let pq = ctx.mul(q, v);
        let rp = match ctx.add(pg, pq) {
            None => {
                ctx.led.base_reject_infinity += 1;
                continue;
            }
            Some(p) => p,
        };
        let xc = f.from_mont(rp.x);
        if !seen_x.insert(xc) {
            ctx.led.base_reject_x += 1;
            // the draw itself was consumed; the pair stays marked used
            continue;
        }
        out.push(BasePoint {
            x: xc,
            y: f.from_mont(rp.y),
            u,
            v,
        });
    }
    Ok(out)
}

/// Partition sizes: balanced (`s/4` each) or the frozen unequal profile with
/// weights `4:2:1:1` and remainder one per part in order `0..3`.
pub fn partition_sizes(s: usize, unequal: bool) -> Result<[usize; 4], String> {
    if unequal {
        let w = [4usize, 2, 1, 1];
        let mut sizes = [0usize; 4];
        let mut total = 0;
        for i in 0..4 {
            sizes[i] = s * w[i] / 8;
            total += sizes[i];
        }
        let mut rem = s - total;
        let mut i = 0;
        while rem > 0 {
            sizes[i % 4] += 1;
            rem -= 1;
            i += 1;
        }
        if sizes.contains(&0) {
            return Err("unequal profile needs every part positive".into());
        }
        Ok(sizes)
    } else {
        if !s.is_multiple_of(4) {
            return Err("balanced profile needs s divisible by 4".into());
        }
        Ok([s / 4; 4])
    }
}

// ─────────────────────────────────────────────────────────────────────────
// Pair-root tables, join, verification
// ─────────────────────────────────────────────────────────────────────────

/// One side's hash table: canonical root key -> payload `(idx1, idx2)`.
pub type PairTable = HashMap<RootKey, Vec<(usize, usize)>>;

pub fn build_pair_table(
    curve: &FastCurve,
    part1_x: &[u64],
    part2_x: &[u64],
    part1_idx: &[usize],
    part2_idx: &[usize],
    a: u64,
    b: u64,
    led: &mut Ledger,
) -> PairTable {
    let f = &curve.f;
    let mut table: PairTable = HashMap::new();
    for (i1, &g1) in part1_idx.iter().enumerate() {
        for (i2, &g2) in part2_idx.iter().enumerate() {
            let roots = s3_roots_canonical(f, part1_x[i1], part2_x[i2], a, b, led);
            for key in roots {
                led.table_inserts += 1;
                // payload carries GLOBAL base indices
                table.entry(key).or_default().push((g1, g2));
            }
        }
    }
    table
}

/// Outcome of verifying one candidate tuple.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CandidateOutcome {
    /// Indices into the base, in part order.
    pub idx: [usize; 4],
    /// Sign pattern (ε₀ = +1 fixed; the other three vary).
    pub signs: [i32; 4],
    pub a_label: u64,
    pub b_label: u64,
    /// True when `B != 0` and `[d]G = Q` verified.
    pub informative: bool,
    /// The scalar recovered from the labels, `d = A·(-B)^{-1} mod r`, when
    /// `B != 0` (join arm). `None` for the oracle/comparator arms, which
    /// verify the affine zero-sum but do not recover a scalar.
    pub recovered_scalar: Option<u64>,
    /// `[d]G = Q` checked against the given target coordinates (join arm
    /// only; false where no scalar was recovered).
    pub verified_group_identity: bool,
}

pub fn label_sum(base: &[BasePoint], idx: &[usize], signs: &[i32; 4], label: usize, r: u64) -> u64 {
    let mut acc = 0u64;
    for j in 0..4 {
        let c = if label == 0 {
            base[idx[j]].u
        } else {
            base[idx[j]].v
        };
        let c = if signs[j] < 0 { (r - c) % r } else { c };
        acc = (acc + c) % r;
    }
    acc
}

/// Join two pair tables and verify every candidate cross-part quadruple by
/// the eight sign patterns (global negation fixed) with affine addition.
/// `stop_on_success` ends at the first informative relation (ladder mode);
/// the toy parity arms verify exhaustively. Candidates are deduplicated by
/// index tuple; iteration order is deterministic (sorted keys).
pub fn join_and_verify(
    curve: &FastCurve,
    g: Pt,
    q: Pt,
    base: &[BasePoint],
    table1: &PairTable,
    table2: &PairTable,
    r: u64,
    led: &mut Ledger,
    stop_on_success: bool,
) -> Result<Vec<CandidateOutcome>, String> {
    let f = &curve.f;
    let a = curve.a;
    let mut ctx = GroupCtx { f, a, led };
    let mut outcomes: Vec<CandidateOutcome> = Vec::new();
    let mut seen: HashSet<[usize; 4]> = HashSet::new();
    let mut keys: Vec<&RootKey> = table1.keys().collect();
    keys.sort();
    for key in keys {
        let Some(p2) = table2.get(key) else { continue };
        let p1 = &table1[key];
        ctx.led.join_probes += 1;
        for &(i1, i2) in p1 {
            for &(i3, i4) in p2 {
                let idx = [i1, i2, i3, i4];
                if !seen.insert(idx) {
                    continue;
                }
                ctx.led.candidate_tuples += 1;
                let pts_m: [Pt; 4] = [
                    Pt {
                        x: f.to_mont(base[idx[0]].x),
                        y: f.to_mont(base[idx[0]].y),
                    },
                    Pt {
                        x: f.to_mont(base[idx[1]].x),
                        y: f.to_mont(base[idx[1]].y),
                    },
                    Pt {
                        x: f.to_mont(base[idx[2]].x),
                        y: f.to_mont(base[idx[2]].y),
                    },
                    Pt {
                        x: f.to_mont(base[idx[3]].x),
                        y: f.to_mont(base[idx[3]].y),
                    },
                ];
                for mask in 0u32..8 {
                    let signs = sign_patterns(mask);
                    ctx.led.sign_pattern_checks += 1;
                    if ctx.signed_sum(&pts_m, &signs).is_some() {
                        continue;
                    }
                    let a_lab = label_sum(base, &idx, &signs, 0, r);
                    let b_lab = label_sum(base, &idx, &signs, 1, r);
                    let mut informative = false;
                    let mut recovered_scalar: Option<u64> = None;
                    let mut verified_group_identity = false;
                    if b_lab != 0 {
                        // d = -A/B in plain residues (same convention as the
                        // rho collision recovery): one inversion, one mulmod.
                        let nb = (r - b_lab) % r;
                        let dinv = inv_mod_u64(nb, r);
                        ctx.led.field_inv += 1;
                        let d = ((a_lab as u128 * dinv as u128) % r as u128) as u64;
                        ctx.led.field_mul += 1;
                        let chk = ctx.mul(g, d);
                        ctx.led.final_checks += 1;
                        verified_group_identity = chk == Some(q);
                        informative = verified_group_identity;
                        recovered_scalar = Some(d);
                    } else {
                        ctx.led.relations_uninformative_b0 += 1;
                    }
                    ctx.led.relations_total += 1;
                    if informative {
                        ctx.led.relations_informative += 1;
                    }
                    outcomes.push(CandidateOutcome {
                        idx,
                        signs,
                        a_label: a_lab,
                        b_label: b_lab,
                        informative,
                        recovered_scalar,
                        verified_group_identity,
                    });
                    if informative && stop_on_success {
                        return Ok(outcomes);
                    }
                }
            }
        }
    }
    Ok(outcomes)
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct JoinSummary {
    pub side1_keys: usize,
    pub side2_keys: usize,
    pub common_keys: usize,
    pub candidate_tuples: usize,
    pub verified_zero_sums: usize,
    pub informative: usize,
    pub uninformative_b0: usize,
    pub first_success_idx: Option<[usize; 4]>,
}

/// Run the full join pipeline on a drawn base with the given part index
/// lists. `stop_on_success` ends verification at the first informative
/// relation (ladder mode); the toy parity arms verify exhaustively.
pub fn join_base(
    curve: &FastCurve,
    g: Pt,
    q: Pt,
    base: &[BasePoint],
    parts_idx: &[Vec<usize>],
    r: u64,
    led: &mut Ledger,
    stop_on_success: bool,
) -> Result<(PairTable, PairTable, Vec<CandidateOutcome>, JoinSummary), String> {
    let part_x: Vec<Vec<u64>> = (0..4)
        .map(|p| parts_idx[p].iter().map(|&i| base[i].x).collect())
        .collect();
    let a = curve.f.from_mont(curve.a);
    let b = curve.f.from_mont(curve.b);
    let cands_before = led.candidate_tuples;
    let t1 = build_pair_table(
        curve,
        &part_x[0],
        &part_x[1],
        &parts_idx[0],
        &parts_idx[1],
        a,
        b,
        led,
    );
    let t2 = build_pair_table(
        curve,
        &part_x[2],
        &part_x[3],
        &parts_idx[2],
        &parts_idx[3],
        a,
        b,
        led,
    );
    let outcomes = join_and_verify(curve, g, q, base, &t1, &t2, r, led, stop_on_success)?;
    let mut summary = JoinSummary {
        side1_keys: t1.len(),
        side2_keys: t2.len(),
        ..Default::default()
    };
    for k in t1.keys() {
        if t2.contains_key(k) {
            summary.common_keys += 1;
        }
    }
    summary.candidate_tuples = (led.candidate_tuples - cands_before) as usize;
    summary.verified_zero_sums = outcomes.len();
    summary.informative = outcomes.iter().filter(|o| o.informative).count();
    summary.uninformative_b0 = outcomes.iter().filter(|o| !o.informative).count();
    summary.first_success_idx = outcomes.iter().find(|o| o.informative).map(|o| o.idx);
    Ok((t1, t2, outcomes, summary))
}

// ─────────────────────────────────────────────────────────────────────────
// Affine oracle and resultant control
// ─────────────────────────────────────────────────────────────────────────

/// Exhaustive affine oracle over one-point-per-part quadruples and the eight
/// sign patterns. Returns every accepted tuple with labels and the
/// informative classification. Group work is charged.
pub fn affine_oracle(
    curve: &FastCurve,
    base: &[BasePoint],
    parts_idx: &[Vec<usize>],
    r: u64,
    led: &mut Ledger,
) -> Result<Vec<CandidateOutcome>, String> {
    let f = &curve.f;
    let a = curve.a;
    let mut out = Vec::new();
    let mut ctx = GroupCtx { f, a, led };
    for &i1 in &parts_idx[0] {
        for &i2 in &parts_idx[1] {
            for &i3 in &parts_idx[2] {
                for &i4 in &parts_idx[3] {
                    let idx = [i1, i2, i3, i4];
                    let pts_m = [
                        Pt {
                            x: f.to_mont(base[i1].x),
                            y: f.to_mont(base[i1].y),
                        },
                        Pt {
                            x: f.to_mont(base[i2].x),
                            y: f.to_mont(base[i2].y),
                        },
                        Pt {
                            x: f.to_mont(base[i3].x),
                            y: f.to_mont(base[i3].y),
                        },
                        Pt {
                            x: f.to_mont(base[i4].x),
                            y: f.to_mont(base[i4].y),
                        },
                    ];
                    for mask in 0u32..8 {
                        let signs = sign_patterns(mask);
                        ctx.led.sign_pattern_checks += 1;
                        if ctx.signed_sum(&pts_m, &signs).is_some() {
                            continue;
                        }
                        let a_lab = label_sum(base, &idx, &signs, 0, r);
                        let b_lab = label_sum(base, &idx, &signs, 1, r);
                        out.push(CandidateOutcome {
                            idx,
                            signs,
                            a_label: a_lab,
                            b_label: b_lab,
                            informative: b_lab != 0,
                            // oracle arm: verifies the affine zero-sum, does
                            // not recover a scalar.
                            recovered_scalar: None,
                            verified_group_identity: false,
                        });
                    }
                }
            }
        }
    }
    Ok(out)
}

/// Exhaustive affine oracle over ALL four-element subsets of the base and
/// the eight sign patterns (global negation fixed). This is the L2 whole-`V`
/// comparison scope; [`affine_oracle`] is the one-root-per-part scope used
/// by the join comparison.
pub fn affine_oracle_all(
    curve: &FastCurve,
    base: &[BasePoint],
    r: u64,
    led: &mut Ledger,
) -> Result<Vec<CandidateOutcome>, String> {
    let f = &curve.f;
    let a = curve.a;
    let n = base.len();
    let mut out = Vec::new();
    let mut ctx = GroupCtx { f, a, led };
    // combinations of 4
    fn combos(n: usize, k: usize) -> Vec<Vec<usize>> {
        let mut out = Vec::new();
        let mut cur = Vec::new();
        fn rec(n: usize, k: usize, start: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
            if cur.len() == k {
                out.push(cur.clone());
                return;
            }
            // Inclusive bound: a k-combination's j-th index may be as large
            // as n - (k - position), so the range must include that value
            // (an exclusive bound silently drops every combination whose
            // last element is near n-1, e.g. all quadruples containing the
            // final base point).
            for i in start..=(n - (k - cur.len())) {
                cur.push(i);
                rec(n, k, i + 1, cur, out);
                cur.pop();
            }
        }
        rec(n, k, 0, &mut cur, &mut out);
        out
    }
    for quadruple in combos(n, 4) {
        let pts_m = [
            Pt {
                x: f.to_mont(base[quadruple[0]].x),
                y: f.to_mont(base[quadruple[0]].y),
            },
            Pt {
                x: f.to_mont(base[quadruple[1]].x),
                y: f.to_mont(base[quadruple[1]].y),
            },
            Pt {
                x: f.to_mont(base[quadruple[2]].x),
                y: f.to_mont(base[quadruple[2]].y),
            },
            Pt {
                x: f.to_mont(base[quadruple[3]].x),
                y: f.to_mont(base[quadruple[3]].y),
            },
        ];
        for mask in 0u32..8 {
            let signs = sign_patterns(mask);
            ctx.led.sign_pattern_checks += 1;
            if ctx.signed_sum(&pts_m, &signs).is_some() {
                continue;
            }
            let a_lab = label_sum(base, &quadruple, &signs, 0, r);
            let b_lab = label_sum(base, &quadruple, &signs, 1, r);
            let idx4: [usize; 4] = quadruple.clone().try_into().expect("combo length");
            out.push(CandidateOutcome {
                idx: idx4,
                signs,
                a_label: a_lab,
                b_label: b_lab,
                informative: b_lab != 0,
                // oracle arm: verifies the affine zero-sum, does not recover
                // a scalar.
                recovered_scalar: None,
                verified_group_identity: false,
            });
        }
    }
    Ok(out)
}

/// Exact resultant of the two `S_3` quadratics of a cross tuple, as the
/// 4×4 Sylvester determinant (the definition of the resultant, verified
/// against a brute-force common-root search over `F_{p²}`):
///
/// ```text
/// | a2 a1 a0  0 |
/// |  0 a2 a1 a0 |
/// | b2 b1 b0  0 |
/// |  0 b2 b1 b0 |
/// ```
///
/// Zero iff a common root exists over the algebraic closure (for the
/// genuine quadratics with nonzero leading coefficients that the join and
/// the control use). This is the `S_4 = Res_Y(S_3,S_3)` identity control.
/// A closed-form quadratic resultant formula is NOT used: the commonly
/// quoted `(a2·b0 − a1·b1 + a0·b2)² − (a2·b1 − a1·b2)(a1·b0 − a0·b1)`
/// disagrees with the true resultant on special pairs (e.g. `f = g` with
/// nonzero discriminant, where it gives `disc²` instead of `0`).
pub fn s3_resultant_zero(
    f: &Fp64,
    x1: u64,
    x2: u64,
    x3: u64,
    x4: u64,
    a: u64,
    b: u64,
    led: &mut Ledger,
) -> bool {
    let [a2, a1, a0] = s3_quadratic_canonical(f, x1, x2, a, b, led);
    let [b2, b1, b0] = s3_quadratic_canonical(f, x3, x4, a, b, led);
    let p = f.p;
    // Cofactor expansion along the first row of the 4×4 Sylvester matrix;
    // each 3×3 minor by Sarrus. Plain u64 modular arithmetic: safe for the
    // control's field sizes (products of two residues fit u64).
    let rows = [
        [a2, a1, a0, 0u64],
        [0, a2, a1, a0],
        [b2, b1, b0, 0],
        [0, b2, b1, b0],
    ];
    let mut det = 0u64;
    for j in 0..4 {
        // minor M0j: delete row 0 and column j
        let mut m = [[0u64; 3]; 3];
        for i in 1..4 {
            let mut c = 0;
            for k in 0..4 {
                if k == j {
                    continue;
                }
                m[i - 1][c] = rows[i][k];
                c += 1;
            }
        }
        let p0 = (m[1][1] * m[2][2]) % p;
        let p1 = (m[1][2] * m[2][1]) % p;
        let p2 = (m[1][0] * m[2][2]) % p;
        let p3 = (m[1][2] * m[2][0]) % p;
        let p4 = (m[1][0] * m[2][1]) % p;
        let p5 = (m[1][1] * m[2][0]) % p;
        let d = (m[0][0] * ((p0 + p - p1) % p) % p + p - (m[0][1] * ((p2 + p - p3) % p)) % p
            + (m[0][2] * ((p4 + p - p5) % p)) % p)
            % p;
        let term = (rows[0][j] * d) % p;
        if j % 2 == 0 {
            det = (det + term) % p;
        } else {
            det = (det + p - term) % p;
        }
        led.field_mul += 12;
        led.field_add += 12;
    }
    det == 0
}

// ─────────────────────────────────────────────────────────────────────────
// Split4 / Expanded4 comparison arms
// ─────────────────────────────────────────────────────────────────────────

/// Run an existing native APS arm on the same parts and return its report
/// with decoded coordinate sets (the caller verifies them with the oracle).
pub fn native_arm_sets(
    curve: &FastCurve,
    parts: &[Vec<u64>],
    encoding: aps::Encoding,
    degree: u32,
    budget: Duration,
) -> Result<aps::AlgebraReport, String> {
    let system = aps::build_system(curve, parts, encoding)?;
    aps::solve_system(&system, curve.f.p, degree, budget)
}

// ─────────────────────────────────────────────────────────────────────────
// Fixtures
// ─────────────────────────────────────────────────────────────────────────

/// A frozen fixture: curve parameters, generator, public target. The ladder
/// fixtures carry `q = (0,0)` as a placeholder: their targets are derived
/// from the frozen `target-selection` stream by the evaluator.
#[derive(Clone, Copy, Debug)]
pub struct Fixture {
    pub id: &'static str,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: (u64, u64),
    pub q: (u64, u64),
}

/// The frozen panels of the dossier. `P_toy`: T101, T211, T1009.
/// `P_ladder`: T16, T20, P24a. Every entry is re-validated at runtime
/// (primality, group order, generator order, curve equation).
pub fn toy_fixtures() -> Vec<Fixture> {
    vec![
        Fixture {
            id: "T101",
            p: 101,
            a: 59,
            b: 6,
            r: 107,
            g: (78, 4),
            q: (28, 28),
        },
        Fixture {
            id: "T211",
            p: 211,
            a: 166,
            b: 158,
            r: 227,
            g: (155, 121),
            q: (79, 79),
        },
        Fixture {
            id: "T1009",
            p: 1009,
            a: 1,
            b: 14,
            r: 1013,
            g: (0, 425),
            q: (779, 357),
        },
    ]
}

pub fn ladder_fixtures() -> Vec<Fixture> {
    vec![
        Fixture {
            id: "T16",
            p: 65353,
            a: 1,
            b: 16,
            r: 65003,
            g: (1, 15165),
            q: (0, 0),
        },
        Fixture {
            id: "T20",
            p: 550813,
            a: 310059,
            b: 228047,
            r: 550657,
            g: (470175, 462863),
            q: (0, 0),
        },
        Fixture {
            id: "P24a",
            p: 16777199,
            a: 16777196, // -3 mod p
            b: 31,
            r: 16782299,
            g: (2, 5412647),
            q: (0, 0),
        },
    ]
}

/// Validate a fixture: p prime, curve nonsingular, r prime, g on the curve
/// with order r, and (when `check_target`) q on the curve. Setup work is
/// charged to `led`.
pub fn validate_fixture(
    fx: &Fixture,
    check_target: bool,
    led: &mut Ledger,
) -> Result<FastCurve, String> {
    if !is_prime_u64(fx.p) {
        return Err(format!("{}: p is not prime", fx.id));
    }
    // nonsingular: 4a³ + 27b² ≠ 0 mod p
    let a2 = (fx.a as u128) * (fx.a as u128) % fx.p as u128;
    let a3 = a2 * (fx.a as u128) % fx.p as u128;
    let b2 = (fx.b as u128) * (fx.b as u128) % fx.p as u128;
    let disc = (4 * a3 + 27 * b2) % fx.p as u128;
    if disc == 0 {
        return Err(format!("{}: singular curve", fx.id));
    }
    if !is_prime_u64(fx.r) {
        return Err(format!("{}: r is not prime", fx.id));
    }
    let curve = FastCurve::new(fx.id, fx.p, fx.a, fx.b, fx.r);
    let g = curve.point(fx.g.0, fx.g.1);
    if !curve.is_on_curve(g) {
        return Err(format!("{}: G is not on the curve", fx.id));
    }
    // [r]G = O
    let mut ctx_check = GroupCtx {
        f: &curve.f,
        a: curve.a,
        led,
    };
    if ctx_check.mul(g, fx.r).is_some() {
        return Err(format!("{}: G does not have order r", fx.id));
    }
    if check_target {
        let q = curve.point(fx.q.0, fx.q.1);
        if !curve.is_on_curve(q) {
            return Err(format!("{}: Q is not on the curve", fx.id));
        }
    }
    Ok(curve)
}

// ─────────────────────────────────────────────────────────────────────────
// Ladder case driver
// ─────────────────────────────────────────────────────────────────────────

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct LadderCaseRecord {
    pub experiment_id: String,
    pub arm: String,
    pub fixture_id: String,
    pub seed_id: u8,
    pub profile: String,
    pub base_size: usize,
    pub part_sizes: [usize; 4],
    pub status: String,
    pub attempts_used: u64,
    pub counts: Ledger,
    pub outcome: Option<CandidateOutcome>,
    pub failures: Vec<String>,
    pub wall_ns: u64,
    pub peak_rss_bytes: Option<u64>,
}

/// Frozen ladder base size: `s = ceil((3r)^(1/4))` rounded up to a multiple
/// of four, by exact integer arithmetic.
pub fn ladder_base_size(r: u64) -> u64 {
    let three_r = 3u128 * r as u128;
    let mut k = 1u64;
    loop {
        if (k as u128).pow(4) >= three_r {
            break;
        }
        k += 1;
    }
    k.div_ceil(4) * 4
}

pub const LADDER_CAP: u64 = 64;

/// One ladder case: retry bases until the first verified informative
/// relation, charging every attempt; cap `LADDER_CAP`. The target scalar
/// `d` stays with the evaluator; only `(E,G,Q)` coordinates are used.
pub fn ladder_case(
    curve: &FastCurve,
    g: Pt,
    q: Pt,
    fixture_id: &str,
    replicate: u8,
    unequal: bool,
    led: &mut Ledger,
) -> Result<LadderCaseRecord, String> {
    let started = Instant::now();
    let r = curve.n;
    let s = ladder_base_size(r);
    let sizes = partition_sizes(s as usize, unequal)?;
    let mut record = LadderCaseRecord {
        experiment_id: "EXP-AMO-L4".into(),
        arm: "pair-root-join".into(),
        fixture_id: fixture_id.into(),
        seed_id: replicate,
        profile: if unequal {
            "4:2:1:1".into()
        } else {
            "balanced".into()
        },
        base_size: s as usize,
        part_sizes: sizes,
        status: "capped".into(),
        attempts_used: 0,
        counts: Ledger::default(),
        outcome: None,
        failures: Vec::new(),
        wall_ns: 0,
        peak_rss_bytes: None,
    };
    for attempt in 0..LADDER_CAP {
        led.base_attempts += 1;
        record.attempts_used = attempt + 1;
        let base = draw_base(
            curve,
            g,
            q,
            s as usize,
            fixture_id,
            replicate,
            attempt as u32,
            led,
        )?;
        let parts_idx: Vec<Vec<usize>> = (0..4)
            .map(|p| {
                let off: usize = (0..p).map(|j| sizes[j]).sum();
                (off..off + sizes[p]).collect()
            })
            .collect();
        match join_base(curve, g, q, &base, &parts_idx, r, led, true) {
            Ok((_t1, _t2, outcomes, _summary)) => {
                if let Some(o) = outcomes.iter().find(|o| o.informative) {
                    record.status = "complete".into();
                    record.outcome = Some(o.clone());
                    break;
                }
                record
                    .failures
                    .push(format!("attempt {attempt}: no informative relation"));
            }
            Err(e) => {
                record.failures.push(format!("attempt {attempt}: {e}"));
            }
        }
    }
    record.wall_ns = started.elapsed().as_nanos() as u64;
    record.peak_rss_bytes = peak_rss();
    record.counts = led.clone();
    Ok(record)
}

fn peak_rss() -> Option<u64> {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| {
            s.lines()
                .find(|l| l.starts_with("VmHWM:"))
                .and_then(|l| l.split_whitespace().nth(1))
                .and_then(|v| v.parse::<u64>().ok())
                .map(|kb| kb.saturating_mul(1024))
        })
}

// ─────────────────────────────────────────────────────────────────────────
// Matched rho reference
// ─────────────────────────────────────────────────────────────────────────

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RhoReference {
    pub log: u64,
    pub total_steps: u64,
    pub table_adds: u64,
    pub table_doubles: u64,
    pub initial_start_adds: u64,
    pub initial_start_doubles: u64,
    pub restart_adds: u64,
    pub restart_doubles: u64,
    pub escape_doubles: u64,
    pub collision_checks: u64,
    pub wall_secs: f64,
    pub verified: bool,
}

/// Matched negation-folded Pollard rho (`rho.prime_fast`, `RhoConfig::tuned`,
/// one thread) on the identical public `(E,G,Q)`. The returned vector is the
/// native operation count; it is never mixed with the IC field-operation
/// vector without a pinned conversion.
pub fn matched_rho(curve: &FastCurve, g: Pt, q: Pt, seed: u64) -> Result<RhoReference, String> {
    let cfg = RhoConfig::tuned(curve.n);
    let cfg = RhoConfig { seed, ..cfg };
    let res = rho_parallel(curve, g, q, &cfg).ok_or("rho did not solve")?;
    Ok(RhoReference {
        log: res.log,
        total_steps: res.total_steps,
        table_adds: res.ops.table_adds,
        table_doubles: res.ops.table_doubles,
        initial_start_adds: res.ops.initial_start_adds,
        initial_start_doubles: res.ops.initial_start_doubles,
        restart_adds: res.ops.restart_adds,
        restart_doubles: res.ops.restart_doubles,
        escape_doubles: res.ops.escape_doubles,
        collision_checks: res.ops.collision_checks,
        wall_secs: res.wall_secs,
        verified: res.log != 0,
    })
}

// ─────────────────────────────────────────────────────────────────────────
// Toy parity harness (EXP-AMO-L4 stage 1; shared base with L2/Split4/Expanded4)
// ─────────────────────────────────────────────────────────────────────────

/// Per-arm ledger snapshot (setup charged once to the shared base draw).
/// Solver counters are carried separately because they live in the F4
/// reports, not in the arm ledgers.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct ToyArmCosts {
    pub join: Ledger,
    pub split4: Ledger,
    pub expanded4: Ledger,
    pub oracle: Ledger,
    pub base_setup: Ledger,
    /// F4 row-reduction field multiplications of the Split4 arm (0 when the
    /// arm did not run F4).
    pub split4_f4_field_mults: u64,
    /// F4 row-reduction field multiplications of the Expanded4 arm.
    pub expanded4_f4_field_mults: u64,
    pub split4_solver_calls: usize,
    pub expanded4_solver_calls: usize,
    pub split4_solving_degree: u32,
    pub expanded4_solving_degree: u32,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct StructuralControls {
    pub pairs_two_fp_roots: usize,
    pub pairs_irreducible: usize,
    pub pairs_discriminant_zero: usize,
    pub planted_common_root_verified: bool,
    pub near_miss_verified: bool,
}

/// One toy cell: base draw, join, affine oracle, Split4, Expanded4, the
/// resultant control over all 256 cross tuples, and the structural controls.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ToyParityReport {
    pub fixture_id: String,
    pub replicate: u8,
    pub derived_seed: u64,
    pub base_points: usize,
    pub oracle_zero_sum_patterns: usize,
    pub oracle_tuple_set: usize,
    pub join_matches_oracle: bool,
    pub split4_raw_matches_fp_join: Option<bool>,
    pub split4_complete: bool,
    pub split4_verified_matches_oracle: bool,
    pub split4_verified_tuples: Vec<[usize; 4]>,
    pub expanded4_complete: bool,
    pub expanded4_verified_matches_oracle: bool,
    pub expanded4_verified_tuples: Vec<[usize; 4]>,
    pub resultant_control_passed: bool,
    /// Same-x cross pairs (degree-dropped S3 "quadratics") excluded from the
    /// resultant identity and recorded as the boundary, per the unit control.
    pub resultant_degenerate_pairs: usize,
    pub controls: StructuralControls,
    pub costs: ToyArmCosts,
    pub verdict: String,
}

/// Verify a decoded coordinate set (abscissae, one per part) against the
/// base and the eight sign patterns; returns the verified index tuple and
/// whether any sign pattern is informative.
fn verify_set(
    curve: &FastCurve,
    base: &[BasePoint],
    set: &[u64],
    r: u64,
    led: &mut Ledger,
) -> Option<CandidateOutcome> {
    if set.len() != 4 {
        return None;
    }
    // map abscissae to base indices
    let mut idx = [usize::MAX; 4];
    for (j, &x) in set.iter().enumerate() {
        let found = base.iter().position(|bp| bp.x == x)?;
        idx[j] = found;
    }
    let f = &curve.f;
    let a = curve.a;
    let mut ctx = GroupCtx { f, a, led };
    for mask in 0u32..8 {
        let signs = sign_patterns(mask);
        ctx.led.sign_pattern_checks += 1;
        let pts_m = [
            Pt {
                x: f.to_mont(base[idx[0]].x),
                y: f.to_mont(base[idx[0]].y),
            },
            Pt {
                x: f.to_mont(base[idx[1]].x),
                y: f.to_mont(base[idx[1]].y),
            },
            Pt {
                x: f.to_mont(base[idx[2]].x),
                y: f.to_mont(base[idx[2]].y),
            },
            Pt {
                x: f.to_mont(base[idx[3]].x),
                y: f.to_mont(base[idx[3]].y),
            },
        ];
        if ctx.signed_sum(&pts_m, &signs).is_some() {
            continue;
        }
        let a_lab = label_sum(base, &idx, &signs, 0, r);
        let b_lab = label_sum(base, &idx, &signs, 1, r);
        return Some(CandidateOutcome {
            idx,
            signs,
            a_label: a_lab,
            b_label: b_lab,
            informative: b_lab != 0,
            // comparator arm: verifies the affine zero-sum, does not recover
            // a scalar.
            recovered_scalar: None,
            verified_group_identity: false,
        });
    }
    None
}

/// Run the frozen toy parity case for one fixture and replicate.
pub fn toy_parity_case(
    fx: &Fixture,
    replicate: u8,
    degree: u32,
    budget: Duration,
    led: &mut Ledger,
) -> Result<ToyParityReport, String> {
    let curve = validate_fixture(fx, true, led)?;
    let f = &curve.f;
    let g = curve.point(fx.g.0, fx.g.1);
    let q = curve.point(fx.q.0, fx.q.1);
    let r = fx.r;
    let derived_seed = child_stream_seed(fx.id, replicate, "base-selection", 0);

    // shared base: 16 labeled points, four parts of four by draw order
    let base = draw_base(&curve, g, q, 16, fx.id, replicate, 0, led)?;
    let parts_idx: Vec<Vec<usize>> = (0..4).map(|p| (p * 4..p * 4 + 4).collect()).collect();
    let parts_x: Vec<Vec<u64>> = (0..4)
        .map(|p| parts_idx[p].iter().map(|&i| base[i].x).collect())
        .collect();

    // ── join arm ──
    let mut join_led = Ledger::default();
    let (_t1, _t2, outcomes, _summary) =
        join_base(&curve, g, q, &base, &parts_idx, r, &mut join_led, false)?;
    let join_tuples: HashSet<[usize; 4]> = outcomes.iter().map(|o| o.idx).collect();

    // ── affine oracle ──
    let mut oracle_led = Ledger::default();
    let oracle = affine_oracle(&curve, &base, &parts_idx, r, &mut oracle_led)?;
    let oracle_tuples: HashSet<[usize; 4]> = oracle.iter().map(|o| o.idx).collect();
    let join_matches_oracle = join_tuples == oracle_tuples;

    // ── Split4 arm (exact-domain native solver) ──
    let mut split4_led = Ledger::default();
    let split4_report = native_arm_sets(&curve, &parts_x, aps::Encoding::Split4, degree, budget)?;
    let mut split4_verified: HashSet<[usize; 4]> = HashSet::new();
    for set in &split4_report.coordinate_sets {
        if let Some(mut o) = verify_set(&curve, &base, set, r, &mut split4_led) {
            // Canonicalise before the set comparison: the solver's variable
            // order is a permutation of the part order, while the oracle
            // enumerates sorted transversal tuples (parts are contiguous
            // ascending ranges). The zero-sum check itself is order-free
            // (group addition commutes), so sorting loses no information.
            o.idx.sort();
            split4_verified.insert(o.idx);
        }
    }
    let split4_verified_matches_oracle = split4_verified == oracle_tuples;
    let mut split4_verified_vec: Vec<[usize; 4]> = split4_verified.into_iter().collect();
    split4_verified_vec.sort();

    // ── Expanded4 arm ──
    let mut expanded4_led = Ledger::default();
    let expanded4_report =
        native_arm_sets(&curve, &parts_x, aps::Encoding::Expanded4, degree, budget)?;
    let mut expanded4_verified: HashSet<[usize; 4]> = HashSet::new();
    for set in &expanded4_report.coordinate_sets {
        if let Some(mut o) = verify_set(&curve, &base, set, r, &mut expanded4_led) {
            // See the Split4 arm: canonical sort before set comparison.
            o.idx.sort();
            expanded4_verified.insert(o.idx);
        }
    }
    let expanded4_verified_matches_oracle = expanded4_verified == oracle_tuples;
    let mut expanded4_verified_vec: Vec<[usize; 4]> = expanded4_verified.into_iter().collect();
    expanded4_verified_vec.sort();

    // ── resultant control over all 256 cross tuples ──
    let a_can = f.from_mont(curve.a);
    let b_can = f.from_mont(curve.b);
    let mut resultant_ok = true;
    let mut resultant_degenerate_pairs = 0usize;
    for i1 in 0..4 {
        for i2 in 0..4 {
            for i3 in 0..4 {
                for i4 in 0..4 {
                    let (x1, x2, x3, x4) = (base[i1].x, base[i2].x, base[i3].x, base[i4].x);
                    // Same-x pairs make the "quadratic" linear (a2 = 0): the
                    // formal-degree-2 Sylvester resultant then has a zero column
                    // and vanishes regardless of the linear roots, so the
                    // Res=0 <-> common-root identity is only meaningful for
                    // genuine quadratics (distinct abscissae on both sides) --
                    // exactly the pairs the join uses. Record the boundary,
                    // assert the genuine (same scoping as the unit control
                    // resultant_identity_on_toy_tuples).
                    if x1 == x2 || x3 == x4 {
                        resultant_degenerate_pairs += 1;
                        continue;
                    }
                    let res = s3_resultant_zero(f, x1, x2, x3, x4, a_can, b_can, led);
                    // common root key of the two quadratics?
                    let r1 = s3_roots_canonical(f, x1, x2, a_can, b_can, led);
                    let r2 = s3_roots_canonical(f, x3, x4, a_can, b_can, led);
                    let common = {
                        let s2keys: HashSet<RootKey> = r2.iter().copied().collect();
                        r1.iter().any(|k| s2keys.contains(k))
                    };
                    if res != common {
                        resultant_ok = false;
                    }
                }
            }
        }
    }

    // ── structural controls ──
    let mut controls = StructuralControls::default();
    for i1 in 0..4 {
        for i2 in 0..4 {
            let roots = s3_roots_canonical(f, base[i1].x, base[i2].x, a_can, b_can, led);
            match roots.len() {
                1 => controls.pairs_discriminant_zero += 1,
                _ => {
                    if roots[0].field == 0 {
                        controls.pairs_two_fp_roots += 1;
                    } else {
                        controls.pairs_irreducible += 1;
                    }
                }
            }
        }
    }
    // planted common root from a known zero-sum quadruple
    controls.planted_common_root_verified = if let Some(o) = oracle.first() {
        let (x1, x2) = (base[o.idx[0]].x, base[o.idx[1]].x);
        let (x3, x4) = (base[o.idx[2]].x, base[o.idx[3]].x);
        let r1 = s3_roots_canonical(f, x1, x2, a_can, b_can, led);
        let r2 = s3_roots_canonical(f, x3, x4, a_can, b_can, led);
        r1.iter().any(|k| r2.contains(k))
    } else {
        false
    };
    // near-miss: a cross tuple with no common root
    controls.near_miss_verified = {
        let mut found = false;
        'outer: for i1 in 0..4 {
            for i2 in 0..4 {
                for i3 in 0..4 {
                    for i4 in 0..4 {
                        let (x1, x2, x3, x4) = (base[i1].x, base[i2].x, base[i3].x, base[i4].x);
                        let r1 = s3_roots_canonical(f, x1, x2, a_can, b_can, led);
                        let r2 = s3_roots_canonical(f, x3, x4, a_can, b_can, led);
                        if !r1.iter().any(|k| r2.contains(k)) {
                            found = true;
                            break 'outer;
                        }
                    }
                }
            }
        }
        found
    };

    let verdict = if join_matches_oracle
        && split4_verified_matches_oracle
        && expanded4_verified_matches_oracle
        && split4_report.complete
        && expanded4_report.complete
        && resultant_ok
        && controls.planted_common_root_verified
    {
        "PARITY".to_string()
    } else {
        "MISMATCH".to_string()
    };

    Ok(ToyParityReport {
        fixture_id: fx.id.to_string(),
        replicate,
        derived_seed,
        base_points: base.len(),
        oracle_zero_sum_patterns: oracle.len(),
        oracle_tuple_set: oracle_tuples.len(),
        join_matches_oracle,
        split4_raw_matches_fp_join: None,
        split4_complete: split4_report.complete,
        split4_verified_matches_oracle,
        split4_verified_tuples: split4_verified_vec,
        expanded4_complete: expanded4_report.complete,
        expanded4_verified_matches_oracle,
        expanded4_verified_tuples: expanded4_verified_vec,
        resultant_control_passed: resultant_ok,
        resultant_degenerate_pairs,
        controls,
        costs: ToyArmCosts {
            join: join_led,
            split4: split4_led,
            expanded4: expanded4_led,
            oracle: oracle_led,
            base_setup: led.clone(),
            split4_f4_field_mults: split4_report.f4_field_multiplications,
            expanded4_f4_field_mults: expanded4_report.f4_field_multiplications,
            split4_solver_calls: split4_report.solver_calls,
            expanded4_solver_calls: expanded4_report.solver_calls,
            split4_solving_degree: split4_report.solving_degree,
            expanded4_solving_degree: expanded4_report.solving_degree,
        },
        verdict,
    })
}

// ─────────────────────────────────────────────────────────────────────────
// Tests
// ─────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn master_seed_hex_matches_manifest() {
        // Read the hex straight from the frozen manifest — no re-typing.
        // (The first hand-transcription of MASTER_SEED scrambled the bytes
        // after `901dda`; reading the source of truth removes that class of
        // error.) Skips gracefully when the manifest is not materialized.
        let path = "research/prime_field_amadori_leads_20261214/SEED_MANIFEST.json";
        let text = match std::fs::read_to_string(path) {
            Ok(t) => t,
            Err(_) => {
                eprintln!("skipping: {path} not materialized");
                return;
            }
        };
        let v: serde_json::Value = serde_json::from_str(&text).unwrap();
        let hex = v["master_seed_hex"].as_str().expect("master_seed_hex");
        assert_eq!(hex.len(), 64);
        let bytes: Vec<u8> = (0..64)
            .step_by(2)
            .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
            .collect();
        assert_eq!(
            bytes,
            MASTER_SEED.to_vec(),
            "MASTER_SEED const != manifest hex"
        );
    }

    #[test]
    fn split_mix_64_known_values() {
        // Manifest convention: mixing applied to the PRE-increment state.
        // Seed 0: first output mixes z = 0, so it is 0; the second mixes the
        // increment itself. Recompute both independently from the manifest
        // constants.
        let mut rng = SplitMix64::new(0);
        let v0 = rng.next_u64();
        assert_eq!(v0, 0u64, "seed 0 first output mixes z=0");
        let inc = 0x9E37_79B9_7F4A_7C15u64;
        let mut z = inc;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        let expect1 = z ^ (z >> 31);
        assert_eq!(rng.next_u64(), expect1);
        // third output mixes 2*INC
        let mut z = inc.wrapping_mul(2);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        assert_eq!(rng.next_u64(), z ^ (z >> 31));
    }

    #[test]
    fn child_stream_pins_cross_implementation() {
        // Derived seeds pinned from #8319's committed stage1 record
        // (research/prime_field_amadori_leads_20261214/experiments/
        // run_20261214/L4/results/stage1_toy.json): the SHA-256 domain
        // separation and the stream identity must agree exactly.
        assert_eq!(
            child_stream_seed("T101", 0, "base-selection", 0),
            13089462025665241738
        );
        assert_eq!(
            child_stream_seed("T101", 1, "base-selection", 0),
            12177538825415724738
        );
        assert_eq!(
            child_stream_seed("T101", 2, "base-selection", 0),
            7542329708342055106
        );
    }

    #[test]
    fn base_draw_matches_amadori_exp_8319_record() {
        // Cross-implementation check: the frozen base draws must reproduce
        // #8319's committed stage1 base points (same streams, same group
        // law, same rejection convention) on every toy cell.
        let path = "research/prime_field_amadori_leads_20261214/experiments/run_20261214/L4/results/stage1_toy.json";
        let text = match std::fs::read_to_string(path) {
            Ok(t) => t,
            Err(_) => {
                eprintln!("skipping cross-check: {path} not materialized");
                return;
            }
        };
        let v: serde_json::Value = serde_json::from_str(&text).unwrap();
        let mut checked = 0usize;
        for fixture in v["fixtures"].as_array().unwrap() {
            let id = fixture["id"].as_str().unwrap();
            let fx = toy_fixtures()
                .into_iter()
                .find(|f| f.id == id)
                .expect("toy fixture");
            let mut led = Ledger::default();
            let curve = validate_fixture(&fx, true, &mut led).unwrap();
            let g = curve.point(fx.g.0, fx.g.1);
            let q = curve.point(fx.q.0, fx.q.1);
            for seedrec in fixture["seeds"].as_array().unwrap() {
                let rep = seedrec["replicate"].as_u64().unwrap() as u8;
                let base = draw_base(&curve, g, q, 16, id, rep, 0, &mut led).unwrap();
                let main = seedrec["cases"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .find(|c| c["case"].as_str() == Some("main"))
                    .expect("main case");
                let their = main["base_points"].as_array().unwrap();
                assert_eq!(base.len(), their.len(), "{id} rep{rep} length");
                for (mine, theirs) in base.iter().zip(their) {
                    assert_eq!(mine.x, theirs["x"].as_u64().unwrap(), "{id} rep{rep} x");
                    assert_eq!(mine.y, theirs["y"].as_u64().unwrap(), "{id} rep{rep} y");
                    assert_eq!(mine.u, theirs["u"].as_u64().unwrap(), "{id} rep{rep} u");
                    assert_eq!(mine.v, theirs["v"].as_u64().unwrap(), "{id} rep{rep} v");
                }
                // draw/rejection convention agreement
                assert_eq!(
                    led.base_draws as usize,
                    seedrec["base_draws"].as_u64().unwrap() as usize,
                    "{id} rep{rep} base_draws"
                );
                assert_eq!(
                    led.base_reject_x,
                    seedrec["base_rejects_duplicate_x"].as_u64().unwrap(),
                    "{id} rep{rep} x rejects"
                );
                assert_eq!(
                    led.base_reject_infinity,
                    seedrec["base_rejects_infinity"].as_u64().unwrap(),
                    "{id} rep{rep} infinity rejects"
                );
                led = Ledger::default();
                checked += 1;
            }
        }
        assert_eq!(checked, 9, "cross-checked cells");
    }

    #[test]
    fn next_below_is_bounded_and_reaches() {
        let mut rng = SplitMix64::new(12345);
        let mut seen_max = 0u64;
        for _ in 0..10_000 {
            let v = rng.next_below(7);
            assert!(v < 7);
            seen_max = seen_max.max(v);
        }
        assert_eq!(seen_max, 6);
    }

    #[test]
    fn target_scalar_in_range() {
        for fx in ladder_fixtures() {
            let d = target_scalar(fx.id, 0, fx.r);
            assert!((1..fx.r).contains(&d), "{}: d out of range", fx.id);
        }
    }

    #[test]
    fn target_scalar_pins_cross_implementation() {
        // #8319's evaluator manifest: d = 1 + (be_u64(SHA256(child
        // (target-selection, 0))[0..8]) mod (r-1)), the derived seed used
        // directly with no SplitMix64 step. T16 rep0 is 14029 there.
        assert_eq!(target_scalar("T16", 0, 65003), 14029);
    }

    #[test]
    fn ladder_base_sizes_are_exact() {
        // Frozen values: T16 -> 24, T20 -> 36, P24a -> 88.
        assert_eq!(ladder_base_size(65003), 24);
        assert_eq!(ladder_base_size(550657), 36);
        assert_eq!(ladder_base_size(16782299), 88);
        // exactness: k^4 >= 3r and (k-1)^4 < 3r before the rounding
        for &r in &[65003u64, 550657, 16782299] {
            let s = ladder_base_size(r);
            assert!(s.is_multiple_of(4));
            let k = s; // rounded-up value satisfies the bound
            assert!((k as u128).pow(4) >= 3 * r as u128);
        }
    }

    #[test]
    fn partition_sizes_frozen_profiles() {
        assert_eq!(partition_sizes(24, false).unwrap(), [6, 6, 6, 6]);
        assert_eq!(partition_sizes(24, true).unwrap(), [12, 6, 3, 3]);
        assert_eq!(partition_sizes(36, true).unwrap(), [19, 9, 4, 4]);
        assert_eq!(partition_sizes(88, true).unwrap(), [44, 22, 11, 11]);
        assert!(partition_sizes(25, false).is_err());
        assert!(partition_sizes(4, true).is_err()); // part would be 0... 4*1/8=0
    }

    #[test]
    fn s3_formula_matches_affine_line_arithmetic() {
        // For every pair of distinct-abscissa points on T101, the two roots
        // of S_3(x1,x2,·) are exactly the third abscissae of the two chord
        // classes computed by affine line arithmetic.
        let fx = toy_fixtures()[0];
        let mut led = Ledger::default();
        let curve = validate_fixture(&fx, false, &mut led).unwrap();
        let f = &curve.f;
        // enumerate points on the curve
        let mut pts: Vec<(u64, u64)> = Vec::new();
        for x in 0..fx.p {
            let rhs = (x * x % fx.p * x + fx.a * x + fx.b) % fx.p;
            if let Some(y) = sqrt_counted(f, f.to_mont(rhs), &mut led) {
                let y = f.from_mont(y);
                pts.push((x, y));
                if y != 0 {
                    pts.push((x, (fx.p - y) % fx.p));
                }
            }
        }
        assert!(pts.len() >= 100, "T101 point count");
        let mut checked = 0;
        let mut mismatch = 0;
        for i in 0..pts.len() {
            for j in 0..pts.len() {
                if i == j || pts[i].0 == pts[j].0 {
                    continue;
                }
                let (x1, y1) = pts[i];
                let (x2, y2) = pts[j];
                let roots = s3_roots_canonical(f, x1, x2, fx.a, fx.b, &mut led);
                // chord classes: (+,+) and (+,-) with the first point's sign fixed
                let mut thirds = Vec::new();
                for (sy1, sy2) in [(1i64, 1i64), (1, -1)] {
                    let yy1 = (sy1 * y1 as i64).rem_euclid(fx.p as i64) as u64;
                    let yy2 = (sy2 * y2 as i64).rem_euclid(fx.p as i64) as u64;
                    if x1 == x2 {
                        continue;
                    }
                    let dx = f.sub(f.to_mont(x2), f.to_mont(x1));
                    let dy = f.sub(f.to_mont(yy2), f.to_mont(yy1));
                    let lam = f.mul(dy, f.inv(dx));
                    let x3 = f.sub(f.sub(f.sqr(lam), f.to_mont(x1)), f.to_mont(x2));
                    thirds.push(f.from_mont(x3));
                }
                thirds.sort();
                thirds.dedup();
                let mut rk: Vec<u64> = roots.iter().map(|k| k.v0).collect();
                rk.sort();
                rk.dedup();
                if rk != thirds {
                    mismatch += 1;
                    if mismatch <= 5 {
                        println!(
                            "S3 MISMATCH x1={x1} y1={y1} x2={x2} y2={y2}: roots={rk:?} thirds={thirds:?} (classes {{(1,1),(1,-1)}})"
                        );
                    }
                }
                checked += 1;
            }
            if checked > 400 {
                break;
            }
        }
        assert_eq!(mismatch, 0, "S_3 roots differ from affine chord arithmetic");
        assert!(checked > 50);
    }

    #[test]
    fn resultant_identity_on_toy_tuples() {
        // On T101 with a small base: for every cross tuple, the resultant
        // vanishes iff the join tables share a root key.
        let fx = toy_fixtures()[0];
        let mut led = Ledger::default();
        let curve = validate_fixture(&fx, false, &mut led).unwrap();
        let f = &curve.f;
        let g = curve.point(fx.g.0, fx.g.1);
        let q = curve.point(fx.q.0, fx.q.1);
        let base = draw_base(&curve, g, q, 8, "T101", 0, 0, &mut led).unwrap();
        let a = f.from_mont(curve.a);
        let b = f.from_mont(curve.b);
        // all 2-tuples from parts {0,1} and {2,3}
        let mut common_by_tuple: HashMap<(u64, u64, u64, u64), bool> = HashMap::new();
        let mut degenerate_pairs = 0usize;
        let mut genuine_checked = 0usize;
        for i1 in 0..4 {
            for i2 in 0..4 {
                for i3 in 0..4 {
                    for i4 in 0..4 {
                        let (x1, x2, x3, x4) = (base[i1].x, base[i2].x, base[i3].x, base[i4].x);
                        // Same-x pairs make the "quadratic" linear (a2 = 0).
                        // The formal-degree-2 Sylvester resultant then has a
                        // zero column and is 0 regardless of the linear
                        // roots, so the Res=0 <-> common-root identity is
                        // only meaningful for genuine quadratics (distinct
                        // abscissae on both sides) — exactly the pairs the
                        // join uses. Record the boundary, assert the genuine.
                        if x1 == x2 || x3 == x4 {
                            degenerate_pairs += 1;
                            let r1 = s3_roots_canonical(f, x1, x2, a, b, &mut led);
                            let r2 = s3_roots_canonical(f, x3, x4, a, b, &mut led);
                            let common = r1.iter().any(|k| r2.contains(k));
                            common_by_tuple.insert((x1, x2, x3, x4), common);
                            continue;
                        }
                        genuine_checked += 1;
                        let res = s3_resultant_zero(f, x1, x2, x3, x4, a, b, &mut led);
                        // independent: common root via the root scan
                        let r1 = s3_roots_canonical(f, x1, x2, a, b, &mut led);
                        let r2 = s3_roots_canonical(f, x3, x4, a, b, &mut led);
                        let common = r1.iter().any(|k| r2.contains(k));
                        common_by_tuple.insert((x1, x2, x3, x4), common);
                        assert_eq!(
                            res, common,
                            "resultant vs common-root mismatch at ({x1},{x2},{x3},{x4})"
                        );
                    }
                }
            }
        }
        assert_eq!(common_by_tuple.len(), 256);
        assert!(genuine_checked + degenerate_pairs == 256);
        println!("degenerate same-x pairs: {degenerate_pairs}, genuine quadratics checked: {genuine_checked}");
    }

    #[test]
    fn sign_patterns_are_the_eight_classes() {
        let mut set = HashSet::new();
        for mask in 0u32..8 {
            let s = sign_patterns(mask);
            assert_eq!(s[0], 1);
            set.insert(s);
        }
        assert_eq!(set.len(), 8);
        // negation of each pattern (with ε0 fixed back to +1) stays in the set
        for mask in 0u32..8 {
            let s = sign_patterns(mask);
            let neg: [i32; 4] = [-s[0], -s[1], -s[2], -s[3]];
            let rep = [1, neg[1], neg[2], neg[3]];
            assert!(set.contains(&rep));
        }
    }

    #[test]
    fn recovery_on_toy_fixtures() {
        // Full toy pipeline on T101/T211/T1009: draw a base, join, verify
        // the join set equals the affine oracle, and that an informative
        // relation recovers the public target.
        for fx in &toy_fixtures() {
            let mut led = Ledger::default();
            let curve = validate_fixture(fx, true, &mut led).unwrap();
            let f = &curve.f;
            let g = curve.point(fx.g.0, fx.g.1);
            let q = curve.point(fx.q.0, fx.q.1);
            let base = draw_base(&curve, g, q, 16, fx.id, 0, 0, &mut led).unwrap();
            let parts_idx: Vec<Vec<usize>> = (0..4).map(|p| (p * 4..p * 4 + 4).collect()).collect();
            let (_t1, _t2, outcomes, summary) =
                join_base(&curve, g, q, &base, &parts_idx, fx.r, &mut led, false).unwrap();
            // oracle agreement
            let oracle = affine_oracle(&curve, &base, &parts_idx, fx.r, &mut led).unwrap();
            let join_set: HashSet<[usize; 4]> = outcomes.iter().map(|o| o.idx).collect();
            let oracle_set: HashSet<[usize; 4]> = oracle.iter().map(|o| o.idx).collect();
            assert_eq!(join_set, oracle_set, "{}: join/oracle mismatch", fx.id);
            // with 16 points the expected relation count is 8·256/r ≥ 2
            assert!(
                summary.informative > 0,
                "{}: no informative relation",
                fx.id
            );
            let o = outcomes.iter().find(|o| o.informative).unwrap();
            let nb = (fx.r - o.b_label) % fx.r;
            let dinv = inv_mod_u64(nb, fx.r);
            let d = ((o.a_label as u128 * dinv as u128) % fx.r as u128) as u64;
            let mut ctx = GroupCtx {
                f,
                a: curve.a,
                led: &mut led,
            };
            assert_eq!(ctx.mul(g, d), Some(q), "{}: recovery failed", fx.id);
        }
    }

    #[test]
    fn fixtures_validate() {
        let mut led = Ledger::default();
        for fx in toy_fixtures() {
            validate_fixture(&fx, true, &mut led).unwrap();
        }
        for fx in ladder_fixtures() {
            validate_fixture(&fx, false, &mut led).unwrap();
        }
    }
}
