//! EXP-AMO-L2B — native non-F4 solver for the L2 Riemann–Roch divisor link
//! system (frozen protocol:
//! `research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L2B-PROTOCOL.md`).
//!
//! The frozen L2 formulation decided the link system with F4; the measured
//! clean negative put 99.8% of the charged cost in the F4 row-reduction
//! stage. This module decides the *same* system natively: given a candidate
//! abscissa 4-tuple, the elementary symmetric values e₁..e₄ are known, and
//! the four link equations
//!
//! ```text
//! eq1: e₁α² + 2ασ − 1 = 0
//! eq2: e₂α² − σ² − 2ατ = 0
//! eq3: e₃α² + 2στ − a = 0
//! eq4: e₄α² − τ² + b = 0
//! ```
//!
//! are 4 equations in 3 unknowns. eq1 forces α ≠ 0; eliminating
//! σ = (1 − e₁α²)/(2α) and τ = (e₂α² − σ²)/(2α) and clearing denominators
//! fraction-free (multiply by powers of α, never divide) gives univariate
//! P₃(α) (deg ≤ 6) and P₄(α) (deg ≤ 8):
//!
//! ```text
//! A     = 1 − e₁α²
//! num_B = 4e₂α⁴ − A²
//! P₃    = 16e₃α⁶ + 2·A·num_B − 16aα⁴
//! P₄    = 64e₄α⁸ + 64bα⁶ − num_B²
//! ```
//!
//! The candidate α values are the roots of gcd(P₃, P₄) over F_p, found with
//! a counted Euclidean algorithm and a counted small-degree root finder (the
//! protocol's charging rule prefers a counted finder over the uncounted
//! `find_roots_fp64_cz` black box; unit tests cross-check the two). Every
//! candidate is back-substituted (σ = A/(2α), τ = (e₂α²−σ²)/(2α)) and handed
//! to the existing `decode_root` verification path, so the accepted-tuple
//! semantics are identical to the F4 path.
//!
//! Domain constraints are replaced by enumeration: whole-V enumerates all
//! C(s,4) abscissa 4-subsets; per-part enumerates the (s/4)⁴ one-point-per-
//! part tuples. All field work is charged to the [`Ledger`]; solver-specific
//! counters live in [`NativeCounters`].
//!
//! All results `[pcc:unverified]`. No exponent, sub-rho or security claim.

use std::collections::{BTreeMap, HashSet};

use serde::{Deserialize, Serialize};

use crate::cryptanalysis::aps_pair_root_join::{BasePoint, Fixture, Ledger};
use crate::cryptanalysis::aps_rr_divisor::{decode_root, DecodedRoot, RootClass};
use crate::cryptanalysis::prime_fast::{find_roots_fp64_cz, FastCurve, Fp64, Pt};

// ─────────────────────────────────────────────────────────────────────────
// Counted univariate polynomial arithmetic over F_p
//
// Coefficients are Montgomery-encoded u64 in ASCENDING order
// (coeffs[k] = coefficient of X^k); the Montgomery encoding of 0 is the
// integer 0. Every operation is charged to the ledger.
// ─────────────────────────────────────────────────────────────────────────

/// Pop trailing zero coefficients (a zero polynomial collapses to `[0]`).
fn poly_trim(a: &mut Vec<u64>) {
    while a.len() > 1 && a[a.len() - 1] == 0 {
        a.pop();
    }
}

fn poly_mul(f: &Fp64, a: &[u64], b: &[u64], led: &mut Ledger) -> Vec<u64> {
    if (a.len() == 1 && a[0] == 0) || (b.len() == 1 && b[0] == 0) {
        return vec![0];
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            if y == 0 {
                continue;
            }
            out[i + j] = f.add(out[i + j], f.mul(x, y));
            led.field_mul += 1;
            led.field_add += 1;
        }
    }
    poly_trim(&mut out);
    out
}

fn poly_sqr(f: &Fp64, a: &[u64], led: &mut Ledger) -> Vec<u64> {
    if a.len() == 1 && a[0] == 0 {
        return vec![0];
    }
    let mut out = vec![0u64; 2 * a.len() - 1];
    for i in 0..a.len() {
        if a[i] == 0 {
            continue;
        }
        out[2 * i] = f.add(out[2 * i], f.sqr(a[i]));
        led.field_sq += 1;
        led.field_add += 1;
        for j in (i + 1)..a.len() {
            if a[j] == 0 {
                continue;
            }
            let t = f.mul(a[i], a[j]);
            led.field_mul += 1;
            out[i + j] = f.add(out[i + j], f.add(t, t));
            led.field_add += 2;
        }
    }
    poly_trim(&mut out);
    out
}

/// Polynomial division by a nonzero b: returns (quotient, remainder).
/// One inversion for the normalisation of b's leading coefficient.
fn poly_divmod(
    f: &Fp64,
    a: &[u64],
    b: &[u64],
    led: &mut Ledger,
    ctr: &mut NativeCounters,
) -> (Vec<u64>, Vec<u64>) {
    let mut rem = a.to_vec();
    poly_trim(&mut rem);
    let bl = b.len();
    if bl == 1 && b[0] == 0 {
        return (vec![0], rem); // division by zero: convention (0, a)
    }
    if rem.len() < bl {
        return (vec![0], rem);
    }
    let inv_lead = f.inv(b[bl - 1]);
    led.field_inv += 1;
    ctr.divmod_inversions += 1;
    let mut q = vec![0u64; rem.len() - bl + 1];
    for k in (bl - 1..rem.len()).rev() {
        let coef = f.mul(rem[k], inv_lead);
        led.field_mul += 1;
        q[k - (bl - 1)] = coef;
        if coef != 0 {
            for j in 0..bl {
                let t = f.mul(coef, b[j]);
                led.field_mul += 1;
                rem[k - (bl - 1) + j] = f.sub(rem[k - (bl - 1) + j], t);
                led.field_add += 1;
            }
        }
    }
    poly_trim(&mut q);
    poly_trim(&mut rem);
    (q, rem)
}

/// Euclidean gcd over F_p, monic, with counted inversions.
fn poly_gcd(
    f: &Fp64,
    mut a: Vec<u64>,
    mut b: Vec<u64>,
    led: &mut Ledger,
    ctr: &mut NativeCounters,
) -> Vec<u64> {
    ctr.prs_steps += 1;
    while !(b.len() == 1 && b[0] == 0) {
        let (_q, r) = poly_divmod(f, &a, &b, led, ctr);
        a = std::mem::replace(&mut b, r); // a <- old b, b <- r
        ctr.prs_steps += 1;
    }
    // monicise
    let lead = *a.last().unwrap_or(&0);
    if lead != 0 {
        let inv = f.inv(lead);
        led.field_inv += 1;
        for c in a.iter_mut() {
            *c = f.mul(*c, inv);
            led.field_mul += 1;
        }
    }
    a
}

/// g / gcd(g, g') — squarefree part, counted.
fn squarefree_part(f: &Fp64, g: &[u64], led: &mut Ledger, ctr: &mut NativeCounters) -> Vec<u64> {
    if g.len() <= 2 {
        return g.to_vec();
    }
    // derivative (ascending): coeffs[k-1] = k * g[k], k = 1..deg
    let mut d: Vec<u64> = vec![0u64; g.len() - 1];
    for i in 1..g.len() {
        let k_mont = f.to_mont((i as u64) % f.p);
        d[i - 1] = f.mul(k_mont, g[i]);
        led.field_mul += 1;
    }
    poly_trim(&mut d);
    let gg = poly_gcd(f, g.to_vec(), d, led, ctr);
    if gg.len() == 1 && gg[0] == 0 {
        return g.to_vec();
    }
    let (q, _) = poly_divmod(f, g, &gg, led, ctr);
    q
}

/// Counted small-degree root finder over F_p. Degrees 1–2 use closed forms;
/// degree ≥ 3 uses Cantor–Zassenhaus splitting with a deterministic attempt
/// sequence after a squarefree pre-pass. Returns sorted distinct roots in
/// canonical [0, p) order, or `None` if the deterministic attempt cap (64)
/// was exhausted (the caller then falls back to `find_roots_fp64_cz` and
/// records the subset in `rootfind_fallback`).
fn roots_counted(
    f: &Fp64,
    g: &[u64],
    led: &mut Ledger,
    ctr: &mut NativeCounters,
    a_start: u64,
) -> Option<Vec<u64>> {
    let deg = g.len() - 1;
    if deg == 0 {
        return Some(vec![]);
    }
    if deg == 1 {
        // monic: X + g0 → root = −g0
        return Some(vec![f.from_mont(f.neg(g[0]))]);
    }
    if deg == 2 {
        let roots = quad_roots(f, g, led, ctr);
        return Some(roots);
    }
    let sf = squarefree_part(f, g, led, ctr);
    let mut roots: Vec<u64> = Vec::new();
    let mut a = a_start % (f.p - 1);
    if a == 0 {
        a = 1;
    }
    if !cz_split(f, &sf, led, ctr, &mut a, &mut roots)? {
        return None;
    }
    roots.sort_unstable();
    roots.dedup();
    Some(roots)
}

/// Roots of a monic quadratic X² + βX + γ given in ascending order
/// ([γ, β, 1]); counted.
fn quad_roots(f: &Fp64, g: &[u64], led: &mut Ledger, ctr: &mut NativeCounters) -> Vec<u64> {
    let beta = g[1];
    let gam = g[0]; // constant coefficient (g[2] is the monic leading 1)
    let four = f.mul(f.add(f.one, f.one), f.add(f.one, f.one));
    led.field_mul += 1;
    let disc = f.sub(f.sqr(beta), f.mul(four, gam));
    led.field_sq += 1;
    led.field_mul += 1;
    led.field_add += 1;
    let Some(s) = f.sqrt(disc) else {
        return vec![]; // no F_p roots
    };
    ctr.rootfind_sqrts += 1;
    let inv2 = f.inv(f.add(f.one, f.one));
    led.field_inv += 1;
    let r0 = f.from_mont(f.mul(f.sub(s, beta), inv2));
    let r1 = f.from_mont(f.mul(f.neg(f.add(s, beta)), inv2));
    let mut out = if r0 == r1 { vec![r0] } else { vec![r0, r1] };
    out.sort_unstable();
    out
}

/// Cantor–Zassenhaus splitting of a squarefree polynomial over F_p whose
/// roots are all F_p-rational (the gcd of two polynomials over a field is
/// squarefree-free after `squarefree_part`). Deterministic attempt sequence,
/// capped; `None` when the cap ran out.
fn cz_split(
    f: &Fp64,
    h: &[u64],
    led: &mut Ledger,
    ctr: &mut NativeCounters,
    a: &mut u64,
    roots: &mut Vec<u64>,
) -> Option<bool> {
    let deg = h.len() - 1;
    if deg == 0 {
        return Some(true);
    }
    if deg == 1 {
        roots.push(f.from_mont(f.neg(h[0])));
        return Some(true);
    }
    if deg == 2 {
        let r = quad_roots(f, h, led, ctr);
        roots.extend(r);
        return Some(true);
    }
    for _attempt in 0..ctr.cz_attempt_cap {
        let t = pow_x_plus_a_mod(f, h, *a, led, ctr); // (X+a)^((p-1)/2) mod h
        let mut t1 = t;
        t1[0] = f.sub(t1[0], f.one);
        led.field_add += 1;
        let g1 = poly_gcd(f, h.to_vec(), t1, led, ctr);
        let d1 = g1.len() - 1;
        if d1 == 0 || d1 == deg {
            // uninformative split; next attempt
            *a = (*a).wrapping_add(1) % (f.p - 1);
            if *a == 0 {
                *a = 1;
            }
            continue;
        }
        let h2 = {
            let (q, _) = poly_divmod(f, h, &g1, led, ctr);
            q
        };
        let ok1 = cz_split(f, &g1, led, ctr, a, roots);
        let ok2 = cz_split(f, &h2, led, ctr, a, roots);
        return if ok1.is_some() && ok2.is_some() {
            Some(true)
        } else {
            None
        };
    }
    None // cap exhausted
}

/// (X + a)^((p−1)/2) mod h, by binary exponentiation in F_p[X]/(h), counted.
fn pow_x_plus_a_mod(
    f: &Fp64,
    h: &[u64],
    a: u64,
    led: &mut Ledger,
    ctr: &mut NativeCounters,
) -> Vec<u64> {
    let exp = (f.p - 1) / 2;
    let mut base = vec![f.to_mont(a % f.p), f.one];
    let mut acc = vec![f.one]; // 1
    let mut e = exp;
    while e > 0 {
        if e & 1 == 1 {
            acc = poly_mul_mod(f, &acc, &base, h, led, ctr);
        }
        e >>= 1;
        if e > 0 {
            base = poly_mul_mod(f, &base, &base, h, led, ctr);
        }
    }
    acc
}

fn poly_mul_mod(
    f: &Fp64,
    a: &[u64],
    b: &[u64],
    h: &[u64],
    led: &mut Ledger,
    ctr: &mut NativeCounters,
) -> Vec<u64> {
    let prod = poly_mul(f, a, b, led);
    poly_mod(f, &prod, h, led, ctr)
}

/// Polynomial remainder mod monic h, counted.
fn poly_mod(
    f: &Fp64,
    a: &[u64],
    h: &[u64],
    led: &mut Ledger,
    ctr: &mut NativeCounters,
) -> Vec<u64> {
    let mut rem = a.to_vec();
    poly_trim(&mut rem);
    let hl = h.len();
    if hl < 2 || rem.len() < hl {
        return rem;
    }
    let inv_lead = f.inv(h[hl - 1]);
    led.field_inv += 1;
    ctr.divmod_inversions += 1;
    for k in (hl - 1..rem.len()).rev() {
        let coef = f.mul(rem[k], inv_lead);
        led.field_mul += 1;
        if coef != 0 {
            for j in 0..hl {
                let t = f.mul(coef, h[j]);
                led.field_mul += 1;
                rem[k - (hl - 1) + j] = f.sub(rem[k - (hl - 1) + j], t);
                led.field_add += 1;
            }
        }
    }
    rem.truncate(hl - 1);
    poly_trim(&mut rem);
    rem
}

// ─────────────────────────────────────────────────────────────────────────
// The subset solver
// ─────────────────────────────────────────────────────────────────────────

/// One uncharged-fallback occurrence, recorded for failure-complete
/// accounting (EXP-AMO-RH protocol, mechanism A3): the exact subset whose
/// counted root-finder hit its attempt cap, the degree of the gcd it was
/// asked to split, and how many roots the uncharged repo finder returned.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct FallbackEvent {
    pub x: [u64; 4],
    pub gcd_degree: u32,
    pub roots_returned: usize,
}

/// Solver-specific counters (the field/group work is in the [`Ledger`]).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct NativeCounters {
    pub subsets_enumerated: u64,
    pub gcd_nonconstant: u64,
    /// Diagnostic (audit 2026-12-16, PR #8406 reachable-gcd theorem): on the
    /// valid domain the monic gcd of the cleared P3/P4 is 1 or α²−t₀, i.e.
    /// degree 0 or 2. A higher-degree actual link gcd is a domain/arithmetic
    /// fault and must be flagged, never silently sent to the uncharged
    /// generic fallback. `#[serde(default)]` keeps v1 L2B records
    /// (serialized before PR #8511) parseable by the replay tool.
    #[serde(default)]
    pub gcd_degree_gt2: u64,
    /// Degree of every actual link gcd computed (0 = constant gcd, no
    /// solution; 2 = the reachable α²−t₀ case; higher = fault).
    /// `#[serde(default)]` as above (v1 L2B records).
    #[serde(default)]
    pub gcd_degree_histogram: BTreeMap<u32, u64>,
    pub prs_steps: u64,
    pub divmod_inversions: u64,
    pub rootfind_calls: u64,
    pub rootfind_sqrts: u64,
    pub rootfind_fallback: u64,
    pub alpha_candidates: u64,
    pub back_substitutions: u64,
    pub decode_errors: u64,
    pub class_counts: BTreeMap<String, usize>,
    /// Failure-complete stream of the uncharged-fallback path (A3): one
    /// event per `rootfind_fallback` increment, never empty when the count
    /// is nonzero. `#[serde(default)]` keeps v1 records parseable.
    #[serde(default)]
    pub fallback_events: Vec<FallbackEvent>,
    /// Deterministic CZ attempt cap (frozen at 64 in the L2B protocol).
    /// Production never changes it; tests may lower it to force the
    /// fallback path and check event completeness. `#[serde(default)]`
    /// keeps v1 records parseable.
    #[serde(default = "default_cz_attempt_cap")]
    pub cz_attempt_cap: u64,
}

fn default_cz_attempt_cap() -> u64 {
    64
}

impl Default for NativeCounters {
    fn default() -> Self {
        Self {
            subsets_enumerated: 0,
            gcd_nonconstant: 0,
            gcd_degree_gt2: 0,
            gcd_degree_histogram: BTreeMap::new(),
            prs_steps: 0,
            divmod_inversions: 0,
            rootfind_calls: 0,
            rootfind_sqrts: 0,
            rootfind_fallback: 0,
            alpha_candidates: 0,
            back_substitutions: 0,
            decode_errors: 0,
            class_counts: BTreeMap::new(),
            fallback_events: Vec::new(),
            cz_attempt_cap: default_cz_attempt_cap(),
        }
    }
}

impl NativeCounters {
    /// `ledger_complete` is true exactly when the uncharged-fallback path
    /// never fired (A3): no uncharged work is hidden by the record.
    pub fn ledger_complete(&self) -> bool {
        self.rootfind_fallback == 0 && self.fallback_events.is_empty()
    }
}

/// Solve the link system for one abscissa 4-tuple and verify every candidate
/// through `decode_root`. Returns the decoded roots (all classes; the caller
/// filters `Verified`).
pub fn solve_subset(
    curve: &FastCurve,
    g: Pt,
    q: Pt,
    base: &[BasePoint],
    r: u64,
    x: [u64; 4],
    led: &mut Ledger,
    ctr: &mut NativeCounters,
) -> Vec<DecodedRoot> {
    let f = &curve.f;
    let p = f.p;
    // curve.a / curve.b are already Montgomery-encoded; the P3/P4
    // arithmetic is Montgomery throughout, so they feed the scalings
    // directly (a from_mont conversion here once made a16/b64 off by an
    // R-factor — found by the Python cross-check).
    ctr.subsets_enumerated += 1;

    // e1..e4 in Montgomery form (canonical inputs, counted arithmetic)
    let xm: [u64; 4] = [
        f.to_mont(x[0]),
        f.to_mont(x[1]),
        f.to_mont(x[2]),
        f.to_mont(x[3]),
    ];
    let e1 = f.add(f.add(f.add(xm[0], xm[1]), xm[2]), xm[3]);
    led.field_add += 3;
    let mut e2 = 0u64;
    for i in 0..4 {
        for j in (i + 1)..4 {
            e2 = f.add(e2, f.mul(xm[i], xm[j]));
            led.field_mul += 1;
            led.field_add += 1;
        }
    }
    let mut e3 = 0u64;
    for i in 0..4 {
        for j in (i + 1)..4 {
            for k in (j + 1)..4 {
                e3 = f.add(e3, f.mul(f.mul(xm[i], xm[j]), xm[k]));
                led.field_mul += 2;
                led.field_add += 1;
            }
        }
    }
    let e4 = f.mul(f.mul(xm[0], xm[1]), f.mul(xm[2], xm[3]));
    led.field_mul += 3;

    // A = 1 − e1α² (ascending: [1, 0, −e1]); A² = [1, 0, −2e1, 0, e1²]
    let a_poly = vec![f.one, 0u64, f.neg(e1)];
    let mut a_sq = poly_sqr(f, &a_poly, led);
    a_sq.resize(5, 0);

    // num_B = 4e₂α⁴ − A² = [−1, 0, 2e₁, 0, 4e₂ − e₁²]  (deg 4)
    let four = f.mul(f.add(f.one, f.one), f.add(f.one, f.one));
    led.field_mul += 1;
    let e2_4 = f.mul(four, e2);
    led.field_mul += 1;
    let num_b = vec![
        f.neg(a_sq[0]),
        0u64,
        f.neg(a_sq[2]),
        0u64,
        f.sub(e2_4, a_sq[4]),
    ];

    // P3 = 16e₃α⁶ + 2·A·num_B − 16aα⁴  (deg ≤ 6)
    let sixteen = f.mul(four, four);
    led.field_mul += 1;
    let e3_16 = f.mul(sixteen, e3);
    led.field_mul += 1;
    let a16 = f.mul(sixteen, curve.a);
    led.field_mul += 1;
    let a_num_b = poly_mul(f, &a_poly, &num_b, led); // deg 6
    let mut p3 = vec![0u64; 7];
    for i in 0..a_num_b.len().min(7) {
        p3[i] = f.add(f.add(p3[i], a_num_b[i]), a_num_b[i]);
        led.field_add += 2;
    }
    p3[6] = f.add(p3[6], e3_16);
    led.field_add += 1;
    p3[4] = f.sub(p3[4], a16);
    led.field_add += 1;
    poly_trim(&mut p3);

    // P4 = 64e₄α⁸ + 64bα⁶ − num_B²  (deg ≤ 8)
    let sixtyfour = f.mul(sixteen, four);
    led.field_mul += 1;
    let e4_64 = f.mul(sixtyfour, e4);
    led.field_mul += 1;
    let b64 = f.mul(sixtyfour, curve.b);
    led.field_mul += 1;
    let mut nb_sq = poly_sqr(f, &num_b, led); // deg 8
    nb_sq.resize(9, 0);
    let mut p4 = vec![0u64; 9];
    for i in 0..9 {
        p4[i] = f.neg(nb_sq[i]);
        led.field_add += 1;
    }
    p4[6] = f.add(p4[6], b64);
    led.field_add += 1;
    p4[8] = f.add(p4[8], e4_64);
    led.field_add += 1;
    poly_trim(&mut p4);

    // degenerate boundaries
    let p3_zero = p3.len() == 1 && p3[0] == 0;
    let p4_zero = p4.len() == 1 && p4[0] == 0;
    let g_poly = if p3_zero && p4_zero {
        *ctr.class_counts
            .entry("degenerate_both".to_string())
            .or_default() += 1;
        return vec![];
    } else if p3_zero {
        *ctr.class_counts
            .entry("degenerate_p3".to_string())
            .or_default() += 1;
        p4.clone()
    } else if p4_zero {
        *ctr.class_counts
            .entry("degenerate_p4".to_string())
            .or_default() += 1;
        p3.clone()
    } else {
        poly_gcd(f, p4.clone(), p3.clone(), led, ctr)
    };

    let deg = g_poly.len() - 1;
    // Reachable-gcd diagnostic (audit 2026-12-16): record the degree of
    // every actual link gcd and flag degree > 2 as a domain/arithmetic
    // fault instead of silently routing it to the uncharged fallback.
    *ctr.gcd_degree_histogram.entry(deg as u32).or_default() += 1;
    if deg > 2 {
        ctr.gcd_degree_gt2 += 1;
        *ctr.class_counts
            .entry("gcd_degree_gt2_fault".to_string())
            .or_default() += 1;
    }
    if deg == 0 {
        return vec![]; // constant gcd: no solution for this subset
    }
    ctr.gcd_nonconstant += 1;

    // roots of the gcd
    ctr.rootfind_calls += 1;
    let g_can: Vec<u64> = g_poly.iter().map(|&c| f.from_mont(c)).collect();
    let a_start = (x[0] ^ x[1] ^ x[2] ^ x[3]) % (p - 1) + 1;
    let roots_alpha = match roots_counted(f, &g_poly, led, ctr, a_start) {
        Some(rs) => rs,
        None => {
            // deterministic attempt cap exhausted: fall back to the repo
            // finder and record the (uncharged) fallback subset. Failure-
            // complete accounting (EXP-AMO-RH A3): one event per fallback,
            // so the record enumerates every subset whose root-finding is
            // uncharged instead of only counting them.
            ctr.rootfind_fallback += 1;
            let rs = find_roots_fp64_cz(f, &g_can);
            ctr.fallback_events.push(FallbackEvent {
                x,
                gcd_degree: deg as u32,
                roots_returned: rs.len(),
            });
            rs
        }
    };

    let mut out = Vec::new();
    for &alpha_can in &roots_alpha {
        let alpha = f.to_mont(alpha_can);
        if alpha == 0 {
            continue; // eq1 forces alpha != 0
        }
        ctr.alpha_candidates += 1;
        // sigma = A(alpha) / (2*alpha)
        let a_val = f.sub(f.one, f.mul(e1, f.sqr(alpha)));
        led.field_sq += 1;
        led.field_mul += 1;
        led.field_add += 1;
        let two_alpha = f.add(alpha, alpha);
        led.field_add += 1;
        let inv_two_alpha = f.inv(two_alpha);
        led.field_inv += 1;
        let sigma = f.mul(a_val, inv_two_alpha);
        led.field_mul += 1;
        // tau = (e2*alpha^2 - sigma^2) / (2*alpha)
        let b_val = f.sub(f.mul(e2, f.sqr(alpha)), f.sqr(sigma));
        led.field_sq += 2;
        led.field_mul += 1;
        led.field_add += 1;
        let tau = f.mul(b_val, inv_two_alpha);
        led.field_mul += 1;
        ctr.back_substitutions += 1;
        let root: Vec<u64> = vec![
            x[0],
            x[1],
            x[2],
            x[3],
            f.from_mont(alpha),
            f.from_mont(sigma),
            f.from_mont(tau),
        ];
        match decode_root(curve, g, q, base, r, &root, led) {
            Ok(d) => {
                let class_name = match &d.class {
                    RootClass::Verified { informative } => {
                        if *informative {
                            "verified_informative"
                        } else {
                            "verified_uninformative_b0"
                        }
                    }
                    RootClass::DegreeDrop => "degree_drop_alpha_zero",
                    RootClass::RepeatedRoot => "repeated_root",
                    RootClass::OrdinateZero => "ordinate_zero",
                    RootClass::Invalid(s) => &format!("invalid:{s}"),
                };
                *ctr.class_counts.entry(class_name.to_string()).or_default() += 1;
                out.push(d);
            }
            Err(e) => {
                ctr.decode_errors += 1;
                *ctr.class_counts
                    .entry(format!("decode_error:{e}"))
                    .or_default() += 1;
            }
        }
    }
    out
}

// ─────────────────────────────────────────────────────────────────────────
// Enumeration drivers
// ─────────────────────────────────────────────────────────────────────────

/// Collect the verified sorted base-index tuples from decoded roots.
fn verified_tuples(base: &[BasePoint], roots: &[DecodedRoot]) -> HashSet<[usize; 4]> {
    let mut verified: HashSet<[usize; 4]> = HashSet::new();
    for d in roots {
        if matches!(d.class, RootClass::Verified { .. }) {
            let mut idx = [usize::MAX; 4];
            for (t, &xj) in d.x.iter().enumerate() {
                idx[t] = base.iter().position(|bp| bp.x == xj).unwrap_or(usize::MAX);
            }
            if idx.iter().all(|&t| t != usize::MAX) {
                idx.sort();
                verified.insert(idx);
            }
        }
    }
    verified
}

/// Whole-V: every C(s,4) abscissa 4-subset of the base.
pub fn native_solve_whole_v(
    curve: &FastCurve,
    base: &[BasePoint],
    g: Pt,
    q: Pt,
    r: u64,
    led: &mut Ledger,
    ctr: &mut NativeCounters,
) -> (HashSet<[usize; 4]>, Vec<DecodedRoot>) {
    let mut all: Vec<DecodedRoot> = Vec::new();
    let n = base.len();
    for i in 0..n {
        for j in (i + 1)..n {
            for k in (j + 1)..n {
                for l in (k + 1)..n {
                    let x = [base[i].x, base[j].x, base[k].x, base[l].x];
                    all.extend(solve_subset(curve, g, q, base, r, x, led, ctr));
                }
            }
        }
    }
    (verified_tuples(base, &all), all)
}

/// Per-part: every (s/4)^4 one-point-per-part tuple.
pub fn native_solve_per_part(
    curve: &FastCurve,
    base: &[BasePoint],
    parts_idx: &[Vec<usize>],
    g: Pt,
    q: Pt,
    r: u64,
    led: &mut Ledger,
    ctr: &mut NativeCounters,
) -> (HashSet<[usize; 4]>, Vec<DecodedRoot>) {
    let mut all: Vec<DecodedRoot> = Vec::new();
    for &i in &parts_idx[0] {
        for &j in &parts_idx[1] {
            for &k in &parts_idx[2] {
                for &l in &parts_idx[3] {
                    let x = [base[i].x, base[j].x, base[k].x, base[l].x];
                    all.extend(solve_subset(curve, g, q, base, r, x, led, ctr));
                }
            }
        }
    }
    (verified_tuples(base, &all), all)
}

// ─────────────────────────────────────────────────────────────────────────
// Holdout fixture H16 (frozen in the L2B protocol before any run)
// ─────────────────────────────────────────────────────────────────────────

/// The L2B holdout cell: p = 1021, a = 1, b = 6, r = 991 (prime, cofactor 1,
/// #E = r by full Legendre enumeration), G = (2, 1017) with [r]G = O, Q =
/// [5]G = (579, 508) with [r]Q = O, 4a³ + 27b² = 976 ≠ 0. Derived and
/// checked before the protocol was frozen.
pub fn holdout_fixtures() -> Vec<Fixture> {
    vec![Fixture {
        id: "H16",
        p: 1021,
        a: 1,
        b: 6,
        r: 991,
        g: (2, 1017),
        q: (579, 508),
    }]
}

// ─────────────────────────────────────────────────────────────────────────
// Tests
// ─────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::aps_pair_root_join::{
        affine_oracle_all, draw_base, toy_fixtures, validate_fixture,
    };

    #[test]
    fn prs_gcd_matches_brute_force_common_roots() {
        // random low-degree polynomials over F_101: the Euclidean gcd's root
        // set must equal the brute-force common-root set.
        let f = Fp64::new(101);
        let mut led = Ledger::default();
        let mut ctr = NativeCounters::default();
        let mut state: u64 = 0x243F6A8885A308D3;
        let mut nx = || {
            state = state.wrapping_add(0x9E3779B97F4A7C15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
            z ^ (z >> 31)
        };
        for trial in 0..200 {
            let da = 1 + (nx() % 6) as usize; // deg 1..6
            let db = 1 + (nx() % 6) as usize;
            let mut pa = vec![0u64; da + 1];
            let mut pb = vec![0u64; db + 1];
            for c in pa.iter_mut() {
                *c = f.to_mont(nx() % f.p);
            }
            for c in pb.iter_mut() {
                *c = f.to_mont(nx() % f.p);
            }
            pa[da] = f.to_mont(1 + nx() % (f.p - 1));
            pb[db] = f.to_mont(1 + nx() % (f.p - 1));
            let g = poly_gcd(&f, pa.clone(), pb.clone(), &mut led, &mut ctr);
            let eval_at = |poly: &Vec<u64>, x: u64| -> u64 {
                let mut acc = 0u64;
                let mut xp = f.one;
                let xm = f.to_mont(x);
                for &c in poly {
                    acc = f.add(acc, f.mul(c, xp));
                    xp = f.mul(xp, xm);
                }
                acc
            };
            let roots_a: Vec<u64> = (0..f.p).filter(|&x| eval_at(&pa, x) == 0).collect();
            let roots_b: Vec<u64> = (0..f.p).filter(|&x| eval_at(&pb, x) == 0).collect();
            let mut common: Vec<u64> = roots_a
                .iter()
                .filter(|r| roots_b.contains(r))
                .copied()
                .collect();
            common.sort_unstable();
            common.dedup();
            let found = roots_counted(&f, &g, &mut led, &mut ctr, 1).unwrap();
            let mut found = found;
            found.sort_unstable();
            let g_is_const = g.len() == 1;
            if g_is_const {
                // a constant gcd has no roots; the common-root set may still
                // be nonempty when the gcd lost its roots to the unit
                // normalisation — but over a field that cannot happen, so
                // both must be empty.
                assert!(
                    common.is_empty(),
                    "trial {trial}: constant gcd but common roots {common:?}"
                );
                assert!(found.is_empty());
            } else {
                assert_eq!(found, common, "trial {trial}: gcd roots != common roots");
            }
        }
        // prescribed gcd degrees 1..4: build pa = g*c1, pb = g*c2 with a
        // random monic gcd g (random roots), so every degree path of the
        // root finder is exercised (the random loop above rarely produces a
        // degree-2 gcd — that gap once hid a quadratic-formula bug).
        for deg in 1..=4usize {
            let mut gpoly = vec![f.one]; // the polynomial 1 (Montgomery)
            let mut roots: Vec<u64> = Vec::new();
            for _ in 0..deg {
                let root = nx() % f.p;
                let mut ng = vec![0u64; gpoly.len() + 1];
                for (i, &c) in gpoly.iter().enumerate() {
                    ng[i] = f.sub(ng[i], f.mul(c, f.to_mont(root)));
                    ng[i + 1] = f.add(ng[i + 1], c);
                }
                gpoly = ng;
                roots.push(root);
            }
            let da = 1 + (nx() % 4) as usize;
            let db = 1 + (nx() % 4) as usize;
            let mut c1 = vec![0u64; da + 1];
            let mut c2 = vec![0u64; db + 1];
            for c in c1.iter_mut() {
                *c = f.to_mont(nx() % f.p);
            }
            c1[da] = f.to_mont(1 + nx() % (f.p - 1));
            // resample c2 until coprime with c1 (rare), so that
            // gcd(pa, pb) = gpoly exactly.
            loop {
                for c in c2.iter_mut() {
                    *c = f.to_mont(nx() % f.p);
                }
                c2[db] = f.to_mont(1 + nx() % (f.p - 1));
                let gcheck = poly_gcd(&f, c1.clone(), c2.clone(), &mut led, &mut ctr);
                if gcheck.len() == 1 {
                    break;
                }
            }
            let pa = poly_mul(&f, &gpoly, &c1, &mut led);
            let pb = poly_mul(&f, &gpoly, &c2, &mut led);
            let g = poly_gcd(&f, pa.clone(), pb.clone(), &mut led, &mut ctr);
            let found = roots_counted(&f, &g, &mut led, &mut ctr, 1).unwrap();
            let mut found = found;
            found.sort_unstable();
            let mut expected = roots.clone();
            expected.sort_unstable();
            expected.dedup();
            assert_eq!(
                found, expected,
                "prescribed-gcd deg {deg}: root finder mismatch"
            );
            assert!(
                g.len() == deg + 1,
                "prescribed-gcd deg {deg}: gcd degree != {deg}"
            );
        }
    }

    #[test]
    fn counted_roots_match_repo_finder_on_real_gcds() {
        // On T101 rep0: rebuild the gcd for every subset and check the
        // counted finder against find_roots_fp64_cz on each nonconstant gcd.
        let fx = toy_fixtures()[0];
        let mut led = Ledger::default();
        let curve = validate_fixture(&fx, true, &mut led).unwrap();
        let f = &curve.f;
        let g = curve.point(fx.g.0, fx.g.1);
        let q = curve.point(fx.q.0, fx.q.1);
        let base = draw_base(&curve, g, q, 16, fx.id, 0, 0, &mut led).unwrap();
        let mut ctr = NativeCounters::default();
        let n = base.len();
        let mut checked = 0usize;
        for i in 0..n {
            for j in (i + 1)..n {
                for k in (j + 1)..n {
                    for l in (k + 1)..n {
                        let x = [base[i].x, base[j].x, base[k].x, base[l].x];
                        let gp = elimination_gcd_for_test(&curve, x, &mut led);
                        if gp.len() > 1 {
                            let gc: Vec<u64> = gp.iter().map(|&c| f.from_mont(c)).collect();
                            let mut repo = find_roots_fp64_cz(f, &gc);
                            let mine = roots_counted(f, &gp, &mut led, &mut ctr, 1).unwrap();
                            repo.sort_unstable();
                            let mut mine = mine;
                            mine.sort_unstable();
                            assert_eq!(repo, mine, "root mismatch at subset ({i},{j},{k},{l})");
                            checked += 1;
                        }
                    }
                }
            }
        }
        assert!(checked > 0, "no nonconstant gcd encountered");
    }

    /// Re-run the elimination for one subset and return the gcd polynomial
    /// (test-only; mirrors solve_subset's construction).
    fn elimination_gcd_for_test(curve: &FastCurve, x: [u64; 4], led: &mut Ledger) -> Vec<u64> {
        let f = &curve.f;
        // curve.a / curve.b are already Montgomery (see solve_subset).
        let xm: [u64; 4] = [
            f.to_mont(x[0]),
            f.to_mont(x[1]),
            f.to_mont(x[2]),
            f.to_mont(x[3]),
        ];
        let e1 = f.add(f.add(f.add(xm[0], xm[1]), xm[2]), xm[3]);
        let mut e2 = 0u64;
        for i in 0..4 {
            for j in (i + 1)..4 {
                e2 = f.add(e2, f.mul(xm[i], xm[j]));
            }
        }
        let mut e3 = 0u64;
        for i in 0..4 {
            for j in (i + 1)..4 {
                for k in (j + 1)..4 {
                    e3 = f.add(e3, f.mul(f.mul(xm[i], xm[j]), xm[k]));
                }
            }
        }
        let e4 = f.mul(f.mul(xm[0], xm[1]), f.mul(xm[2], xm[3]));
        let a_poly = vec![f.one, 0u64, f.neg(e1)];
        let mut a_sq = poly_sqr(f, &a_poly, led);
        a_sq.resize(5, 0);
        let four = f.mul(f.add(f.one, f.one), f.add(f.one, f.one));
        let e2_4 = f.mul(four, e2);
        let num_b = vec![
            f.neg(a_sq[0]),
            0u64,
            f.neg(a_sq[2]),
            0u64,
            f.sub(e2_4, a_sq[4]),
        ];
        let sixteen = f.mul(four, four);
        let e3_16 = f.mul(sixteen, e3);
        let a16 = f.mul(sixteen, curve.a);
        let a_num_b = poly_mul(f, &a_poly, &num_b, led);
        let mut p3 = vec![0u64; 7];
        for i in 0..a_num_b.len().min(7) {
            p3[i] = f.add(f.add(p3[i], a_num_b[i]), a_num_b[i]);
        }
        p3[6] = f.add(p3[6], e3_16);
        p3[4] = f.sub(p3[4], a16);
        poly_trim(&mut p3);
        let sixtyfour = f.mul(sixteen, four);
        let e4_64 = f.mul(sixtyfour, e4);
        let b64 = f.mul(sixtyfour, curve.b);
        let mut nb_sq = poly_sqr(f, &num_b, led);
        nb_sq.resize(9, 0);
        let mut p4 = vec![0u64; 9];
        for i in 0..9 {
            p4[i] = f.neg(nb_sq[i]);
        }
        p4[6] = f.add(p4[6], b64);
        p4[8] = f.add(p4[8], e4_64);
        poly_trim(&mut p4);
        let mut ctr = NativeCounters::default();
        poly_gcd(f, p4, p3, led, &mut ctr)
    }

    #[test]
    fn elimination_finds_the_known_zero_sum_quadruple_parabola() {
        // On T101 rep0: take a known zero-sum quadruple from the per-part
        // oracle, brute-force the parabola through its signed points, and
        // check the native solver finds that alpha as a root.
        let fx = toy_fixtures()[0];
        let mut led = Ledger::default();
        let curve = validate_fixture(&fx, true, &mut led).unwrap();
        let f = &curve.f;
        let p = f.p;
        let g = curve.point(fx.g.0, fx.g.1);
        let q = curve.point(fx.q.0, fx.q.1);
        let base = draw_base(&curve, g, q, 16, fx.id, 0, 0, &mut led).unwrap();
        let parts_idx: Vec<Vec<usize>> = (0..4).map(|pp| (pp * 4..pp * 4 + 4).collect()).collect();
        let oracle = crate::cryptanalysis::aps_pair_root_join::affine_oracle(
            &curve, &base, &parts_idx, fx.r, &mut led,
        )
        .unwrap();
        assert!(!oracle.is_empty());
        let o = &oracle[0];
        let xs: [u64; 4] = [
            base[o.idx[0]].x,
            base[o.idx[1]].x,
            base[o.idx[2]].x,
            base[o.idx[3]].x,
        ];
        let ys: Vec<u64> = (0..4)
            .map(|j| {
                let yj = base[o.idx[j]].y;
                if o.signs[j] > 0 {
                    yj
                } else {
                    (p - yj) % p
                }
            })
            .collect();
        // brute-force the parabola y = alpha*x^2 + sigma*x + tau
        let mut found_alpha: Option<u64> = None;
        'outer: for a in 0..p {
            for s in 0..p {
                let t = (ys[0] + p - (a * xs[0] % p * xs[0] % p + s * xs[0]) % p) % p;
                let ok = (1..4).all(|j| {
                    let pred = (a * xs[j] % p * xs[j] % p + s * xs[j] % p + t) % p;
                    pred == ys[j]
                });
                if ok {
                    found_alpha = Some(a);
                    break 'outer;
                }
            }
        }
        let alpha_star = found_alpha.expect("parabola exists by the zero-sum property");
        let mut ctr = NativeCounters::default();
        let roots = solve_subset(&curve, g, q, &base, fx.r, xs, &mut led, &mut ctr);
        let alphas: Vec<u64> = roots.iter().map(|d| d.alpha).collect();
        assert!(
            alphas.contains(&alpha_star),
            "native solver did not find the parabola alpha={alpha_star}; found {alphas:?}"
        );
    }

    #[test]
    fn p3p4_matches_python_crosscheck_on_known_quadruple() {
        // Regression guard for the elimination construction: on the
        // Python-verified subset (base indices 0,1,2,4 of T101 rep0, whose
        // brute-force parabola has alpha = 59), the canonical P3/P4 must
        // equal the independently computed values
        //   P3 = [99, 0, 44, 0, 3, 0, 62]
        //   P4 = [100, 0, 63, 0, 38, 0, 87, 0, 34]
        // and the solver must find the parabola's alpha.
        let fx = toy_fixtures()[0];
        let mut led = Ledger::default();
        let curve = validate_fixture(&fx, true, &mut led).unwrap();
        let f = &curve.f;
        let g = curve.point(fx.g.0, fx.g.1);
        let q = curve.point(fx.q.0, fx.q.1);
        let base = draw_base(&curve, g, q, 16, fx.id, 0, 0, &mut led).unwrap();
        let xs: [u64; 4] = [base[0].x, base[1].x, base[2].x, base[4].x];
        let (p3, p4) = elimination_p3p4_for_test(&curve, xs, &mut led);
        let p3c: Vec<u64> = p3.iter().map(|&c| f.from_mont(c)).collect();
        let p4c: Vec<u64> = p4.iter().map(|&c| f.from_mont(c)).collect();
        assert_eq!(p3c, vec![99, 0, 44, 0, 3, 0, 62], "P3 construction");
        assert_eq!(
            p4c,
            vec![100, 0, 63, 0, 38, 0, 87, 0, 34],
            "P4 construction"
        );
        let mut ctr = NativeCounters::default();
        let roots = solve_subset(&curve, g, q, &base, fx.r, xs, &mut led, &mut ctr);
        assert!(
            roots.iter().any(|d| d.alpha == 59),
            "solver did not find the parabola alpha=59; found {:?}",
            roots.iter().map(|d| d.alpha).collect::<Vec<_>>()
        );
        assert!(
            ctr.gcd_nonconstant >= 1,
            "gcd was constant on a zero-sum subset"
        );
    }

    /// Like elimination_gcd_for_test but returns the (P3, P4) pair and
    /// prints every intermediate in canonical form for the Python
    /// cross-check.
    fn elimination_p3p4_for_test(
        curve: &FastCurve,
        x: [u64; 4],
        led: &mut Ledger,
    ) -> (Vec<u64>, Vec<u64>) {
        let f = &curve.f;
        // curve.a / curve.b are already Montgomery (see solve_subset).
        let xm: [u64; 4] = [
            f.to_mont(x[0]),
            f.to_mont(x[1]),
            f.to_mont(x[2]),
            f.to_mont(x[3]),
        ];
        let e1 = f.add(f.add(f.add(xm[0], xm[1]), xm[2]), xm[3]);
        let mut e2 = 0u64;
        for i in 0..4 {
            for j in (i + 1)..4 {
                e2 = f.add(e2, f.mul(xm[i], xm[j]));
            }
        }
        let mut e3 = 0u64;
        for i in 0..4 {
            for j in (i + 1)..4 {
                for k in (j + 1)..4 {
                    e3 = f.add(e3, f.mul(f.mul(xm[i], xm[j]), xm[k]));
                }
            }
        }
        let e4 = f.mul(f.mul(xm[0], xm[1]), f.mul(xm[2], xm[3]));
        let a_poly = vec![f.one, 0u64, f.neg(e1)];
        let mut a_sq = poly_sqr(f, &a_poly, led);
        a_sq.resize(5, 0);
        let four = f.mul(f.add(f.one, f.one), f.add(f.one, f.one));
        let e2_4 = f.mul(four, e2);
        let num_b = vec![
            f.neg(a_sq[0]),
            0u64,
            f.neg(a_sq[2]),
            0u64,
            f.sub(e2_4, a_sq[4]),
        ];
        let sixteen = f.mul(four, four);
        let e3_16 = f.mul(sixteen, e3);
        let a16 = f.mul(sixteen, curve.a);
        let a_num_b = poly_mul(f, &a_poly, &num_b, led);
        let mut p3 = vec![0u64; 7];
        for i in 0..a_num_b.len().min(7) {
            p3[i] = f.add(f.add(p3[i], a_num_b[i]), a_num_b[i]);
        }
        p3[6] = f.add(p3[6], e3_16);
        p3[4] = f.sub(p3[4], a16);
        poly_trim(&mut p3);
        let sixtyfour = f.mul(sixteen, four);
        let e4_64 = f.mul(sixtyfour, e4);
        let b64 = f.mul(sixtyfour, curve.b);
        let mut nb_sq = poly_sqr(f, &num_b, led);
        nb_sq.resize(9, 0);
        let mut p4 = vec![0u64; 9];
        for i in 0..9 {
            p4[i] = f.neg(nb_sq[i]);
        }
        p4[6] = f.add(p4[6], b64);
        p4[8] = f.add(p4[8], e4_64);
        poly_trim(&mut p4);
        (p3, p4)
    }

    #[test]
    fn native_whole_v_parity_on_t101_rep0() {
        let fx = toy_fixtures()[0];
        let mut led = Ledger::default();
        let curve = validate_fixture(&fx, true, &mut led).unwrap();
        let g = curve.point(fx.g.0, fx.g.1);
        let q = curve.point(fx.q.0, fx.q.1);
        let base = draw_base(&curve, g, q, 16, fx.id, 0, 0, &mut led).unwrap();
        let mut ctr = NativeCounters::default();
        let (verified, _all) = native_solve_whole_v(&curve, &base, g, q, fx.r, &mut led, &mut ctr);
        let mut oled = Ledger::default();
        let oracle = affine_oracle_all(&curve, &base, fx.r, &mut oled).unwrap();
        let oracle_tuples: HashSet<[usize; 4]> = oracle.iter().map(|o| o.idx).collect();
        assert_eq!(
            verified,
            oracle_tuples,
            "whole-V parity failed; oracle={} native={}",
            oracle_tuples.len(),
            verified.len()
        );
        assert_eq!(verified.len(), 141, "T101 rep0 known ground truth");
    }

    #[test]
    fn holdout_h16_fixture_validates_and_parity_holds() {
        let fx = holdout_fixtures()[0];
        let mut led = Ledger::default();
        let curve = validate_fixture(&fx, true, &mut led).unwrap();
        assert_eq!(curve.n, 991);
        let g = curve.point(fx.g.0, fx.g.1);
        let q = curve.point(fx.q.0, fx.q.1);
        let base = draw_base(&curve, g, q, 16, fx.id, 0, 0, &mut led).unwrap();
        let mut ctr = NativeCounters::default();
        let (verified, _all) = native_solve_whole_v(&curve, &base, g, q, fx.r, &mut led, &mut ctr);
        let mut oled = Ledger::default();
        let oracle = affine_oracle_all(&curve, &base, fx.r, &mut oled).unwrap();
        let oracle_tuples: HashSet<[usize; 4]> = oracle.iter().map(|o| o.idx).collect();
        assert_eq!(verified, oracle_tuples, "H16 rep0 parity");
    }

    #[test]
    fn charged_link_eval_matches_uncharged_and_charges_ledger() {
        // The charged mirror of f4_fp::eval must compute the same value and
        // charge exactly powmod_muls(k)+1 field multiplications per variable
        // with exponent k > 0, plus one accumulator addition per term.
        use crate::cryptanalysis::aps_rr_divisor::{charged_link_eval, link_equations};
        use crate::cryptanalysis::f4_fp;
        let p = 1021u64;
        let eqs = link_equations(p, 1, 6);
        let mut led = Ledger::default();
        let mut state: u64 = 0x243F6A8885A308D3;
        let mut nx = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            state >> 11
        };
        for _ in 0..16 {
            let root: Vec<u64> = (0..7).map(|_| nx() % p).collect();
            for eq in &eqs {
                let before_mul = led.field_mul;
                let before_add = led.field_add;
                let charged = charged_link_eval(eq, &root, p, &mut led);
                assert_eq!(charged, f4_fp::eval(eq, &root, p), "value mismatch");
                assert_eq!(
                    led.field_add - before_add,
                    eq.len() as u64,
                    "one accumulator addition per term"
                );
                let expected_mul: u64 = eq
                    .iter()
                    .map(|(e, _)| {
                        e.iter()
                            .filter(|&&k| k > 0)
                            .map(|&k| f4_fp::powmod_muls(u64::from(k)) + 1)
                            .sum::<u64>()
                    })
                    .sum();
                assert_eq!(led.field_mul - before_mul, expected_mul, "mul charge");
            }
        }
    }

    #[test]
    fn decode_root_link_check_is_charged() {
        // decode_root must route the link-equation verification through the
        // charged mirror. A zero root fails eq1 on its constant term (-1),
        // so exactly eq1's six terms are evaluated:
        //   4 terms x_i*alpha^2:  (powmod_muls(1)+1) + (powmod_muls(2)+1) = 3+4 = 7 each
        //   1 term  2*alpha*sigma: 3+3 = 6
        //   1 constant term:       0
        // -> field_mul = 34, field_add = 6.
        let fx = holdout_fixtures()[0];
        let mut setup = Ledger::default();
        let curve = validate_fixture(&fx, true, &mut setup).unwrap();
        let g = curve.point(fx.g.0, fx.g.1);
        let q = curve.point(fx.q.0, fx.q.1);
        let base = draw_base(&curve, g, q, 16, fx.id, 0, 0, &mut setup).unwrap();
        let root = vec![0u64; 7];
        let mut led = Ledger::default();
        let d = decode_root(&curve, g, q, &base, fx.r, &root, &mut led).unwrap();
        assert!(
            matches!(d.class, RootClass::Invalid(_)),
            "zero root must fail eq1"
        );
        assert_eq!(led.field_mul, 34, "link-eval multiplication charges");
        assert_eq!(led.field_add, 6, "link-eval accumulator charges");
    }

    #[test]
    fn gcd_degree_diagnostic_on_valid_domain() {
        // On the valid domain the reachable monic gcd is degree 0 or 2
        // (audit theorem). Every subset must record its gcd degree in the
        // histogram; degenerate P3/P4 branches must never fire (their
        // constant terms are -2/-1, never 0 mod p), so the histogram total
        // equals the number of enumerated subsets.
        let fx = holdout_fixtures()[0];
        let mut led = Ledger::default();
        let curve = validate_fixture(&fx, true, &mut led).unwrap();
        let g = curve.point(fx.g.0, fx.g.1);
        let q = curve.point(fx.q.0, fx.q.1);
        let base = draw_base(&curve, g, q, 16, fx.id, 0, 0, &mut led).unwrap();
        let mut ctr = NativeCounters::default();
        let (_verified, _all) = native_solve_whole_v(&curve, &base, g, q, fx.r, &mut led, &mut ctr);
        assert_eq!(ctr.gcd_degree_gt2, 0, "reachable-gcd fault on valid domain");
        let hist_total: u64 = ctr.gcd_degree_histogram.values().sum();
        assert_eq!(
            hist_total, ctr.subsets_enumerated,
            "gcd degree histogram must cover every subset (degenerate branches silent)"
        );
        assert!(
            ctr.gcd_degree_histogram.keys().all(|&d| d <= 2),
            "observed gcd degrees: {:?}",
            ctr.gcd_degree_histogram
        );
    }
}
