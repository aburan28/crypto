//! Increment 4b.3 — isogeny data from level-2 theta nulls, the Remark-18 route
//! (no 8-torsion needed because the codomain nulls are known).
//!
//! theta_g relation (isogeny_algos/src/theta_g.rs header, after Dartois 2024
//! arXiv:2407.15492 §2.8/§4.2): for f: A -> B with kernel K2,
//!
//!     H(S(theta^A(x))) = H(theta^B(f x)) * D,   D = H(theta^B(0)),
//!
//! and at x = 0 this reads x0 := H(S(null_A)) = D^2 componentwise up to the
//! projective scale (theta_g's consistency check `proj_eq_v(sq_all(d), x0)`).
//! Dartois Remark 18: when the 8-torsion points T'' are unknown and only a
//! 2-torsion basis of the kernel is known, the codomain nulls still compute
//! from 2^g - 1 square roots of H(S(null_A)) with sign choices - "not all sign
//! choices may be valid". Here the signs are not guessed: B's coordinate
//! nulls theta_B[(c, 0)] are known natively from increment 4a
//! (individual_thetas: 64 candidates under the global sign flip, which D^2
//! does not see), so
//!
//!     D = hadamard(theta_B[(c,0)]_c)   is checked against   x0 = hadamard(null_A^2)
//!
//! by projective proportionality. A passing (candidate, shift) pair certifies
//! the isogeny data - null_A from the correspondence solver, theta_B from 4a -
//! and decides the theta_S/theta_J shift knob; the structure map (2-torsion
//! signed permutations, eq. (3) of Dartois §2.5) and eval come next.
//!
//! Coordinate convention (theta_g "index bit k = characteristic component k"):
//! null/coordinate index c in 0..8 <-> characteristic (c, 0) with
//! c = c0 | c1<<1 | c2<<2, matching correspondence::char_idx.

use crate::ff::Field;
use crate::tables::ThetaTables;
use crate::theta::{even_chars, Char};
use crate::tower::{El, Tower};

/// Hadamard transform (theta_g::wht): H(u)_chi = sum_c (-1)^{popcount(chi & c)} u_c.
pub fn hadamard(t: &Tower, x: &[El]) -> Vec<El> {
    let mut v = x.to_vec();
    let n = v.len();
    let mut h = 1;
    while h < n {
        for i in (0..n).step_by(2 * h) {
            for j in i..i + h {
                let (a, b) = (v[j].clone(), v[j + h].clone());
                v[j] = t.add(&a, &b);
                v[j + h] = t.sub(&a, &b);
            }
        }
        h *= 2;
    }
    v
}

/// Componentwise square.
pub fn sq_all(t: &Tower, x: &[El]) -> Vec<El> {
    x.iter().map(|v| t.mul(v, v)).collect()
}

/// Projective proportionality (theta_g::proj_eq_v): x proportional to y.
pub fn proj_eq(t: &Tower, x: &[El], y: &[El]) -> bool {
    let k = (0..x.len()).find(|&i| !t.is_zero(&x[i]));
    match k {
        None => y.iter().all(|v| t.is_zero(v)),
        Some(k) => {
            if t.is_zero(&y[k]) {
                return false;
            }
            (0..x.len()).all(|i| t.mul(&x[k], &y[i]) == t.mul(&y[k], &x[i]))
        }
    }
}

/// B's 8 coordinate nulls theta_B[(c, 0)] out of a candidate individual-theta
/// vector (even_chars() order).
pub fn b_coordinate_nulls(cand_vals: &[El]) -> Vec<El> {
    let chars = even_chars();
    (0..8)
        .map(|c| {
            let ch: Char = ([c & 1, (c >> 1) & 1, (c >> 2) & 1], [0, 0, 0]);
            let idx = chars
                .iter()
                .position(|x| *x == ch)
                .expect("char (c,0) is even");
            cand_vals[idx].clone()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::correspondence::level2_nulls;
    use crate::roots::es_values;
    use crate::tables::{formulas_dir, load};
    use crate::theta::{individual_thetas, load_riemann, theta_squares};
    use std::sync::OnceLock;

    fn ctx() -> (&'static Tower, &'static ThetaTables, Vec<El>) {
        static T: OnceLock<(Tower, ThetaTables, Vec<El>)> = OnceLock::new();
        let (t, tables, es) = T.get_or_init(|| {
            let t = Tower::new();
            let tables = load(&formulas_dir()).expect("load tables");
            let es = es_values(&t, 4);
            (t, tables, es)
        });
        (t, tables, es.clone())
    }

    /// Diagnostic (scale-free): u := H(D^2)/8; r_c := u_c / M_c^2. If the
    /// failure is an eps^2 = zeta in mu_4 factor on the A side, then
    /// r_c / r_0 in mu_4 for all c (the overall scale cancels in the quotient).
    /// Tries both B-side coordinate indexings: b-part = 0 and a-part = 0.
    #[test]
    fn eps_diagnostic_ratios_are_fourth_roots() {
        let (t, tables, es) = ctx();
        let sq = theta_squares(t, tables, &es);
        let rels = load_riemann(&tables.riemann_raw);
        let cands = individual_thetas(t, &sq, &rels);
        let i4 = t.i4().clone();
        let mu4: Vec<El> = vec![t.one(), t.neg(&t.one()), i4.clone(), t.neg(&i4)];
        let is_mu4 = |v: &El| mu4.iter().any(|z| *z == *v);
        let eight_inv = t.inv(&t.from_u64(8));
        let chars = even_chars();
        let mut found: Vec<(usize, usize, &'static str, Vec<El>)> = Vec::new();
        for shift in 0..8usize {
            let sh = [shift & 1, (shift >> 1) & 1, (shift >> 2) & 1];
            let m = level2_nulls(t, tables, &es, sh);
            let m2 = sq_all(t, &m);
            for (ci, cand) in cands.iter().enumerate() {
                for (tag, pick) in [("b0", false), ("a0", true)].iter() {
                    let mut tb0 = vec![t.zero(); 8];
                    let mut ok = true;
                    for c in 0..8 {
                        let ch: Char = if *pick {
                            ([0, 0, 0], [c & 1, (c >> 1) & 1, (c >> 2) & 1])
                        } else {
                            ([c & 1, (c >> 1) & 1, (c >> 2) & 1], [0, 0, 0])
                        };
                        match chars.iter().position(|x| *x == ch) {
                            Some(idx) => tb0[c] = cand.vals[idx].clone(),
                            None => { ok = false; break; }
                        }
                    }
                    if !ok { continue; }
                    let d = hadamard(t, &tb0);
                    let d2 = sq_all(t, &d);
                    let u: Vec<El> = hadamard(t, &d2).iter().map(|v| t.mul(v, &eight_inv)).collect();
                    let ratios: Vec<El> = u.iter().zip(m2.iter()).map(|(a, b)| t.mul(a, &t.inv(b))).collect();
                    let r0 = &ratios[0];
                    let quotients: Vec<El> = ratios.iter().map(|r| t.mul(r, &t.inv(r0))).collect();
                    if quotients.iter().all(|q| is_mu4(q)) {
                        found.push((shift, ci, tag, quotients));
                    }
                }
            }
        }
        println!("mu_4-quotient (shift, candidate, indexing) pairs: {}", found.len());
        let kind = |z: &El| -> &'static str {
            if *z == t.one() { "1" }
            else if *z == t.neg(&t.one()) { "-1" }
            else if *z == i4 { "i" }
            else { "-i" }
        };
        for (s, ci, tag, q) in found.iter().take(10) {
            let kinds: Vec<&str> = q.iter().map(kind).collect();
            println!("  shift={s} cand={ci} {tag}: zeta/zeta_0 pattern {:?}", kinds);
        }
        assert!(!found.is_empty(), "no (shift, candidate, indexing) has mu_4 quotients");
    }
}
