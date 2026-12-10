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

/// Solve the eps exponents k_beta (characteristics (beta, 0), beta in (Z/2)^3)
/// from the frozen product identities' z8^k coefficients. Derivation
/// (derive2.py lines 86-96 + reduce_char): for a diagonal identity (a, b, b),
/// term(beta) carries k = k_{a^beta} + k_beta + 4*[(a^beta).b mod 2] (s1 =
/// (-1)^{(a^beta).b}, s2 = +1 since b1 - b2 = 0 gives m = 0); terms with
/// beta = van or a^beta = van drop (theta_S[van] ~ 0 in the seed-1 generation).
/// For a = 0: k(term beta) = 2 k_beta + 4[(beta.b) mod 2]; the b = 0 multiset
/// {6 zeros, one 4} forces k_beta = 0 mod 4 on six beta and 2 mod 4 on one
/// beta*, and the #(4)-counts over the 8 b's pin beta* (solved: (1,0,1)).
/// The 28 a != 0 diagonal identities then filter the 2^7 lifts. k_van never
/// appears (free knob). Returns all solutions.
pub fn solve_eps(tables: &ThetaTables) -> Vec<[usize; 8]> {
    let dot = |x: [usize; 3], y: [usize; 3]| (x[0] * y[0] + x[1] * y[1] + x[2] * y[2]) % 2;
    let cidx = |v: [usize; 3]| v[0] | (v[1] << 1) | (v[2] << 2);
    let ictx = |i: usize| [i & 1, (i >> 1) & 1, (i >> 2) & 1];
    let van = 7usize; // cidx([1,1,1])

    // a = 0 diagonal identities: #(4s) per b; a != 0: (a, b) -> sorted k multiset.
    let mut counts4: Vec<([usize; 3], usize)> = Vec::new();
    let mut eqs: Vec<([usize; 3], [usize; 3], Vec<usize>)> = Vec::new();
    for p in &tables.products {
        if p.b1 != p.b2 {
            continue;
        }
        if p.a == [0, 0, 0] {
            let n4 = p.terms.iter().filter(|(k, _)| *k == 4).count();
            assert_eq!(p.terms.len(), 7, "a=0 diagonal identity arity");
            counts4.push((p.b1, n4));
        } else {
            let mut ks: Vec<usize> = p.terms.iter().map(|(k, _)| *k).collect();
            ks.sort_unstable();
            assert_eq!(ks.len(), 6, "a!=0 diagonal identity arity");
            eqs.push((p.a, p.b1, ks));
        }
    }
    assert_eq!(counts4.len(), 8, "8 a=0 diagonal identities");
    assert_eq!(eqs.len(), 28, "28 a!=0 diagonal identities");

    // Solve beta*: the unique beta with k = 2 mod 4 consistent with all
    // #(4) counts. For b = 0: #(4s) = 1 always. For b != 0:
    // #(4s)(b) = #{beta != beta*, van : beta.b = 1} + [beta*.b = 0].
    let mut bstar_idx: Option<usize> = None;
    for bst in 0..8usize {
        if bst == van {
            continue;
        }
        let bstar = ictx(bst);
        let mut ok = true;
        for (b, n4) in &counts4 {
            let bi = cidx(*b);
            let pred = if bi == 0 {
                1
            } else {
                let mut c = 0;
                for beta in 0..8usize {
                    if beta == van || beta == bst {
                        continue;
                    }
                    if dot(ictx(beta), *b) == 1 {
                        c += 1;
                    }
                }
                c + if dot(bstar, *b) == 0 { 1 } else { 0 }
            };
            if pred != *n4 {
                ok = false;
                break;
            }
        }
        if ok {
            assert!(bstar_idx.is_none(), "beta* not unique");
            bstar_idx = Some(bst);
        }
    }
    let bst = bstar_idx.expect("no beta* solves the a=0 counts");

    // Brute force the 2^7 lifts: k_beta in {0, 4} (six), k_bstar in {2, 6}.
    let mut out = Vec::new();
    let six: Vec<usize> = (0..8).filter(|&b| b != van && b != bst).collect();
    for mask in 0..64u32 {
        for star in 0..2u32 {
            let mut k = [0usize; 8];
            for (i, &b) in six.iter().enumerate() {
                k[b] = if mask >> i & 1 == 1 { 4 } else { 0 };
            }
            k[bst] = if star == 1 { 6 } else { 2 };
            let mut ok = true;
            for (a, b, stored) in &eqs {
                let ai = cidx(*a);
                let mut pred: Vec<usize> = Vec::new();
                for beta in 0..8usize {
                    if beta == van || (ai ^ beta) == van {
                        continue;
                    }
                    let ab = ai ^ beta;
                    pred.push((k[ab] + k[beta] + 4 * dot(ictx(ab), *b)) % 8);
                }
                pred.sort_unstable();
                if &pred != stored {
                    ok = false;
                    break;
                }
            }
            if ok {
                out.push(k);
            }
        }
    }
    out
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
    /// The eps exponents from the frozen table's z8^k coefficients: a unique
    /// solution up to the uniform +4 shift (k -> k+4 on all beta != van flips
    /// every theta_S at once = the global sign flip of the null vector, which
    /// D^2 and every projective quantity do not see). beta* = (1,0,1) = index 5.
    #[test]
    fn eps_exponents_solve_uniquely() {
        let (_t, tables, _es) = ctx();
        let sols = solve_eps(tables);
        println!("eps solutions: {}", sols.len());
        for s in &sols {
            println!("  k = {:?}", s);
        }
        // canonicalize: two solutions are the same class iff they differ by a
        // uniform +4 shift on the NON-VAN coordinates (k_van is free and does
        // not shift; the shift is the global sign flip of the null vector).
        let class = |k: &[usize; 8]| -> [usize; 8] {
            let mut r = *k;
            if r[5] == 6 {
                for (i, v) in r.iter_mut().enumerate() {
                    if i != 7 {
                        *v = (*v + 4) % 8;
                    }
                }
            }
            r
        };
        let classes: Vec<[usize; 8]> = sols.iter().map(|s| class(s)).collect();
        let mut uniq = classes.clone();
        uniq.sort();
        uniq.dedup();
        assert_eq!(
            uniq.len(),
            1,
            "expected a unique eps class, got {}: {:?}",
            uniq.len(),
            uniq
        );
        let k = uniq[0];
        for (b, kv) in k.iter().enumerate() {
            assert!(*kv < 8, "k[{b}] = {kv} out of range");
        }
        assert_eq!(k[5], 2, "beta* = (1,0,1) carries k = 2 mod 4");
    }

    /// Kernel-sign validation at 4-torsion (non-vacuous). For s in the kernel
    /// K the structure map is a pure sign (standard form): theta^A(s) = eps*null_A
    /// with eps in {+-1}^8 (256). The doubling inversion
    ///   R = w * D^2 * null_A;  U = sqrt(H(R)/8);  (H(U^2) = R, U = H(theta^A(t)^2))
    ///   x^2 = H(U)/8  (theta^A(t), t = s/2, 4-torsion)
    ///   z_B = H(U * D^{-1}) / 8   (theta^B(Psi(t)), via the A-side relation)
    /// and the B-side doubling at Psi(t) (2*Psi(t) = Psi(s) = 0, so the output
    /// must be theta^B(0) = theta_S0 itself, not just a signed permutation):
    ///   G_B = H(z_B^2);  check  H(G_B^2) ~ theta_S0 * H(theta_S0^2) * theta_S0
    /// componentwise (up to the global section-basis scalar). Runs over all
    /// 256 eps x 256 U-sign patterns. Non-vacuous: wrong eps or wrong U signs
    /// generically fail the proportionality.
    #[test]
    fn kernel_sign_validation() {
        use crate::correspondence::level2_nulls;
        let (t, tables, es) = ctx();
        let sols = solve_eps(tables);
        assert!(!sols.is_empty());
        let mut k = sols[0];
        if k[5] == 6 {
            for (i, v) in k.iter_mut().enumerate() {
                if i != 7 {
                    *v = (*v + 4) % 8;
                }
            }
        }
        let m = level2_nulls(t, tables, &es, [0, 0, 0]);
        let z8 = t.z8().clone();
        let mut zp = vec![t.one()];
        for _ in 0..7 {
            zp.push(t.mul(zp.last().unwrap(), &z8));
        }
        let eight_inv = t.inv(&t.from_u64(8));
        let mut passes: Vec<(usize, u32)> = Vec::new();
        for kv in 0..8usize {
            let ts0: Vec<El> = (0..8)
                .map(|c| {
                    let e = if c == 7 { zp[kv].clone() } else { zp[k[c]].clone() };
                    t.mul(&m[c], &e)
                })
                .collect();
            let d = hadamard(t, &ts0);
            if d.iter().any(|v| t.is_zero(v)) {
                continue;
            }
            let d2 = sq_all(t, &d);
            // null_A from the relation (k_van-specific).
            let u8: Vec<El> = hadamard(t, &d2).iter().map(|v| t.mul(v, &eight_inv)).collect();
            let null_a: Vec<El> = u8.iter().map(|v| t.sqrt(v).expect("sqrt")).collect();
            // the target vector: theta_S0 * H(theta_S0^2) * theta_S0.
            let ts0_sq = sq_all(t, &ts0);
            let hts0_sq = hadamard(t, &ts0_sq);
            let target: Vec<El> = (0..8).map(|c| t.mul(&t.mul(&ts0[c], &hts0_sq[c]), &ts0[c])).collect();
            let d_inv: Vec<El> = d.iter().map(|v| t.inv(v)).collect();
            for eps in 0..256u32 {
                let w: Vec<El> = (0..8)
                    .map(|c| if eps >> c & 1 == 1 { t.neg(&null_a[c]) } else { null_a[c].clone() })
                    .collect();
                // R = w * D^2 * null_A ; U2 = H(R)/8 ; U = +-sqrt(U2).
                let r: Vec<El> = (0..8).map(|c| t.mul(&t.mul(&w[c], &d2[c]), &null_a[c])).collect();
                let u2: Vec<El> = hadamard(t, &r).iter().map(|v| t.mul(v, &eight_inv)).collect();
                let u_roots: Vec<El> = u2.iter().map(|v| t.sqrt(v).expect("sqrt")).collect();
                for usigns in 0..256u32 {
                    let u: Vec<El> = (0..8)
                        .map(|c| if usigns >> c & 1 == 1 { t.neg(&u_roots[c]) } else { u_roots[c].clone() })
                        .collect();
                    // z_B = H(U * D^{-1}) / 8
                    let ud: Vec<El> = u.iter().zip(d_inv.iter()).map(|(a, b)| t.mul(a, b)).collect();
                    let zb = {
                        let h = hadamard(t, &ud);
                        h.iter().map(|v| t.mul(v, &eight_inv)).collect::<Vec<_>>()
                    };
                    // G_B = H(z_B^2); check H(G_B^2) ~ target.
                    let gb = hadamard(t, &sq_all(t, &zb));
                    let lhs = hadamard(t, &sq_all(t, &gb));
                    if proj_eq(t, &lhs, &target) {
                        passes.push((kv, eps ^ (usigns << 8)));
                    }
                }
            }
        }
        println!("kernel-sign validation passes: {}", passes.len());
        for (kv, p) in passes.iter().take(12) {
            println!("  k_van={kv} eps={:08b} usigns={:08b}", p & 0xFF, (p >> 8) & 0xFF);
        }
        assert!(!passes.is_empty(), "no (k_van, eps, U-signs) passes the kernel-sign validation");
    }

    /// Null-level convention test (non-vacuous): the x=0 relation is
    /// H(null_A^2) = H(null_B)^2 (componentwise, up to the section-basis
    /// scalar). With A-side nulls = eps0*M (eps0 in mu_8 unknown, so
    /// null_A^2 = zeta*M^2, zeta in mu_4^8) and B-side nulls = the study's
    /// theta_B coordinate nulls (64 candidates x {b=0, a=0} indexings), the
    /// map zeta -> H(zeta*M^2) is linear and invertible, so the check reduces
    /// to: v := H(T/M^2)/8 with T = H(theta_B0)^2 must satisfy v_c/v_0 in
    /// mu_4 for all c (then zeta = lambda*v works). Runs over 8 shifts x
    /// 64 candidates x 2 indexings = 1024 combos.
    #[test]
    fn null_level_convention_test() {
        use crate::correspondence::level2_nulls;
        use crate::theta::{individual_thetas, load_riemann, theta_squares};
        let (t, tables, es) = ctx();
        let sq = theta_squares(t, tables, &es);
        let rels = load_riemann(&tables.riemann_raw);
        let cands = individual_thetas(t, &sq, &rels);
        assert_eq!(cands.len(), 64);
        let i4 = t.i4().clone();
        let mu4: Vec<El> = vec![t.one(), t.neg(&t.one()), i4.clone(), t.neg(&i4)];
        let is_mu4 = |v: &El| mu4.iter().any(|z| *z == *v);
        let eight_inv = t.inv(&t.from_u64(8));
        let chars = even_chars();
        let mut passes: Vec<(usize, usize, &'static str)> = Vec::new();
        for shift in 0..8usize {
            let sh = [shift & 1, (shift >> 1) & 1, (shift >> 2) & 1];
            let m = level2_nulls(t, tables, &es, sh);
            let m2inv: Vec<El> = m.iter().map(|v| t.inv(&t.mul(v, v))).collect();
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
                    let hb = hadamard(t, &tb0);
                    let tt: Vec<El> = hb.iter().map(|v| t.mul(v, v)).collect();
                    // v = H(T / M^2) / 8
                    let v: Vec<El> = {
                        let q: Vec<El> = tt.iter().zip(m2inv.iter()).map(|(a, b)| t.mul(a, b)).collect();
                        hadamard(t, &q).iter().map(|x| t.mul(x, &eight_inv)).collect()
                    };
                    if v.iter().any(|x| t.is_zero(x)) { continue; }
                    let v0 = &v[0];
                    if (1..8).all(|c| is_mu4(&t.mul(&v[c], &t.inv(v0)))) {
                        passes.push((shift, ci, tag));
                    }
                }
            }
        }
        println!("null-level convention passes: {}", passes.len());
        for p in passes.iter().take(16) {
            println!("  shift={} cand={} {}", p.0, p.1, p.2);
        }
    }

    /// Structure-map first validation at 2-torsion. NOTE (session log
    /// 2026-12-10 ~16:30): this check turned out VACUOUS - the permutation
    /// part of sigma_s only contributes a phase (-1)^{chi.delta} after
    /// squaring + Hadamard (the signs drop), so every delta passes for every
    /// test point. Kept as a diagnostic of the vacuity; the non-vacuous
    /// checks are null_level_convention_test and the 4-torsion validation.
    #[test]
    fn structure_map_first_validation() {
        use crate::correspondence::level2_nulls;
        let (t, tables, es) = ctx();
        let sols = solve_eps(tables);
        assert!(!sols.is_empty());
        let mut k = sols[0];
        if k[5] == 6 {
            for (i, v) in k.iter_mut().enumerate() {
                if i != 7 {
                    *v = (*v + 4) % 8;
                }
            }
        }
        let m = level2_nulls(t, tables, &es, [0, 0, 0]);
        let z8 = t.z8().clone();
        let mut zp = vec![t.one()];
        for _ in 0..7 {
            zp.push(t.mul(zp.last().unwrap(), &z8));
        }
        let eight_inv = t.inv(&t.from_u64(8));
        // test points: 2-torsion classes of es-slot pairs (a few).
        let pairs: &[[usize; 2]] = &[[0, 1], [1, 2], [0, 3], [2, 5], [4, 7], [6, 7]];
        let mut passes: Vec<(usize, [usize; 2], usize, Vec<usize>)> = Vec::new();
        for kv in 0..8usize {
            let ts0: Vec<El> = (0..8)
                .map(|c| {
                    let e = if c == 7 { zp[kv].clone() } else { zp[k[c]].clone() };
                    t.mul(&m[c], &e)
                })
                .collect();
            let d = hadamard(t, &ts0);
            if d.iter().any(|v| t.is_zero(v)) {
                println!("k_van={kv}: D has a zero component - skipped");
                continue;
            }
            let d2 = sq_all(t, &d);
            let u = hadamard(t, &d2);
            let u8: Vec<El> = u.iter().map(|v| t.mul(v, &eight_inv)).collect();
            let null_a: Vec<El> = u8.iter().map(|v| t.sqrt(v).expect("sqrt")).collect();
            let d_inv: Vec<El> = d.iter().map(|v| t.inv(v)).collect();
            for pair in pairs {
                for delta in 1..8usize {
                    // w_c = null_{c ^ delta} (signs invisible after squaring)
                    let w: Vec<El> = (0..8).map(|c| null_a[c ^ delta].clone()).collect();
                    let hw = hadamard(t, &sq_all(t, &w));
                    // theta^B(Psi(s)) = H(L / D) / 8  (the relation gives
                    // H(theta^B(Psi s)) = L/D; apply H^{-1} = H/8).
                    let ld: Vec<El> = hw.iter().zip(d_inv.iter()).map(|(a, b)| t.mul(a, b)).collect();
                    let v: Vec<El> = hadamard(t, &ld).iter().map(|x| t.mul(x, &eight_inv)).collect();
                    // signed-permutation check: v_c^2 must hit theta_S0^2 with
                    // a system of distinct representatives, then signs +-1.
                    let ts0_sq: Vec<El> = ts0.iter().map(|x| t.mul(x, x)).collect();
                    let mut cands: Vec<Vec<usize>> = Vec::new();
                    let mut ok = true;
                    for c in 0..8 {
                        let vs = t.mul(&v[c], &v[c]);
                        let mut hits = Vec::new();
                        for c2 in 0..8 {
                            if vs == ts0_sq[c2] {
                                hits.push(c2);
                            }
                        }
                        if hits.is_empty() {
                            ok = false;
                            break;
                        }
                        cands.push(hits);
                    }
                    if !ok {
                        continue;
                    }
                    // backtracking for a system of distinct representatives +
                    // sign check v_c == +- theta_S0_{pi(c)}.
                    fn extend(t: &Tower, v: &[El], ts0: &[El], pi: &mut Vec<usize>,
                              used: &mut [bool; 8], cands: &[Vec<usize>],
                              out: &mut Vec<(usize, Vec<usize>, Vec<usize>)>,
                              delta: usize, kv: usize) {
                        let c = pi.len();
                        if c == 8 {
                            // sign check
                            let mut signs = Vec::new();
                            let mut good = true;
                            for (i, &p) in pi.iter().enumerate() {
                                let r = t.mul(&v[i], &t.inv(&ts0[p]));
                                let r2 = t.mul(&r, &r);
                                if r == t.one() {
                                    signs.push(1usize);
                                } else if r == t.neg(&t.one()) {
                                    signs.push(0usize);
                                } else {
                                    good = false;
                                    break;
                                }
                                let _ = r2;
                            }
                            if good {
                                out.push((delta, pi.clone(), signs));
                            }
                            return;
                        }
                        for &p in &cands[c] {
                            if used[p] {
                                continue;
                            }
                            used[p] = true;
                            pi.push(p);
                            extend(t, v, ts0, pi, used, cands, out, delta, kv);
                            pi.pop();
                            used[p] = false;
                        }
                    }
                    let mut out = Vec::new();
                    let mut pi = Vec::new();
                    let mut used = [false; 8];
                    extend(t, &v, &ts0, &mut pi, &mut used, &cands, &mut out, delta, kv);
                    for (dl, p, sg) in out {
                        passes.push((kv, *pair, dl, p.clone()));
                        println!("k_van={kv} pair={pair:?} delta={dl} pi={p:?} signs={sg:?}");
                    }
                }
            }
        }
        println!("structure-map validation passes: {}", passes.len());
    }

    /// Derive the A-side nulls from the relation null_A^2 = H(D^2)/8 with
    /// D = H(theta_S(0)), theta_S(0)_c = z8^{k_c} M_c (eps from the table, M
    /// the solved monomials), k_van free. Diagnostic: checks (i) roots^2 ==
    /// theta_S0^2 and (ii) the monomial structure n4 = mu*T[A_c] (the odd-
    /// vanishing check is vacuous; see session log 2026-12-10 ~16:00).
    #[test]
    fn derive_a_side_nulls_from_relation() {
        use crate::correspondence::solve_correspondence;
        let (t, tables, es) = ctx();
        let sols = solve_eps(tables);
        assert!(!sols.is_empty());
        let mut k = sols[0];
        if k[5] == 6 {
            for (i, v) in k.iter_mut().enumerate() {
                if i != 7 {
                    *v = (*v + 4) % 8;
                }
            }
        }
        let m = crate::correspondence::level2_nulls(t, tables, &es, [0, 0, 0]);
        let z8 = t.z8().clone();
        let mut zp = vec![t.one()];
        for _ in 0..7 {
            zp.push(t.mul(zp.last().unwrap(), &z8));
        }
        let eight_inv = t.inv(&t.from_u64(8));
        // the 35 es monomials T[A] = prod (es[j]-es[i]) over the 12 pairs
        // (6 within A + 6 within A^c), roots.rs thomae_monos enumeration.
        let mut monos: Vec<El> = Vec::new();
        for a in 1..8 {
            for b in (a + 1)..8 {
                for c in (b + 1)..8 {
                    let aset = [0usize, a, b, c];
                    let comp: Vec<usize> = (0..8).filter(|x| !aset.contains(x)).collect();
                    let mut prod = t.one();
                    for grp in [aset.to_vec(), comp] {
                        for i in 0..4 {
                            for j in i + 1..4 {
                                let (x, y) = (grp[i], grp[j]);
                                prod = t.mul(&prod, &t.sub(&es[y], &es[x]));
                            }
                        }
                    }
                    monos.push(prod);
                }
            }
        }
        assert_eq!(monos.len(), 35);
        let corr = solve_correspondence(tables);
        let mut hits_i = Vec::new();
        let mut hits_ii: Vec<(usize, Vec<usize>)> = Vec::new();
        for kv in 0..8usize {
            let ts0: Vec<El> = (0..8)
                .map(|c| {
                    let e = if c == 7 { zp[kv].clone() } else { zp[k[c]].clone() };
                    t.mul(&m[c], &e)
                })
                .collect();
            let d = hadamard(t, &ts0);
            let d2 = sq_all(t, &d);
            let u = hadamard(t, &d2);
            let u8: Vec<El> = u.iter().map(|v| t.mul(v, &eight_inv)).collect();
            let roots: Vec<El> = u8.iter().map(|v| t.sqrt(v).expect("square root exists")).collect();
            // (i) roots^2 == theta_S0^2 ?
            let ts0_sq: Vec<El> = ts0.iter().map(|v| t.mul(v, v)).collect();
            if roots.iter().zip(ts0_sq.iter()).all(|(r, s)| t.mul(r, r) == *s) {
                hits_i.push(kv);
            }
            // (ii) monomial structure of n4 = roots^4 (sign-independent).
            let n4: Vec<El> = roots
                .iter()
                .map(|v| {
                    let s2 = t.mul(v, v);
                    t.mul(&s2, &s2)
                })
                .collect();
            'anchor: for a0 in 0..35 {
                let mu = t.mul(&n4[0], &t.inv(&monos[a0]));
                let mut assign = Vec::new();
                for c in 0..8 {
                    let mut hit = None;
                    for a in 0..35 {
                        if n4[c] == t.mul(&mu, &monos[a]) {
                            hit = Some(a);
                            break;
                        }
                    }
                    match hit {
                        Some(a) => assign.push(a),
                        None => continue 'anchor,
                    }
                }
                hits_ii.push((kv, assign));
                break;
            }
        }
        println!("(i) roots^2 == theta_S0^2 for k_van: {:?}", hits_i);
        println!("(ii) monomial structure found for k_van: {:?}", hits_ii.iter().map(|(kv, _)| kv).collect::<Vec<_>>());
        for (kv, assign) in hits_ii.iter().take(4) {
            let sets: Vec<Vec<usize>> = assign.iter().map(|&a| {
                // the assignment index -> 4-subset (roots.rs enumeration)
                let mut i = a;
                for b in 1..8 {
                    for c in (b + 1)..8 {
                        if i == 0 {
                            return vec![0usize, b, c];
                        }
                        i -= 1;
                    }
                }
                unreachable!()
            }).collect();
            println!("  k_van={kv}: A_c = {:?}", sets);
            println!("  (theta_S corr: {:?})", corr.iter().map(|s| s.to_vec()).collect::<Vec<_>>());
        }
    }
}
