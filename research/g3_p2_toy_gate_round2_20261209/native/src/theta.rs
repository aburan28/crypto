//! Increment 4a — `theta_squares`: the theta-square products of the model
//! builder, natively (fpquartic.py:224).
//!
//! For the 8 Weierstrass values `es` (roots.rs: es_values), the 28 fourth
//! roots `rho_ij = (es[j] - es[i])^{1/4}` (double Tonelli-Shanks square
//! roots — both exist for every `d in F_{p^7}*` in `F_{p^28}`:
//! `d^{(p^28-1)/4} = (d^{(p^7-1)/4})^S = 1` with `S = p^21+p^14+p^7+1 = 0
//! mod 4`, so the first square root is itself a square), and the powers
//! `zp[k] = z8^k` (k = 0..7), each frozen product identity
//!
//!   Theta[(a, b1, b2)] = sum_k zp[k] * prod_idx rho[idx]^{v[idx]}
//!
//! (106 identities from `formulas/prod_001000.json`) is evaluated in the
//! tower. The root choices are arbitrary (the study verified the final
//! statistic is invariant under re-choices; the sign patterns that matter
//! are fixed later by the Riemann relations in `individual_thetas`).
//!
//! Consistency check (test): with `Theta[(a,b1,b2)] = theta[a;b1]*theta[a;b2]`,
//! every off-diagonal product must satisfy
//! `Theta[(a,b1,b2)]^2 = Theta[(a,b1,b1)] * Theta[(a,b2,b2)]` whenever the
//! two diagonal products are among the 106 — a real algebraic check that the
//! table + rho computation is mutually consistent.

use crate::ff::Field;
use crate::tables::{ThetaTables, formulas_dir, load};
use crate::tower::{El, Tower};

/// Fourth root by double Tonelli-Shanks square root (both exist for
/// nonzero `d` in the tower over `F_{p^7}`; see module docs).
pub fn fourth_root(t: &Tower, d: &El) -> El {
    assert!(!t.is_zero(d), "fourth root of zero");
    let s1 = t.sqrt(d).expect("sqrt of a square");
    t.sqrt(&s1).expect("second sqrt")
}

/// One evaluated theta-square product.
#[derive(Clone, Debug)]
pub struct ThetaSquare {
    pub a: [usize; 3],
    pub b1: [usize; 3],
    pub b2: [usize; 3],
    pub value: El,
}

/// Evaluate all 106 theta-square products for the given `es` values.
pub fn theta_squares(t: &Tower, tables: &ThetaTables, es: &[El]) -> Vec<ThetaSquare> {
    assert_eq!(es.len(), 8, "es must hold the 8 Weierstrass values");
    let rho: Vec<El> = tables
        .pairs
        .iter()
        .map(|&(i, j)| {
            assert!(i < 8 && j < 8, "pair index out of range");
            fourth_root(t, &t.sub(&es[j], &es[i]))
        })
        .collect();
    let mut zp = vec![t.one()];
    for _ in 0..7 {
        zp.push(t.mul(zp.last().unwrap(), t.z8()));
    }
    let mut out = Vec::with_capacity(tables.products.len());
    for p in &tables.products {
        let mut acc = t.zero();
        for (k, v) in &p.terms {
            assert!(*k < 8, "z8 power {k} out of range");
            assert_eq!(v.len(), rho.len(), "exponent vector length");
            let mut term = zp[*k].clone();
            for (idx, &e) in v.iter().enumerate() {
                if e != 0 {
                    term = t.mul(&term, &t.pow(&rho[idx], e as u64));
                }
            }
            acc = t.add(&acc, &term);
        }
        out.push(ThetaSquare { a: p.a, b1: p.b1, b2: p.b2, value: acc });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::roots::es_values;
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

    #[test]
    fn evaluates_all_106_products() {
        let (t, tables, es) = ctx();
        let sq = theta_squares(t, tables, &es);
        assert_eq!(sq.len(), 106);
        assert_eq!(sq.len(), tables.products.len());
        // Non-degenerate: not all zero (a vanishing even theta would mean a
        // hyperelliptic codomain — not this instance, label "Jacobian").
        let zeros = sq.iter().filter(|s| t.is_zero(&s.value)).count();
        assert!(zeros < sq.len(), "all theta squares vanish");
    }

    #[test]
    fn off_diagonal_square_consistency() {
        let (t, tables, es) = ctx();
        let sq = theta_squares(t, tables, &es);
        let key = |s: &ThetaSquare| (s.a, s.b1, s.b2);
        let mut map = std::collections::HashMap::new();
        for s in &sq {
            map.insert(key(s), s.value.clone());
        }
        let mut checked = 0;
        for s in &sq {
            if s.b1 == s.b2 {
                continue;
            }
            let d1 = map.get(&(s.a, s.b1, s.b1.clone()));
            let d2 = map.get(&(s.a, s.b2, s.b2.clone()));
            if let (Some(d1), Some(d2)) = (d1, d2) {
                // Theta[(a,b1,b2)]^2 = Theta[(a,b1,b1)] * Theta[(a,b2,b2)].
                let lhs = t.mul(&s.value, &s.value);
                let rhs = t.mul(d1, d2);
                assert_eq!(lhs, rhs, "square identity failed for {:?}", key(s));
                checked += 1;
            }
        }
        assert!(checked > 0, "no off-diagonal square checks fired — weak test");
        println!("square-identity checks fired: {checked}");
    }
}

// ---------------------------------------------------------------------------
// individual_thetas (fpquartic.py:243): extract the individual theta values
// from the squares, up to the row sign patterns, filtering by the 315 frozen
// Riemann relations.

/// A theta characteristic: (a | b) halves, 3-bit vectors over F_2.
pub type Char = ([usize; 3], [usize; 3]);

/// The 36 even characteristics q(c) = a.b = 0 (mod 2), in the study's order
/// (a ascending, then b ascending over BITS3 = lex 3-bit vectors).
pub fn even_chars() -> Vec<Char> {
    let mut out = Vec::new();
    for a in 0..8u64 {
        let av = [(a >> 2) as usize, ((a >> 1) & 1) as usize, (a & 1) as usize];
        for b in 0..8u64 {
            let bv = [(b >> 2) as usize, ((b >> 1) & 1) as usize, (b & 1) as usize];
            let q = (av[0] * bv[0] + av[1] * bv[1] + av[2] * bv[2]) % 2;
            if q == 0 {
                out.push((av, bv));
            }
        }
    }
    out
}

/// One Riemann relation: m0 + s2*m1 + s3*m2 = 0 with m_i = prod of the
/// theta values over the 4 characteristics of k_i.
#[derive(Clone, Debug)]
pub struct RiemannRel {
    pub ks: Vec<Vec<Char>>,
    pub signs: (i64, i64),
}

/// Typed loader for riemann_rel.json (carried raw by ThetaTables).
pub fn load_riemann(rels_json: &crate::json::Json) -> Vec<RiemannRel> {
    let arr = rels_json.as_arr().expect("riemann array");
    let mut out = Vec::with_capacity(arr.len());
    for entry in arr {
        let ev = entry.as_arr().expect("entry");
        assert_eq!(ev.len(), 2, "entry arity");
        let ks_json = ev[0].as_arr().expect("ks");
        let mut ks = Vec::new();
        for k in ks_json {
            let mut chars = Vec::new();
            for c in k.as_arr().expect("k") {
                let cv = c.as_arr().expect("char");
                assert_eq!(cv.len(), 2, "char arity");
                let av = cv[0].nums().expect("a bits");
                let bv = cv[1].nums().expect("b bits");
                assert_eq!(av.len(), 3);
                assert_eq!(bv.len(), 3);
                chars.push((
                    [av[0] as usize, av[1] as usize, av[2] as usize],
                    [bv[0] as usize, bv[1] as usize, bv[2] as usize],
                ));
            }
            ks.push(chars);
        }
        let ss = ev[1].nums().expect("signs");
        assert_eq!(ss.len(), 2, "sign arity");
        out.push(RiemannRel { ks, signs: (ss[0], ss[1]) });
    }
    out
}

/// One candidate individual-theta vector, indexed by `even_chars()` order.
#[derive(Clone, Debug)]
pub struct ThetaVec {
    pub vals: Vec<El>,
}

/// Extract candidate theta vectors from the squares: per row `a`, fix the
/// reference `b0` (first nonzero diagonal square), take its square root, and
/// divide the row's off-diagonal squares by it; then filter the 128 row sign
/// patterns (first row fixed +1, mirroring `dict(zip(BITS3, (1,) + bits))`)
/// by the Riemann relations. Returns all passing candidates in the study's
/// enumeration order (itertools.product((1,-1), repeat=7) lexicographic).
pub fn individual_thetas(
    t: &Tower,
    sq: &[ThetaSquare],
    rels: &[RiemannRel],
) -> Vec<ThetaVec> {
    use std::collections::HashMap;
    let chars = even_chars();
    let n = chars.len();
    // Key: (a, b1, b2) — three 3-bit vectors, matching the study's P[(a,b1,b2)].
    let mut pmap: HashMap<([usize; 3], [usize; 3], [usize; 3]), El> = HashMap::new();
    for s in sq {
        pmap.insert((s.a, s.b1, s.b2), s.value.clone());
    }
    // Rows: a -> sorted list of b with (a,b) even.
    let mut rows: Vec<Vec<Char>> = (0..8).map(|_| Vec::new()).collect();
    let mut char_index: HashMap<Char, usize> = HashMap::new();
    for (i, c) in chars.iter().enumerate() {
        char_index.insert(*c, i);
        let a_idx = (c.0[0] * 4 + c.0[1] * 2 + c.0[2]) as usize;
        rows[a_idx].push(*c);
    }
    for r in rows.iter_mut() {
        r.sort();
    }
    // base[(a,b)] per row.
    let mut base: Vec<El> = vec![t.zero(); n];
    for r in 0..8 {
        let bs: Vec<Char> = rows[r].clone();
        // b0: first b with nonzero diagonal square.
        let b0 = *bs
            .iter()
            .find(|b| {
                let key = (b.0, b.1, b.1); // (a, b, b)
                pmap.get(&key).map_or(false, |v| !t.is_zero(v))
            })
            .expect("zero_row");
        let a = b0.0;
        let d0 = pmap.get(&(a, b0.1, b0.1)).expect("diagonal square");
        let t0 = t.sqrt(d0).expect("sqrt of diagonal");
        for b in &bs {
            let idx = char_index[b];
            if *b == b0 {
                base[idx] = t0.clone();
            } else {
                let (lo, hi) = if b0.1 <= b.1 { (b0.1, b.1) } else { (b.1, b0.1) };
                let p = pmap.get(&(a, lo, hi)).expect("off-diagonal square");
                base[idx] = t.mul(p, &t.inv(&t0));
            }
        }
        // Sanity: row products match the squares.
        for b1 in &bs {
            for b2 in &bs {
                let i1 = char_index[b1];
                let i2 = char_index[b2];
                let (lo, hi) = if b1.1 <= b2.1 { (b1.1, b2.1) } else { (b2.1, b1.1) };
                let p = &pmap[&(b1.0, lo, hi)];
                assert_eq!(t.mul(&base[i1], &base[i2]), *p, "same-row product mismatch");
            }
        }
    }
    assert!(base.iter().all(|v| !t.is_zero(v)), "vanishing_even_theta");

    // 128 sign patterns, first row (+1) fixed; enumeration mirrors
    // itertools.product((1,-1), repeat=7): position i takes value
    // -1 iff bit (6-i) of the pattern index is 1.
    let mut cands: Vec<ThetaVec> = Vec::new();
    for n_pat in 0..127u32 + 1 {
        let mut signs = [1i64; 8];
        for i in 0..7 {
            let bit = (n_pat >> (6 - i)) & 1;
            signs[i + 1] = if bit == 1 { -1 } else { 1 };
        }
        let th: Vec<El> = (0..n)
            .map(|i| {
                let c = chars[i];
                let a_idx = (c.0[0] * 4 + c.0[1] * 2 + c.0[2]) as usize;
                if signs[a_idx] == 1 {
                    base[i].clone()
                } else {
                    t.neg(&base[i])
                }
            })
            .collect();
        // Riemann relation filter.
        let mut ok = true;
        for rel in rels {
            let mut m = vec![t.zero(); 3];
            for (mi, k) in rel.ks.iter().enumerate() {
                let mut v = t.one();
                for c in k {
                    let ci = char_index[c];
                    v = t.mul(&v, &th[ci]);
                }
                m[mi] = v;
            }
            let m1 = if rel.signs.0 == 1 { m[1].clone() } else { t.neg(&m[1]) };
            let m2 = if rel.signs.1 == 1 { m[2].clone() } else { t.neg(&m[2]) };
            let tot = t.add(&m[0], &t.add(&m1, &m2));
            if !t.is_zero(&tot) {
                ok = false;
                break;
            }
        }
        if ok {
            cands.push(ThetaVec { vals: th });
        }
    }
    cands
}

#[cfg(test)]
mod individual_tests {
    use super::*;
    use crate::roots::es_values;
    use crate::tables::load;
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

    #[test]
    fn even_char_count() {
        assert_eq!(even_chars().len(), 36);
    }

    #[test]
    fn riemann_relations_load() {
        let (_t, tables, _es) = ctx();
        let rels = load_riemann(&tables.riemann_raw);
        assert_eq!(rels.len(), 315);
        for r in &rels {
            assert_eq!(r.ks.len(), 3, "relation arity");
            for k in &r.ks {
                assert_eq!(k.len(), 4, "product arity");
            }
        }
    }

    #[test]
    fn individual_thetas_yield_64_candidates() {
        let (t, tables, es) = ctx();
        let sq = theta_squares(t, tables, &es);
        let rels = load_riemann(&tables.riemann_raw);
        let cands = individual_thetas(t, &sq, &rels);
        // The study's census diagnostic recorded n_row_sign_patterns_ok = 64
        // on every row: the relations cut 128 patterns to 64 (global sign
        // symmetry: each m_i is a product of 4 theta values, so the
        // relations are invariant under th -> -th).
        assert_eq!(cands.len(), 64, "got {} candidates", cands.len());
        // The enumeration fixes the first row's sign at +1, so the 64 passing
        // patterns are NOT closed under the global flip inside the list; the
        // flip lives outside it. Verify the underlying invariance instead:
        // each m_i is a product of 4 theta values, so the global sign flip
        // leaves every relation unchanged — check it directly on the first
        // candidate's flip.
        let chars = even_chars();
        let neg: Vec<El> = cands[0].vals.iter().map(|v| t.neg(v)).collect();
        for rel in &rels {
            let mut m = vec![t.zero(); 3];
            for (mi, k) in rel.ks.iter().enumerate() {
                let mut v = t.one();
                for c in k {
                    let ci = chars.iter().position(|x| *x == *c).expect("char");
                    v = t.mul(&v, &neg[ci]);
                }
                m[mi] = v;
            }
            let m1 = if rel.signs.0 == 1 { m[1].clone() } else { t.neg(&m[1]) };
            let m2 = if rel.signs.1 == 1 { m[2].clone() } else { t.neg(&m[2]) };
            let tot = t.add(&m[0], &t.add(&m1, &m2));
            assert!(t.is_zero(&tot), "global flip broke a relation");
        }
    }
}

// ---------------------------------------------------------------------------
// frobenius_label_action (fpquartic.py:285): recover the Frobenius label
// action g on the 36 even characteristics from the theta squares:
// (Theta^p)(c) = lambda * mu4 * Theta(g c), recovered by matching fourth
// powers of ratios (the fourth power kills the 8th-root ambiguity). The
// action is affine: apply(c) = h + sum_{k: v_k = 1} cols[k] over F_2^6.

/// The affine label action: g (index map on even characteristics), plus the
/// F_2-affine data (h, cols) reproducing g on all 36 even characteristics.
#[derive(Clone, Debug)]
pub struct LabelAction {
    /// g[c] = index of the image characteristic of c (even_chars order).
    pub g: Vec<usize>,
    pub h: [usize; 6],
    pub cols: [[usize; 6]; 6],
}

impl LabelAction {
    /// Apply the affine action to a characteristic (F_2^6 affine map).
    pub fn apply(&self, c: &Char) -> Char {
        let v = [c.0[0], c.0[1], c.0[2], c.1[0], c.1[1], c.1[2]];
        let mut out = self.h;
        for k in 0..6 {
            if v[k] == 1 {
                for i in 0..6 {
                    out[i] = (out[i] + self.cols[k][i]) % 2;
                }
            }
        }
        (
            [out[0], out[1], out[2]],
            [out[3], out[4], out[5]],
        )
    }
}

/// Recover the label action from the theta squares. Returns None unless
/// exactly one reference `d` yields a bijective g (the study: unique on
/// every row, `label_matches = 1`).
pub fn frobenius_label_action(t: &Tower, sq: &[ThetaSquare]) -> Option<LabelAction> {
    use std::collections::HashMap;
    let chars = even_chars();
    let n = chars.len();
    let mut pmap: HashMap<([usize; 3], [usize; 3], [usize; 3]), El> = HashMap::new();
    for s in sq {
        pmap.insert((s.a, s.b1, s.b2), s.value.clone());
    }
    // Theta[c] = the diagonal square P[(a, b, b)].
    let theta_diag: Vec<El> = chars
        .iter()
        .map(|c| pmap.get(&(c.0, c.1, c.1)).expect("diagonal square").clone())
        .collect();
    let sT: Vec<El> = theta_diag.iter().map(|v| t.pow(v, 47)).collect();
    let four4: Vec<El> = theta_diag.iter().map(|v| t.pow(v, 4)).collect();
    let cref = 0usize; // ZC = ((0,0,0),(0,0,0)) is the first even characteristic.
    let sT_ref4 = t.pow(&sT[cref], 4);

    let mut found: Vec<Vec<usize>> = Vec::new();
    for d in 0..n {
        let base = t.mul(&four4[d], &t.inv(&sT_ref4));
        let mut g = vec![usize::MAX; n];
        let mut ok = true;
        for c in 0..n {
            let s4 = t.pow(&sT[c], 4);
            let tt = t.mul(&s4, &base);
            let hits: Vec<usize> = (0..n).filter(|&i| four4[i] == tt).collect();
            if hits.len() != 1 {
                ok = false;
                break;
            }
            g[c] = hits[0];
        }
        if ok {
            let uniq: std::collections::HashSet<usize> = g.iter().copied().collect();
            if uniq.len() == n {
                found.push(g);
            }
        }
    }
    if found.len() != 1 {
        return None;
    }
    let g = found[0].clone();
    let char_pos: HashMap<Char, usize> = chars.iter().copied().enumerate().map(|(i, c)| (c, i)).collect();
    let vec6 = |c: &Char| [c.0[0], c.0[1], c.0[2], c.1[0], c.1[1], c.1[2]];
    let h = vec6(&chars[g[cref]]);
    let mut cols = [[0usize; 6]; 6];
    for k in 0..6 {
        let e: Vec<usize> = (0..6).map(|i| if i == k { 1 } else { 0 }).collect();
        let c = ([e[0], e[1], e[2]], [e[3], e[4], e[5]]);
        let img = g[*char_pos.get(&c).expect("unit characteristic even")];
        let ib = vec6(&chars[img]);
        for i in 0..6 {
            cols[k][i] = (ib[i] + h[i]) % 2;
        }
    }
    let act = LabelAction { g, h, cols };
    // Affinity assert: apply reproduces g on all 36 even characteristics.
    for (i, c) in chars.iter().enumerate() {
        assert_eq!(act.apply(c), chars[act.g[i]], "label action not affine at {c:?}");
    }
    Some(act)
}

#[cfg(test)]
mod label_tests {
    use super::*;
    use crate::roots::es_values;
    use crate::tables::load;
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

    #[test]
    fn label_action_recovered_and_affine() {
        let (t, tables, es) = ctx();
        let sq = theta_squares(t, tables, &es);
        let act = frobenius_label_action(t, &sq).expect("label action not unique");
        // Bijective on the 36 even characteristics.
        let mut seen = std::collections::BTreeSet::new();
        for &gi in &act.g {
            assert!(seen.insert(gi), "g not bijective");
        }
        assert_eq!(seen.len(), 36);
        // The affine apply agrees with g (asserted inside) and is F_2-affine:
        // apply(c1 + c2) = apply(c1) + apply(c2) + apply(ZC).
        let chars = even_chars();
        let zc = chars[0];
        let azc = act.apply(&zc);
        for c1 in &chars {
            for c2 in &chars {
                let sum = (
                    [(c1.0[0] + c2.0[0]) % 2, (c1.0[1] + c2.0[1]) % 2, (c1.0[2] + c2.0[2]) % 2],
                    [(c1.1[0] + c2.1[0]) % 2, (c1.1[1] + c2.1[1]) % 2, (c1.1[2] + c2.1[2]) % 2],
                );
                let a1 = act.apply(c1);
                let a2 = act.apply(c2);
                let lhs = act.apply(&sum);
                let rhs = (
                    [(a1.0[0] + a2.0[0] + azc.0[0]) % 2, (a1.0[1] + a2.0[1] + azc.0[1]) % 2, (a1.0[2] + a2.0[2] + azc.0[2]) % 2],
                    [(a1.1[0] + a2.1[0] + azc.1[0]) % 2, (a1.1[1] + a2.1[1] + azc.1[1]) % 2, (a1.1[2] + a2.1[2] + azc.1[2]) % 2],
                );
                assert_eq!(lhs, rhs, "not F_2-affine");
            }
        }
    }
}

#[cfg(test)]
mod thomae_probe {
    use super::*;
    use crate::roots::{es_values, thomae_monos};

    fn eq(t: &Tower, a: &El, b: &El) -> bool {
        t.is_zero(&t.sub(a, b))
    }

    /// Structural probe (4b.1, 2026-12-10): does B's individual-theta data
    /// sit on the Thomae monomials over `es`? The frozen p=47 B has NO
    /// vanishing even theta (individual_thetas asserts it), yet there are 36
    /// even characteristics vs 35 monomials (4-subsets containing slot 0;
    /// A ~ complement give the same monomial). Record the count structure
    /// (vanishing / distinct) and whether a kappa matching vals[c] =
    /// kappa * T[A_c] exists on the distinct values.
    #[test]
    fn b_side_thomae_count_structure() {
        let t = Tower::new();
        let tables = load(&formulas_dir()).expect("tables");
        let es = es_values(&t, 4);
        let sq = theta_squares(&t, &tables, &es);
        let rels = load_riemann(&tables.riemann_raw);
        let cands = individual_thetas(&t, &sq, &rels);
        assert!(!cands.is_empty());
        let th = &cands[0];
        // theta[c]^4 for each of the 36 even characteristics.
        let vals: Vec<El> = th
            .vals
            .iter()
            .map(|v| {
                let v2 = t.mul(v, v);
                t.mul(&v2, &v2)
            })
            .collect();
        let monos = thomae_monos(&t, &es);
        assert_eq!(monos.len(), 35);
        assert_eq!(vals.len(), 36);

        let zeros = vals.iter().filter(|v| t.is_zero(v)).count();
        // Distinct non-zero values (pairwise; El ordering not assumed).
        let nz: Vec<usize> = (0..36).filter(|&i| !t.is_zero(&vals[i])).collect();
        let mut distinct: Vec<usize> = Vec::new();
        for &i in &nz {
            if !distinct.iter().any(|&j| eq(&t, &vals[i], &vals[j])) {
                distinct.push(i);
            }
        }
        println!(
            "B theta^4: {} vanishing; {} non-vanishing; {} distinct",
            zeros,
            nz.len(),
            distinct.len()
        );

        // kappa matching on the distinct values vs the 35 monomials.
        let mut matched = false;
        if distinct.len() <= 35 {
            'anchor: for a0 in 0..35 {
                let kappa = t.mul(&vals[distinct[0]], &t.inv(&monos[a0]));
                let mut used = [false; 35];
                let mut ok = true;
                for &di in &distinct {
                    let target = t.mul(&vals[di], &t.inv(&kappa));
                    let mut hit = None;
                    for a in 0..35 {
                        if !used[a] && eq(&t, &target, &monos[a]) {
                            hit = Some(a);
                            break;
                        }
                    }
                    match hit {
                        Some(a) => used[a] = true,
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if ok {
                    matched = true;
                    println!("  kappa matching FOUND (anchor mono {a0})");
                    break 'anchor;
                }
            }
        }
        if !matched {
            println!("  kappa matching: NONE on distinct values");
        }
        // Structural facts pinned for the frozen p=47 instance:
        //  - B has no vanishing even theta (individual_thetas relies on this);
        //  - all 36 theta^4 values are distinct;
        //  - they do NOT sit on the 35 Thomae monomials over es (no kappa):
        //    es is isogeny-input data for the PRODS duplication identities,
        //    not B's own branch points (B = Jac(plane quartic), not
        //    hyperelliptic). The Thomae monomials apply to J (hyperelliptic),
        //    via its own branch data (roots.rs raw_u_values), not to B.
        assert_eq!(zeros, 0, "B unexpectedly has a vanishing even theta");
        assert_eq!(distinct.len(), 36, "B theta^4 values not all distinct");
        assert!(!matched, "B theta unexpectedly sits on the es Thomae monomials");
    }
}
