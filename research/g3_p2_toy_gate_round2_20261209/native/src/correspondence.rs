//! Increment 4b.1 (cont.) — the characteristic<->4-subset correspondence of the
//! 8 level-2 theta nulls of J(C), and the nulls themselves (the gating piece of
//! the theta_g reuse option, README 4b.3; session log 2026-12-10 ~13:40).
//!
//! Conventions (pinned from isogeny_algos/src/theta_g.rs and the study's
//! thetalib.py):
//!  * theta_g null index m <-> theta constant [m/2, 0](0) (split_score docstring;
//!    fundamental_squares_g's Riemann relation out[a*m+b] = sum_c (-1)^{b.c} n_c
//!    n_{c^a}), i.e. study characteristic (a, b) = (m, 0), with
//!    thetas(T)[(a,b)] = theta[a/2; b/2](0, T). Parity: (m, 0) is even for every
//!    m (a.b == 0), so all 8 coordinate nulls are even theta constants.
//!  * Thomae: theta[c]^4 = detA^2 * kappa * T[A_c]. isogeny_g is projectively
//!    invariant under a common scaling of the nulls (every quantity is a ratio:
//!    x0 = H(S(null^2)), the D-chi/D-chi' ratios, the D^2 ~ H(S(null)) check),
//!    so the char-0 normalisation (detA, kappa) cancels and it suffices to take
//!    n_c := M_{A_c} = prod of rho_ij over the 12 pairs within A_c and within
//!    A_c^c, rho_ij = (es[j] - es[i])^{1/4} with the same deterministic root
//!    choice as theta::theta_squares (so n_c^4 = T_es[A_c] exactly).
//!
//! The correspondence is read from the frozen prods table (formulas/
//! prod_001000.json — es convention, no sigma_l0 transport needed):
//!  * a = 0 diagonal identities (b1 = b2 = b; 8 identities, 7 terms each):
//!    theta_B[0;b]^2 = sum_beta theta_S[(beta,0)]^2; every term is
//!    z8^k * M_A^2 — exponent vector all 2s with nnz 12 — so A is read off as
//!    the K4 u K4 components of the pair graph of e/2. There are 7 terms
//!    because beta = (1,1,1) vanishes at tau+S (report field
//!    vanishing_even_tauS = [(1,1,1),(0,0,0)]). All 8 identities give the same
//!    7-subset set (tested); the term<->beta labels are lost in the sum and are
//!    recovered by the search below.
//!  * a != 0 diagonal identities (28 identities, 6 terms each): term(beta) =
//!    theta_S[(a(+)-beta,0)] * theta_S[(beta,0)] = z8^k * M_{A(a(+)-beta)} *
//!    M_{A(beta)} — exponent vector chi(A1) + chi(A2) (16 ones, 4 twos). The
//!    terms are b-independent (tested); beta = (1,1,1) and beta = a(+)(1,1,1)
//!    drop out (vanishing factor).
//!  * Search: bijections of the 7 known subsets onto the 7 non-vanishing a-axis
//!    characteristics, pruned by (i) affine XOR-linearity
//!    A_(c,0) = A_(0,0,0) (+) L.c (the study's subset_map_linear closure,
//!    derive.py), and (ii) the a != 0 predicted-vs-stored term multisets.
//!    A_((1,1,1),0) is then derived by linearity. Uniqueness is asserted in
//!    tests; the definitive certification remains the isogeny_g + Smith
//!    T1-T6 agreement of the next increment.
//!
//! Shift knob: the solved correspondence is the theta_S one (S = [0,0,1,0,0,0]
//! of the frozen config). theta_S[c] and theta_J[c] differ by the S-shift on
//! characteristics (quasi-periodicity), i.e. by some sigma(S) in the char
//! lattice; level2_nulls therefore takes an explicit shift s with
//! n_c = M_{corr[c (+) s]}. s = [0,0,0] assumes the two coincide; if the Smith
//! agreement of increment 4b.3 fails, the 8 shifts are the first knob to try
//! (session log 2026-12-10).
//!
//! Resolved (2026-12-10, tests pin uniqueness): the unique solution is
//!   A_(0,0,0),0 = {0,2,4,6}   A_(0,0,1),0 = {0,1,3,4}
//!   A_(0,1,0),0 = {0,2,3,5}   A_(0,1,1),0 = {0,1,5,6}
//!   A_(1,0,0),0 = {0,3,6,7}   A_(1,0,1),0 = {0,1,2,7}
//!   A_(1,1,0),0 = {0,4,5,7}   A_(1,1,1),0 = {0,2,4,6}  (vanishing char:
//!   shares its monomial with the base - the 36-vs-35 collision reading).
//! All 8 nulls are nonzero over F_{47^28} (the seed-1 "vanishing_even_tauS"
//! was a numerical-configuration artifact, not an F_47 fact). Series analysis
//! of the S = s_11 quasi-periodicity (thetalib thetas at T+S: the factor
//! (-1)^{n_1(1+a_1)} z8^{a_1} flips the second a-component) suggests the
//! theta_J reading is the shift [0,1,0] (index ^2) of this theta_S solution -
//! a hypothesis until the increment-4b.3 Smith agreement decides.

use crate::ff::Field;
use crate::tables::ThetaTables;
use crate::tower::{El, Tower};

/// Characteristic index convention: (x, y, z) -> x | y<<1 | z<<2 (component k
/// is bit k, matching theta_g's "index bit k = characteristic component k").
pub fn char_idx(c: [usize; 3]) -> usize {
    c[0] | (c[1] << 1) | (c[2] << 2)
}

/// The a-axis characteristic that vanishes at tau+S (frozen report field
/// vanishing_even_tauS = [(1,1,1),(0,0,0)]).
pub const VAN: [usize; 3] = [1, 1, 1];

/// chi(A): the 28-dim F_2 pair indicator — 1 on the 6 pairs within A and the
/// 6 pairs within A^c, in `pairs` indexing (tables.pairs).
pub fn chi(pairs: &[(usize, usize)], a: &[usize; 4]) -> Vec<usize> {
    let mut out = vec![0usize; pairs.len()];
    for (idx, &(i, j)) in pairs.iter().enumerate() {
        let ai = a.contains(&i);
        let aj = a.contains(&j);
        if ai == aj {
            out[idx] = 1;
        }
    }
    out
}

/// Read the 4-subset out of an exponent vector with entries in {0, 2} and
/// nnz 12 (a term z8^k * M_A^2): e/2 = chi(A); the pair graph is K4(A) u
/// K4(A^c) with every slot of degree 3. Returns the normed component
/// (lexicographically smaller of the two, kernel.rs normset convention).
pub fn subset_from_double(pairs: &[(usize, usize)], e: &[usize]) -> Option<[usize; 4]> {
    assert_eq!(e.len(), pairs.len());
    let mut adj = [[false; 8]; 8];
    let mut n = 0usize;
    for (idx, &ex) in e.iter().enumerate() {
        if ex == 2 {
            let (i, j) = pairs[idx];
            adj[i][j] = true;
            adj[j][i] = true;
            n += 1;
        } else if ex != 0 {
            return None;
        }
    }
    if n != 12 {
        return None;
    }
    // connected component of slot 0
    let mut comp = [false; 8];
    comp[0] = true;
    for _ in 0..8 {
        let mut changed = false;
        for i in 0..8 {
            if comp[i] {
                for j in 0..8 {
                    if adj[i][j] && !comp[j] {
                        comp[j] = true;
                        changed = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }
    let s1: Vec<usize> = (0..8).filter(|&i| comp[i]).collect();
    if s1.len() != 4 {
        return None;
    }
    let s2: Vec<usize> = (0..8).filter(|i| !comp[*i]).collect();
    let pick = if s1 < s2 { &s1 } else { &s2 };
    Some([pick[0], pick[1], pick[2], pick[3]])
}

/// The 7-subset set of the a=0 diagonal identity terms; identical across all
/// 8 identities (asserted).
pub fn a_axis_subset_set(tables: &ThetaTables) -> Vec<[usize; 4]> {
    let mut set: Option<Vec<[usize; 4]>> = None;
    let mut n_id = 0;
    for p in &tables.products {
        if p.a != [0, 0, 0] || p.b1 != p.b2 {
            continue;
        }
        n_id += 1;
        let mut subs: Vec<[usize; 4]> = p
            .terms
            .iter()
            .map(|(_, e)| subset_from_double(&tables.pairs, e).expect("a=0 diagonal term shape"))
            .collect();
        subs.sort();
        subs.dedup();
        match &set {
            None => set = Some(subs),
            Some(s) => assert_eq!(*s, subs, "a=0 diagonal identities disagree"),
        }
    }
    assert_eq!(n_id, 8, "expected 8 a=0 diagonal identities");
    let set = set.unwrap();
    assert_eq!(set.len(), 7, "expected 7 distinct subsets (8 betas - vanishing)");
    set
}

fn permutations7() -> Vec<[usize; 7]> {
    fn rec(cur: &mut Vec<usize>, rest: &mut Vec<usize>, out: &mut Vec<[usize; 7]>) {
        if rest.is_empty() {
            out.push([cur[0], cur[1], cur[2], cur[3], cur[4], cur[5], cur[6]]);
            return;
        }
        for i in 0..rest.len() {
            let v = rest.remove(i);
            cur.push(v);
            rec(cur, rest, out);
            cur.pop();
            rest.insert(i, v);
        }
    }
    let mut out = Vec::new();
    rec(&mut Vec::new(), &mut (0..7).collect::<Vec<usize>>(), &mut out);
    out
}

/// All assignments of the 7 known subsets to the 7 non-vanishing a-axis
/// characteristics that are affine-XOR-linear and reproduce every a != 0
/// diagonal identity's term exponent multiset. Each solution carries the
/// derived vanishing subset A_((1,1,1),0) at index char_idx(VAN).
pub fn solve_correspondence(tables: &ThetaTables) -> Vec<[[usize; 4]; 8]> {
    let pairs = &tables.pairs;
    let set = a_axis_subset_set(tables);
    let van_i = char_idx(VAN);
    let nz: Vec<usize> = (0..8).filter(|&c| c != van_i).collect();

    // stored a != 0 diagonal term multisets, one per a (b-independent: the
    // 4 stored identities per a agree — asserted in a_axis_term_consistency).
    let mut stored: Vec<(usize, Vec<Vec<usize>>)> = Vec::new();
    for p in &tables.products {
        if p.a == [0, 0, 0] || p.b1 != p.b2 {
            continue;
        }
        let ai = char_idx(p.a);
        let mut terms: Vec<Vec<usize>> = p.terms.iter().map(|(_, e)| e.clone()).collect();
        terms.sort();
        if let Some((_, prev)) = stored.iter_mut().find(|(x, _)| *x == ai) {
            assert_eq!(*prev, terms, "a!=0 diagonal terms depend on b for a={:?}", p.a);
        } else {
            stored.push((ai, terms));
        }
    }
    assert_eq!(stored.len(), 7, "expected 7 a!=0 diagonal classes");

    let mask = |s: &[usize; 4]| -> u8 { s.iter().fold(0u8, |m, &i| m | (1 << i)) };
    // pair indicator of a mask (representative-independent: chi(v) = chi(v ^ 255))
    let chi_m = |m: u8| -> Vec<usize> {
        pairs
            .iter()
            .map(|&(i, j)| if (m >> i & 1) == (m >> j & 1) { 1 } else { 0 })
            .collect()
    };

    let mut solutions = Vec::new();
    for perm in permutations7() {
        let mut assign = [[0usize; 4]; 8];
        for (i, &c) in nz.iter().enumerate() {
            assign[c] = set[perm[i]];
        }
        let masks: Vec<u8> = (0..8).map(|c| mask(&assign[c])).collect();
        // (1) linearity of the base differences: D_c = A_c (+) A_0 (mask xor);
        // chi(D_{c1^c2}) = chi(D_{c1} ^ D_{c2}) for all distinct non-vanishing
        // c1, c2 with c1^c2 non-vanishing. (The plain symmetric difference
        // cancels the base, so the differences - not the subsets - are linear.)
        let d: Vec<u8> = masks.iter().map(|&m| m ^ masks[0]).collect();
        let mut ok = true;
        'lin: for x in 0..nz.len() {
            for y in (x + 1)..nz.len() {
                let c3 = nz[x] ^ nz[y];
                if c3 == van_i {
                    continue;
                }
                if chi_m(d[c3]) != chi_m(d[nz[x]] ^ d[nz[y]]) {
                    ok = false;
                    break 'lin;
                }
            }
        }
        if !ok {
            continue;
        }
        // (2) the vanishing subset derived by linearity must be consistent
        // across all decompositions van = c1 ^ (c1 ^ van), c1 != 0 (c1 = 0 is
        // circular: it would need A_van itself).
        let norm_set = |m: u8| -> u8 {
            let comp = (!m) & 0xFF;
            let bits = |x: u8| -> Vec<usize> { (0..8).filter(|&i| x >> i & 1 == 1).collect() };
            let (b1, b2) = (bits(m), bits(comp));
            if b1 <= b2 {
                m
            } else {
                comp
            }
        };
        let mut vans: Option<u8> = None;
        for &c1 in &nz {
            if c1 == 0 {
                continue;
            }
            let v = norm_set(masks[c1] ^ masks[c1 ^ van_i]);
            match vans {
                None => vans = Some(v),
                Some(w) if w == v => {}
                Some(_) => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok {
            continue;
        }
        let mv = vans.unwrap();
        let van_subset: [usize; 4] = {
            let mut v: Vec<usize> = (0..8).filter(|&i| mv >> i & 1 == 1).collect();
            v.sort();
            [v[0], v[1], v[2], v[3]]
        };
        let mut full = assign;
        full[van_i] = van_subset;
        // (3) a != 0 diagonal term multisets: predicted
        // {chi(A_(a^beta)) + chi(A_(beta)) : beta notin {van, a^van}}.
        for &(ai, ref terms) in &stored {
            let mut predicted: Vec<Vec<usize>> = Vec::new();
            for b in 0..8usize {
                if b == van_i || (ai ^ b) == van_i {
                    continue; // vanishing factor drops the term
                }
                let c1 = ai ^ b; // char (a (+)- beta, 0)
                let mut e = chi(pairs, &full[c1]);
                let e2 = chi(pairs, &full[b]);
                for (x, y) in e.iter_mut().zip(e2) {
                    *x += y;
                }
                predicted.push(e);
            }
            predicted.sort();
            if predicted != *terms {
                ok = false;
                break;
            }
        }
        if ok {
            solutions.push(full);
        }
    }
    solutions
}

/// The unique correspondence (asserted), then the 8 level-2 theta nulls of
/// J(C): n_c = M_{corr[c (+) s]} with the same rho root choices as
/// theta::theta_squares. `shift` is the theta_S -> theta_J char-lattice knob
/// (module docs); [0,0,0] is the default reading.
pub fn level2_nulls(t: &Tower, tables: &ThetaTables, es: &[El], shift: [usize; 3]) -> Vec<El> {
    assert_eq!(es.len(), 8);
    let sols = solve_correspondence(tables);
    assert_eq!(sols.len(), 1, "correspondence not unique: {} solutions", sols.len());
    let corr = &sols[0];
    let s = char_idx(shift);
    let rho: Vec<El> = tables
        .pairs
        .iter()
        .map(|&(i, j)| crate::theta::fourth_root(t, &t.sub(&es[j], &es[i])))
        .collect();
    (0..8)
        .map(|c| {
            let a = &corr[c ^ s];
            let mut acc = t.one();
            for (idx, &e) in chi(&tables.pairs, a).iter().enumerate() {
                if e == 1 {
                    acc = t.mul(&acc, &rho[idx]);
                }
            }
            acc
        })
        .collect()
}

/// Port of isogeny_algos::theta_g::fundamental_squares_g: out[a*m+b] =
/// theta[a/2, b/2](0)^2 = sum_c (-1)^{b.c} n_c n_{c^a} from the 8 level-2
/// nulls. For genuine nulls of a ppav the 28 odd entries (a.b odd) vanish
/// (Riemann) and the 36 even entries do not (non-degenerate instance).
pub fn fundamental_squares(t: &Tower, n: &[El]) -> Vec<El> {
    let m = n.len();
    assert_eq!(m, 8);
    let mut out = vec![t.zero(); m * m];
    for a in 0..m {
        for b in 0..m {
            let mut s = t.zero();
            for c in 0..m {
                let p = t.mul(&n[c], &n[c ^ a]);
                if (b & c).count_ones() % 2 == 1 {
                    s = t.sub(&s, &p);
                } else {
                    s = t.add(&s, &p);
                }
            }
            out[a * m + b] = s;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::roots::es_values;
    use crate::tables::{formulas_dir, load};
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
    fn subset_readback_roundtrips() {
        let (t, tables, _es) = ctx();
        let pairs = &tables.pairs;
        // every 4-subset containing 0: chi -> double -> read back the same norm.
        for a in 1..8 {
            for b in (a + 1)..8 {
                for c in (b + 1)..8 {
                    let aset = [0usize, a, b, c];
                    let mut e = chi(pairs, &aset);
                    for x in e.iter_mut() {
                        *x *= 2;
                    }
                    let got = subset_from_double(pairs, &e).expect("readback");
                    let mut comp: Vec<usize> = (0..8).filter(|i| !aset.contains(i)).collect();
                    comp.sort();
                    let pick = if aset.as_slice() <= comp.as_slice() { aset } else { [comp[0], comp[1], comp[2], comp[3]] };
                    assert_eq!(got, pick, "roundtrip for {:?}", aset);
                }
            }
        }
        // off-shape vectors are rejected
        let mut bad = vec![0usize; pairs.len()];
        bad[0] = 1;
        assert!(subset_from_double(pairs, &bad).is_none());
    }

    #[test]
    fn correspondence_is_unique() {
        let (_t, tables, _es) = ctx();
        let sols = solve_correspondence(tables);
        assert_eq!(sols.len(), 1, "expected a unique correspondence, got {}", sols.len());
    }

    #[test]
    fn nulls_are_nonzero_and_distinct() {
        let (t, tables, es) = ctx();
        let n = level2_nulls(t, tables, &es, [0, 0, 0]);
        assert_eq!(n.len(), 8);
        for v in &n {
            assert!(!t.is_zero(v), "vanishing level-2 null");
        }
        // the 7 non-vanishing-subset nulls have distinct 4th powers (the 35
        // es monomials are distinct, roots::thomae_tests); the 8th (derived
        // vanishing char) either collides with one of the 7 (the 36-vs-35
        // collision reading) or with a non-a-axis char - record which.
        let fourths: Vec<El> = n.iter().map(|v| {
            let s2 = t.mul(v, v);
            t.mul(&s2, &s2)
        }).collect();
        let mut distinct: Vec<El> = Vec::new();
        for v in &fourths {
            if !distinct.iter().any(|d| d == v) {
                distinct.push(v.clone());
            }
        }
        println!("distinct null^4 values: {} of 8", distinct.len());
        assert!(distinct.len() >= 7, "unexpected null collision pattern");
    }

    #[test]
    fn nulls_satisfy_the_riemann_vanishing_pattern() {
        let (t, tables, es) = ctx();
        let n = level2_nulls(t, tables, &es, [0, 0, 0]);
        let fs = fundamental_squares(t, &n);
        // Odd characteristics vanish for any ppav (Riemann) - but note the
        // odd check is VACUOUS as a test of the nulls: the relation output
        // satisfies out = (-1)^{ab} out = -out = 0 identically for odd
        // (a,b), ANY null vector (session log 2026-12-10 ~16:00). The
        // load-bearing parts are the even-entry non-vanishing (below) and
        // the monomial exactness test. Shift-invariant (a shift permutes
        // the nulls up to signs), so this does not certify the labelling -
        // the Smith agreement decides that.
        for a in 0..8 {
            for b in 0..8 {
                let v = &fs[a * 8 + b];
                if (a & b).count_ones() % 2 == 1 {
                    assert!(t.is_zero(v), "odd entry ({a},{b}) nonzero");
                } else {
                    assert!(!t.is_zero(v), "even entry ({a},{b}) vanishes");
                }
            }
        }
        // The 36-vs-35 collision, pinned: A_van = A_0, so n_0 == n_7.
        assert!(n[0] == n[7], "collision pair n_0, n_7 not equal");
    }

    #[test]
    fn null_fourth_power_is_the_es_monomial() {
        let (t, tables, es) = ctx();
        let n = level2_nulls(t, tables, &es, [0, 0, 0]);
        let sols = solve_correspondence(tables);
        let corr = &sols[0];
        for c in 0..8 {
            let a = corr[c];
            // T_es[A] = prod (es[j] - es[i]) over the 12 pairs within A and A^c
            let mut mono = t.one();
            for &(i, j) in &tables.pairs {
                let ai = a.contains(&i);
                let aj = a.contains(&j);
                if ai == aj {
                    mono = t.mul(&mono, &t.sub(&es[j], &es[i]));
                }
            }
            let s2 = t.mul(&n[c], &n[c]);
            let n4 = t.mul(&s2, &s2);
            assert!(n4 == mono, "null {c}: n^4 != T_es[A]");
        }
    }
}
