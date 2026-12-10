//! Howe–Leprévost–Poonen glue of `E1 × E2` into split genus-2 classes.
//!
//! Standalone except path-deps on the frozen census and Richelot-walk crates.
//! `[pcc:unverified]`.

use hecdlp_bad_isogeny_class_20261209 as census;
use hecdlp_bad_isogeny_class_20261209::{
    elliptic_trace, is_squarefree, quintic_poly, SplitKind, Weil, EXHAUSTIVE_QUINTIC,
};
use hecdlp_richelot_split_walk_20261209 as walk;
use hecdlp_richelot_split_walk_20261209::{
    even_sextic_keys, quadratic_splittings, quintic_split_models, richelot, weil_of, Richelot,
};
use std::collections::{BTreeSet, HashMap};

pub const STUDY: &str = "hecdlp_glue_split_class_20261209";
pub const MASTER_SEED_HEX: &str =
    "c350b963d05a8f94063826e8262101efb141b8ffa512c8b6f42c3152e1b72cbc";
pub const ARM_A_U64: u64 = 2_393_812_615_164_786_869;
pub const ARM_B_U64: u64 = 13_291_059_165_384_271_501;
pub const HOLDOUT_U64: u64 = 1_548_775_730_211_945_826;
pub const GLUE_PRIMES: [u64; 4] = EXHAUSTIVE_QUINTIC;

pub type Poly = Vec<u64>;
pub type Triple = [u64; 3];

const PERMS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

fn pw(p: u64, mut b: u64, mut e: u64) -> u64 {
    let mut r = 1 % p;
    b %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % p;
        }
        b = b * b % p;
        e >>= 1;
    }
    r
}

fn inv(p: u64, a: u64) -> Option<u64> {
    if a % p == 0 {
        None
    } else {
        Some(pw(p, a, p - 2))
    }
}

fn sub(p: u64, x: u64, y: u64) -> u64 {
    (x + p - (y % p)) % p
}

fn add(p: u64, x: u64, y: u64) -> u64 {
    (x + y) % p
}

fn mul(p: u64, x: u64, y: u64) -> u64 {
    (x * y) % p
}

fn sq(p: u64, x: u64) -> u64 {
    mul(p, x, x)
}

fn trim(mut a: Poly) -> Poly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

fn poly_mul(p: u64, a: &[u64], b: &[u64]) -> Poly {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            r[i + j] = (r[i + j] + x * y) % p;
        }
    }
    trim(r)
}

fn scale(p: u64, a: &[u64], c: u64) -> Poly {
    trim(a.iter().map(|&x| x * c % p).collect())
}

fn cubic_from_roots(p: u64, r: Triple) -> Poly {
    let (a, b, c) = (r[0], r[1], r[2]);
    let s1 = add(p, add(p, a, b), c);
    let s2 = add(p, add(p, mul(p, a, b), mul(p, b, c)), mul(p, c, a));
    let s3 = mul(p, mul(p, a, b), c);
    vec![sub(p, 0, s3), s2, sub(p, 0, s1), 1]
}

/// HLP glue, Castryck–Decru normalisation without the published `−1` twist.
pub fn glue(p: u64, a: Triple, b: Triple) -> Option<Poly> {
    let d = |x: u64, y: u64| sub(p, x, y);
    let (a1, a2, a3) = (a[0], a[1], a[2]);
    let (b1, b2, b3) = (b[0], b[1], b[2]);
    let aa1 = add(
        p,
        add(
            p,
            mul(p, sq(p, d(a1, a2)), inv(p, d(b1, b2))?),
            mul(p, sq(p, d(a2, a3)), inv(p, d(b2, b3))?),
        ),
        mul(p, sq(p, d(a3, a1)), inv(p, d(b3, b1))?),
    );
    let bb1 = add(
        p,
        add(
            p,
            mul(p, sq(p, d(b1, b2)), inv(p, d(a1, a2))?),
            mul(p, sq(p, d(b2, b3)), inv(p, d(a2, a3))?),
        ),
        mul(p, sq(p, d(b3, b1)), inv(p, d(a3, a1))?),
    );
    let aa2 = add(
        p,
        add(p, mul(p, a1, d(b3, b2)), mul(p, a2, d(b1, b3))),
        mul(p, a3, d(b2, b1)),
    );
    let bb2 = add(
        p,
        add(p, mul(p, b1, d(a3, a2)), mul(p, b2, d(a1, a3))),
        mul(p, b3, d(a2, a1)),
    );
    if aa1 == 0 || bb1 == 0 || aa2 == 0 || bb2 == 0 {
        return None;
    }
    let da = mul(
        p,
        mul(p, sq(p, d(a1, a2)), sq(p, d(a2, a3))),
        sq(p, d(a3, a1)),
    );
    let db = mul(
        p,
        mul(p, sq(p, d(b1, b2)), sq(p, d(b2, b3))),
        sq(p, d(b3, b1)),
    );
    let inv_aa2 = inv(p, aa2)?;
    let inv_bb2 = inv(p, bb2)?;
    let big_a = mul(p, db, mul(p, aa1, inv_aa2));
    let big_b = mul(p, da, mul(p, bb1, inv_bb2));
    let quad = |x1: u64, x2: u64, x3: u64, y1: u64, y2: u64, y3: u64| -> Poly {
        vec![
            mul(p, big_b, mul(p, d(y2, y1), d(y1, y3))),
            0,
            mul(p, big_a, mul(p, d(x2, x1), d(x1, x3))),
        ]
    };
    let q1 = quad(a1, a2, a3, b1, b2, b3);
    let q2 = quad(a2, a3, a1, b2, b3, b1);
    let q3 = quad(a3, a1, a2, b3, b1, b2);
    let c = poly_mul(p, &poly_mul(p, &q1, &q2), &q3);
    if c.len() < 6 {
        None
    } else {
        Some(c)
    }
}

pub fn triples(p: u64) -> Vec<Triple> {
    let mut out = Vec::new();
    for a in 0..p {
        for b in (a + 1)..p {
            for c in (b + 1)..p {
                out.push([a, b, c]);
            }
        }
    }
    out
}

pub fn permute(t: Triple, perm: [usize; 3]) -> Triple {
    [t[perm[0]], t[perm[1]], t[perm[2]]]
}

/// Split odd-quintic `(t,s)` that contain at least one `Δ=0` model.
pub fn delta0_keys(p: u64) -> BTreeSet<(i64, i64)> {
    let is_sq = census::squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let even = even_sextic_keys(p);
    let mut keys = BTreeSet::new();
    for c0 in 0..p {
        for c1 in 0..p {
            for c2 in 0..p {
                for c3 in 0..p {
                    for c4 in 0..p {
                        let f = quintic_poly([c0, c1, c2, c3, c4]);
                        if !is_squarefree(&f, p) {
                            continue;
                        }
                        let Some(w) = weil_of(p, &f, &is_sq, nu) else {
                            continue;
                        };
                        if !matches!(w.kind, SplitKind::Split { .. }) {
                            continue;
                        }
                        let key = (w.t, w.s);
                        if even.contains(&key) {
                            continue;
                        }
                        let Ok(splits) = quadratic_splittings(p, &f) else {
                            continue;
                        };
                        if splits
                            .iter()
                            .any(|g| matches!(richelot(p, g), Richelot::Split { .. }))
                        {
                            keys.insert(key);
                        }
                    }
                }
            }
        }
    }
    keys
}

#[derive(Clone, Debug)]
pub struct GluePrime {
    pub p: u64,
    pub triples: usize,
    pub tried: u64,
    pub degenerate: u64,
    pub not_squarefree: u64,
    pub newton_fail: u64,
    pub accepted: u64,
    pub h_l_mismatches: u64,
    pub unique_models: u64,
    pub hit_keys: BTreeSet<(i64, i64)>,
    pub even_keys: BTreeSet<(i64, i64)>,
    pub split_quintic_keys: BTreeSet<(i64, i64)>,
    pub delta0_keys: BTreeSet<(i64, i64)>,
    pub no_d0_no_even: BTreeSet<(i64, i64)>,
    pub glue_hits_target: BTreeSet<(i64, i64)>,
    pub glue_miss_target: BTreeSet<(i64, i64)>,
    pub glue_hits_even: usize,
    pub even_form: u64,
}

impl GluePrime {
    pub fn h_glue(&self) -> bool {
        self.glue_miss_target.is_empty()
    }
}

fn traces_of(kind: SplitKind) -> Option<(i64, i64)> {
    match kind {
        SplitKind::Split { t1, t2 } => Some((t1, t2)),
        _ => None,
    }
}

pub fn glue_arm(p: u64, reverse: bool) -> GluePrime {
    let is_sq = census::squares_table(p);
    let nu = census::nonsquare(p, &is_sq);
    let mut ts = triples(p);
    if reverse {
        ts.reverse();
    }
    let traces: Vec<i64> = ts
        .iter()
        .map(|&r| {
            elliptic_trace(&cubic_from_roots(p, r), p, &is_sq).expect("3-split cubic")
        })
        .collect();
    let even = even_sextic_keys(p);
    let qmap = quintic_split_models(p);
    let split_q: BTreeSet<(i64, i64)> = qmap.keys().copied().collect();
    let d0 = delta0_keys(p);
    let no_d0_no_even: BTreeSet<(i64, i64)> = split_q
        .iter()
        .copied()
        .filter(|k| !even.contains(k) && !d0.contains(k))
        .collect();

    #[derive(Clone, Copy)]
    struct Counted {
        raw: Option<Weil>,
        twist: Option<Weil>,
    }
    let mut cache: HashMap<Poly, Counted> = HashMap::new();
    let mut hit_keys = BTreeSet::new();
    let mut tried = 0u64;
    let mut degenerate = 0u64;
    let mut not_sf = 0u64;
    let mut newton_fail = 0u64;
    let mut accepted = 0u64;
    let mut h_l = 0u64;
    let mut even_form = 0u64;

    for (i, &ra) in ts.iter().enumerate() {
        let ta = traces[i];
        for (j, &rb0) in ts.iter().enumerate() {
            let tb = traces[j];
            let (u, v) = if ta >= tb { (ta, tb) } else { (tb, ta) };
            for perm in PERMS {
                tried += 1;
                let rb = permute(rb0, perm);
                let Some(raw) = glue(p, ra, rb) else {
                    degenerate += 1;
                    continue;
                };
                if !is_squarefree(&raw, p) {
                    not_sf += 1;
                    continue;
                }
                let counted = if let Some(c) = cache.get(&raw) {
                    *c
                } else {
                    let wr = weil_of(p, &raw, &is_sq, nu);
                    if wr.is_none() {
                        newton_fail += 1;
                    }
                    let tw = scale(p, &raw, nu);
                    let wt = if is_squarefree(&tw, p) {
                        weil_of(p, &tw, &is_sq, nu)
                    } else {
                        None
                    };
                    let c = Counted {
                        raw: wr,
                        twist: wt,
                    };
                    cache.insert(raw.clone(), c);
                    c
                };
                let match_tr = |w: Weil| {
                    matches!(traces_of(w.kind), Some((w1, w2)) if w1 == u && w2 == v)
                };
                if let Some(w) = counted
                    .raw
                    .filter(|&w| match_tr(w))
                    .or_else(|| counted.twist.filter(|&w| match_tr(w)))
                {
                    accepted += 1;
                    hit_keys.insert((w.t, w.s));
                    if walk::has_even_sextic_translate(p, &raw) {
                        even_form += 1;
                    }
                } else if counted.raw.is_some() || counted.twist.is_some() {
                    h_l += 1;
                }
            }
        }
    }

    let glue_hits_target: BTreeSet<(i64, i64)> = no_d0_no_even
        .intersection(&hit_keys)
        .copied()
        .collect();
    let glue_miss_target: BTreeSet<(i64, i64)> = no_d0_no_even
        .difference(&hit_keys)
        .copied()
        .collect();
    let glue_hits_even = even.intersection(&hit_keys).count();

    GluePrime {
        p,
        triples: ts.len(),
        tried,
        degenerate,
        not_squarefree: not_sf,
        newton_fail,
        accepted,
        h_l_mismatches: h_l,
        unique_models: cache.len() as u64,
        hit_keys,
        even_keys: even,
        split_quintic_keys: split_q,
        delta0_keys: d0,
        no_d0_no_even,
        glue_hits_target,
        glue_miss_target,
        glue_hits_even,
        even_form,
    }
}

pub fn holdout_key(g: &GluePrime) -> Option<(i64, i64)> {
    g.no_d0_no_even.iter().copied().max()
}

#[cfg(test)]
mod tests {
    use super::*;
    use census::{count_hyp_fp, squares_table};
    use walk::simple_first_model;

    #[test]
    fn seed_pins() {
        assert_eq!(ARM_A_U64, 2_393_812_615_164_786_869);
        assert_eq!(ARM_B_U64, 13_291_059_165_384_271_501);
        assert_eq!(HOLDOUT_U64, 1_548_775_730_211_945_826);
        assert_eq!(MASTER_SEED_HEX.len(), 64);
        assert_eq!(GLUE_PRIMES, [5, 7, 11, 13]);
    }

    #[test]
    fn glue_lpoly_matches_product_at_p5() {
        let p = 5u64;
        let is_sq = squares_table(p);
        let nu = census::nonsquare(p, &is_sq);
        let a = [0u64, 1, 2];
        let b = [0u64, 1, 3];
        let f = glue(p, a, b).expect("glue");
        assert!(is_squarefree(&f, p));
        let ta = elliptic_trace(&cubic_from_roots(p, a), p, &is_sq).unwrap();
        let tb = elliptic_trace(&cubic_from_roots(p, b), p, &is_sq).unwrap();
        let w = weil_of(p, &f, &is_sq, nu).expect("weil");
        match w.kind {
            SplitKind::Split { t1, t2 } => {
                let (u, v) = if ta >= tb { (ta, tb) } else { (tb, ta) };
                assert_eq!((t1, t2), (u, v));
            }
            other => panic!("expected split, got {other:?}"),
        }
        let n_e1 = count_hyp_fp(&cubic_from_roots(p, a), p, 1, &is_sq);
        let n_e2 = count_hyp_fp(&cubic_from_roots(p, b), p, 1, &is_sq);
        assert_eq!(w.jac as i128, (n_e1 as i128) * (n_e2 as i128));
    }

    #[test]
    fn h_neg_simple_not_glued_at_p5() {
        let g = glue_arm(5, false);
        let (w, _) = simple_first_model(5).expect("simple");
        assert!(matches!(w.kind, SplitKind::Simple));
        assert!(
            !g.hit_keys.contains(&(w.t, w.s)),
            "H-neg: simple (t,s)=({},{}) was glued",
            w.t,
            w.s
        );
        assert_eq!(g.h_l_mismatches, 0);
    }

    #[test]
    fn glue_arm_replay_p5() {
        let a = glue_arm(5, false);
        let b = glue_arm(5, false);
        assert_eq!(a.hit_keys, b.hit_keys);
        assert_eq!(a.accepted, b.accepted);
        assert_eq!(a.tried, b.tried);
        let rev = glue_arm(5, true);
        assert_eq!(a.hit_keys, rev.hit_keys);
        assert_eq!(a.h_l_mismatches, 0);
        assert!(!a.no_d0_no_even.is_empty() || a.split_quintic_keys.len() == a.even_keys.len() + a.delta0_keys.len());
    }
}
