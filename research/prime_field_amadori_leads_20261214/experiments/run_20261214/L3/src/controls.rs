use std::collections::BTreeSet;

use crate::census::{Census, Class};
use crate::closure::{AliasInfo, Closure};
use crate::curve::{Ledger, Pt};
use crate::json::J;
use crate::oracle::{Fx, Oracle};

pub struct Ctl {
    pub name: &'static str,
    pub pass: bool,
    pub detail: J,
}

fn ctl(name: &'static str, pass: bool, detail: Vec<(&str, J)>) -> Ctl {
    Ctl { name, pass, detail: J::obj(detail) }
}

/// Fixed three-point control base: P1=[3]G+[5]Q, P2=[7]G+[11]Q, P3=-(P1+P2) with chosen labels.
/// `b_zero` selects the B=0 labelling; otherwise B=13.
fn control_triple(fx: &Fx, b_zero: bool) -> Option<(Vec<Pt>, Vec<(u64, u64)>)> {
    let cv = fx.curve;
    let r = fx.r;
    let mut l = Ledger::default();
    let (u1, v1, u2, v2) = (3u64, 5u64, 7u64, 11u64);
    let p1 = cv.add(cv.mul(fx.g, u1, &mut l), cv.mul(fx.q, v1, &mut l), &mut l);
    let p2 = cv.add(cv.mul(fx.g, u2, &mut l), cv.mul(fx.q, v2, &mut l), &mut l);
    let p3 = cv.neg(cv.add(p1, p2, &mut l), &mut l);
    let su = (u1 + u2) % r;
    let sv = (v1 + v2) % r;
    let d = fx.d_eval;
    let v3 = if b_zero { (r - sv) % r } else { (r - sv + 13) % r };
    let t = (2 * r - sv - v3) % r;
    let u3 = (r - su + t * d % r) % r;
    let check = cv.add(cv.mul(fx.g, u3, &mut l), cv.mul(fx.q, v3, &mut l), &mut l);
    if check != p3 {
        return None;
    }
    Some((vec![p1, p2, p3], vec![(u1, v1), (u2, v2), (u3, v3)]))
}

pub fn group_exhaustive(fx: &Fx) -> Ctl {
    let o = Oracle::new(fx.curve);
    let cv = fx.curve;
    let pts = o.enumerate();
    let mut mismatches = 0u64;
    let mut pairs = 0u64;
    let mut l = Ledger::default();
    let mut lo = Ledger::default();
    for &p in &pts {
        for &q in &pts {
            pairs += 1;
            if cv.add(p, q, &mut l) != o.add(p, q, &mut lo) {
                mismatches += 1;
            }
        }
    }
    ctl(
        "group_law_exhaustive_primary_vs_oracle",
        mismatches == 0 && pts.len() as u64 == fx.r,
        vec![
            ("fixture_id", J::s(fx.id)),
            ("group_elements", J::U(pts.len() as u64)),
            ("pairs_checked", J::U(pairs)),
            ("mismatches", J::U(mismatches)),
        ],
    )
}

pub fn planted_alias(fx: &Fx, cl: &Closure, ai: &AliasInfo) -> Ctl {
    let z = cl.pair_index[&(0, 1)];
    let mut c = Census::new(fx, cl.pts.clone(), cl.labs.clone(), ai.basis.clone(), ai.gens.clone());
    let cls = c.classify([0, 1, z], [1, 1, -1]);
    let v = c.incidence([0, 1, z], [1, 1, -1]);
    let mut l = Ledger::default();
    let reduces_to_zero = ai.basis.in_span(&v, &mut l);
    ctl(
        "planted_alias_X_plus_Y_minus_XY",
        cls == Class::Alias && reduces_to_zero,
        vec![
            ("fixture_id", J::s(fx.id)),
            ("indices", J::A(vec![J::U(0), J::U(1), J::U(z as u64)])),
            ("class", J::s(cls.name())),
            ("incidence_in_W", J::B(reduces_to_zero)),
        ],
    )
}

pub fn planted_nonalias(fx: &Fx) -> Ctl {
    let (pts, labs) = match control_triple(fx, false) {
        Some(x) => x,
        None => {
            return ctl("planted_non_alias_B_nonzero", false, vec![("error", J::s("labels inconsistent"))]);
        }
    };
    let mut c = Census::new(fx, pts, labs, crate::linalg::Echelon::new(3, fx.r), vec![]);
    let cls = c.classify([0, 1, 2], [1, 1, 1]);
    let (d_ok, a_b) = match c.inf.first() {
        Some(x) => (x.d == fx.d_eval, (x.a, x.b)),
        None => (false, (0, 0)),
    };
    ctl(
        "planted_non_alias_B_nonzero_accepted",
        cls == Class::Informative && d_ok,
        vec![
            ("fixture_id", J::s(fx.id)),
            ("class", J::s(cls.name())),
            ("A", J::U(a_b.0)),
            ("B", J::U(a_b.1)),
            ("d_recovered_equals_evaluator_d", J::B(d_ok)),
        ],
    )
}

pub fn b0_branch(fx: &Fx) -> Ctl {
    let (pts, labs) = match control_triple(fx, true) {
        Some(x) => x,
        None => {
            return ctl("b_zero_branch_retained", false, vec![("error", J::s("labels inconsistent"))]);
        }
    };
    let mut c = Census::new(fx, pts, labs, crate::linalg::Echelon::new(3, fx.r), vec![]);
    let cls = c.classify([0, 1, 2], [1, 1, 1]);
    ctl(
        "b_zero_branch_retained",
        cls == Class::B0 && c.tally.b0 == 1 && c.tally.informative == 0,
        vec![
            ("fixture_id", J::s(fx.id)),
            ("class", J::s(cls.name())),
            ("uninformative_retained", J::U(c.tally.b0)),
        ],
    )
}

pub fn sign_dedup(fx: &Fx, cl: &Closure, ai: &AliasInfo) -> Ctl {
    let mut c = Census::new(fx, cl.pts.clone(), cl.labs.clone(), ai.basis.clone(), ai.gens.clone());
    let r = fx.r;
    let mut keys: BTreeSet<Vec<i64>> = BTreeSet::new();
    let mut neg_ok = true;
    for mask in 0u8..8 {
        let sg = [
            1i8,
            if mask & 1 == 1 { -1 } else { 1 },
            if mask & 2 == 2 { -1 } else { 1 },
        ];
        let neg = [-sg[0], -sg[1], -sg[2]];
        let vp = c.incidence([0, 1, 2], sg);
        let vn = c.incidence([0, 1, 2], neg);
        if vp.iter().zip(&vn).any(|(a, b)| (a + b) % r != 0) {
            neg_ok = false;
        }
        let key: Vec<i64> = {
            let mut t = [(0usize, sg[0]), (1, sg[1]), (2, sg[2])];
            t.sort_by_key(|e| e.0);
            let mut s = [t[0].1, t[1].1, t[2].1];
            if s[0] < 0 {
                for x in s.iter_mut() {
                    *x = -*x;
                }
            }
            s.iter().map(|&x| x as i64).collect()
        };
        keys.insert(key);
    }
    let _ = c.classify([0, 1, 2], [1, 1, 1]);
    ctl(
        "sign_global_negation_dedup",
        keys.len() == 4 && neg_ok,
        vec![
            ("fixture_id", J::s(fx.id)),
            ("raw_patterns", J::U(8)),
            ("distinct_after_dedup", J::U(keys.len() as u64)),
            ("negation_gives_minus_incidence", J::B(neg_ok)),
        ],
    )
}

pub fn label_perm(fx: &Fx, cl: &Closure, ai: &AliasInfo) -> Ctl {
    let s = cl.s;
    let mut orig = Census::new(fx, cl.pts.clone(), cl.labs.clone(), ai.basis.clone(), ai.gens.clone());
    orig.run_all();
    let perm: Vec<(u64, u64)> = (0..s).map(|i| cl.labs[(i + 1) % s]).collect();
    let mut pc = Census::new(fx, cl.pts.clone(), perm, ai.basis.clone(), ai.gens.clone());
    pc.run_all();
    let zo: Vec<([usize; 3], [i8; 3])> = orig.zlog.iter().map(|z| (z.0, z.1)).collect();
    let zp: Vec<([usize; 3], [i8; 3])> = pc.zlog.iter().map(|z| (z.0, z.1)).collect();
    let alias_o: Vec<_> = orig.zlog.iter().filter(|z| z.2 == Class::Alias).map(|z| (z.0, z.1)).collect();
    let alias_p: Vec<_> = pc.zlog.iter().filter(|z| z.2 == Class::Alias).map(|z| (z.0, z.1)).collect();
    let zero_same = zo == zp;
    let alias_same = alias_o == alias_p;
    let changed = orig
        .zlog
        .iter()
        .zip(pc.zlog.iter())
        .filter(|(a, b)| a.2 != b.2)
        .count();
    ctl(
        "label_permutation_zero_set_invariant",
        zero_same && alias_same,
        vec![
            ("fixture_id", J::s(fx.id)),
            ("zero_sum_set_identical", J::B(zero_same)),
            ("alias_set_identical", J::B(alias_same)),
            ("class_changes_after_label_permutation", J::U(changed as u64)),
            ("permuted_informative_accepted", J::U(pc.tally.informative)),
            ("original_informative", J::U(orig.tally.informative)),
        ],
    )
}

pub fn run(fx: &Fx, cl: &Closure, ai: &AliasInfo) -> Vec<Ctl> {
    vec![
        group_exhaustive(fx),
        planted_alias(fx, cl, ai),
        planted_nonalias(fx),
        b0_branch(fx),
        sign_dedup(fx, cl, ai),
        label_perm(fx, cl, ai),
    ]
}
