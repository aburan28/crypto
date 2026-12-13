//! Commensurate membership accounting for the prime-field PDP cold mechanisms.
//!
//! `research/prime_pdp_cold_scaling_bigger_20261212` (PR #7923) reports the
//! density-1 cold winner as unresolved across units. Its both-lazy arm charges
//! one point comparison per element of a linear `r_seen` scan, while its rival
//! arms look membership up in a `BTreeMap`, which charges nothing: the receipt
//! shows full split at exactly 3 point comparisons per median query while its
//! left table grows from 60,936 to 227,528 states.
//!
//! This crate prices membership the same way for every arm. [`ChargedSet`]
//! counts every key comparison it actually performs; the arms below are the
//! merged mechanisms with their membership structure swapped for it and
//! nothing else changed. The baseline arms are not reimplemented here: they
//! are called from the merged crate through a path dependency.
//!
//! Every number produced here is `[pcc:unverified]`.

use base::{Curve, Pt, SplitTable, Stats, U};
use prime_pdp_cold_scaling_bigger as base;

/// Deterministic 64-bit mix of a point, fixed for all runs (no `RandomState`,
/// no per-process seed): replays hash to the same slots.
#[inline]
pub fn pt_mix(p: &Pt) -> u64 {
    let mut z = p.x ^ (p.y.rotate_left(32));
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

/// Open-addressing membership table with exact comparison accounting.
///
/// Power-of-two capacity, linear probing, growth when the load factor would
/// exceed 1/2. Insertion is **first-wins**: a key already present keeps its
/// stored value, which is what the linear scan it replaces did (the scan
/// returned the earliest-inserted match).
///
/// Accounting: one point comparison per occupied slot whose key is compared,
/// on probe, on insert, and on every reinsertion performed during growth.
/// Nothing is derived or modelled; the counter counts the comparisons the
/// structure makes.
pub struct ChargedSet {
    slots: Vec<Option<(Pt, Vec<Pt>)>>,
    mask: usize,
    len: usize,
    /// Comparisons charged to building the table (inserts and growth).
    pub insert_comparisons: u64,
    /// Comparisons charged to probing the table.
    pub probe_comparisons: u64,
}

impl Default for ChargedSet {
    fn default() -> Self {
        Self::new()
    }
}

impl ChargedSet {
    pub fn new() -> Self {
        Self::with_capacity_pow2(16)
    }

    pub fn with_capacity_pow2(cap: usize) -> Self {
        let cap = cap.max(4).next_power_of_two();
        Self {
            slots: (0..cap).map(|_| None).collect(),
            mask: cap - 1,
            len: 0,
            insert_comparisons: 0,
            probe_comparisons: 0,
        }
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    pub fn capacity(&self) -> usize {
        self.slots.len()
    }

    /// Total comparisons this table has charged.
    pub fn comparisons(&self) -> u64 {
        self.insert_comparisons + self.probe_comparisons
    }

    /// First-wins insert. Returns true when the key was new.
    pub fn insert(&mut self, key: Pt, val: Vec<Pt>) -> bool {
        if (self.len + 1) * 2 > self.slots.len() {
            self.grow();
        }
        let mut i = (pt_mix(&key) as usize) & self.mask;
        loop {
            match &self.slots[i] {
                None => {
                    self.slots[i] = Some((key, val));
                    self.len += 1;
                    return true;
                }
                Some((k, _)) => {
                    self.insert_comparisons += 1;
                    if *k == key {
                        // first-wins: the stored value stays
                        return false;
                    }
                    i = (i + 1) & self.mask;
                }
            }
        }
    }

    /// Probe. Returns the stored value for the key, if present.
    pub fn get(&mut self, key: &Pt) -> Option<&Vec<Pt>> {
        let mut i = (pt_mix(key) as usize) & self.mask;
        let mut found: Option<usize> = None;
        loop {
            match &self.slots[i] {
                None => break,
                Some((k, _)) => {
                    self.probe_comparisons += 1;
                    if k == key {
                        found = Some(i);
                        break;
                    }
                    i = (i + 1) & self.mask;
                }
            }
        }
        found.map(|i| &self.slots[i].as_ref().unwrap().1)
    }

    fn grow(&mut self) {
        let fresh: Vec<Option<(Pt, Vec<Pt>)>> = (0..self.slots.len() * 2).map(|_| None).collect();
        let old = std::mem::replace(&mut self.slots, fresh);
        self.mask = self.slots.len() - 1;
        self.len = 0;
        for e in old.into_iter().flatten() {
            let (k, v) = e;
            let mut i = (pt_mix(&k) as usize) & self.mask;
            loop {
                match &self.slots[i] {
                    None => {
                        self.slots[i] = Some((k, v));
                        self.len += 1;
                        break;
                    }
                    Some((kk, _)) => {
                        // a reinsertion's comparisons are real work and are charged
                        self.insert_comparisons += 1;
                        debug_assert!(*kk != k);
                        i = (i + 1) & self.mask;
                    }
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// charged helpers: identical semantics to the merged crate's private helpers
// ---------------------------------------------------------------------------

#[inline]
fn gad(curve: &Curve, a: Option<Pt>, b: Option<Pt>, st: &mut Stats) -> Option<Pt> {
    st.group_adds += 1;
    st.group_law_calls += 1;
    curve.add(a, b)
}

#[inline]
fn gneg(curve: &Curve, a: Option<Pt>, st: &mut Stats) -> Option<Pt> {
    st.group_law_calls += 1;
    curve.neg(a)
}

#[inline]
fn cmp_point(st: &mut Stats) {
    st.point_comparisons += 1;
}

/// Odometer over index tuples, as in the merged crate.
fn next_idx(idx: &mut [usize], n: usize) -> bool {
    let mut pos = idx.len();
    loop {
        if pos == 0 {
            return false;
        }
        pos -= 1;
        idx[pos] += 1;
        if idx[pos] < n {
            return true;
        }
        idx[pos] = 0;
    }
}

/// Full prefix-sum rule chain, as in the merged crate.
///
/// Transcribed statement for statement from the merged source so that the
/// charged arms differ from their twins in the membership structure and in
/// nothing else; the loop shape is kept as written there rather than
/// idiomatised, because the invariance control compares the two line by line.
#[allow(clippy::needless_range_loop)]
fn rule_chain_ok(curve: &Curve, wit: &[Pt], r: Pt, st: &mut Stats) -> bool {
    let mut s = wit[0];
    for j in 1..wit.len() - 1 {
        cmp_point(st);
        if s.x == wit[j].x {
            return false;
        }
        match gad(curve, Some(s), Some(wit[j]), st) {
            Some(t) => s = t,
            None => return false,
        }
    }
    let last = wit[wit.len() - 1];
    cmp_point(st);
    if s.x == last.x {
        return false;
    }
    gad(curve, Some(s), Some(last), st) == Some(r)
}

// ---------------------------------------------------------------------------
// the arms under test
// ---------------------------------------------------------------------------

/// `lazy_both_query` with `r_seen` and the phase-2 left set held in a
/// [`ChargedSet`] instead of a linear `Vec` scan and a `BTreeMap`.
///
/// Every arithmetic step, every rule chain and every traversal order is the
/// merged function's. Only the membership structure differs, so the group
/// additions and group-law calls must match the merged arm exactly and the
/// witness must be byte-identical (predictions P1 and P2 of `PROTOCOL.md`).
pub fn lazy_both_query_charged(
    curve: &Curve,
    box_points: &[Pt],
    m: usize,
    r: Pt,
) -> (Option<Vec<Pt>>, Stats, u64, u64) {
    let k = m / 2;
    let mut st = Stats::default();
    let n = box_points.len();
    let mut r_seen = ChargedSet::new();
    let mut r_idx = vec![0usize; m - k];
    let mut l_idx = vec![0usize; k];

    // phase 1: interleave right scanning with left generation
    loop {
        let mut r_sum: Option<(Pt, Vec<usize>)> = None;
        loop {
            let mut s: Option<Pt> = None;
            let mut ok = true;
            for &i in &r_idx {
                let p = box_points[i];
                s = match s {
                    None => Some(p),
                    Some(acc) => {
                        cmp_point(&mut st);
                        if acc.x == p.x {
                            ok = false;
                            break;
                        }
                        gad(curve, Some(acc), Some(p), &mut st)
                    }
                };
            }
            if ok {
                r_sum = s.map(|v| (v, r_idx.clone()));
            }
            if !next_idx(&mut r_idx, n) {
                break;
            }
            if r_sum.is_some() {
                break;
            }
        }
        let Some((rs, r_wit_idx)) = r_sum else { break };
        r_seen.insert(rs, r_wit_idx.iter().map(|&i| box_points[i]).collect());

        let mut ls: Option<Pt> = None;
        let mut l_wit: Vec<Pt> = Vec::new();
        let mut ok = true;
        for &i in &l_idx {
            let p = box_points[i];
            l_wit.push(p);
            ls = match ls {
                None => Some(p),
                Some(acc) => {
                    cmp_point(&mut st);
                    if acc.x == p.x {
                        ok = false;
                        break;
                    }
                    gad(curve, Some(acc), Some(p), &mut st)
                }
            };
        }
        if !ok {
            if !next_idx(&mut l_idx, n) {
                break;
            }
            continue;
        }
        let Some(ls) = ls else { continue };
        let neg = gneg(curve, Some(ls), &mut st);
        let comp = match neg {
            Some(nn) => gad(curve, Some(r), Some(nn), &mut st),
            None => None,
        };
        if let Some(comp) = comp {
            if let Some(rw) = r_seen.get(&comp).cloned() {
                let mut wit: Vec<Pt> = l_wit.clone();
                wit.extend(rw);
                if rule_chain_ok(curve, &wit, r, &mut st) {
                    let (ic, pc) = (r_seen.insert_comparisons, r_seen.probe_comparisons);
                    st.point_comparisons += ic + pc;
                    return (Some(wit), st, ic, pc);
                }
            }
        }
        if !next_idx(&mut l_idx, n) {
            break;
        }
    }

    // phase 2: regenerate the left set, then scan right sums against it
    let mut l_set = ChargedSet::new();
    let mut l_idx2 = vec![0usize; k];
    loop {
        let mut s: Option<Pt> = None;
        let mut ok = true;
        let mut w: Vec<Pt> = Vec::new();
        for &i in &l_idx2 {
            let p = box_points[i];
            w.push(p);
            s = match s {
                None => Some(p),
                Some(acc) => {
                    cmp_point(&mut st);
                    if acc.x == p.x {
                        ok = false;
                        break;
                    }
                    gad(curve, Some(acc), Some(p), &mut st)
                }
            };
        }
        if ok {
            if let Some(v) = s {
                l_set.insert(v, w);
            }
        }
        if !next_idx(&mut l_idx2, n) {
            break;
        }
    }
    let mut r_idx2 = vec![0usize; m - k];
    loop {
        let mut s: Option<Pt> = None;
        let mut ok = true;
        for &i in &r_idx2 {
            let p = box_points[i];
            s = match s {
                None => Some(p),
                Some(acc) => {
                    cmp_point(&mut st);
                    if acc.x == p.x {
                        ok = false;
                        break;
                    }
                    gad(curve, Some(acc), Some(p), &mut st)
                }
            };
        }
        if ok {
            if let Some(sum) = s {
                let neg = gneg(curve, Some(sum), &mut st);
                let comp = match neg {
                    Some(nn) => gad(curve, Some(r), Some(nn), &mut st),
                    None => None,
                };
                if let Some(comp) = comp {
                    if let Some(lw) = l_set.get(&comp).cloned() {
                        let rw: Vec<Pt> = r_idx2.iter().map(|&i| box_points[i]).collect();
                        let mut wit: Vec<Pt> = lw;
                        wit.extend(rw);
                        if rule_chain_ok(curve, &wit, r, &mut st) {
                            let ic = r_seen.insert_comparisons + l_set.insert_comparisons;
                            let pc = r_seen.probe_comparisons + l_set.probe_comparisons;
                            st.point_comparisons += ic + pc;
                            return (Some(wit), st, ic, pc);
                        }
                    }
                }
            }
        }
        if !next_idx(&mut r_idx2, n) {
            let ic = r_seen.insert_comparisons + l_set.insert_comparisons;
            let pc = r_seen.probe_comparisons + l_set.probe_comparisons;
            st.point_comparisons += ic + pc;
            return (None, st, ic, pc);
        }
    }
}

/// A [`ChargedSet`] copy of a membership structure the merged arms got for
/// free, with the comparisons its construction costs recorded.
pub struct ChargedLeftHalf {
    pub set: ChargedSet,
    pub build_comparisons: u64,
}

pub type ChargedLeft = ChargedLeftHalf;

impl ChargedLeftHalf {
    pub fn from_split(split: &SplitTable) -> Self {
        Self::from_map(&split.left)
    }

    pub fn from_map(m: &std::collections::BTreeMap<Pt, Vec<Pt>>) -> Self {
        let mut set = ChargedSet::with_capacity_pow2(m.len() * 2 + 4);
        for (k, v) in m.iter() {
            set.insert(*k, v.clone());
        }
        let build_comparisons = set.insert_comparisons;
        Self {
            set,
            build_comparisons,
        }
    }

    /// Membership-only structure (the `in_box` set of the on-demand arm).
    pub fn from_points(pts: &[Pt]) -> Self {
        let mut set = ChargedSet::with_capacity_pow2(pts.len() * 2 + 4);
        for p in pts {
            set.insert(*p, Vec::new());
        }
        let build_comparisons = set.insert_comparisons;
        Self {
            set,
            build_comparisons,
        }
    }
}

/// `SplitTable::query` with the `BTreeMap::get` membership replaced by a
/// charged probe. The traversal order, arithmetic and rule chain are the
/// merged query's; only the membership lookup is priced.
#[allow(clippy::needless_range_loop, clippy::if_same_then_else)]
pub fn split_query_charged(
    split: &SplitTable,
    left: &mut ChargedLeft,
    r: Pt,
) -> (Option<Vec<Pt>>, Stats, u64) {
    let curve = &split.curve;
    let mut st = Stats::default();
    let probes_before = left.set.probe_comparisons;
    for (rs, rw) in &split.right {
        let Some(neg) = gneg(curve, Some(*rs), &mut st) else {
            continue;
        };
        let Some(comp) = gad(curve, Some(r), Some(neg), &mut st) else {
            continue;
        };
        let Some(lw) = left.set.get(&comp).cloned() else {
            st.table_lookups += 1;
            continue;
        };
        st.table_lookups += 1;
        let wit: Vec<Pt> = lw.iter().chain(rw.iter()).copied().collect();
        let mut s = wit[0];
        let mut ok = true;
        for j in 1..wit.len() - 1 {
            cmp_point(&mut st);
            if s.x == wit[j].x {
                ok = false;
                break;
            }
            match gad(curve, Some(s), Some(wit[j]), &mut st) {
                Some(t) => s = t,
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            let last = wit[wit.len() - 1];
            cmp_point(&mut st);
            if s.x == last.x {
                ok = false;
            } else if gad(curve, Some(s), Some(last), &mut st) != Some(r) {
                ok = false;
            }
        }
        if ok {
            let probes = left.set.probe_comparisons - probes_before;
            st.point_comparisons += probes;
            return (Some(wit), st, probes);
        }
    }
    let probes = left.set.probe_comparisons - probes_before;
    st.point_comparisons += probes;
    (None, st, probes)
}

/// `lazy_right_query` with the `BTreeMap` membership replaced by a charged
/// probe. Traversal, arithmetic and rule chain are the merged query's.
pub fn lazy_right_query_charged(
    left: &mut ChargedLeftHalf,
    curve: &Curve,
    box_points: &[Pt],
    m: usize,
    r: Pt,
) -> (Option<Vec<Pt>>, Stats, u64) {
    let mut st = Stats::default();
    let k = m - m / 2;
    let n = box_points.len();
    let probes_before = left.set.probe_comparisons;
    let mut idx = vec![0usize; k];
    let finish = |st: &mut Stats, left: &ChargedLeftHalf| -> u64 {
        let probes = left.set.probe_comparisons - probes_before;
        st.point_comparisons += probes;
        probes
    };
    loop {
        let sum = match gen_right_sum(curve, box_points, &idx, &mut st) {
            Some(t) => t,
            None => {
                if !next_idx(&mut idx, n) {
                    let pr = finish(&mut st, left);
                    return (None, st, pr);
                }
                continue;
            }
        };
        let neg = gneg(curve, Some(sum), &mut st);
        let comp = match neg {
            Some(nn) => gad(curve, Some(r), Some(nn), &mut st),
            None => None,
        };
        let lw = match comp {
            Some(c) => left.set.get(&c).cloned(),
            None => None,
        };
        let Some(lw) = lw else {
            if !next_idx(&mut idx, n) {
                let pr = finish(&mut st, left);
                return (None, st, pr);
            }
            continue;
        };
        let wit: Vec<Pt> = lw
            .iter()
            .chain(idx.iter().map(|&i| &box_points[i]))
            .copied()
            .collect();
        if rule_chain_ok(curve, &wit, r, &mut st) {
            let pr = finish(&mut st, left);
            return (Some(wit), st, pr);
        }
        if !next_idx(&mut idx, n) {
            let pr = finish(&mut st, left);
            return (None, st, pr);
        }
    }
}

fn gen_right_sum(curve: &Curve, box_points: &[Pt], idx: &[usize], st: &mut Stats) -> Option<Pt> {
    let mut s: Option<Pt> = None;
    for &i in idx {
        let p = box_points[i];
        s = match s {
            None => Some(p),
            Some(acc) => {
                cmp_point(st);
                if acc.x == p.x {
                    return None;
                }
                gad(curve, Some(acc), Some(p), st)
            }
        };
    }
    s
}

/// `ondemand_211_query` with the `BTreeSet` box-membership test replaced by a
/// charged probe.
pub fn ondemand_211_query_charged(
    curve: &Curve,
    box_points: &[Pt],
    in_box: &mut ChargedLeftHalf,
    r: Pt,
) -> (Option<Vec<Pt>>, Stats, u64) {
    assert!(box_points.len() >= 2);
    let mut st = Stats::default();
    let n = box_points.len();
    let probes_before = in_box.set.probe_comparisons;
    let mut i3 = 0usize;
    let mut i4 = 0usize;
    loop {
        let a = box_points[i3];
        let b = box_points[i4];
        let mut ok = true;
        let mut s: Option<Pt> = None;
        cmp_point(&mut st);
        if a.x != b.x {
            s = gad(curve, Some(a), Some(b), &mut st);
        } else {
            ok = false;
        }
        if ok {
            if let Some(sum) = s {
                let neg = gneg(curve, Some(sum), &mut st);
                let c = match neg {
                    Some(nn) => gad(curve, Some(r), Some(nn), &mut st),
                    None => None,
                };
                if let Some(c) = c {
                    for &p1 in box_points {
                        let d = match gneg(curve, Some(p1), &mut st) {
                            Some(nn) => gad(curve, Some(c), Some(nn), &mut st),
                            None => continue,
                        };
                        if let Some(d) = d {
                            st.table_lookups += 1;
                            if in_box.set.get(&d).is_some() {
                                let wit = vec![p1, d, a, b];
                                if rule_chain_ok(curve, &wit, r, &mut st) {
                                    let pr = in_box.set.probe_comparisons - probes_before;
                                    st.point_comparisons += pr;
                                    return (Some(wit), st, pr);
                                }
                            }
                        }
                    }
                }
            }
        }
        i4 += 1;
        if i4 >= n {
            i4 = 0;
            i3 += 1;
            if i3 >= n {
                let pr = in_box.set.probe_comparisons - probes_before;
                st.point_comparisons += pr;
                return (None, st, pr);
            }
        }
    }
}

/// Deterministic FNV-1a hash of a witness, as in the merged measurement.
pub fn wit_hash(w: &[Pt]) -> u64 {
    let mut h = 0xcbf29ce484222325u64;
    for p in w {
        for b in p.x.to_le_bytes().iter().chain(p.y.to_le_bytes().iter()) {
            h ^= *b as u64;
            h = h.wrapping_mul(0x100000001b3);
        }
    }
    h
}

/// Deterministic FNV-1a hash of one point.
pub fn pt_hash(p: &Pt) -> u64 {
    wit_hash(std::slice::from_ref(p))
}

pub fn curve_of(p: U) -> Option<(Curve, U, Pt)> {
    base::prime_order_curve(p)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn toy() -> (Curve, U, Pt) {
        // smallest ladder-shaped toy: a prime-order curve over a small prime
        curve_of(1021).expect("toy curve")
    }

    #[test]
    fn charged_set_is_first_wins_and_counts_every_comparison() {
        let (c, _n, _g) = toy();
        let pts: Vec<Pt> = (0..40u64)
            .flat_map(|x| c.points_with_x(x))
            .take(24)
            .collect();
        assert!(pts.len() > 4);
        let mut s = ChargedSet::new();
        assert!(s.insert(pts[0], vec![pts[0]]));
        // same key again keeps the first value and charges the comparison
        let before = s.insert_comparisons;
        assert!(!s.insert(pts[0], vec![pts[1]]));
        assert_eq!(s.insert_comparisons, before + 1);
        assert_eq!(s.get(&pts[0]).unwrap(), &vec![pts[0]]);
        // an absent key charges only the occupied slots it inspects
        let p_before = s.probe_comparisons;
        let _ = s.get(&pts[3]);
        assert!(s.probe_comparisons >= p_before);
        assert_eq!(s.len(), 1);
    }

    #[test]
    fn charged_set_survives_growth_without_losing_keys() {
        let (c, _n, _g) = toy();
        let pts: Vec<Pt> = (0..200u64).flat_map(|x| c.points_with_x(x)).collect();
        assert!(pts.len() > 50);
        let mut s = ChargedSet::with_capacity_pow2(4);
        for p in &pts {
            s.insert(*p, vec![*p]);
        }
        assert!(s.capacity() > 4, "table must have grown");
        for p in &pts {
            assert_eq!(s.get(p).unwrap(), &vec![*p], "key lost across growth");
        }
    }

    /// P1 and P2 of PROTOCOL.md, on a toy cell: the charged arm must return
    /// the merged arm's witness and its arithmetic, exactly.
    #[test]
    fn charged_both_lazy_matches_the_merged_arm_on_a_toy_cell() {
        let (c, n, _g) = toy();
        let root = ((n as f64).powf(0.25)) as u64;
        let e = base::Engine::with_b(c.clone(), (root * 4).min(c.p));
        let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
        assert!(box_points.len() >= 4);
        let mut checked = 0;
        for x in 0..c.p.min(60) {
            for r in c.points_with_x(x) {
                let (w0, s0) = base::lazy_both_query(&c, &box_points, 4, r);
                let (w1, s1, _, _) = lazy_both_query_charged(&c, &box_points, 4, r);
                assert_eq!(w0, w1, "witness differs at target {r:?}");
                assert_eq!(s0.group_adds, s1.group_adds, "adds differ at {r:?}");
                assert_eq!(
                    s0.group_law_calls, s1.group_law_calls,
                    "group-law calls differ at {r:?}"
                );
                checked += 1;
            }
        }
        assert!(checked > 0, "no targets checked");
    }

    /// P1/P2 for the right-lazy pair.
    #[test]
    fn charged_right_lazy_matches_the_merged_arm() {
        let (c, n, _g) = toy();
        let root = ((n as f64).powf(0.25)) as u64;
        let e = base::Engine::with_b(c.clone(), (root * 4).min(c.p));
        let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
        let (left, _st) = base::build_left_half(&e, 4);
        let mut charged = ChargedLeftHalf::from_map(&left);
        let mut checked = 0;
        for x in 0..c.p.min(60) {
            for r in c.points_with_x(x) {
                let (w0, s0) = base::lazy_right_query(&left, &c, &box_points, 4, r);
                let (w1, s1, _) = lazy_right_query_charged(&mut charged, &c, &box_points, 4, r);
                assert_eq!(w0, w1, "witness differs at {r:?}");
                assert_eq!(s0.group_adds, s1.group_adds);
                assert_eq!(s0.group_law_calls, s1.group_law_calls);
                checked += 1;
            }
        }
        assert!(checked > 0);
    }

    /// P1/P2 for the on-demand pair.
    #[test]
    fn charged_on_demand_matches_the_merged_arm() {
        let (c, n, _g) = toy();
        let root = ((n as f64).powf(0.25)) as u64;
        let e = base::Engine::with_b(c.clone(), (root * 4).min(c.p));
        let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
        let in_box: std::collections::BTreeSet<Pt> = box_points.iter().copied().collect();
        let mut charged = ChargedLeftHalf::from_points(&box_points);
        let mut checked = 0;
        for x in 0..c.p.min(40) {
            for r in c.points_with_x(x) {
                let (w0, s0) = base::ondemand_211_query(&c, &box_points, &in_box, r);
                let (w1, s1, _) = ondemand_211_query_charged(&c, &box_points, &mut charged, r);
                assert_eq!(w0, w1, "witness differs at {r:?}");
                assert_eq!(s0.group_adds, s1.group_adds);
                assert_eq!(s0.group_law_calls, s1.group_law_calls);
                checked += 1;
            }
        }
        assert!(checked > 0);
    }

    /// The charged split query must return the merged query's witness and
    /// arithmetic, and charge strictly more comparisons than its 3.
    #[test]
    fn charged_split_query_matches_the_merged_query_and_prices_membership() {
        let (c, n, _g) = toy();
        let root = ((n as f64).powf(0.25)) as u64;
        let e = base::Engine::with_b(c.clone(), (root * 4).min(c.p));
        let split = base::build_split_table(&e, 4);
        let mut left = ChargedLeft::from_split(&split);
        let mut hits = 0;
        for x in 0..c.p.min(60) {
            for r in c.points_with_x(x) {
                let (w0, s0) = split.query(r);
                let (w1, s1, probes) = split_query_charged(&split, &mut left, r);
                assert_eq!(w0, w1, "witness differs at {r:?}");
                assert_eq!(s0.group_adds, s1.group_adds);
                assert_eq!(s0.group_law_calls, s1.group_law_calls);
                if w0.is_some() {
                    assert!(
                        s1.point_comparisons >= s0.point_comparisons,
                        "charged membership cannot cost less than unpriced membership"
                    );
                    assert!(probes > 0, "a successful query must probe the left table");
                    hits += 1;
                }
            }
        }
        assert!(hits > 0, "no successful queries on the toy cell");
    }
}
