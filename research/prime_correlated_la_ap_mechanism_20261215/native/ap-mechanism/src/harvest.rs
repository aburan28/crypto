//! Factor base, target schedules (arms a–f of `PROTOCOL.md`) and m = 2 relation-row harvesting.
//!
//! A row records `R = s_i P_i + s_j P_j` with distinct columns and `s ∈ {+1, −1}`, sorted by column and
//! normalized so the first coefficient is `+1` (a row represents the pair `{R, −R}`), rows deduplicated.
//! The per-target private column is dropped: the object is the factor-base projection, exactly as in
//! isogeny-labs/crypto#8170. The harvest loop is vendored verbatim from that crate's `harvest.rs` so that
//! arms (a) and (d) reproduce #8170's per-cell `rows_sha256` (the A/A control).
use crate::diffset::DiffSet;
use crate::ec::{Curve, Pt};
use crate::rng::{child_seed, Rng};
use std::collections::{HashMap, HashSet};

pub type Row = Vec<(usize, i8)>;

pub fn normalize(mut row: Row) -> Row {
    row.sort_by_key(|t| t.0);
    if row[0].1 < 0 {
        for t in &mut row {
            t.1 = -t.1;
        }
    }
    row
}

/// Frozen factor base: the first `n_cols` points with x = 1, 2, ... having a nonzero smaller-y root.
pub fn build_fb(c: &Curve, n_cols: usize) -> Vec<Pt> {
    let mut fb = Vec::with_capacity(n_cols);
    let mut x = 1u64;
    while fb.len() < n_cols && x < c.p {
        if let Some(y) = crate::ec::sqrt_mod(c.rhs(x), c.p) {
            if y != 0 {
                fb.push(Pt::Aff(x, y));
            }
        }
        x += 1;
    }
    assert_eq!(fb.len(), n_cols, "factor base short for p={}", c.p);
    fb
}

/// Baby-step giant-step discrete log in the prime-order group `<G>` (used only by the instance generator
/// to learn the scalar of a factor-base point when the step is built as `T = P_1 − P_2`).
pub fn dlog_bsgs(c: &Curve, g: Pt, target: Pt) -> u64 {
    let r = c.r;
    let m = (r as f64).sqrt().ceil() as u64;
    // table: [i m] G -> i
    let mut table: HashMap<(u64, u64), u64> = HashMap::with_capacity(m as usize);
    let mut cur = Pt::Inf;
    for i in 0..m {
        if let Pt::Aff(x, y) = cur {
            table.insert((x, y), i);
        }
        cur = c.add(cur, c.mul(m, g));
    }
    let neg_g = c.neg(g);
    let mut t = target;
    for j in 0..m {
        if let Pt::Aff(x, y) = t {
            if let Some(&i) = table.get(&(x, y)) {
                return (i * m + j) % r;
            }
        }
        t = c.add(t, neg_g);
    }
    panic!("dlog_bsgs: target not in <G>");
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arm {
    /// (a) reference, the #8170 arm
    ApChain,
    /// (b) T forced into the difference set
    ApTinV,
    /// (c) T forced outside the difference set
    ApToutV,
    /// (d) iid targets
    Iid,
    /// (e) same targets as (a), carrier [M_FB | G | T]
    ApNoQ,
    /// (f) same targets as (a), random valid carrier per target
    ApRandRep,
    /// (g) matched Erdos-Renyi null
    ErNull,
}

pub const ARMS: [Arm; 7] = [
    Arm::ApChain,
    Arm::ApTinV,
    Arm::ApToutV,
    Arm::Iid,
    Arm::ApNoQ,
    Arm::ApRandRep,
    Arm::ErNull,
];

impl Arm {
    pub fn name(&self) -> &'static str {
        match self {
            Arm::ApChain => "ap_chain",
            Arm::ApTinV => "ap_chain_TinV",
            Arm::ApToutV => "ap_chain_ToutV",
            Arm::Iid => "iid",
            Arm::ApNoQ => "ap_chain_noQ",
            Arm::ApRandRep => "ap_chain_randrep",
            Arm::ErNull => "er_null",
        }
    }
    pub fn parse(s: &str) -> Option<Arm> {
        Some(match s {
            "ap_chain" => Arm::ApChain,
            "ap_chain_TinV" => Arm::ApTinV,
            "ap_chain_ToutV" => Arm::ApToutV,
            "iid" => Arm::Iid,
            "ap_chain_noQ" => Arm::ApNoQ,
            "ap_chain_randrep" => Arm::ApRandRep,
            "er_null" => Arm::ErNull,
            _ => return None,
        })
    }
    /// Arms that harvest curve targets (e and f reuse the harvest of a).
    pub fn is_harvested(&self) -> bool {
        matches!(self, Arm::ApChain | Arm::ApTinV | Arm::ApToutV | Arm::Iid)
    }
    pub fn is_ap(&self) -> bool {
        !matches!(self, Arm::Iid | Arm::ErNull)
    }
    /// Arms with a carrier matrix.
    pub fn has_carrier(&self) -> bool {
        !matches!(self, Arm::ErNull)
    }
    /// Kind of carrier columns.
    pub fn carrier_kind(&self) -> Option<CarrierKind> {
        match self {
            Arm::ApChain | Arm::ApTinV | Arm::ApToutV => Some(CarrierKind::AffineGQ),
            Arm::Iid => Some(CarrierKind::RandomGQ),
            Arm::ApNoQ => Some(CarrierKind::GT),
            Arm::ApRandRep => Some(CarrierKind::RandomGQ),
            Arm::ErNull => None,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CarrierKind {
    /// columns (G, Q), entries affine in the window index
    AffineGQ,
    /// columns (G, Q), entries a random valid representation per target
    RandomGQ,
    /// columns (G, T), entries (k_0, j)
    GT,
}

pub struct Seeds {
    /// #8170's `ap_params` child seed (under #8170's root)
    pub ap_params: u64,
    /// #8170's `iid` child seed (under #8170's root)
    pub iid: u64,
    pub dlp_target: u64,
    pub tin_v: u64,
    pub tout_v: u64,
    pub carrier: u64,
    pub iid_carrier: u64,
    pub randrep: u64,
    pub er_null: u64,
}

/// A probed target: the point, its window index `j` (`R_0 + [j]T`; 0 for iid) and its scalar `k` with
/// `R = [k]G` (known to the instance generator; for iid it is the drawn scalar).
#[derive(Clone, Copy)]
pub struct Target {
    pub pt: Pt,
    pub widx: usize,
    pub k: u64,
}

pub struct Harvest {
    pub rows: Vec<Row>,
    /// index of the probed target that produced each row (probe order)
    pub row_targets: Vec<usize>,
    /// window index `j` of each row's target (`R_0 + [j]T`) for AP arms; 0 for iid
    pub row_window_idx: Vec<usize>,
    /// overall sign of each normalized row: the signed sum of the row is `eps · R` (+1 or −1)
    pub row_eps: Vec<i8>,
    /// every probed target in probe order
    pub targets: Vec<Target>,
    pub probes: usize,
    pub dup_targets: usize,
    pub shortfall: bool,
    pub setup_adds: u64,
    pub setup_muls: u64,
    pub setup_invs: u64,
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
    /// scalars of T and R_0 with respect to G (for (b), T's scalar is recovered by BSGS)
    pub t_scalar: u64,
    pub start_scalar: u64,
    pub t_point: Pt,
    pub start_point: Pt,
    /// `x(T) ∈ D_x`
    pub t_in_diffset: bool,
    /// (b): the pair (i1, i2) with T = P_i1 − P_i2; (c): number of draws before T ∉ D
    pub tinv_pair: Option<(usize, usize)>,
    pub toutv_draws: usize,
}

/// Harvest `target_rows` weight-2 relation rows for one curve arm (arms a–d).
#[allow(clippy::too_many_arguments)]
pub fn harvest(
    c: &Curve,
    g: Pt,
    fb: &[Pt],
    ds: &DiffSet,
    arm: Arm,
    target_rows: usize,
    window: usize,
    seeds: &Seeds,
) -> Harvest {
    assert!(arm.is_harvested(), "{} is not a harvested arm", arm.name());
    let n_cols = fb.len();
    c.reset_counters();
    let mut pt_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(n_cols * 2);
    for (i, &pt) in fb.iter().enumerate() {
        if let Pt::Aff(x, y) = pt {
            assert!(pt_map.insert(x, (i, y)).is_none(), "duplicate x in factor base");
        }
    }

    // --- target production (counted as setup) ---
    let mut tinv_pair = None;
    let mut toutv_draws = 0usize;
    let (mut t_scalar, start_scalar, start_point, t_point, mut source): (u64, u64, Pt, Pt, Source) =
        if arm.is_ap() {
            // #8170's draw order: T scalar, then R_0 scalar; (b) and (c) draw both and override only T
            let mut ap = Rng::new(seeds.ap_params);
            let t_drawn = 1 + ap.below(c.r - 1);
            let start_scalar = 1 + ap.below(c.r - 1);
            let start = c.mul(start_scalar, g);
            let (t_scalar, step, extra) = match arm {
                Arm::ApTinV => {
                    let mut rng = Rng::new(seeds.tin_v);
                    let (i1, i2) = loop {
                        let i1 = rng.below(n_cols as u64) as usize;
                        let i2 = rng.below(n_cols as u64) as usize;
                        if i1 != i2 {
                            break (i1, i2);
                        }
                    };
                    let step = c.add(fb[i1], c.neg(fb[i2]));
                    (0u64, step, Some((i1, i2)))
                }
                Arm::ApToutV => {
                    let mut rng = Rng::new(seeds.tout_v);
                    let (t, step) = loop {
                        let t = 1 + rng.below(c.r - 1);
                        toutv_draws += 1;
                        let step = c.mul(t, g);
                        if !ds.contains(c, step) {
                            break (t, step);
                        }
                    };
                    (t, step, None)
                }
                _ => (t_drawn, c.mul(t_drawn, g), None),
            };
            tinv_pair = extra;
            let mut pts: Vec<Pt> = Vec::with_capacity(window);
            let mut cur = start;
            for _ in 0..window {
                cur = c.add(cur, step);
                pts.push(cur);
            }
            (t_scalar, start_scalar, start, step, Source::Window { pts, cursor: 0 })
        } else {
            (
                0,
                0,
                Pt::Inf,
                Pt::Inf,
                Source::Uniform { base: g, rng: Rng::new(seeds.iid), left: window },
            )
        };
    // for (b) the step's scalar was not drawn: recover it (instance-generator work, not an experiment cost)
    if arm == Arm::ApTinV {
        t_scalar = dlog_bsgs(c, g, t_point);
    }
    let t_in_diffset = if arm.is_ap() { ds.contains(c, t_point) } else { false };
    if arm == Arm::ApTinV {
        assert!(t_in_diffset, "TinV: T = P_1 - P_2 must lie in D");
    }
    if arm == Arm::ApToutV {
        assert!(!t_in_diffset, "ToutV: T must lie outside D");
    }
    let (setup_adds, setup_muls, setup_invs) = c.counters();
    c.reset_counters();

    let mut rows: Vec<Row> = Vec::with_capacity(target_rows);
    let mut row_targets: Vec<usize> = Vec::with_capacity(target_rows);
    let mut row_window_idx: Vec<usize> = Vec::with_capacity(target_rows);
    let mut row_eps: Vec<i8> = Vec::with_capacity(target_rows);
    let mut targets: Vec<Target> = Vec::new();
    let mut seen: HashSet<Row> = HashSet::with_capacity(target_rows * 2);
    let mut seen_x: HashSet<u64> = HashSet::new();
    let mut probes = 0usize;
    let mut dup_targets = 0usize;
    let mut shortfall = true;

    'outer: while rows.len() < target_rows {
        let (r_pt, w_idx, k) = match source.next(c) {
            Some(p) => p,
            None => break,
        };
        probes += 1;
        let tix = probes - 1;
        // an AP window can pass through O (R_0 + [j]T = O for some j <= W); that probe yields no row but
        // keeps its probe index, so a placeholder target is stored to keep `targets` indexed by probe
        let rxt = match r_pt {
            Pt::Aff(x, _) => x,
            Pt::Inf => {
                targets.push(Target { pt: Pt::Inf, widx: w_idx, k: 0 });
                continue;
            }
        };
        targets.push(Target { pt: r_pt, widx: w_idx, k });
        // A target's +-class is identified by its x-coordinate: the two points with a given x are +-P.
        let is_dup = !seen_x.insert(rxt);
        if is_dup {
            dup_targets += 1;
        }
        for (k, &fbk) in fb.iter().enumerate() {
            for &(sk, sub) in &[(1i8, c.neg(fbk)), (-1i8, fbk)] {
                if let Pt::Aff(rx, ry) = c.add(r_pt, sub) {
                    if let Some(&(i, fy)) = pt_map.get(&rx) {
                        if i == k {
                            continue;
                        }
                        let si = if fy == ry { 1i8 } else { -1i8 };
                        // the true decomposition is R = sk·P_k + si·P_i; normalization may flip both signs
                        let flipped = (if i < k { si } else { sk }) < 0;
                        let row = normalize(vec![(i, si), (k, sk)]);
                        if seen.insert(row.clone()) {
                            rows.push(row);
                            row_targets.push(tix);
                            row_window_idx.push(w_idx);
                            row_eps.push(if flipped { -1i8 } else { 1i8 });
                            if rows.len() >= target_rows {
                                shortfall = false;
                                break 'outer;
                            }
                        }
                    }
                }
            }
        }
    }
    if rows.len() >= target_rows {
        shortfall = false;
    }
    let (adds, muls, invs) = c.counters();
    Harvest {
        rows,
        row_targets,
        row_window_idx,
        row_eps,
        targets,
        probes,
        dup_targets,
        shortfall,
        setup_adds,
        setup_muls,
        setup_invs,
        adds,
        muls,
        invs,
        t_scalar,
        start_scalar,
        t_point,
        start_point,
        t_in_diffset,
        tinv_pair,
        toutv_draws,
    }
}

enum Source {
    /// A materialized window of points `R_0 + [j]T`, j = 1.., visited in order.
    Window { pts: Vec<Pt>, cursor: usize },
    /// Fresh uniform multiples of `G`, drawn lazily.
    Uniform { base: Pt, rng: Rng, left: usize },
}

impl Source {
    fn next(&mut self, c: &Curve) -> Option<(Pt, usize, u64)> {
        match self {
            Source::Window { pts, cursor } => {
                if *cursor >= pts.len() {
                    return None;
                }
                let p = pts[*cursor];
                let w = *cursor + 1;
                *cursor += 1;
                Some((p, w, 0))
            }
            Source::Uniform { base, rng, left } => {
                if *left == 0 {
                    return None;
                }
                *left -= 1;
                let k = 1 + rng.below(c.r - 1);
                Some((c.mul(k, *base), 0, k))
            }
        }
    }
}

fn two_distinct(rng: &mut Rng, lo: usize, hi: usize) -> (usize, usize) {
    loop {
        let a = lo + rng.below((hi - lo) as u64) as usize;
        let b = lo + rng.below((hi - lo) as u64) as usize;
        if a != b {
            return (a, b);
        }
    }
}

fn signed(rng: &mut Rng, a: usize, b: usize) -> Row {
    let sa = if rng.next_u64() & 1 == 0 { 1i8 } else { -1 };
    let sb = if rng.next_u64() & 1 == 0 { 1i8 } else { -1 };
    normalize(vec![(a, sa), (b, sb)])
}

/// Matched Erdos-Renyi null: `n_rows` distinct weight-2 rows, columns uniform and distinct, signs uniform.
pub fn er_null(n_rows: usize, n_cols: usize, seed: u64) -> Vec<Row> {
    let mut rng = Rng::new(seed);
    let mut rows = Vec::with_capacity(n_rows);
    let mut seen: HashSet<Row> = HashSet::new();
    while rows.len() < n_rows {
        let (a, b) = two_distinct(&mut rng, 0, n_cols);
        let row = signed(&mut rng, a, b);
        if seen.insert(row.clone()) {
            rows.push(row);
        }
    }
    rows
}

/// Rows of a target, grouped by probe index: `per_target[i]` = row indices of probe `i`.
pub fn rows_per_probe(rows: &[usize], probes: usize) -> Vec<Vec<usize>> {
    let mut per = vec![Vec::new(); probes];
    for (ri, &t) in rows.iter().enumerate() {
        per[t].push(ri);
    }
    per
}

/// Mean number of shared columns between the row supports of consecutive probed targets
/// (= #8170's `consec_overlap`), and the Jaccard fraction of shared columns (the new statistic).
/// `None` when fewer than two consecutive probes both produced rows.
pub fn consecutive_overlap(rows: &[Row], row_targets: &[usize]) -> (Option<f64>, Option<f64>) {
    let mut per: HashMap<usize, HashSet<usize>> = HashMap::new();
    for (row, &t) in rows.iter().zip(row_targets) {
        let e = per.entry(t).or_default();
        for &(c, _) in row {
            e.insert(c);
        }
    }
    let keys: Vec<usize> = {
        let mut k: Vec<usize> = per.keys().copied().collect();
        k.sort_unstable();
        k
    };
    let mut tot = 0usize;
    let mut jac = 0f64;
    let mut n = 0usize;
    for w in keys.windows(2) {
        if w[1] == w[0] + 1 {
            let a = &per[&w[0]];
            let b = &per[&w[1]];
            let inter = a.intersection(b).count();
            let union = a.union(b).count();
            tot += inter;
            jac += inter as f64 / union as f64;
            n += 1;
        }
    }
    if n == 0 {
        (None, None)
    } else {
        (Some(tot as f64 / n as f64), Some(jac / n as f64))
    }
}

/// Scalar helper: `(a - b) mod r`.
pub fn sub_mod(a: u64, b: u64, r: u64) -> u64 {
    (a + r - b % r) % r
}

/// Scalar helper: `a * b mod r` (r < 2^32, so products fit in u64).
pub fn mul_mod(a: u64, b: u64, r: u64) -> u64 {
    a % r * (b % r) % r
}

impl Harvest {
    /// The scalar `k` with `R = [k]G` of a probed target: `k_0 + j t (mod r)` for AP arms, the drawn
    /// scalar for iid.
    pub fn scalar_of(&self, t: &Target, r: u64) -> u64 {
        if t.widx > 0 {
            (self.start_scalar + mul_mod(t.widx as u64, self.t_scalar, r)) % r
        } else {
            t.k
        }
    }
}

/// Child seeds of one `(p, rep)` cell, exactly as `SEEDS.json` names the streams.
pub fn seeds_for(p: u64, rep: usize, root: &str, root_8170: &str) -> Seeds {
    Seeds {
        ap_params: child_seed(&format!("ap_params|p={}|rep={}", p, rep), root_8170),
        iid: child_seed(&format!("iid|p={}|rep={}", p, rep), root_8170),
        dlp_target: child_seed(&format!("dlp_target|p={}|rep={}", p, rep), root),
        tin_v: child_seed(&format!("tinV|p={}|rep={}", p, rep), root),
        tout_v: child_seed(&format!("toutV|p={}|rep={}", p, rep), root),
        carrier: child_seed(&format!("carrier|p={}|rep={}", p, rep), root),
        iid_carrier: child_seed(&format!("iid_carrier|p={}|rep={}", p, rep), root),
        randrep: child_seed(&format!("randrep|p={}|rep={}", p, rep), root),
        er_null: child_seed(&format!("er_null|p={}|rep={}", p, rep), root),
    }
}

#[cfg(test)]
pub(crate) fn seeds_for_test(p: u64, rep: usize) -> Seeds {
    seeds_for(p, rep, ROOT, ROOT_8170)
}

pub const ROOT: &str = "0x20261215APMECH01";
pub const ROOT_8170: &str = "0x20261214AFC0DE01";

#[cfg(test)]
mod tests {
    use super::*;
    use crate::diffset::k1_linkable;
    use crate::ec::{find_curve, generator};

    fn setup(p: u64, n_cols: usize) -> (Curve, Pt, Vec<Pt>, DiffSet) {
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let g = generator(&c);
        let fb = build_fb(&c, n_cols);
        let ds = DiffSet::build(&c, &fb);
        (c, g, fb, ds)
    }

    /// Every harvested row must actually decompose its target on the curve; the target's scalar must be right.
    #[test]
    fn rows_are_true_relations() {
        let p = 16381u64;
        let (c, g, fb, ds) = setup(p, 160);
        for arm in [Arm::ApChain, Arm::ApTinV, Arm::ApToutV, Arm::Iid] {
            let h = harvest(&c, g, &fb, &ds, arm, 200, 3200, &seeds_for_test(p, 0));
            assert_eq!(h.rows.len(), 200, "{}", arm.name());
            assert!(!h.shortfall, "{} short", arm.name());
            for (row, &tix) in h.rows.iter().zip(&h.row_targets) {
                assert_eq!(row.len(), 2);
                assert_eq!(row[0].1, 1, "normalization");
                assert!(row[0].0 < row[1].0, "sorted, distinct");
                let mut acc = Pt::Inf;
                for &(i, s) in row {
                    acc = c.add(acc, if s > 0 { fb[i] } else { c.neg(fb[i]) });
                }
                let t = h.targets[tix].pt;
                assert!(acc == t || acc == c.neg(t), "{} row is not a decomposition of its target", arm.name());
                // window index and scalar agree with R_0 + [j]T
                if arm.is_ap() {
                    let expect = c.add(h.start_point, c.mul(h.targets[tix].widx as u64, h.t_point));
                    assert_eq!(t, expect);
                    assert_eq!(h.targets[tix].k, 0, "AP scalars are derived, not stored");
                } else {
                    assert_eq!(t, c.mul(h.targets[tix].k, g));
                }
            }
        }
    }

    #[test]
    fn tinv_and_toutv_do_what_they_say() {
        let p = 16381u64;
        let (c, g, fb, ds) = setup(p, 160);
        let s = seeds_for_test(p, 0);
        let hi = harvest(&c, g, &fb, &ds, Arm::ApTinV, 200, 3200, &s);
        let (i1, i2) = hi.tinv_pair.unwrap();
        assert_eq!(hi.t_point, c.add(fb[i1], c.neg(fb[i2])));
        assert!(hi.t_in_diffset);
        assert!(k1_linkable(&c, &fb, hi.t_point) >= 2, "P_i2 + T = P_i1 and -P_i1 + T = -P_i2");
        assert_eq!(c.mul(hi.t_scalar, g), hi.t_point, "BSGS recovers T's scalar");
        let ho = harvest(&c, g, &fb, &ds, Arm::ApToutV, 200, 3200, &s);
        assert!(!ho.t_in_diffset);
        assert!(ho.toutv_draws >= 1);
        assert_eq!(k1_linkable(&c, &fb, ho.t_point), 0);
        assert_eq!(c.mul(ho.t_scalar, g), ho.t_point);
        // paired on R_0
        let ha = harvest(&c, g, &fb, &ds, Arm::ApChain, 200, 3200, &s);
        assert_eq!(ha.start_scalar, hi.start_scalar);
        assert_eq!(ha.start_scalar, ho.start_scalar);
        assert_eq!(ha.t_scalar, 1 + {
            let mut ap = Rng::new(s.ap_params);
            ap.below(c.r - 1)
        });
    }

    /// An AP window that passes through O keeps its probe indices aligned with `targets`.
    #[test]
    fn window_through_infinity_keeps_indices_aligned() {
        // a 5-point base makes the harvest exhaust the whole window, so O is reached in ~W/r of the reps
        let p = 16381u64;
        let (c, g, fb, ds) = setup(p, 5);
        let mut found = 0;
        for rep in 0..40 {
            let h = harvest(&c, g, &fb, &ds, Arm::ApChain, 200, 3200, &seeds_for_test(p, rep));
            assert_eq!(h.targets.len(), h.probes, "rep {}", rep);
            if h.targets.iter().any(|t| t.pt == Pt::Inf) {
                found += 1;
                for (row, &tix) in h.rows.iter().zip(&h.row_targets) {
                    assert_ne!(h.targets[tix].pt, Pt::Inf, "a row cannot belong to the probe at O");
                    let mut acc = Pt::Inf;
                    for &(i, s) in row {
                        acc = c.add(acc, if s > 0 { fb[i] } else { c.neg(fb[i]) });
                    }
                    assert!(acc == h.targets[tix].pt || acc == c.neg(h.targets[tix].pt));
                }
            }
        }
        assert!(found >= 1, "expected at least one window through O in 40 reps at 14 bits");
    }

    #[test]
    fn harvest_is_deterministic() {
        let p = 65537u64;
        let (c, g, fb, ds) = setup(p, 260);
        let s = seeds_for_test(p, 3);
        let a = harvest(&c, g, &fb, &ds, Arm::ApToutV, 325, 5200, &s);
        let b2 = harvest(&c, g, &fb, &ds, Arm::ApToutV, 325, 5200, &s);
        assert_eq!(a.rows, b2.rows);
        assert_eq!((a.adds, a.muls, a.invs), (b2.adds, b2.muls, b2.invs));
        assert_eq!(a.toutv_draws, b2.toutv_draws);
    }

    #[test]
    fn bsgs_recovers_scalars() {
        let p = 16381u64;
        let (c, g, fb, _) = setup(p, 160);
        for &k in &[1u64, 2, 16492, 9000, 7777] {
            assert_eq!(dlog_bsgs(&c, g, c.mul(k, g)), k);
        }
        assert_eq!(dlog_bsgs(&c, g, fb[5]), dlog_bsgs(&c, g, fb[5]));
        assert_eq!(c.mul(dlog_bsgs(&c, g, fb[5]), g), fb[5]);
    }

    #[test]
    fn consecutive_overlap_counts_shared_columns() {
        let rows = vec![
            normalize(vec![(5, 1), (7, -1)]),
            normalize(vec![(5, 1), (9, 1)]),
            normalize(vec![(1, 1), (2, 1)]),
        ];
        let t = vec![0usize, 1, 2];
        let (count, rate) = consecutive_overlap(&rows, &t);
        assert!((count.unwrap() - 0.5).abs() < 1e-12, "got {:?}", count);
        // target 0: {5,7}, target 1: {5,9}: Jaccard 1/3; target 1 vs 2: 0/4
        assert!((rate.unwrap() - 1.0 / 6.0).abs() < 1e-12, "got {:?}", rate);
        assert_eq!(consecutive_overlap(&[], &[]), (None, None));
    }

    #[test]
    fn synthetic_arm_has_the_matched_shape() {
        let rows = er_null(525, 420, 7);
        assert_eq!(rows.len(), 525);
        assert!(rows.iter().all(|r| r.len() == 2 && r[0].1 == 1 && r[0].0 < r[1].0));
    }

    #[test]
    fn rows_per_probe_groups() {
        let per = rows_per_probe(&[0, 0, 2], 4);
        assert_eq!(per, vec![vec![0, 1], vec![], vec![2], vec![]]);
    }
}
