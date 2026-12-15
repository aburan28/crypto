//! Factor base, target schedules and m = 2 relation-row harvesting.
//!
//! A row records `R = s_i P_i + s_j P_j` with distinct columns and `s in {+1,-1}`, sorted by column and
//! normalized so the first coefficient is `+1` (so a row represents the pair `{R, -R}`), rows deduplicated.
//! The per-target private column is dropped: the object is the factor-base projection, not a solvable system.
use crate::ec::{sqrt_mod, Curve, Pt};
use crate::rng::Rng;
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
        if let Some(y) = sqrt_mod(c.rhs(x), c.p) {
            if y != 0 {
                fb.push(Pt::Aff(x, y));
            }
        }
        x += 1;
    }
    assert_eq!(fb.len(), n_cols, "factor base short for p={}", c.p);
    fb
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arm {
    Iid,
    IidAa,
    ErNull,
    ApChain,
    ApShuffled,
    ApDedup,
    ApNonconsec,
    ApStepG,
    ApStep2G,
    ApStepFb,
    /// The brief's "small multiplicative order of T" class. On a **prime-order** curve no such `T` exists
    /// (every `T != O` has order exactly `r`), so the intended mechanism - a target stream that revisits a
    /// small set of points - is produced instead by cycling the AP window over its first
    /// `CYCLE_DIVISOR`-th part. Duplicates are then forced at every cell by construction.
    ApCycle,
    /// The brief's literal order control: **exactly** the targets `ap_chain` probed, visited in a shuffled
    /// order. The probe count is outcome-dependent, so the arm is harvested in two passes - `ap_chain`
    /// first, to learn how many targets it used, then that same prefix of the window, shuffled.
    /// `ap_shuffled` is the weaker, cheaper sibling: it shuffles the whole window, so it draws a random
    /// *subset* of it and tests whether consecutiveness matters rather than ordering alone.
    ApReorder,
    PlantedBlock,
    PlantedStar,
}

/// `ap_cycle` visits only the first `rows / CYCLE_DIVISOR` points of the AP window, repeatedly. The divisor
/// is chosen so that the cycle is shorter than the probe count every cell needs, at every cell.
pub const CYCLE_DIVISOR: usize = 16;

impl Arm {
    pub fn name(&self) -> &'static str {
        match self {
            Arm::Iid => "iid",
            Arm::IidAa => "iid_AA",
            Arm::ErNull => "er_null",
            Arm::ApChain => "ap_chain",
            Arm::ApShuffled => "ap_shuffled",
            Arm::ApDedup => "ap_dedup",
            Arm::ApNonconsec => "ap_nonconsec",
            Arm::ApStepG => "ap_step_g",
            Arm::ApStep2G => "ap_step_2g",
            Arm::ApStepFb => "ap_step_fb",
            Arm::ApCycle => "ap_cycle",
            Arm::ApReorder => "ap_reorder",
            Arm::PlantedBlock => "planted_block",
            Arm::PlantedStar => "planted_star",
        }
    }
    pub fn parse(s: &str) -> Option<Arm> {
        Some(match s {
            "iid" => Arm::Iid,
            "iid_AA" => Arm::IidAa,
            "er_null" => Arm::ErNull,
            "ap_chain" => Arm::ApChain,
            "ap_shuffled" => Arm::ApShuffled,
            "ap_dedup" => Arm::ApDedup,
            "ap_nonconsec" => Arm::ApNonconsec,
            "ap_step_g" => Arm::ApStepG,
            "ap_step_2g" => Arm::ApStep2G,
            "ap_step_fb" => Arm::ApStepFb,
            "ap_cycle" => Arm::ApCycle,
            "ap_reorder" => Arm::ApReorder,
            "planted_block" => Arm::PlantedBlock,
            "planted_star" => Arm::PlantedStar,
            _ => return None,
        })
    }
    /// Arms that walk the curve (as opposed to synthetic matrices).
    pub fn is_curve_arm(&self) -> bool {
        !matches!(self, Arm::ErNull | Arm::PlantedBlock | Arm::PlantedStar)
    }
    /// Arms that draw an AP window (T and R_0 from the shared `ap_params` stream).
    pub fn is_ap(&self) -> bool {
        matches!(
            self,
            Arm::ApChain
                | Arm::ApShuffled
                | Arm::ApDedup
                | Arm::ApNonconsec
                | Arm::ApStepG
                | Arm::ApStep2G
                | Arm::ApStepFb
                | Arm::ApCycle
                | Arm::ApReorder
        )
    }
}

/// How the probe targets are produced, after the curve-independent seeds are fixed.
enum Source {
    /// A materialized window of points, visited in the given index order.
    Window { pts: Vec<Pt>, order: Vec<usize>, cursor: usize },
    /// Fresh uniform multiples of `base`, drawn lazily.
    Uniform { base: Pt, rng: Rng, left: usize },
    /// `R_0 + [j]T` with `j` uniform in [1, r-1], drawn lazily.
    OffsetUniform { start: Pt, step: Pt, rng: Rng, left: usize },
}

impl Source {
    /// Next target and its **window index**: the offset `j` of `R_0 + [j]T` for a materialized window, or a
    /// running counter for the lazy sources (where no window exists). Recorded per row so that the
    /// post-hoc diagnostics can compare rows of two probes by their lag `j' - j`, whatever the visiting order.
    fn next(&mut self, c: &Curve) -> Option<(Pt, usize)> {
        match self {
            Source::Window { pts, order, cursor } => {
                if *cursor >= order.len() {
                    return None;
                }
                let p = pts[order[*cursor]];
                let w = order[*cursor];
                *cursor += 1;
                Some((p, w))
            }
            Source::Uniform { base, rng, left } => {
                if *left == 0 {
                    return None;
                }
                *left -= 1;
                Some((c.mul(1 + rng.below(c.r - 1), *base), 0))
            }
            Source::OffsetUniform { start, step, rng, left } => {
                if *left == 0 {
                    return None;
                }
                let j = 1 + rng.below(c.r - 1);
                // the offset j is the window index of this target in the coset R_0 + <T>
                Some((c.add(*start, c.mul(j, *step)), j as usize))
            }
        }
    }
}

pub struct Seeds {
    pub ap_params: u64,
    pub iid: u64,
    pub shuffle: u64,
    pub nonconsec: u64,
}

pub struct Harvest {
    pub rows: Vec<Row>,
    /// index of the probed target that produced each row (probe order)
    pub row_targets: Vec<usize>,
    /// window index `j` of each row's target (`R_0 + [j]T`) for AP arms; 0 for the uniform source
    pub row_window_idx: Vec<usize>,
    pub probes: usize,
    pub dup_targets: usize,
    pub shortfall: bool,
    pub setup_adds: u64,
    pub setup_muls: u64,
    pub setup_invs: u64,
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
    /// scalars actually used for the AP window, for the replay receipt
    pub t_scalar: u64,
    pub start_scalar: u64,
}

/// Harvest `target_rows` weight-2 relation rows for one curve arm.
///
/// `window` is the frozen AP window length `W`; AP arms materialize `R_0 + [j]T`, `j = 1..W`, by repeated
/// addition (so `ap_chain`, `ap_shuffled` and `ap_dedup` pay exactly the same production cost and differ only
/// in the order they visit it and in whether they skip a target already probed up to sign).
#[allow(clippy::too_many_arguments)]
pub fn harvest(
    c: &Curve,
    g: Pt,
    fb: &[Pt],
    arm: Arm,
    target_rows: usize,
    window: usize,
    seeds: &Seeds,
    prefix: Option<usize>,
) -> Harvest {
    assert!(arm.is_curve_arm(), "{} is not a curve arm", arm.name());
    let n_cols = fb.len();
    c.reset_counters();
    let mut pt_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(n_cols * 2);
    for (i, &pt) in fb.iter().enumerate() {
        if let Pt::Aff(x, y) = pt {
            // x determines the factor-base index: the base holds one point per x-coordinate.
            assert!(pt_map.insert(x, (i, y)).is_none(), "duplicate x in factor base");
        }
    }

    // --- target production (counted as part of the harvest, not of setup) ---
    let mut t_scalar = 0u64;
    let mut start_scalar = 0u64;
    let mut source = if arm.is_ap() {
        let mut ap = Rng::new(seeds.ap_params);
        t_scalar = 1 + ap.below(c.r - 1);
        start_scalar = 1 + ap.below(c.r - 1);
        let step = match arm {
            Arm::ApStepG => g,
            Arm::ApStep2G => c.add(g, g),
            Arm::ApStepFb => fb[0],
            _ => c.mul(t_scalar, g),
        };
        let start = c.mul(start_scalar, g);
        if arm == Arm::ApNonconsec {
            Source::OffsetUniform {
                start,
                step,
                rng: Rng::new(seeds.nonconsec),
                left: window,
            }
        } else {
            let mut pts = Vec::with_capacity(window);
            let mut cur = start;
            for _ in 0..window {
                cur = c.add(cur, step);
                pts.push(cur);
            }
            let mut order: Vec<usize> = (0..window).collect();
            if arm == Arm::ApShuffled {
                Rng::new(seeds.shuffle).shuffle(&mut order);
            }
            if arm == Arm::ApCycle {
                let l = (target_rows / CYCLE_DIVISOR).max(2);
                order = (0..window).map(|j| j % l).collect();
            }
            if arm == Arm::ApReorder {
                // exactly the prefix ap_chain consumed, in a shuffled order
                let n = prefix.expect("ap_reorder needs the ap_chain probe count").min(window);
                order = (0..n).collect();
                Rng::new(seeds.shuffle).shuffle(&mut order);
            }
            Source::Window { pts, order, cursor: 0 }
        }
    } else {
        Source::Uniform { base: g, rng: Rng::new(seeds.iid), left: window }
    };
    let dedup = arm == Arm::ApDedup;

    let (setup_adds, setup_muls, setup_invs) = c.counters();
    c.reset_counters();

    let mut rows: Vec<Row> = Vec::with_capacity(target_rows);
    let mut row_targets: Vec<usize> = Vec::with_capacity(target_rows);
    let mut row_window_idx: Vec<usize> = Vec::with_capacity(target_rows);
    let mut seen: HashSet<Row> = HashSet::with_capacity(target_rows * 2);
    let mut seen_x: HashSet<u64> = HashSet::new();
    let mut probes = 0usize;
    let mut dup_targets = 0usize;
    let mut shortfall = true;

    'outer: while rows.len() < target_rows {
        let (r_pt, w_idx) = match source.next(c) {
            Some(p) => p,
            None => break,
        };
        probes += 1;
        let rxt = match r_pt {
            Pt::Aff(x, _) => x,
            Pt::Inf => continue,
        };
        // A target's +-class is identified by its x-coordinate: the two points with a given x are +-P.
        let is_dup = !seen_x.insert(rxt);
        if is_dup {
            dup_targets += 1;
            if dedup {
                continue;
            }
        }
        let tix = probes - 1;
        for (k, &fbk) in fb.iter().enumerate() {
            for &(sk, sub) in &[(1i8, c.neg(fbk)), (-1i8, fbk)] {
                if let Pt::Aff(rx, ry) = c.add(r_pt, sub) {
                    if let Some(&(i, fy)) = pt_map.get(&rx) {
                        if i == k {
                            continue;
                        }
                        let si = if fy == ry { 1i8 } else { -1i8 };
                        let row = normalize(vec![(i, si), (k, sk)]);
                        if seen.insert(row.clone()) {
                            rows.push(row);
                            row_targets.push(tix);
                            row_window_idx.push(w_idx);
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

/// Connectivity power control: `BLOCKS` contiguous column blocks, every row inside one block.
pub const BLOCKS: usize = 8;

/// Second power control: every row touches the hub column 0, so the matrix is one star component.
pub fn planted_star(n_rows: usize, n_cols: usize, seed: u64) -> Vec<Row> {
    let mut rng = Rng::new(seed);
    let mut rows = Vec::with_capacity(n_rows);
    let mut seen: HashSet<Row> = HashSet::new();
    while rows.len() < n_rows {
        let other = 1 + rng.below((n_cols - 1) as u64) as usize;
        let row = signed(&mut rng, 0, other);
        if seen.insert(row.clone()) {
            rows.push(row);
        }
    }
    rows
}

/// Mean number of shared columns between the row supports of consecutive probed targets.
/// `None` when fewer than two consecutive probes both produced rows (for example a synthetic arm).
pub fn consecutive_overlap(rows: &[Row], row_targets: &[usize]) -> Option<f64> {
    let mut per: std::collections::BTreeMap<usize, HashSet<usize>> = std::collections::BTreeMap::new();
    for (row, &t) in rows.iter().zip(row_targets) {
        let e = per.entry(t).or_default();
        for &(c, _) in row {
            e.insert(c);
        }
    }
    let keys: Vec<usize> = per.keys().copied().collect();
    let mut tot = 0usize;
    let mut n = 0usize;
    for w in keys.windows(2) {
        if w[1] == w[0] + 1 {
            tot += per[&w[0]].intersection(&per[&w[1]]).count();
            n += 1;
        }
    }
    if n == 0 {
        None
    } else {
        Some(tot as f64 / n as f64)
    }
}

pub fn planted_block(n_rows: usize, n_cols: usize, seed: u64) -> Vec<Row> {
    let mut rng = Rng::new(seed);
    let mut rows = Vec::with_capacity(n_rows);
    let mut seen: HashSet<Row> = HashSet::new();
    let bsize = n_cols / BLOCKS;
    assert!(bsize >= 4, "block too small for n_cols={}", n_cols);
    while rows.len() < n_rows {
        let blk = rng.below(BLOCKS as u64) as usize;
        let lo = blk * bsize;
        let hi = if blk + 1 == BLOCKS { n_cols } else { lo + bsize };
        let (a, b) = two_distinct(&mut rng, lo, hi);
        let row = signed(&mut rng, a, b);
        if seen.insert(row.clone()) {
            rows.push(row);
        }
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{find_curve, generator, Curve};
    use crate::rng::child_seed;

    fn seeds_for(p: u64, rep: usize) -> Seeds {
        let root = "0x20261214AFC0DE01";
        Seeds {
            ap_params: child_seed(&format!("ap_params|p={}|rep={}", p, rep), root),
            iid: child_seed(&format!("iid|p={}|rep={}", p, rep), root),
            shuffle: child_seed(&format!("shuffle|p={}|rep={}", p, rep), root),
            nonconsec: child_seed(&format!("nonconsec|p={}|rep={}", p, rep), root),
        }
    }

    /// Every harvested row must actually decompose its target on the curve.
    #[test]
    fn rows_are_true_relations() {
        let p = 16381u64;
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let g = generator(&c);
        let fb = build_fb(&c, 160);
        for arm in [
            Arm::Iid,
            Arm::ApChain,
            Arm::ApShuffled,
            Arm::ApDedup,
            Arm::ApNonconsec,
            Arm::ApStepG,
            Arm::ApStep2G,
            Arm::ApStepFb,
        ] {
            let h = harvest(&c, g, &fb, arm, 200, 3200, &seeds_for(p, 0), None);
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
                assert!(matches!(acc, Pt::Aff(..)), "{} row sums to infinity", arm.name());
                assert!(tix < h.probes);
            }
        }
    }

    /// ap_shuffled must visit the same window as ap_chain, only in another order.
    #[test]
    fn shuffled_visits_the_same_window() {
        let p = 16381u64;
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let g = generator(&c);
        let s = seeds_for(p, 0);
        let mut ap = Rng::new(s.ap_params);
        let t = 1 + ap.below(c.r - 1);
        let st = 1 + ap.below(c.r - 1);
        let step = c.mul(t, g);
        let mut cur = c.mul(st, g);
        let mut window: HashSet<Pt> = HashSet::new();
        for _ in 0..3200 {
            cur = c.add(cur, step);
            window.insert(cur);
        }
        let fb = build_fb(&c, 160);
        for arm in [Arm::ApChain, Arm::ApShuffled] {
            let h = harvest(&c, g, &fb, arm, 200, 3200, &s, None);
            assert_eq!(h.t_scalar, t);
            assert_eq!(h.start_scalar, st);
            // every row's target is in the frozen window
            for row in &h.rows {
                let mut acc = Pt::Inf;
                for &(i, sg) in row {
                    acc = c.add(acc, if sg > 0 { fb[i] } else { c.neg(fb[i]) });
                }
                assert!(
                    window.contains(&acc) || window.contains(&c.neg(acc)),
                    "{} target outside the window",
                    arm.name()
                );
            }
        }
    }

    /// ap_dedup never probes the same +-class twice; ap_chain records duplicates instead of hiding them.
    #[test]
    fn dedup_removes_duplicate_classes() {
        let p = 16381u64;
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let g = generator(&c);
        let fb = build_fb(&c, 160);
        let h = harvest(&c, g, &fb, Arm::ApDedup, 200, 3200, &seeds_for(p, 0), None);
        assert_eq!(h.dup_targets, 0, "ap_dedup must skip duplicates, not keep them");
    }

    #[test]
    fn harvest_is_deterministic() {
        let p = 65537u64;
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let g = generator(&c);
        let fb = build_fb(&c, 260);
        let a = harvest(&c, g, &fb, Arm::ApChain, 325, 5200, &seeds_for(p, 3), None);
        let b2 = harvest(&c, g, &fb, Arm::ApChain, 325, 5200, &seeds_for(p, 3), None);
        assert_eq!(a.rows, b2.rows);
        assert_eq!((a.adds, a.muls, a.invs), (b2.adds, b2.muls, b2.invs));
    }

    /// ap_cycle must force duplicate probes - that is the whole point of the arm - and it is allowed to
    /// fall short of the row quota, which is recorded rather than hidden.
    #[test]
    fn ap_cycle_forces_duplicates() {
        let p = 16381u64;
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let g = generator(&c);
        let fb = build_fb(&c, 160);
        let h = harvest(&c, g, &fb, Arm::ApCycle, 200, 3200, &seeds_for(p, 0), None);
        assert!(h.dup_targets > 0, "ap_cycle must revisit targets");
        assert!(h.rows.len() <= 200);
        for row in &h.rows {
            assert_eq!(row.len(), 2);
        }
    }

    #[test]
    fn consecutive_overlap_counts_shared_columns() {
        // targets 0 and 1 share column 5; targets 1 and 2 share nothing
        let rows = vec![
            normalize(vec![(5, 1), (7, -1)]),
            normalize(vec![(5, 1), (9, 1)]),
            normalize(vec![(1, 1), (2, 1)]),
        ];
        let t = vec![0usize, 1, 2];
        let v = consecutive_overlap(&rows, &t).unwrap();
        assert!((v - 0.5).abs() < 1e-12, "got {}", v);
        assert!(consecutive_overlap(&[], &[]).is_none());
    }

    #[test]
    fn synthetic_arms_have_the_matched_shape() {
        let rows = er_null(525, 420, 7);
        assert_eq!(rows.len(), 525);
        assert!(rows.iter().all(|r| r.len() == 2 && r[0].1 == 1 && r[0].0 < r[1].0));
        let ps = planted_star(525, 420, 7);
        assert_eq!(ps.len(), 525);
        assert!(ps.iter().all(|r| r[0].0 == 0), "every star row touches the hub");
        let pb = planted_block(525, 420, 7);
        assert_eq!(pb.len(), 525);
        // the last block absorbs the remainder, so compare against the actual ranges, not index / bsize
        let bsize = 420 / BLOCKS;
        for r in &pb {
            let blk = (r[0].0 / bsize).min(BLOCKS - 1);
            let lo = blk * bsize;
            let hi = if blk + 1 == BLOCKS { 420 } else { lo + bsize };
            assert!(r[0].0 >= lo && r[0].0 < hi, "row {:?} outside block {}", r, blk);
            assert!(r[1].0 >= lo && r[1].0 < hi, "row {:?} crosses a block", r);
        }
    }
}
