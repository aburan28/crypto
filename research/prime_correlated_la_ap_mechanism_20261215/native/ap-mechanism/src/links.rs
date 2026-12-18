//! Row linkage through the step's orbit (the link relation of #8170, pre-registered here) and the
//! lag-1 (difference-set) part of it.
//!
//! Two rows of targets `R_0 + [j]T` and `R_0 + [j']T` are **linked** when they share one column with the
//! same sign and their other terms `σ P_v`, `τ P_u` satisfy `σ P_v − τ P_u = ±[j' − j]T`: the second row
//! exists because the first does (`shift_support_edge` of #8170's Lean file). `link1_frac` restricts the
//! lag to `j' = j + 1`; by `consecutive_same_sign_needs_diff` (`lean/ApMechanism.lean`) it is exactly 0
//! when `T ∉ D`. The **orbit degree** is the mean number of factor-base points `P_v` with
//! `P_v ∓ P_u = [±k]T` for some `1 ≤ k ≤ probes`.
use crate::ec::{Curve, Pt};
use crate::harvest::Row;
use std::collections::HashMap;

/// Multiples `[k]T` for `-window ≤ k ≤ window`, keyed by point.
pub fn step_multiples(c: &Curve, step: Pt, window: usize) -> HashMap<Pt, i64> {
    let mut m: HashMap<Pt, i64> = HashMap::with_capacity(2 * window);
    let mut cur = Pt::Inf;
    for k in 1..=window {
        cur = c.add(cur, step);
        m.insert(cur, k as i64);
        m.insert(c.neg(cur), -(k as i64));
    }
    m
}

fn signed_pt(c: &Curve, fb: &[Pt], col: usize, s: i8) -> Pt {
    if s > 0 {
        fb[col]
    } else {
        c.neg(fb[col])
    }
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct LinkStats {
    /// fraction of rows linked to some other row through `[±k]T`, any lag `|k| ≤ window`
    pub link_frac: f64,
    /// fraction of rows (whose successor target was probed and produced rows) linked to a row of the successor
    pub link1_frac: f64,
    /// mean number of `P_v` with `P_v ∓ P_u = [±k]T`, `1 ≤ k ≤ probes`
    pub orbit_degree: f64,
    pub rows: usize,
    pub rows_linkable_next: usize,
}

/// Link statistics of one AP matrix. `widx` is the window index of each row's target.
pub fn link_stats(
    c: &Curve,
    fb: &[Pt],
    rows: &[Row],
    widx: &[usize],
    mult: &HashMap<Pt, i64>,
    probes: usize,
    window: usize,
) -> LinkStats {
    let n = rows.len();
    let signed: Vec<[Pt; 2]> = rows
        .iter()
        .map(|row| [signed_pt(c, fb, row[0].0, row[0].1), signed_pt(c, fb, row[1].0, row[1].1)])
        .collect();
    let has_rows: HashMap<usize, Vec<usize>> = {
        let mut m: HashMap<usize, Vec<usize>> = HashMap::new();
        for (i, &w) in widx.iter().enumerate() {
            m.entry(w).or_default().push(i);
        }
        m
    };
    let mut linked = vec![false; n];
    let mut linked_next = vec![false; n];
    for i in 0..n {
        let wi = widx[i] as i64;
        for j in 0..n {
            if i == j {
                continue;
            }
            let k = widx[j] as i64 - wi;
            if k == 0 {
                continue;
            }
            let (ri, rj) = (&rows[i], &rows[j]);
            let mut is_linked = false;
            'pairs: for (a, b) in [(0usize, 0usize), (0, 1), (1, 0), (1, 1)] {
                if ri[a].0 == rj[b].0 && ri[a].1 == rj[b].1 {
                    let (oa, ob) = (1 - a, 1 - b);
                    // A row is normalized (first coefficient +), so its signed sum is `ε · R` with `ε = ±1`
                    // fixed by the target. For a propagation link the two rows carry the same `ε` (the
                    // shared column has the same sign in both), hence `S_j - S_i = ε [k]T`.
                    let diff = c.add(signed[j][ob], c.neg(signed[i][oa]));
                    if mult.get(&diff).map(|m| m.unsigned_abs() == k.unsigned_abs()).unwrap_or(false) {
                        is_linked = true;
                        break 'pairs;
                    }
                }
            }
            if is_linked {
                linked[i] = true;
                if k == 1 {
                    linked_next[i] = true;
                }
            }
        }
    }
    let rows_linkable_next = (0..n).filter(|&i| has_rows.contains_key(&(widx[i] + 1))).count();
    let link_frac = linked.iter().filter(|&&b| b).count() as f64 / n.max(1) as f64;
    let link1_frac = linked_next.iter().filter(|&&b| b).count() as f64 / rows_linkable_next.max(1) as f64;

    // orbit graph on the factor base
    let nf = fb.len();
    let mut deg = vec![0usize; nf];
    let max_lag = probes.min(window) as i64;
    for u in 0..nf {
        for v in 0..nf {
            if u == v {
                continue;
            }
            let d = c.add(fb[v], c.neg(fb[u]));
            let s = c.add(fb[v], fb[u]);
            let kd = mult.get(&d).copied().unwrap_or(0);
            let ks = mult.get(&s).copied().unwrap_or(0);
            let in_range = |k: i64| k != 0 && k.unsigned_abs() as i64 <= max_lag;
            if in_range(kd) || in_range(ks) {
                deg[u] += 1;
            }
        }
    }
    let orbit_degree = deg.iter().sum::<usize>() as f64 / nf.max(1) as f64;
    LinkStats { link_frac, link1_frac, orbit_degree, rows: n, rows_linkable_next }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::harvest::{build_fb, normalize, Arm, Harvest};
    use crate::ec::{find_curve, generator};

    fn planted(arm: Arm) -> (Curve, Vec<Pt>, Harvest, HashMap<Pt, i64>) {
        let p = 16381u64;
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let g = generator(&c);
        let fb = build_fb(&c, 160);
        let ds = crate::diffset::DiffSet::build(&c, &fb);
        let seeds = crate::harvest::seeds_for_test(p, 0);
        let h = crate::harvest::harvest(&c, g, &fb, &ds, arm, 200, 3200, &seeds);
        let mult = step_multiples(&c, h.t_point, 3200);
        (c, fb, h, mult)
    }

    /// Planted: a chain whose step lies in the difference set has lag-1 linked rows; a chain whose step
    /// lies outside it has none.
    #[test]
    fn planted_tin_has_lag1_links_and_tout_has_none() {
        let (c, fb, h, mult) = planted(Arm::ApTinV);
        assert!(h.t_in_diffset);
        let ls = link_stats(&c, &fb, &h.rows, &h.row_window_idx, &mult, h.probes, 3200);
        assert!(ls.link1_frac > 0.0, "a planted T ∈ D must produce lag-1 linked rows");
        assert!(ls.link_frac > ls.link1_frac, "links at larger lags outnumber lag-1 links");
        // every lag-1 link is a genuine same-sign shared column between consecutive targets
        let (_, _, h0, mult0) = planted(Arm::ApToutV);
        assert!(!h0.t_in_diffset);
        let ls0 = link_stats(&c, &fb, &h0.rows, &h0.row_window_idx, &mult0, h0.probes, 3200);
        assert_eq!(ls0.link1_frac, 0.0, "T ∉ D forbids lag-1 links");
        assert!(ls0.link_frac > 0.0, "links through other lags [k]T ∈ D persist");
    }

    #[test]
    fn link_stats_on_a_hand_built_block() {
        // rows r0 = P1 + P2 (target 5), r1 = P3 + P2 (target 6) with P3 - P1 = T: linked at lag 1
        let p = 16381u64;
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let g = generator(&c);
        let fb = build_fb(&c, 160);
        // find a pair (u, v) with P_v - P_u = some small multiple of G? Simpler: choose T := P_v - P_u
        // for u = 1, v = 2 and build rows directly.
        let t = c.add(fb[2], c.neg(fb[1]));
        let mult = step_multiples(&c, t, 10);
        // targets: R5 = P1 + P4, R6 = R5 + T = P2 + P4  (rows share P4 with the same sign)
        let rows = vec![normalize(vec![(1, 1), (4, 1)]), normalize(vec![(2, 1), (4, 1)])];
        let widx = vec![5usize, 6];
        let ls = link_stats(&c, &fb, &rows, &widx, &mult, 10, 10);
        assert_eq!(ls.rows, 2);
        assert_eq!(ls.rows_linkable_next, 1);
        assert!((ls.link1_frac - 1.0).abs() < 1e-12);
        assert!((ls.link_frac - 1.0).abs() < 1e-12);
        // with the lag changed to 2 the same rows are not linked at lag 1
        let widx2 = vec![5usize, 7];
        let ls2 = link_stats(&c, &fb, &rows, &widx2, &mult, 10, 10);
        assert_eq!(ls2.link1_frac, 0.0);
        let _ = g;
    }
}
