//! Post-hoc diagnostics, chosen AFTER the frozen panels were read. They decide nothing: every frozen
//! rule of `PROTOCOL.md` is read on `run::PanelOut::decisions` alone. They exist to characterise the
//! structure that the controls leave behind, and every number they produce is labelled post hoc.
//!
//! The quantity they measure. For an AP arm with step `T`, two relation rows of targets `R_0 + [j]T` and
//! `R_0 + [j']T` are **linked** when they share one column with the same sign and their other terms `σ P_v`
//! and `τ P_u` satisfy `σ P_v − τ P_u = [j' − j] T`. A linked row is not an independent relation: given the
//! first, the second exists because `[k]T` has a weight-2 relation over the factor base (the Lean lemma
//! `shift_support_edge`). Connected components of the link graph on rows are **blocks**; the number of
//! blocks is the number of independent relations the harvest actually produced. The **step-orbit graph**
//! has the factor base as vertices and an edge `{u, v}` whenever `P_v − P_u` or `P_v + P_u` is `[±k]T` for
//! some `1 ≤ k ≤ probes`; its components are the sets between which propagation can take place.
use crate::ec::{Curve, Pt};
use crate::graph::{component_spans, graph_stats};
use crate::harvest::{build_fb, harvest, Arm, Row, Seeds};
use crate::json::J;
use crate::linalg::rank_fp;
use crate::rng::Rng;
use crate::run::{main_cells, seeds_for, verified_curve, Cell, ROOT};
use crate::stats::{mean, sd};
use std::collections::{BTreeMap, HashMap, HashSet};

fn find(parent: &mut Vec<usize>, v: usize) -> usize {
    if parent[v] == v {
        v
    } else {
        let r = find(parent, parent[v]);
        parent[v] = r;
        r
    }
}

/// Multiples `[k]T` for `-(window) ≤ k ≤ window`, keyed by point, for an AP cell's default step.
fn step_multiples(c: &Curve, g: Pt, r: u64, seeds: &Seeds, window: usize) -> (HashMap<Pt, i64>, Pt) {
    let mut ap = Rng::new(seeds.ap_params);
    let t = 1 + ap.below(r - 1);
    let _start = 1 + ap.below(r - 1);
    let step = c.mul(t, g);
    let mut m: HashMap<Pt, i64> = HashMap::with_capacity(2 * window);
    let mut cur = Pt::Inf;
    for k in 1..=window {
        cur = c.add(cur, step);
        m.insert(cur, k as i64);
        m.insert(c.neg(cur), -(k as i64));
    }
    (m, step)
}

/// Signed point of a row term.
fn signed_pt(c: &Curve, fb: &[Pt], col: usize, s: i8) -> Pt {
    if s > 0 {
        fb[col]
    } else {
        c.neg(fb[col])
    }
}

struct BlockStats {
    blocks: usize,
    largest_block: usize,
    seed_giant: usize,
    seed_components: usize,
    full_giant: usize,
    full_components: usize,
    full_rank: usize,
}

/// Link graph on the rows of one matrix (order-free), its blocks, and the graph of one row per block.
fn block_stats(
    c: &Curve,
    fb: &[Pt],
    rows: &[Row],
    widx: &[usize],
    mult: &HashMap<Pt, i64>,
    n_cols: usize,
    r: u64,
) -> BlockStats {
    let n = rows.len();
    let signed: Vec<[Pt; 2]> = rows
        .iter()
        .map(|row| [signed_pt(c, fb, row[0].0, row[0].1), signed_pt(c, fb, row[1].0, row[1].1)])
        .collect();
    let mut parent: Vec<usize> = (0..n).collect();
    for i in 0..n {
        for j in (i + 1)..n {
            let k = widx[j] as i64 - widx[i] as i64;
            if k == 0 {
                continue;
            }
            let (ri, rj) = (&rows[i], &rows[j]);
            let mut linked = false;
            'pairs: for (a, b) in [(0usize, 0usize), (0, 1), (1, 0), (1, 1)] {
                if ri[a].0 == rj[b].0 && ri[a].1 == rj[b].1 {
                    let (oa, ob) = (1 - a, 1 - b);
                    // A row is normalized (first coefficient +), so its signed sum is `ε · R` with
                    // `ε = ±1` fixed by the target. For a propagation link the two rows carry the same
                    // `ε` (the shared column has the same sign in both), hence `S_j - S_i = ε [k]T`:
                    // the lag must match up to sign.
                    let diff = c.add(signed[j][ob], c.neg(signed[i][oa]));
                    if mult.get(&diff).map(|m| m.unsigned_abs() == k.unsigned_abs()).unwrap_or(false) {
                        linked = true;
                        break 'pairs;
                    }
                }
            }
            if linked {
                let (x, y) = (find(&mut parent, i), find(&mut parent, j));
                if x != y {
                    parent[x] = y;
                }
            }
        }
    }
    let mut by_block: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in 0..n {
        by_block.entry(find(&mut parent, i)).or_default().push(i);
    }
    let seeds: Vec<Row> = by_block.values().map(|v| rows[v[0]].clone()).collect();
    let sg = graph_stats(&seeds, n_cols);
    let fg = graph_stats(rows, n_cols);
    BlockStats {
        blocks: by_block.len(),
        largest_block: by_block.values().map(Vec::len).max().unwrap_or(0),
        seed_giant: sg.giant,
        seed_components: sg.components,
        full_giant: fg.giant,
        full_components: fg.components,
        full_rank: rank_fp(rows, r),
    }
}

/// Step-orbit graph on the factor base: edges `{u, v}` with `P_v ∓ P_u = [±k]T`, `1 ≤ k ≤ max_lag`.
fn orbit_stats(c: &Curve, fb: &[Pt], mult: &HashMap<Pt, i64>, max_lag: usize, rows: &[Row]) -> (usize, usize, usize, usize, usize) {
    let n = fb.len();
    let mut parent: Vec<usize> = (0..n).collect();
    let mut edges = 0usize;
    for u in 0..n {
        for v in (u + 1)..n {
            let d = c.add(fb[v], c.neg(fb[u]));
            let s = c.add(fb[v], fb[u]);
            let kd = mult.get(&d).copied().unwrap_or(0);
            let ks = mult.get(&s).copied().unwrap_or(0);
            let in_range = |k: i64| k != 0 && k.unsigned_abs() <= max_lag as u64;
            if !in_range(kd) && !in_range(ks) {
                continue;
            }
            edges += 1;
            let (x, y) = (find(&mut parent, u), find(&mut parent, v));
            if x != y {
                parent[x] = y;
            }
        }
    }
    let mut size = vec![0usize; n];
    for u in 0..n {
        size[find(&mut parent, u)] += 1;
    }
    let comps = size.iter().filter(|&&s| s > 0).count();
    let giant = size.iter().copied().max().unwrap_or(0);
    // distinct orbit components among the rows' columns, and distinct component pairs among the rows
    let mut touched: HashSet<usize> = HashSet::new();
    let mut pairs: HashSet<(usize, usize)> = HashSet::new();
    for row in rows {
        let (a, b) = (find(&mut parent, row[0].0), find(&mut parent, row[1].0));
        touched.insert(a);
        touched.insert(b);
        pairs.insert((a.min(b), a.max(b)));
    }
    (edges, comps, giant, touched.len(), pairs.len())
}

fn mean_sd(v: &[f64]) -> (J, J) {
    if v.is_empty() {
        (J::Null, J::Null)
    } else {
        (J::N(mean(v)), J::N(sd(v)))
    }
}

/// Section B and C: blocks and running rank, per frozen cell and arm, over the primary reps.
fn blocks_and_rank(reps: usize) -> (Vec<J>, Vec<J>) {
    let mut out_blocks: Vec<J> = Vec::new();
    let mut out_rank: Vec<J> = Vec::new();
    let arms = [Arm::ApChain, Arm::ApReorder, Arm::ApShuffled, Arm::Iid];
    for cell in main_cells() {
        let (cv, g) = verified_curve(&cell);
        let fb = build_fb(&cv, cell.n_cols);
        let mut acc_blocks: BTreeMap<(&'static str, &'static str), Vec<f64>> = BTreeMap::new();
        let mut acc_rank: BTreeMap<(&'static str, &'static str), Vec<f64>> = BTreeMap::new();
        for rep in 0..reps {
            let seeds = seeds_for(&cell, rep, ROOT);
            let (mult, _step) = step_multiples(&cv, g, cv.r, &seeds, cell.window);
            // ap_reorder visits exactly the targets ap_chain probed, so it needs that probe count first
            let prefix = harvest(&cv, g, &fb, Arm::ApChain, cell.rows, cell.window, &seeds, None).probes;
            for arm in arms {
                let h = harvest(&cv, g, &fb, arm, cell.rows, cell.window, &seeds, Some(prefix));
                assert_eq!(h.rows.len(), cell.rows);
                // running rank in probe order (the brief's "rank increment per row", summarised at quarters)
                for (q, name) in [(0.25f64, "rank_q1"), (0.5, "rank_q2"), (0.75, "rank_q3"), (1.0, "rank_full")] {
                    let k = ((cell.rows as f64) * q).round() as usize;
                    acc_rank.entry((arm.name(), name)).or_default().push(rank_fp(&h.rows[..k], cv.r) as f64 / k as f64);
                }
                acc_rank.entry((arm.name(), "giant")).or_default().push(graph_stats(&h.rows, cell.n_cols).giant as f64);
                if !arm.is_ap() {
                    continue;
                }
                let bs = block_stats(&cv, &fb, &h.rows, &h.row_window_idx, &mult, cell.n_cols, cv.r);
                let e = arm.name();
                acc_blocks.entry((e, "probes")).or_default().push(h.probes as f64);
                acc_blocks.entry((e, "rows")).or_default().push(h.rows.len() as f64);
                acc_blocks.entry((e, "blocks")).or_default().push(bs.blocks as f64);
                acc_blocks.entry((e, "linked_fraction")).or_default().push(1.0 - bs.blocks as f64 / h.rows.len() as f64);
                acc_blocks.entry((e, "largest_block_rows")).or_default().push(bs.largest_block as f64);
                acc_blocks.entry((e, "seed_graph_giant")).or_default().push(bs.seed_giant as f64);
                acc_blocks.entry((e, "seed_graph_components")).or_default().push(bs.seed_components as f64);
                acc_blocks.entry((e, "full_giant")).or_default().push(bs.full_giant as f64);
                acc_blocks.entry((e, "full_components")).or_default().push(bs.full_components as f64);
                acc_blocks.entry((e, "rank")).or_default().push(bs.full_rank as f64);
                // the step-orbit graph is a property of (T, factor base, lag range); the lag range is the
                // arm's own probe count (all arms fill the same quota, so the ranges are comparable), and
                // the cluster-pair count then reads: how many orbit-cluster pairs the rows of this arm connect
                let lag_range = h.probes;
                let (oe, oc, og, touched, pairs) = orbit_stats(&cv, &fb, &mult, lag_range, &h.rows);
                acc_blocks.entry((e, "orbit_edges")).or_default().push(oe as f64);
                acc_blocks.entry((e, "orbit_degree_mean")).or_default().push(2.0 * oe as f64 / cell.n_cols as f64);
                acc_blocks.entry((e, "orbit_components")).or_default().push(oc as f64);
                acc_blocks.entry((e, "orbit_giant")).or_default().push(og as f64);
                acc_blocks.entry((e, "orbit_components_touched_by_rows")).or_default().push(touched as f64);
                acc_blocks.entry((e, "orbit_component_pairs_in_rows")).or_default().push(pairs as f64);
                if arm == Arm::ApChain {
                    // negative control: the same rows scored with a step they were not produced with
                    let wrong = Seeds { ap_params: seeds.ap_params ^ 0xdead_beef, ..seeds };
                    let (mw, _) = step_multiples(&cv, g, cv.r, &wrong, cell.window);
                    let bw = block_stats(&cv, &fb, &h.rows, &h.row_window_idx, &mw, cell.n_cols, cv.r);
                    acc_blocks.entry(("ap_chain_wrong_step", "blocks")).or_default().push(bw.blocks as f64);
                    acc_blocks
                        .entry(("ap_chain_wrong_step", "linked_fraction"))
                        .or_default()
                        .push(1.0 - bw.blocks as f64 / h.rows.len() as f64);
                }
            }
        }
        for ((arm, stat), v) in &acc_blocks {
            let (m, s) = mean_sd(v);
            out_blocks.push(J::obj(vec![
                ("p", J::U(cell.p)),
                ("n_cols", J::U(cell.n_cols as u64)),
                ("arm", J::s(arm)),
                ("stat", J::s(stat)),
                ("mean", m),
                ("sd", s),
                ("reps", J::U(v.len() as u64)),
            ]));
        }
        for ((arm, stat), v) in &acc_rank {
            let (m, s) = mean_sd(v);
            out_rank.push(J::obj(vec![
                ("p", J::U(cell.p)),
                ("n_cols", J::U(cell.n_cols as u64)),
                ("arm", J::s(arm)),
                ("stat", J::s(stat)),
                ("mean", m),
                ("sd", s),
                ("reps", J::U(v.len() as u64)),
            ]));
        }
    }
    (out_blocks, out_rank)
}

/// Section A: component geometry (span over size), the diagnostic written before the block structure
/// was understood; kept so the report's reasoning chain is reproducible.
fn component_geometry(reps: usize) -> Vec<J> {
    let mut out: Vec<J> = Vec::new();
    for cell in main_cells() {
        let (cv, g) = verified_curve(&cell);
        let fb = build_fb(&cv, cell.n_cols);
        for arm in [Arm::Iid, Arm::ApChain, Arm::ApReorder, Arm::ApShuffled, Arm::PlantedBlock] {
            let mut ratios: Vec<f64> = Vec::new();
            let mut big: Vec<f64> = Vec::new();
            let mut sizes: Vec<f64> = Vec::new();
            for rep in 0..reps {
                let seeds = seeds_for(&cell, rep, ROOT);
                let rows = if arm.is_curve_arm() {
                    let prefix = if arm == Arm::ApReorder {
                        Some(harvest(&cv, g, &fb, Arm::ApChain, cell.rows, cell.window, &seeds, None).probes)
                    } else {
                        None
                    };
                    harvest(&cv, g, &fb, arm, cell.rows, cell.window, &seeds, prefix).rows
                } else {
                    let name = "planted|planted_block";
                    let seed = crate::rng::child_seed(&format!("{}|p={}|rep={}", name, cell.p, rep), ROOT);
                    crate::harvest::planted_block(cell.rows, cell.n_cols, seed)
                };
                for (size, span) in component_spans(&rows, cell.n_cols) {
                    if size < 2 {
                        continue;
                    }
                    ratios.push(span as f64 / size as f64);
                    sizes.push(size as f64);
                    if size >= 5 {
                        big.push(span as f64 / size as f64);
                    }
                }
            }
            out.push(J::obj(vec![
                ("p", J::U(cell.p)),
                ("n_cols", J::U(cell.n_cols as u64)),
                ("arm", J::s(arm.name())),
                ("components_measured", J::U(ratios.len() as u64)),
                ("span_over_size_mean", J::N(mean(&ratios))),
                ("span_over_size_mean_size_ge_5", J::N(mean(&big))),
                ("component_size_mean", J::N(mean(&sizes))),
                ("spread_if_uniform", J::N(cell.n_cols as f64 / mean(&sizes).max(1.0))),
            ]));
        }
    }
    out
}

/// Section D: a small-base sweep at fixed p (the frozen density panel covers `n_cols >= 210` only).
/// The window is widened so the quota is reachable at tiny coverage; that choice is post hoc.
fn small_base(reps: usize) -> Vec<J> {
    let base = main_cells()[2];
    let mut out: Vec<J> = Vec::new();
    for n_cols in [40usize, 80, 140, 210] {
        let rows = n_cols * 5 / 4;
        let delta = 2.0 * n_cols as f64 * (n_cols as f64 - 1.0) / base.r as f64;
        let window = std::cmp::max(16 * rows, ((40.0 * rows as f64) / delta).ceil() as usize).min(base.r as usize - 2);
        let suffix: &'static str = n_cols.to_string().leak();
        let cell = Cell { n_cols, rows, window, delta, suffix, ..base };
        let (cv, g) = verified_curve(&cell);
        let fb = build_fb(&cv, cell.n_cols);
        let mut acc: BTreeMap<(&'static str, &'static str), Vec<f64>> = BTreeMap::new();
        let mut shortfalls = 0usize;
        for rep in 0..reps {
            let seeds = seeds_for(&cell, rep, ROOT);
            let (mult, _) = step_multiples(&cv, g, cv.r, &seeds, cell.window);
            for arm in [Arm::Iid, Arm::ApChain] {
                let h = harvest(&cv, g, &fb, arm, cell.rows, cell.window, &seeds, None);
                if h.shortfall {
                    shortfalls += 1;
                }
                let gs = graph_stats(&h.rows, cell.n_cols);
                let rk = rank_fp(&h.rows, cv.r);
                acc.entry((arm.name(), "probes")).or_default().push(h.probes as f64);
                acc.entry((arm.name(), "rows")).or_default().push(h.rows.len() as f64);
                acc.entry((arm.name(), "giant_frac")).or_default().push(gs.giant as f64 / n_cols as f64);
                acc.entry((arm.name(), "components")).or_default().push(gs.components as f64);
                acc.entry((arm.name(), "rank_over_rows")).or_default().push(rk as f64 / h.rows.len() as f64);
                if arm == Arm::ApChain {
                    let bs = block_stats(&cv, &fb, &h.rows, &h.row_window_idx, &mult, cell.n_cols, cv.r);
                    let (_, oc, og, _, pairs) = orbit_stats(&cv, &fb, &mult, h.probes, &h.rows);
                    acc.entry((arm.name(), "blocks")).or_default().push(bs.blocks as f64);
                    acc.entry((arm.name(), "largest_block_rows")).or_default().push(bs.largest_block as f64);
                    acc.entry((arm.name(), "orbit_components")).or_default().push(oc as f64);
                    acc.entry((arm.name(), "orbit_giant")).or_default().push(og as f64);
                    acc.entry((arm.name(), "orbit_component_pairs_in_rows")).or_default().push(pairs as f64);
                }
            }
        }
        for ((arm, stat), v) in &acc {
            let (m, s) = mean_sd(v);
            out.push(J::obj(vec![
                ("p", J::U(cell.p)),
                ("n_cols", J::U(n_cols as u64)),
                ("delta", J::N(delta)),
                ("window", J::U(window as u64)),
                ("arm", J::s(arm)),
                ("stat", J::s(stat)),
                ("mean", m),
                ("sd", s),
                ("reps", J::U(v.len() as u64)),
                ("shortfall_cells", J::U(shortfalls as u64)),
            ]));
        }
    }
    out
}

/// The whole post-hoc diagnostic, as one JSON document.
pub fn run_diag(reps: usize) -> J {
    let (blocks, rank) = blocks_and_rank(reps);
    J::obj(vec![
        ("schema", J::s("apctl.posthoc/v1")),
        (
            "status",
            J::s("POST HOC: chosen after the frozen panels were read; decides nothing; no frozen rule reads it [pcc:unverified]"),
        ),
        (
            "definitions",
            J::obj(vec![
                ("linked_rows", J::s("two rows of targets R_0+[j]T and R_0+[j']T are linked when they share one column with the same sign and their other signed terms differ by [(j'-j)]T (Lean: shift_support_edge); a linked row is implied by the row it links to")),
                ("blocks", J::s("connected components of the link graph on the rows, in any order; the number of blocks is the number of independent relations the harvest produced")),
                ("seed_graph", J::s("the signed graph of one representative row per block: the connectivity an iid harvest with as many independent rows would have")),
                ("orbit_graph", J::s("vertices = factor-base columns, edges {u,v} with P_v - P_u or P_v + P_u equal to [+/-k]T for 1 <= k <= lag range (probes for consecutive arms, the whole window for ap_shuffled); its components are the sets between which a decomposition propagates")),
                ("iid_chance", J::s("ap_chain_wrong_step: the ap_chain rows scored against a step they were not produced with; the chance level of the link test")),
                ("rank_q*", J::s("exact rank of the first quarter/half/three quarters of the rows in probe order, divided by that row count (the brief's running rank increment, summarised)")),
            ]),
        ),
        ("reps", J::U(reps as u64)),
        ("component_geometry", J::A(component_geometry(reps))),
        ("blocks", J::A(blocks)),
        ("running_rank", J::A(rank)),
        ("small_base", J::A(small_base(reps))),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::harvest::normalize;

    #[test]
    fn linked_rows_are_detected_and_unlinked_ignored() {
        let (b, r) = crate::ec::find_curve(16381);
        let cv = Curve::new(16381, 3, b, r);
        let g = crate::ec::generator(&cv);
        let _ = g;
        let fb = build_fb(&cv, 6);
        // choose T := P_1 - P_0 so that [1]T = P_1 - P_0 links columns 0 and 1
        let step = cv.add(fb[1], cv.neg(fb[0]));
        let mut mult: HashMap<Pt, i64> = HashMap::new();
        mult.insert(step, 1);
        mult.insert(cv.neg(step), -1);
        // row A at window 1: R = P_2 + P_0 ; row B at window 2: R' = R + T = P_2 + P_1  -> linked
        // row C at window 3: an unrelated decomposition P_3 + P_4 -> not linked
        let rows = vec![
            normalize(vec![(0, 1), (2, 1)]),
            normalize(vec![(1, 1), (2, 1)]),
            normalize(vec![(3, 1), (4, 1)]),
        ];
        let widx = vec![1usize, 2, 3];
        let bs = block_stats(&cv, &fb, &rows, &widx, &mult, 6, cv.r);
        assert_eq!(bs.blocks, 2, "rows A and B form one block; C is another");
        assert_eq!(bs.largest_block, 2);
        // with the window index of B changed to 5 (lag 4, not a multiple relation here), nothing links
        let widx2 = vec![1usize, 5, 6];
        let bs2 = block_stats(&cv, &fb, &rows, &widx2, &mult, 6, cv.r);
        assert_eq!(bs2.blocks, 3);
        // orientation: the row for -R' = -(P_2 + P_1) is normalized to [(1,+),(2,-)]... it shares column 2
        // with row A but with the opposite sign, so it is NOT a propagation link of row A
        let rows3 = vec![normalize(vec![(0, 1), (2, 1)]), normalize(vec![(1, 1), (2, -1)])];
        let bs3 = block_stats(&cv, &fb, &rows3, &[1usize, 2], &mult, 6, cv.r);
        assert_eq!(bs3.blocks, 2);
        // while the rows for -R and -R' (both flipped) share column 2 with the same sign and link
        // (normalization maps both flipped rows back to A and B, so the flipped case is the first one)
        // orientation with a real flip: row for -R' where R' = P_1 + P_2 is [(1,-1),(2,-1)] -> normalized
        // to [(1,+),(2,+)] = B; a genuine mixed-orientation pair is A with the row of R'' = P_1 - P_2
        let bs4 = block_stats(&cv, &fb, &rows, &[3usize, 2, 1], &mult, 6, cv.r);
        assert_eq!(bs4.blocks, 2, "order-free: the lag sign flips with the order; C stays alone");
    }
}
