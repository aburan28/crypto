//! Direct PDP relation-finding experiments: factor-base box selection and a
//! precomputed batch decomposition table. No external asymptotic papers are
//! used. Toy prime fields only; exact arithmetic and verification.

use prime_pdp_relation_speedup::*;
use std::fmt::Write as _;

fn opt_u64(v: Option<u64>) -> String {
    v.map(|x| x.to_string()).unwrap_or_else(|| "null".into())
}

#[derive(Clone, Copy, Debug)]
enum Model {
    Base,
    Dilate(u64),
    Shift(u64),
}

/// First-hit shifted-box search. A box crossing p is evaluated as the two
/// disjoint canonical intervals [shift,p) and [0,(shift+b0)%p), never as raw
/// noncanonical abscissae.
fn find_shift(curve: &Curve, r: Pt, m: usize, b0: u64, shift: u64) -> (bool, Stats) {
    let p = curve.p;
    let end = shift + b0;
    let e = Engine::with_b(*curve, end.min(p));
    if end <= p {
        let spec = BoxSpec {
            lo: shift,
            hi: end,
            sign: None,
        };
        let (ans, st) = e.find_first_boxes(r, m, &vec![spec; m]);
        return (ans.is_some(), st);
    }
    // Wrapped box: search every assignment of the two canonical intervals to
    // the coordinates, including mixed assignments.
    let intervals = vec![
        vec![
            BoxSpec {
                lo: shift,
                hi: p,
                sign: None,
            },
            BoxSpec {
                lo: 0,
                hi: end % p,
                sign: None,
            },
        ];
        m
    ];
    let (ans, st) = e.find_first_union(r, m, &intervals);
    (ans.is_some(), st)
}

fn eval_model_full(
    curve: &Curve,
    m: usize,
    b0: u64,
    model: Model,
    targets: &[Pt],
) -> (u64, u64, Stats) {
    let mut cov = 0u64;
    let mut relations = 0u64;
    let mut all = Stats::default();
    for &r in targets {
        let (found, st) = match model {
            Model::Base => {
                let e = Engine::with_b(*curve, b0);
                let (ans, st) = e.find_first_general(r, m, &[]);
                (ans.is_some(), st)
            }
            Model::Dilate(u) => {
                let cu = dilated_curve(curve, u);
                let ru = dilate_point(curve, u, r);
                let e = Engine::with_b(cu, b0);
                let (ans, st) = e.find_first_general(ru, m, &[]);
                (ans.is_some(), st)
            }
            Model::Shift(shift) => find_shift(curve, r, m, b0, shift),
        };
        all.add(&st);
        if found {
            cov += 1;
            relations += 1; // one first-hit relation per found target
        }
    }
    (cov, relations, all)
}

fn eval_model(curve: &Curve, m: usize, b0: u64, model: Model, targets: &[Pt]) -> (u64, Stats) {
    let (cov, _, st) = eval_model_full(curve, m, b0, model, targets);
    (cov, st)
}

fn min_b(curve: &Curve, r: Pt, m: usize, bs: &[u64]) -> (Option<u64>, Stats) {
    let mut total = Stats::default();
    for &b in bs {
        let e = Engine::with_b(*curve, b);
        let (ans, st) = e.find_first_general(r, m, &[]);
        total.add(&st);
        if ans.is_some() {
            return (Some(b), total);
        }
    }
    (None, total)
}

fn min_b_shift(curve: &Curve, r: Pt, m: usize, shift: u64, bs: &[u64]) -> (Option<u64>, Stats) {
    let mut total = Stats::default();
    for &b in bs {
        let (found, st) = find_shift(curve, r, m, b, shift);
        total.add(&st);
        if found {
            return (Some(b), total);
        }
    }
    (None, total)
}

fn main() {
    let mut report = String::new();
    let mut hard_ok = true;
    let curves = [(101, 3, 7), (251, 1, 9), (1019, 5, 11)];
    let mut selection_json = Vec::new();

    for (p, a, b) in curves {
        let c = Curve::new(p, a, b);
        let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
        for m in [2usize, 3] {
            let reference_b = Engine::new(c, m).b;
            let mut bs: Vec<u64> = vec![2, 4, 8, 16, 32, 64]
                .into_iter()
                .filter(|&x| x <= 2 * reference_b)
                .collect();
            bs.push(2 * reference_b);
            bs.sort_unstable();
            bs.dedup();
            for &r in pts.iter().take(4) {
                let (base, base_st) = min_b(&c, r, m, &bs);
                // Isomorphic dilations; the best box is selected by exact
                // decomposition counts, not by a heuristic score.
                let mut best_dilation: Option<(u64, u64)> = None; // (u, B)
                let mut dilation_st = Stats::default();
                for u in 1..=16u64 {
                    let cu = dilated_curve(&c, u);
                    let ru = dilate_point(&c, u, r);
                    let (bu, st) = min_b(&cu, ru, m, &bs);
                    dilation_st.add(&st);
                    if let Some(bu) = bu {
                        if best_dilation.map_or(true, |(_, old)| bu < old) {
                            best_dilation = Some((u, bu));
                        }
                    }
                }
                // Shifted boxes on the same curve.
                let step = std::cmp::max(1, p / 16);
                let mut best_shift: Option<(u64, u64)> = None; // (shift, B)
                let mut shift_st = Stats::default();
                let mut shift = 0u64;
                while shift < p {
                    let (bu, st) = min_b_shift(&c, r, m, shift, &bs);
                    shift_st.add(&st);
                    if let Some(bu) = bu {
                        if best_shift.map_or(true, |(_, old)| bu < old) {
                            best_shift = Some((shift, bu));
                        }
                    }
                    shift = shift.saturating_add(step);
                }
                // Transport control: a decomposition found on the best
                // dilated model maps back to the original target exactly.
                let mut transport_ok = true;
                if let Some((u, bu)) = best_dilation {
                    let cu = dilated_curve(&c, u);
                    let ru = dilate_point(&c, u, r);
                    let eu = Engine::with_b(cu, bu);
                    let (ans, _) = eu.lexleast(ru, m, "semaev");
                    if let Some((_s, pts_u)) = ans {
                        let inv_u = modinv(u, p).unwrap();
                        let inv2 = m_mul(inv_u, inv_u, p);
                        let inv3 = m_mul(inv2, inv_u, p);
                        let mut sum = None;
                        for pu in pts_u {
                            let back = Pt {
                                x: m_mul(inv2, pu.x, p),
                                y: m_mul(inv3, pu.y, p),
                            };
                            sum = c.add(sum, Some(back));
                        }
                        transport_ok = sum == Some(r);
                    } else {
                        transport_ok = false;
                    }
                }
                hard_ok &= transport_ok;
                let _ = writeln!(
                    report,
                    "select p={} m={} R=({},{}) base={} dilation={} shift={} transport={}",
                    p,
                    m,
                    r.x,
                    r.y,
                    opt_u64(base),
                    best_dilation
                        .map(|(u, b)| format!("u{}:B{}", u, b))
                        .unwrap_or_else(|| "none".into()),
                    best_shift
                        .map(|(s, b)| format!("s{}:B{}", s, b))
                        .unwrap_or_else(|| "none".into()),
                    transport_ok
                );
                let _ = writeln!(
                    report,
                    "  selection cost (group adds / root computations): base {}/{} dilation {}/{} shift {}/{}",
                    base_st.group_adds,
                    base_st.quadratic_solves,
                    dilation_st.group_adds,
                    dilation_st.quadratic_solves,
                    shift_st.group_adds,
                    shift_st.quadratic_solves
                );
                selection_json.push(format!(
                    "{{\"p\":{},\"m\":{},\"R\":[{},{}],\"base_min_B\":{},\"dilation_min_B\":{},\"dilation_u\":{},\"shift_min_B\":{},\"shift\":{},\"transport_ok\":{},\"base_group_adds\":{},\"dilation_group_adds\":{},\"shift_group_adds\":{},\"base_quadratic_solves\":{},\"dilation_quadratic_solves\":{},\"shift_quadratic_solves\":{}}}",
                    p,
                    m,
                    r.x,
                    r.y,
                    opt_u64(base),
                    opt_u64(best_dilation.map(|x| x.1)),
                    opt_u64(best_dilation.map(|x| x.0)),
                    opt_u64(best_shift.map(|x| x.1)),
                    opt_u64(best_shift.map(|x| x.0)),
                    transport_ok,
                    base_st.group_adds,
                    dilation_st.group_adds,
                    shift_st.group_adds,
                    base_st.quadratic_solves,
                    dilation_st.quadratic_solves,
                    shift_st.quadratic_solves
                ));
            }
        }
    }

    // Shared-model coverage: choose one dilation or shift for a whole target
    // panel at the reference B, and charge the evaluation of every candidate
    // model. This measures whether box selection can pay for itself when
    // relation finding is batched.
    let mut coverage_json = Vec::new();
    for (p, a, b) in curves {
        let c = Curve::new(p, a, b);
        let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
        for m in [2usize, 3] {
            let b0 = Engine::new(c, m).b;
            let targets: Vec<Pt> = pts.iter().take(8).copied().collect();
            let mut base_cov = 0u64;
            let mut base_st = Stats::default();
            for &r in &targets {
                let e = Engine::with_b(c, b0);
                let (ans, st) = e.find_first_general(r, m, &[]);
                base_st.add(&st);
                if ans.is_some() {
                    base_cov += 1;
                }
            }
            let mut best_d: Option<(u64, u64, Stats)> = None; // u, coverage, stats
            let mut all_d = Stats::default();
            for u in 1..=16u64 {
                let cu = dilated_curve(&c, u);
                let mut cov = 0u64;
                let mut st_all = Stats::default();
                for &r in &targets {
                    let ru = dilate_point(&c, u, r);
                    let e = Engine::with_b(cu, b0);
                    let (ans, st) = e.find_first_general(ru, m, &[]);
                    st_all.add(&st);
                    if ans.is_some() {
                        cov += 1;
                    }
                }
                all_d.add(&st_all);
                if best_d.as_ref().map_or(true, |(_, old, _)| cov > *old) {
                    best_d = Some((u, cov, st_all));
                }
            }
            let mut best_s: Option<(u64, u64, Stats)> = None; // shift, coverage, stats
            let mut all_s = Stats::default();
            let step = std::cmp::max(1, p / 16);
            let mut shift = 0u64;
            while shift < p {
                let mut cov = 0u64;
                let mut st_all = Stats::default();
                for &r in &targets {
                    let (found, st) = find_shift(&c, r, m, b0, shift);
                    st_all.add(&st);
                    if found {
                        cov += 1;
                    }
                }
                all_s.add(&st_all);
                if best_s.as_ref().map_or(true, |(_, old, _)| cov > *old) {
                    best_s = Some((shift, cov, st_all));
                }
                shift = shift.saturating_add(step);
            }
            let (du, dc, dst) = best_d.unwrap();
            let (ss, sc, sst) = best_s.unwrap();
            let _ = writeln!(
                report,
                "coverage p={} m={} B={}: base {}/8 | best dilation u={} {}/8 (adds {}) | best shift s={} {}/8 (adds {}) | all-model adds dilation={} shift={}",
                p, m, b0, base_cov, du, dc, dst.group_adds, ss, sc, sst.group_adds,
                all_d.group_adds, all_s.group_adds
            );
            coverage_json.push(format!(
                "{{\"p\":{},\"m\":{},\"B\":{},\"base_coverage\":{},\"best_dilation_u\":{},\"best_dilation_coverage\":{},\"best_dilation_group_adds\":{},\"best_shift\":{},\"best_shift_coverage\":{},\"best_shift_group_adds\":{},\"all_dilation_group_adds\":{},\"all_shift_group_adds\":{}}}",
                p, m, b0, base_cov, du, dc, dst.group_adds, ss, sc, sst.group_adds,
                all_d.group_adds, all_s.group_adds
            ));
        }
    }

    // Held-out model selection: choose on the first two targets, evaluate on
    // the remaining six, and charge the complete pilot search.
    let mut holdout_json = Vec::new();
    for (p, a, b) in curves {
        let c = Curve::new(p, a, b);
        let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
        for m in [2usize, 3] {
            let b0 = Engine::new(c, m).b;
            let targets: Vec<Pt> = pts.iter().take(8).copied().collect();
            let pilot = &targets[..2];
            let holdout = &targets[2..];
            let mut models = vec![Model::Base];
            models.extend((1..=16u64).map(Model::Dilate));
            let step = std::cmp::max(1, p / 16);
            let mut shift = 0u64;
            while shift < p {
                models.push(Model::Shift(shift));
                shift = shift.saturating_add(step);
            }
            let mut pilot_total = Stats::default();
            let mut best = Model::Base;
            let mut best_cov = 0u64;
            let mut best_adds = u64::MAX;
            for model in models {
                let (cov, st) = eval_model(&c, m, b0, model, pilot);
                pilot_total.add(&st);
                if cov > best_cov || (cov == best_cov && st.group_adds < best_adds) {
                    best = model;
                    best_cov = cov;
                    best_adds = st.group_adds;
                }
            }
            let (hold_cov, hold_st) = eval_model(&c, m, b0, best, holdout);
            let (base_hold_cov, _base_hold_st) = eval_model(&c, m, b0, Model::Base, holdout);
            let (_, base_all_st) = eval_model(&c, m, b0, Model::Base, &targets);
            let mut charged = pilot_total.clone();
            charged.add(&hold_st);
            let _ = writeln!(
                report,
                "holdout p={} m={}: chosen={:?} pilot coverage={}/2 holdout={}/{} base holdout={}/{} | charged selection+holdout adds={} vs base-all adds={}",
                p, m, best, best_cov, hold_cov, holdout.len(), base_hold_cov, holdout.len(),
                charged.group_adds, base_all_st.group_adds
            );
            holdout_json.push(format!(
                "{{\"p\":{},\"m\":{},\"chosen\":\"{:?}\",\"pilot_coverage\":{},\"holdout_coverage\":{},\"base_holdout_coverage\":{},\"charged_group_adds\":{},\"base_all_group_adds\":{}}}",
                p, m, best, best_cov, hold_cov, base_hold_cov, charged.group_adds, base_all_st.group_adds
            ));
        }
    }

    // Cheap coordinate-only predictors: no oracle calls during selection.
    // Per-target: dilate to minimize the presented target's x, or center a
    // shifted box on the target x. Shared: choose the dilation minimizing the
    // pilot's total presented x, then evaluate on held-out targets.
    let mut predictor_json = Vec::new();
    for (p, a, b) in curves {
        let c = Curve::new(p, a, b);
        let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
        for m in [2usize, 3] {
            let b0 = Engine::new(c, m).b;
            let targets: Vec<Pt> = pts.iter().take(8).copied().collect();
            let holdout = &targets[2..];
            let mut per_cov = 0u64;
            let mut per_st = Stats::default();
            for &r in holdout {
                // coordinate-only dilation predictor
                let mut best_u = 1u64;
                let mut best_x = u64::MAX;
                for u in 1..=16u64 {
                    let x = dilate_point(&c, u, r).x;
                    if x < best_x {
                        best_x = x;
                        best_u = u;
                    }
                }
                let (cov, st) = eval_model(&c, m, b0, Model::Dilate(best_u), &[r]);
                per_st.add(&st);
                per_cov += cov;
            }
            let mut center_cov = 0u64;
            let mut center_st = Stats::default();
            for &r in holdout {
                let shift = (r.x + p - b0 / 2) % p;
                let (cov, st) = eval_model(&c, m, b0, Model::Shift(shift), &[r]);
                center_st.add(&st);
                center_cov += cov;
            }
            // Shared cheap predictor on the two pilot targets.
            let pilot = &targets[..2];
            let mut shared_u = 1u64;
            let mut shared_score = u128::MAX;
            for u in 1..=16u64 {
                let score: u128 = pilot
                    .iter()
                    .map(|&r| dilate_point(&c, u, r).x as u128)
                    .sum();
                if score < shared_score {
                    shared_score = score;
                    shared_u = u;
                }
            }
            let (shared_cov, shared_st) = eval_model(&c, m, b0, Model::Dilate(shared_u), holdout);
            let (base_cov, base_st) = eval_model(&c, m, b0, Model::Base, holdout);
            let _ = writeln!(
                report,
                "predictor p={} m={}: per-target min-x dilation {}/{} (adds {}) | centered shift {}/{} (adds {}) | shared min-x u={} {}/{} (adds {}) | base {}/{} (adds {})",
                p, m, per_cov, holdout.len(), per_st.group_adds,
                center_cov, holdout.len(), center_st.group_adds,
                shared_u, shared_cov, holdout.len(), shared_st.group_adds,
                base_cov, holdout.len(), base_st.group_adds
            );
            predictor_json.push(format!(
                "{{\"p\":{},\"m\":{},\"per_target_minx_coverage\":{},\"per_target_minx_group_adds\":{},\"centered_shift_coverage\":{},\"centered_shift_group_adds\":{},\"shared_minx_u\":{},\"shared_minx_coverage\":{},\"shared_minx_group_adds\":{},\"base_coverage\":{},\"base_group_adds\":{}}}",
                p, m, per_cov, per_st.group_adds, center_cov, center_st.group_adds,
                shared_u, shared_cov, shared_st.group_adds, base_cov, base_st.group_adds
            ));
        }
    }

    // Cost/yield tradeoff for centered boxes: coverage alone is not a win, so
    // report group additions per found decomposition over a wider panel.
    let mut tradeoff_json = Vec::new();
    for (p, a, b) in [(101, 3, 7), (251, 1, 9), (1019, 5, 11), (4093, 7, 3)] {
        let c = Curve::new(p, a, b);
        let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
        for m in [2usize, 3] {
            let bref = Engine::new(c, m).b;
            for b0 in [std::cmp::max(2, bref / 2), bref, 2 * bref] {
                let targets: Vec<Pt> = pts.iter().take(16).copied().collect();
                let (base_cov, base_rel, base_st) =
                    eval_model_full(&c, m, b0, Model::Base, &targets);
                let mut center_cov = 0u64;
                let mut center_rel = 0u64;
                let mut center_st = Stats::default();
                for &r in &targets {
                    let shift = (r.x + p - b0 / 2) % p;
                    let (cov, rel, st) = eval_model_full(&c, m, b0, Model::Shift(shift), &[r]);
                    center_st.add(&st);
                    center_cov += cov;
                    center_rel += rel;
                }
                let base_cost = if base_cov > 0 {
                    Some(base_st.group_adds as f64 / base_cov as f64)
                } else {
                    None
                };
                let center_cost = if center_cov > 0 {
                    Some(center_st.group_adds as f64 / center_cov as f64)
                } else {
                    None
                };
                let base_rel_cost = if base_rel > 0 {
                    Some(base_st.group_adds as f64 / base_rel as f64)
                } else {
                    None
                };
                let center_rel_cost = if center_rel > 0 {
                    Some(center_st.group_adds as f64 / center_rel as f64)
                } else {
                    None
                };
                let _ = writeln!(
                    report,
                    "tradeoff p={} m={} B={}: base {}/{} adds={} cost/found={} | centered {}/{} adds={} cost/found={}",
                    p, m, b0, base_cov, targets.len(), base_st.group_adds,
                    base_cost.map(|v| format!("{:.2}", v)).unwrap_or_else(|| "null".into()),
                    center_cov, targets.len(), center_st.group_adds,
                    center_cost.map(|v| format!("{:.2}", v)).unwrap_or_else(|| "null".into())
                );
                let _ = writeln!(
                    report,
                    "  relations: base={} cost/relation={} | centered={} cost/relation={}",
                    base_rel,
                    base_rel_cost
                        .map(|v| format!("{:.2}", v))
                        .unwrap_or_else(|| "null".into()),
                    center_rel,
                    center_rel_cost
                        .map(|v| format!("{:.2}", v))
                        .unwrap_or_else(|| "null".into())
                );
                tradeoff_json.push(format!(
                    "{{\"p\":{},\"m\":{},\"B\":{},\"base_coverage\":{},\"base_group_adds\":{},\"base_cost_per_found\":{},\"centered_coverage\":{},\"centered_group_adds\":{},\"centered_cost_per_found\":{},\"base_relations\":{},\"centered_relations\":{},\"base_cost_per_relation\":{},\"centered_cost_per_relation\":{}}}",
                    p, m, b0, base_cov, base_st.group_adds,
                    base_cost.map(|v| v.to_string()).unwrap_or_else(|| "null".into()),
                    center_cov, center_st.group_adds,
                    center_cost.map(|v| v.to_string()).unwrap_or_else(|| "null".into()),
                    base_rel,
                    center_rel,
                    base_rel_cost.map(|v| v.to_string()).unwrap_or_else(|| "null".into()),
                    center_rel_cost.map(|v| v.to_string()).unwrap_or_else(|| "null".into())
                ));
            }
        }
    }

    // Batch decomposition table: one setup, then exact lookups.
    let mut batch_json = Vec::new();
    for (p, a, b) in curves {
        let c = Curve::new(p, a, b);
        let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
        for m in [2usize, 3] {
            let e = Engine::new(c, m);
            let table = build_decomposition_table(&e, m);
            let table_dp = build_decomposition_table_dp(&e, m);
            let same_keys = table.map.len() == table_dp.map.len()
                && table.map.keys().all(|k| table_dp.map.contains_key(k));
            let mut dp_witness_ok = true;
            for (r, tuple) in &table_dp.map {
                let mut sum = None;
                for &pnt in tuple {
                    sum = c.add(sum, Some(pnt));
                }
                dp_witness_ok &= sum == Some(*r);
            }
            let mut found = 0u64;
            let mut lookup_ok = true;
            let mut lookup_adds = 0u64;
            let mut same_found = true;
            let mut oracle_adds = 0u64;
            let mut oracle_quads = 0u64;
            let mut oracle_relations = 0u64;
            for &r in pts.iter().take(8) {
                if let Some(tuple) = table.map.get(&r) {
                    found += 1;
                    let mut sum = None;
                    for &p in tuple {
                        sum = c.add(sum, Some(p));
                        lookup_adds += 1;
                    }
                    lookup_ok &= sum == Some(r);
                }
                let fresh = Engine::new(c, m);
                let (ans, st) = fresh.find_first_general(r, m, &[]);
                oracle_adds += st.group_adds;
                oracle_quads += st.quadratic_solves;
                oracle_relations += ans.is_some() as u64;
                same_found &= ans.is_some() == table.map.contains_key(&r);
            }
            hard_ok &= lookup_ok && same_keys && dp_witness_ok && same_found;
            let _ = writeln!(
                report,
                "batch p={} m={}: table entries={} build adds={} tuples={} | 8 targets found={} lookup_ok={} | per-target oracle adds={} quads={}",
                p, m, table.map.len(), table.stats.group_adds, table.stats.tuples_enumerated,
                found, lookup_ok, oracle_adds, oracle_quads
            );
            let _ = writeln!(
                report,
                "  DP table: entries={} adds={} transitions={} same_keys={} witness_ok={}",
                table_dp.map.len(),
                table_dp.stats.group_adds,
                table_dp.stats.dp_transitions,
                same_keys,
                dp_witness_ok
            );
            let matched_table_adds = table_dp.stats.group_adds + lookup_adds;
            let matched_ratio = if matched_table_adds > 0 {
                Some(oracle_adds as f64 / matched_table_adds as f64)
            } else {
                None
            };
            let table_cost = if table.map.is_empty() {
                None
            } else {
                Some(table.stats.group_adds as f64 / table.map.len() as f64)
            };
            let oracle_cost = if oracle_relations == 0 {
                None
            } else {
                Some(oracle_adds as f64 / oracle_relations as f64)
            };
            let _ = writeln!(
                report,
                "  per-relation: table setup/entry={} | oracle adds/relation={} (relations={})",
                table_cost
                    .map(|v| format!("{:.2}", v))
                    .unwrap_or_else(|| "null".into()),
                oracle_cost
                    .map(|v| format!("{:.2}", v))
                    .unwrap_or_else(|| "null".into()),
                oracle_relations
            );
            let _ = writeln!(
                report,
                "  matched batch (8 targets, one relation per found target): direct adds={} table DP+lookup adds={} ratio={} found-set-equal={}",
                oracle_adds, matched_table_adds,
                matched_ratio.map(|v| format!("{:.3}", v)).unwrap_or_else(|| "null".into()),
                same_found
            );
            batch_json.push(format!(
                "{{\"p\":{},\"m\":{},\"table_entries\":{},\"build_group_adds\":{},\"tuples_enumerated\":{},\"targets\":8,\"found\":{},\"lookup_ok\":{},\"oracle_group_adds\":{},\"oracle_quadratic_solves\":{},\"oracle_relations\":{},\"table_cost_per_entry\":{},\"oracle_cost_per_relation\":{},\"dp_table_entries\":{},\"dp_table_group_adds\":{},\"dp_table_transitions\":{},\"dp_same_keys\":{},\"dp_witness_ok\":{},\"matched_table_group_adds\":{},\"matched_direct_group_adds\":{},\"matched_ratio\":{},\"matched_found_set_equal\":{}}}",
                p, m, table.map.len(), table.stats.group_adds, table.stats.tuples_enumerated,
                found, lookup_ok, oracle_adds, oracle_quads, oracle_relations,
                table_cost.map(|v| v.to_string()).unwrap_or_else(|| "null".into()),
                oracle_cost.map(|v| v.to_string()).unwrap_or_else(|| "null".into()),
                table_dp.map.len(),
                table_dp.stats.group_adds,
                table_dp.stats.dp_transitions,
                same_keys,
                dp_witness_ok,
                matched_table_adds,
                oracle_adds,
                matched_ratio.map(|v| v.to_string()).unwrap_or_else(|| "null".into()),
                same_found
            ));
        }
    }

    // Matched batch scaling: identical target prefixes, one first-hit relation
    // per found target, DP setup plus counted lookup verification.
    let mut scaling_json = Vec::new();
    for (p, a, b) in curves {
        let c = Curve::new(p, a, b);
        let pts: Vec<Pt> = (0..p).flat_map(|x| c.points_with_x(x)).collect();
        for m in [2usize, 3] {
            let e = Engine::new(c, m);
            let table = build_decomposition_table_dp(&e, m);
            let mut direct_prefix = 0u64;
            let mut lookup_prefix = 0u64;
            let mut found_equal = true;
            for (i, &r) in pts.iter().take(64).enumerate() {
                let fresh = Engine::new(c, m);
                let (ans, st) = fresh.find_first_general(r, m, &[]);
                direct_prefix += st.group_adds;
                if let Some(tuple) = table.map.get(&r) {
                    lookup_prefix += tuple.len() as u64;
                }
                found_equal &= ans.is_some() == table.map.contains_key(&r);
                let n = i + 1;
                if [1usize, 2, 4, 8, 16, 32, 64].contains(&n) {
                    let table_total = table.stats.group_adds + lookup_prefix;
                    let ratio = if table_total > 0 {
                        Some(direct_prefix as f64 / table_total as f64)
                    } else {
                        None
                    };
                    let _ = writeln!(
                        report,
                        "batch-scale p={} m={} N={}: direct={} table={} direct/table={} found-equal={}",
                        p, m, n, direct_prefix, table_total,
                        ratio.map(|v| format!("{:.3}", v)).unwrap_or_else(|| "null".into()),
                        found_equal
                    );
                    scaling_json.push(format!(
                        "{{\"p\":{},\"m\":{},\"N\":{},\"direct_group_adds\":{},\"table_group_adds\":{},\"direct_over_table\":{},\"found_set_equal\":{}}}",
                        p, m, n, direct_prefix, table_total,
                        ratio.map(|v| v.to_string()).unwrap_or_else(|| "null".into()),
                        found_equal
                    ));
                }
            }
            hard_ok &= found_equal;
        }
    }

    // Batch-table rank control: the stored decompositions must be usable as
    // relations, not merely cheap lookups. Targets are assigned their exact
    // logarithms by an independent direct table solely to form the relation
    // rows; rank is computed over the prime subgroup order.
    let mut rank_json = Vec::new();
    for (p, a, b) in curves {
        let c = Curve::new(p, a, b);
        let Some((n, g)) = prime_subgroup(&c) else {
            continue;
        };
        for m in [2usize, 3] {
            let e = Engine::new(c, m);
            let table = build_decomposition_table_dp(&e, m);
            let mut f = Vec::new();
            for x in 0..e.b {
                f.extend(e.by_x[x as usize].clone());
            }
            let cols = f.len();
            let mut rows: Vec<Vec<U>> = Vec::new();
            let mut rank = 0;
            let mut used = 0usize;
            let mut entries: Vec<_> = table.map.iter().collect();
            entries.sort_by_key(|(r, _)| (r.x, r.y));
            for (r, tuple) in entries {
                let Some(t) = dlog_direct_table(&c, g, *r, n) else {
                    continue;
                };
                let mut row = vec![0u64; cols + 1];
                for pnt in tuple {
                    let idx = f.iter().position(|&q| q == *pnt).unwrap();
                    row[idx] = m_add(row[idx], 1, n);
                }
                row[cols] = t;
                rows.push(row);
                used += 1;
                rank = echelon(&mut rows, cols, n);
                if rank == cols {
                    break;
                }
            }
            let _ = writeln!(
                report,
                "rank p={} n={} m={}: table rows used={} rank={}/{} (full={})",
                p,
                n,
                m,
                used,
                rank,
                cols,
                rank == cols
            );
            rank_json.push(format!(
                "{{\"p\":{},\"a\":{},\"b\":{},\"n\":{},\"m\":{},\"rows_used\":{},\"rank\":{},\"columns\":{},\"full_rank\":{}}}",
                p, a, b, n, m, used, rank, cols, rank == cols
            ));
        }
    }

    println!("{}", report);
    println!("HARD CHECKS: {}", if hard_ok { "PASS" } else { "FAIL" });
    let json = format!(
        "{{\n  \"schema\": \"prime-pdp-relation-speedup/v1\",\n  \"tier\": \"toy\",\n  \"hard_ok\": {},\n  \"selection_panel\": [{}],\n  \"coverage_panel\": [{}],\n  \"holdout_panel\": [{}],\n  \"predictor_panel\": [{}],\n  \"tradeoff_panel\": [{}],\n  \"batch_panel\": [{}],\n  \"batch_scaling_panel\": [{}],\n  \"rank_panel\": [{}],\n  \"notes\": [\"direct PDP box-selection and batch-table measurements; no external asymptotic papers; no speed or asymptotic claim\"]\n}}\n",
        hard_ok,
        selection_json.join(",\n    "),
        coverage_json.join(",\n    "),
        holdout_json.join(",\n    "),
        predictor_json.join(",\n    "),
        tradeoff_json.join(",\n    "),
        batch_json.join(",\n    "),
        scaling_json.join(",\n    "),
        rank_json.join(",\n    ")
    );
    std::fs::create_dir_all("runs").expect("runs dir");
    std::fs::write("runs/raw-result.json", &json).expect("write raw result");
    std::fs::write("runs/run-output-20261211.txt", &report).expect("write report");
    println!("wrote runs/raw-result.json ({} bytes)", json.len());
    if !hard_ok {
        std::process::exit(1);
    }
}
