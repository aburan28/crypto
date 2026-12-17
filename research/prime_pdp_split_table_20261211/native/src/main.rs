use prime_pdp_split_table::*;
use std::fmt::Write as _;

/// Deterministic target generation for matched workloads: a fixed-seed LCG
/// over field elements, taking the first point of each x. Same targets for
/// every arm of a comparison.
fn lcg_targets(c: &Curve, n: usize, seed: u64) -> Vec<Pt> {
    let mut x = seed;
    let mut out = Vec::new();
    while out.len() < n {
        x = x
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let xx = x % c.p;
        let pts = c.points_with_x(xx);
        if !pts.is_empty() {
            out.push(pts[0]);
        }
    }
    out
}

fn group_points(c: &Curve) -> Vec<Pt> {
    let mut pts = Vec::new();
    for x in 0..c.p {
        pts.extend(c.points_with_x(x));
    }
    pts
}

fn main() {
    let mut report = String::new();
    let mut hard_ok = true;
    let mut construction_json = Vec::new();
    let mut overlap_json = Vec::new();
    let mut workload_json = Vec::new();
    let mut rank_json = Vec::new();

    // ---- fixtures ---------------------------------------------------------
    // Small batch curves carried over from the prior study, plus a larger
    // prime-order fixture where the split halves do not saturate |G|:
    // b^2 < n with b^3 > n, so the DP builder saturates by level 3 while the
    // split halves stay at ~b^2 states.
    let small = [
        (101u64, 3i64, 7i64, 11u64),
        (251, 1, 9, 16),
        (1019, 5, 11, 20),
    ];
    let big = prime_order_curve(4093).expect("prime-order fixture at p=4093");
    let (big_curve, big_n, big_g) = big;
    let big_b = 30u64;
    let _ = big_g;
    assert!(big_b * big_b < big_n, "big fixture must have b^2 < |G|");

    // ---- panel 1: construction state counts -------------------------------
    for &(p, a, b, b0) in &small {
        let c = Curve::new(p, a, b);
        let e = Engine::with_b(c, b0);
        let m = 4;
        let n_all = c.order_by_enumeration();
        let dp = build_decomposition_table_dp(&e, m);
        let split = build_split_table(&e, m);
        let box_pts: usize = (0..e.b).map(|x| e.by_x[x as usize].len()).sum();
        let _ = writeln!(
            report,
            "construction p={} b={} m={}: |G|={} box={} | DP states={} adds={} | split {}+{}={} adds={} | split<dp={}",
            p,
            b0,
            m,
            n_all,
            box_pts,
            dp.map.len(),
            dp.stats.group_adds,
            split.left_states(),
            split.right_states(),
            split.left_states() + split.right_states(),
            split.stats.group_adds,
            split.stats.group_adds < dp.stats.group_adds
        );
        construction_json.push(format!(
            "{{\"p\":{},\"a\":{},\"b\":{},\"box\":{},\"m\":{},\"group_order\":{},\"dp_states\":{},\"dp_adds\":{},\"split_left\":{},\"split_right\":{},\"split_adds\":{},\"b_squared_ge_group_order\":{}}}",
            p, a, b, box_pts, m, n_all, dp.map.len(), dp.stats.group_adds,
            split.left_states(), split.right_states(), split.stats.group_adds,
            b0 * b0 >= n_all
        ));
    }
    {
        let e = Engine::with_b(big_curve, big_b);
        let m = 4;
        let dp = build_decomposition_table_dp(&e, m);
        let split = build_split_table(&e, m);
        let box_pts: usize = (0..e.b).map(|x| e.by_x[x as usize].len()).sum();
        let states_ok = split.left_states() + split.right_states() < dp.map.len();
        let adds_ok = split.stats.group_adds < dp.stats.group_adds;
        let _ = writeln!(
            report,
            "construction p=4093 (prime order n={}) b={} m={}: | DP states={} adds={} | split {}+{}={} adds={} | HARD {}",
            big_n,
            big_b,
            m,
            dp.map.len(),
            dp.stats.group_adds,
            split.left_states(),
            split.right_states(),
            split.left_states() + split.right_states(),
            split.stats.group_adds,
            states_ok && adds_ok
        );
        hard_ok &= states_ok && adds_ok;
        construction_json.push(format!(
            "{{\"p\":4093,\"a\":{},\"b\":{},\"box\":{},\"m\":{},\"group_order\":{},\"prime_order\":{},\"dp_states\":{},\"dp_adds\":{},\"split_left\":{},\"split_right\":{},\"split_adds\":{},\"hard\":{}}}",
            big_curve.a, big_curve.b, box_pts, m, big_curve.order_by_enumeration(), big_n,
            dp.map.len(), dp.stats.group_adds, split.left_states(), split.right_states(), split.stats.group_adds,
            states_ok && adds_ok
        ));
    }

    // ---- panel 2: found-set overlap and witness verification --------------
    for &(p, a, b, b0) in &[(1019u64, 5i64, 11i64, 20u64), (0, 0, 0, 0)] {
        let (c, e, label) = if p == 0 {
            (
                big_curve,
                Engine::with_b(big_curve, big_b),
                "4093".to_string(),
            )
        } else {
            (
                Curve::new(p, a, b),
                Engine::with_b(Curve::new(p, a, b), b0),
                format!("{}", p),
            )
        };
        let m = 4;
        let dp = build_decomposition_table_dp(&e, m);
        let split = build_split_table(&e, m);
        let pts = group_points(&c);
        let mut dp_found = 0usize;
        let mut split_found = 0usize;
        let mut misses = 0usize;
        let mut verified = true;
        for &r in &pts {
            let in_dp = dp.map.contains_key(&r);
            dp_found += in_dp as usize;
            let (ans, _) = split.query(r);
            if let Some(wit) = ans {
                split_found += 1;
                let mut tot: Option<Pt> = None;
                for &q in &wit {
                    tot = match tot {
                        None => Some(q),
                        Some(acc) => c.add(Some(acc), Some(q)),
                    };
                }
                if tot != Some(r) || !in_dp {
                    verified = false;
                }
            } else if in_dp {
                misses += 1;
            }
        }
        let _ = writeln!(
            report,
            "overlap p={}: targets={} dp_found={} split_found={} misses={} subset_and_verified={}",
            label,
            pts.len(),
            dp_found,
            split_found,
            misses,
            verified
        );
        hard_ok &= verified;
        overlap_json.push(format!(
            "{{\"p\":{},\"targets\":{},\"dp_found\":{},\"split_found\":{},\"misses\":{},\"verified\":{}}}",
            if p == 0 { 4093 } else { p },
            pts.len(),
            dp_found,
            split_found,
            misses,
            verified
        ));
    }

    // ---- panel 3: matched workload totals and crossover -------------------
    // Same targets, one first-hit relation per found target. DP query is one
    // table lookup per target; split query is charged the measured scan
    // (group additions and lookups). Construction charged in full to each arm.
    let seed = 0x2026_1211u64;
    for &(p, a, b, b0) in &[(1019u64, 5i64, 11i64, 20u64), (0, 0, 0, 0)] {
        let (c, label) = if p == 0 {
            (big_curve, "4093".to_string())
        } else {
            (Curve::new(p, a, b), format!("{}", p))
        };
        let e = Engine::with_b(c, if p == 0 { big_b } else { b0 });
        let m = 4;
        let dp = build_decomposition_table_dp(&e, m);
        let split = build_split_table(&e, m);
        let dp_constr = dp.stats.group_adds;
        let split_constr = split.stats.group_adds;
        let _ = writeln!(
            report,
            "workload p={}: construction dp={} split={}",
            label, dp_constr, split_constr
        );
        let mut won_at: Vec<usize> = Vec::new();
        for &n in &[32usize, 128, 256, 512, 1024, 2048] {
            let targets = lcg_targets(&c, n, seed);
            let mut q_adds = 0u64;
            let mut q_lookups = 0u64;
            let mut s_found = 0usize;
            for &r in &targets {
                let (ans, st) = split.query(r);
                q_adds += st.group_adds;
                q_lookups += st.table_lookups;
                s_found += ans.is_some() as usize;
            }
            let dp_total = dp_constr; // DP queries are lookups only
            let split_total = split_constr + q_adds;
            let ratio = split_total as f64 / dp_total as f64;
            if split_total < dp_total {
                won_at.push(n);
            }
            let _ = writeln!(
                report,
                "workload p={} N={}: split queries adds={} lookups={} found={}/{} | totals dp={} split={} ratio={:.3}",
                label, n, q_adds, q_lookups, s_found, n, dp_total, split_total, ratio
            );
            workload_json.push(format!(
                "{{\"p\":{},\"n_targets\":{},\"dp_construction\":{},\"split_construction\":{},\"split_query_adds\":{},\"split_query_lookups\":{},\"split_found\":{},\"dp_total_adds\":{},\"split_total_adds\":{},\"ratio\":{:.3},\"split_wins\":{}}}",
                if p == 0 { 4093 } else { p },
                n,
                dp_constr,
                split_constr,
                q_adds,
                q_lookups,
                s_found,
                dp_total,
                split_total,
                ratio,
                split_total < dp_total
            ));
        }
        let _ = writeln!(
            report,
            "workload p={}: split total below DP at N={:?}",
            label, won_at
        );
        if p == 0 {
            // hard check on the large fixture: the split arm must win at some
            // measured workload size
            hard_ok &= !won_at.is_empty();
        }
    }

    // ---- panel 4: rank control over the split table -----------------------
    // Relations come from split-table queries on all group points, exactly as
    // the prior study took them from table entries; rows use the same
    // deterministic order and the same prime-subgroup logarithms.
    for &(p, a, b) in &[(101u64, 3i64, 7i64), (251, 1, 9), (1019, 5, 11)] {
        let c = Curve::new(p, a, b);
        let Some((n, g)) = prime_subgroup(&c) else {
            continue;
        };
        for m in [2usize, 3] {
            let e = Engine::new(c, m);
            let split = build_split_table(&e, m);
            let mut f = Vec::new();
            for x in 0..e.b {
                f.extend(e.by_x[x as usize].clone());
            }
            let cols = f.len();
            let mut rows: Vec<Vec<U>> = Vec::new();
            let mut rank = 0;
            let mut used = 0usize;
            let pts = group_points(&c);
            let mut found: Vec<(Pt, Vec<Pt>)> = Vec::new();
            for &r in &pts {
                let (ans, _) = split.query(r);
                if let Some(wit) = ans {
                    found.push((r, wit));
                }
            }
            found.sort_by_key(|(r, _)| (r.x, r.y));
            for (r, tuple) in &found {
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
                "rank p={} n={} m={}: split rows used={} rank={}/{} (full={})",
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
        "{{\n  \"schema\": \"prime-pdp-split-table/v1\",\n  \"tier\": \"toy\",\n  \"hard_ok\": {},\n  \"construction_panel\": [{}],\n  \"overlap_panel\": [{}],\n  \"workload_panel\": [{}],\n  \"rank_panel\": [{}],\n  \"notes\": [\"split-state batch table construction study; follow-up of prime_pdp_relation_speedup_20261211 (PR #7876)\", \"group-addition units only; box construction, root work, hash/memory unpriced and shared by both arms\", \"LCG target seed 0x20261211\", \"KB checked: rootfinding_decomposition paper family only; no prior split-state PDP table found\"]\n}}\n",
        hard_ok,
        construction_json.join(","),
        overlap_json.join(","),
        workload_json.join(","),
        rank_json.join(",")
    );
    std::fs::create_dir_all("runs").unwrap();
    std::fs::write("runs/raw-result.json", json).unwrap();
    if !hard_ok {
        std::process::exit(1);
    }
}
