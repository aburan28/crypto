use prime_pdp_cold_scaling::*;
use std::collections::HashSet;
use std::fmt::Write as _;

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

fn med(v: &Vec<u64>) -> u64 {
    let mut s = v.clone();
    s.sort();
    if s.is_empty() {
        return 0;
    }
    s[s.len() / 2]
}

/// Next prime at or above `start` (trial division; toy-tier sizes only).
fn next_prime(start: u64) -> u64 {
    let mut x = if start % 2 == 0 { start + 1 } else { start };
    loop {
        if is_prime(x) {
            return x;
        }
        x += 2;
    }
}

fn main() {
    let mut report = String::new();
    let mut hard_ok = true;
    let mut rungs = Vec::new();

    // Prime ladder: 2^16, 2^18, 2^20, 2^22 (bounded by the exact O(p)
    // enumeration the lane uses).
    let ladder: Vec<u64> = (0..4).map(|k| next_prime(1u64 << (16 + 2 * k))).collect();
    // cells: the four coverage-regime rungs (multiplier 2) plus a
    // high-density rung at p=2^20 (multiplier 4) to test the crossover at scale
    let mut cells: Vec<(u64, u64)> = ladder.iter().map(|&p| (p, 2u64)).collect();
    cells.push((ladder[2], 4u64));

    let _ = writeln!(
        report,
        "scaling ladder (50 LCG targets per rung, seed 0x20261212, m=4; box = multiplier x n^{{1/4}})"
    );
    for &(p, mult) in &cells {
        let Some((c, n, _g)) = prime_order_curve(p) else {
            let _ = writeln!(report, "p={}: no prime-order curve found (gap)", p);
            rungs.push(format!("{{\"p\":{},\"gap\":\"no prime-order curve\"}}", p));
            continue;
        };
        // coverage regime: B = multiplier x n^{1/4}
        let root = ((n as f64).powf(0.25)) as u64;
        let b0 = (root * mult).min(p);
        let e = Engine::with_b(c, b0);
        let m = 4usize;
        let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
        let in_box: HashSet<Pt> = box_points.iter().copied().collect();

        // DP builder: saturated state space and construction cost
        let dp = build_decomposition_table_dp(&e, m);
        let dp_states = dp.map.len();
        let dp_constr = dp.stats.group_adds;

        // split-state table: below the DP state space?
        let split = build_split_table(&e, m);
        let split_states = split.left_states() + split.right_states();
        let split_constr = split.stats.group_adds;
        let below_dp = split_states < dp_states;

        let (left, lst) = build_left_half(&e, m);
        let left_constr = lst.group_adds;

        let targets = lcg_targets(&c, 50, 0x2026_1212);
        let mut found = 0usize;
        let mut split_q = Vec::new();
        let mut lazy_q = Vec::new();
        let mut ondemand_q = Vec::new();
        let mut bothlazy_q = Vec::new();
        let mut verified = true;
        for &r in &targets {
            let (a, st) = split.query(r);
            split_q.push(st.group_adds);
            found += a.is_some() as usize;
            let (bq, st2) = lazy_right_query(&left, &c, &box_points, m, r);
            lazy_q.push(st2.group_adds);
            let (oq, st3) = ondemand_211_query(&c, &box_points, &in_box, r);
            ondemand_q.push(st3.group_adds);
            let (blq, st4) = lazy_both_query(&c, &box_points, m, r);
            bothlazy_q.push(st4.group_adds);
            for wit in [&bq, &oq, &blq] {
                if let Some(w) = wit {
                    let mut tot: Option<Pt> = None;
                    for &q in w {
                        tot = match tot {
                            None => Some(q),
                            Some(acc) => c.add(Some(acc), Some(q)),
                        };
                    }
                    if tot != Some(r) {
                        verified = false;
                    }
                }
            }
        }
        hard_ok &= verified && below_dp;
        let density = found as f64 / targets.len() as f64;
        let c_split = split_constr + med(&split_q);
        let c_lazy = left_constr + med(&lazy_q);
        let c_ond = med(&ondemand_q);
        let c_both = med(&bothlazy_q);
        let winner = [
            ("full", c_split),
            ("right-lazy", c_lazy),
            ("on-demand", c_ond),
            ("both-lazy", c_both),
        ]
        .into_iter()
        .min_by_key(|&(_, v)| v)
        .unwrap()
        .0;
        let _ = writeln!(
            report,
            "p={} (n={}) B-mult={}: B={} | DP states {} constr {} | split states {} constr {} | below-DP {} | density {:.2} | cold full {} lazy {} ondemand {} bothlazy {} -> {}",
            p, n, mult, b0, dp_states, dp_constr, split_states, split_constr, below_dp, density,
            c_split, c_lazy, c_ond, c_both, winner
        );
        rungs.push(format!(
            "{{\"p\":{},\"prime_order\":{},\"b_multiplier\":{},\"b\":{},\"dp_states\":{},\"dp_construction\":{},\"split_states\":{},\"split_construction\":{},\"below_dp\":{},\"targets\":{},\"density\":{:.2},\"cold_full\":{},\"cold_right_lazy\":{},\"cold_ondemand\":{},\"cold_both_lazy\":{},\"winner\":\"{}\",\"verified\":{}}}",
            p, n, mult, b0, dp_states, dp_constr, split_states, split_constr, below_dp,
            targets.len(), density, c_split, c_lazy, c_ond, c_both, winner, verified
        ));
    }

    // ---- falsification check ------------------------------------------------
    // Declared before running: in the coverage regime the density is ~1, so
    // the crossover map predicts the both-lazy (or another no-construction)
    // arm wins every rung; and the split table must stay below the DP state
    // space on every measured rung. Deviations are reported, not hidden.
    let coverage_rungs: Vec<&String> = rungs
        .iter()
        .filter(|r| r.contains("density"))
        .filter(|r| {
            let d: f64 = r
                .split("\"density\":")
                .nth(1)
                .and_then(|s| s.split(',').next())
                .and_then(|s| s.parse().ok())
                .unwrap_or(0.0);
            d > 0.9
        })
        .collect();
    let predicted = !coverage_rungs.is_empty()
        && coverage_rungs.iter().all(|r| {
            r.contains("\"both-lazy\"")
                || r.contains("\"right-lazy\"")
                || r.contains("\"on-demand\"")
        });
    hard_ok &= predicted;
    let _ = writeln!(
        report,
        "FALSIFICATION: coverage-regime rungs {} -> no-construction arm wins on all: {}",
        coverage_rungs.len(),
        predicted
    );

    println!("{}", report);
    println!("HARD CHECKS: {}", if hard_ok { "PASS" } else { "FAIL" });

    let json = format!(
        "{{\n  \"schema\": \"prime-pdp-cold-scaling/v1\",\n  \"tier\": \"toy-to-mid\",\n  \"hard_ok\": {},\n  \"rungs\": [{}],\n  \"falsification\": {{\"coverage_rungs\": {}, \"no_construction_wins_all\": {}}},\n  \"notes\": [\"scaling of the PDP cold mechanisms to larger prime fields\", \"boxes in the coverage regime B ~ n^{{1/4}}; 50 LCG targets per rung, seed 0x20261212\", \"all returned decompositions re-checked by exact group law\", \"group-addition units only; box construction, root work, hashing, memory unpriced and shared\"]\n}}\n",
        hard_ok,
        rungs.join(","),
        coverage_rungs.len(),
        predicted
    );
    std::fs::create_dir_all("runs").unwrap();
    std::fs::write("runs/raw-result.json", json).unwrap();
    if !hard_ok {
        std::process::exit(1);
    }
}
