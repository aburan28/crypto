use prime_pdp_cold_single_target::*;
use std::fmt::Write as _;

/// Deterministic LCG targets (same generator as the lane's earlier studies).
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

fn main() {
    let mut report = String::new();
    let mut hard_ok = true;
    let mut panels = Vec::new();

    // ---- main fixture: p=4093 prime order, b=30, m=4 ----------------------
    let (c, n, _g) = prime_order_curve(4093).expect("prime-order fixture");
    let b0 = 30u64;
    let m = 4usize;
    let e = Engine::with_b(c, b0);
    let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();

    // arms' construction costs
    let split = build_split_table(&e, m);
    let split_constr = split.stats.group_adds;
    let (left, lst) = build_left_half(&e, m);
    let left_constr = lst.group_adds;

    // matched targets
    let targets = lcg_targets(&c, 200, 0x2026_1212);
    let mut lazy_q = Vec::new();
    let mut split_q = Vec::new();
    let mut direct_q = Vec::new();
    let mut lazy_found = 0usize;
    let mut split_found = 0usize;
    let mut direct_found = 0usize;
    let mut ondemand_q = Vec::new();
    let mut bothlazy_q = Vec::new();
    let mut ondemand_found = 0usize;
    let mut bothlazy_found = 0usize;
    let mut verified = true;
    for &r in &targets {
        let (a, st) = split.query(r);
        split_q.push(st.group_adds);
        split_found += a.is_some() as usize;
        let (b, st2) = lazy_right_query(&left, &c, &box_points, m, r);
        lazy_q.push(st2.group_adds);
        lazy_found += b.is_some() as usize;
        if let Some(wit) = b {
            let mut tot: Option<Pt> = None;
            for &q in &wit {
                tot = match tot {
                    None => Some(q),
                    Some(acc) => c.add(Some(acc), Some(q)),
                };
            }
            if tot != Some(r) {
                verified = false;
            }
        }
        let in_box: std::collections::HashSet<Pt> = box_points.iter().copied().collect();
        let (o, st4) = ondemand_211_query(&c, &box_points, &in_box, r);
        ondemand_q.push(st4.group_adds);
        ondemand_found += o.is_some() as usize;
        if let Some(wit) = o {
            let mut tot: Option<Pt> = None;
            for &q in &wit {
                tot = match tot {
                    None => Some(q),
                    Some(acc) => c.add(Some(acc), Some(q)),
                };
            }
            if tot != Some(r) {
                verified = false;
            }
        }
        let (bl, st5) = lazy_both_query(&c, &box_points, m, r);
        bothlazy_q.push(st5.group_adds);
        bothlazy_found += bl.is_some() as usize;
        if let Some(wit) = bl {
            let mut tot: Option<Pt> = None;
            for &q in &wit {
                tot = match tot {
                    None => Some(q),
                    Some(acc) => c.add(Some(acc), Some(q)),
                };
            }
            if tot != Some(r) {
                verified = false;
            }
        }
        let (d, st3) = direct_ksum_first_hit(&c, &box_points, m, r);
        direct_q.push(st3.group_adds);
        direct_found += d.is_some() as usize;
        if let Some(wit) = d {
            let mut tot: Option<Pt> = None;
            for &q in &wit {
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
    hard_ok &= verified;

    let med = |v: &Vec<u64>| -> u64 {
        let mut s = v.clone();
        s.sort();
        s[s.len() / 2]
    };
    let _ = writeln!(
        report,
        "cold main fixture (b=30, m=4, n={}): {} matched targets",
        n,
        targets.len()
    );
    let _ = writeln!(
        report,
        "  full split:  construction {} + query median {} (found {}/{})",
        split_constr,
        med(&split_q),
        split_found,
        targets.len()
    );
    let _ = writeln!(
        report,
        "  right-lazy:  construction {} + query median {} (found {}/{})",
        left_constr,
        med(&lazy_q),
        lazy_found,
        targets.len()
    );
    let _ = writeln!(
        report,
        "  on-demand 2+1+1: no construction + query median {} (found {}/{})",
        med(&ondemand_q),
        ondemand_found,
        targets.len()
    );
    let _ = writeln!(
        report,
        "  both-lazy: no construction + query median {} (found {}/{})",
        med(&bothlazy_q),
        bothlazy_found,
        targets.len()
    );
    let _ = writeln!(
        report,
        "  direct k-SUM: query median {} (found {}/{})",
        med(&direct_q),
        direct_found,
        targets.len()
    );
    let full_total = split_constr + med(&split_q);
    let lazy_total = left_constr + med(&lazy_q);
    let _ = writeln!(
        report,
        "  cold totals: full {} vs lazy {} vs direct {}; lazy<full on {} targets",
        full_total,
        lazy_total,
        med(&direct_q),
        lazy_q
            .iter()
            .zip(&split_q)
            .filter(|(l, s)| *l + left_constr < *s + split_constr)
            .count()
    );
    panels.push(format!(
        "{{\"fixture\":\"p=4093,b=30,m=4\",\"targets\":{},\"split_construction\":{},\"split_query_median\":{},\"split_found\":{},\"lazy_construction\":{},\"lazy_query_median\":{},\"lazy_found\":{},\"ondemand_query_median\":{},\"ondemand_found\":{},\"bothlazy_query_median\":{},\"bothlazy_found\":{},\"direct_query_median\":{},\"direct_found\":{},\"cold_total_full\":{},\"cold_total_lazy\":{},\"cold_total_ondemand\":{},\"cold_total_bothlazy\":{},\"verified\":{}}}",
        targets.len(), split_constr, med(&split_q), split_found,
        left_constr, med(&lazy_q), lazy_found,
        med(&ondemand_q), ondemand_found, med(&bothlazy_q), bothlazy_found,
        med(&direct_q), direct_found,
        full_total, lazy_total, med(&ondemand_q), med(&bothlazy_q), verified
    ));

    // ---- sparse fixture miss case: b=10, m=3 ------------------------------
    let e2 = Engine::with_b(c, 10);
    let box2: Vec<Pt> = (0..e2.b)
        .flat_map(|x| e2.by_x[x as usize].clone())
        .collect();
    let split2 = build_split_table(&e2, 3);
    let (left2, lst2) = build_left_half(&e2, 3);
    let sparse_targets = lcg_targets(&c, 200, 0x2026_1212);
    let mut miss = 0usize;
    let mut lazy_miss_cost = Vec::new();
    let mut split_miss_cost = Vec::new();
    let mut bothlazy_miss_cost = Vec::new();
    for &r in &sparse_targets {
        let (a, st) = split2.query(r);
        if a.is_none() {
            miss += 1;
            split_miss_cost.push(st.group_adds);
            let (_, st2) = lazy_right_query(&left2, &c, &box2, 3, r);
            lazy_miss_cost.push(st2.group_adds);
            let (_, st3) = lazy_both_query(&c, &box2, 3, r);
            bothlazy_miss_cost.push(st3.group_adds);
        }
    }
    let _ = writeln!(
        report,
        "sparse fixture (b=10, m=3): misses {}/200 | miss query medians: lazy {} split {} both-lazy {}",
        miss,
        med(&lazy_miss_cost),
        med(&split_miss_cost),
        med(&bothlazy_miss_cost)
    );
    panels.push(format!(
        "{{\"fixture\":\"p=4093,b=10,m=3\",\"misses\":{},\"lazy_miss_query_median\":{},\"split_miss_query_median\":{},\"bothlazy_miss_query_median\":{},\"lazy_construction\":{},\"split_construction\":{}}}",
        miss,
        med(&lazy_miss_cost),
        med(&split_miss_cost),
        med(&bothlazy_miss_cost),
        lst2.group_adds,
        split2.stats.group_adds
    ));

    // ---- falsification ----------------------------------------------------
    // Declared before running: right-lazy cold total must be below the full
    // split cold total on a majority of the matched decomposable targets.
    let lazy_wins = lazy_q
        .iter()
        .zip(&split_q)
        .filter(|(l, s)| *l + left_constr < *s + split_constr)
        .count();
    let fals_ok = lazy_wins * 2 > targets.len();
    hard_ok &= fals_ok;
    let _ = writeln!(
        report,
        "FALSIFICATION: lazy beats full on {} of {} targets -> {}",
        lazy_wins,
        targets.len(),
        if fals_ok { "PASS" } else { "FAIL" }
    );

    println!("{}", report);
    println!("HARD CHECKS: {}", if hard_ok { "PASS" } else { "FAIL" });

    let json = format!(
        "{{\n  \"schema\": \"prime-pdp-cold-single-target/v1\",\n  \"tier\": \"toy\",\n  \"hard_ok\": {},\n  \"panels\": [{}],\n  \"falsification\": {{\"lazy_beats_full_on\": {}, \"of\": {}, \"passed\": {}}},\n  \"notes\": [\"cold single-target PDP decomposition cost; construction charged per arm, query per target\", \"matched LCG targets, seed 0x20261212; all returned decompositions re-checked by exact group law\", \"group-addition units only; box construction, root work, hashing, memory unpriced and shared\", \"direct k-SUM baseline: combinations with repetition in lexicographic index order\"]\n}}\n",
        hard_ok,
        panels.join(","),
        lazy_wins,
        targets.len(),
        fals_ok
    );
    std::fs::create_dir_all("runs").unwrap();
    std::fs::write("runs/raw-result.json", json).unwrap();
    if !hard_ok {
        std::process::exit(1);
    }
}
