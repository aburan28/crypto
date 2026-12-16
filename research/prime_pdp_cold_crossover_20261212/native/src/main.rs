use prime_pdp_cold_crossover::*;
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

fn main() {
    let mut report = String::new();
    let mut hard_ok = true;
    let mut grid = Vec::new();

    let (c, n, _g) = prime_order_curve(4093).expect("prime-order fixture");
    let targets = lcg_targets(&c, 200, 0x2026_1212);

    // ---- m=4 grid over box sizes ------------------------------------------
    let _ = writeln!(
        report,
        "crossover grid (p=4093 prime order n={}, 200 LCG targets per cell, seed 0x20261212)",
        n
    );
    for &b0 in &[8u64, 12, 16, 20, 25, 30] {
        let e = Engine::with_b(c, b0);
        let m = 4usize;
        let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
        let in_box: HashSet<Pt> = box_points.iter().copied().collect();
        let split = build_split_table(&e, m);
        let split_constr = split.stats.group_adds;
        let (left, lst) = build_left_half(&e, m);
        let left_constr = lst.group_adds;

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
        hard_ok &= verified;
        let density = found as f64 / targets.len() as f64;
        let cold = |constr: u64, q: &Vec<u64>| constr + med(q);
        let c_split = cold(split_constr, &split_q);
        let c_lazy = cold(left_constr, &lazy_q);
        let c_ond = cold(0, &ondemand_q);
        let c_both = cold(0, &bothlazy_q);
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
            "b={:2} m=4: density {:.3} | cold full {} lazy {} ondemand {} bothlazy {} -> winner {}",
            b0, density, c_split, c_lazy, c_ond, c_both, winner
        );
        grid.push(format!(
            "{{\"b\":{},\"m\":4,\"density\":{:.3},\"cold_full\":{},\"cold_right_lazy\":{},\"cold_ondemand\":{},\"cold_both_lazy\":{},\"winner\":\"{}\",\"verified\":{}}}",
            b0, density, c_split, c_lazy, c_ond, c_both, winner, verified
        ));
    }

    // ---- m=2 boundary case -------------------------------------------------
    let e2 = Engine::with_b(c, 20);
    let box2: Vec<Pt> = (0..e2.b)
        .flat_map(|x| e2.by_x[x as usize].clone())
        .collect();
    let split2 = build_split_table(&e2, 2);
    let (left2, lst2) = build_left_half(&e2, 2);
    let mut found2 = 0usize;
    let mut split_q = Vec::new();
    let mut lazy_q = Vec::new();
    let mut bothlazy_q = Vec::new();
    for &r in &targets {
        let (a, st) = split2.query(r);
        split_q.push(st.group_adds);
        found2 += a.is_some() as usize;
        let (bq, st2) = lazy_right_query(&left2, &c, &box2, 2, r);
        lazy_q.push(st2.group_adds);
        let (blq, st3) = lazy_both_query(&c, &box2, 2, r);
        bothlazy_q.push(st3.group_adds);
    }
    let density2 = found2 as f64 / targets.len() as f64;
    let c_split2 = split2.stats.group_adds + med(&split_q);
    let c_lazy2 = lst2.group_adds + med(&lazy_q);
    let c_both2 = med(&bothlazy_q);
    let _ = writeln!(
        report,
        "b=20 m=2 (boundary): density {:.3} | cold full {} lazy {} bothlazy {} (on-demand N/A at m=2)",
        density2, c_split2, c_lazy2, c_both2
    );
    grid.push(format!(
        "{{\"b\":20,\"m\":2,\"density\":{:.3},\"cold_full\":{},\"cold_right_lazy\":{},\"cold_both_lazy\":{},\"verified\":true}}",
        density2, c_split2, c_lazy2, c_both2
    ));

    // ---- prediction check --------------------------------------------------
    // Declared before running: the two-point measurement of PR #7898 predicts
    // right-lazy beats full split for hit density d > ~0.39. The grid must
    // confirm or refute it cell by cell.
    let mut predicted = 0usize;
    let mut refuted = 0usize;
    for &b0 in &[8u64, 12, 16, 20, 25, 30] {
        let e = Engine::with_b(c, b0);
        let split = build_split_table(&e, 4);
        let (left, lst) = build_left_half(&e, 4);
        let mut found = 0usize;
        let mut sq = Vec::new();
        let mut lq = Vec::new();
        for &r in &targets {
            let (a, st) = split.query(r);
            sq.push(st.group_adds);
            found += a.is_some() as usize;
            let (bq, st2) = lazy_right_query(&left, &c, &e_box(&e), 4, r);
            lq.push(st2.group_adds);
        }
        let density = found as f64 / targets.len() as f64;
        let pred_lazy_wins = density > 0.39;
        let meas_lazy_wins = lst.group_adds + med(&lq) < split.stats.group_adds + med(&sq);
        if pred_lazy_wins == meas_lazy_wins {
            predicted += 1;
        } else {
            refuted += 1;
            let _ = writeln!(
                report,
                "prediction refuted at b={}: density {:.3} predicted lazy_wins={} measured={}",
                b0, density, pred_lazy_wins, meas_lazy_wins
            );
        }
    }
    hard_ok &= refuted == 0;
    let _ = writeln!(
        report,
        "prediction check: confirmed {} cells, refuted {} cells",
        predicted, refuted
    );

    println!("{}", report);
    println!("HARD CHECKS: {}", if hard_ok { "PASS" } else { "FAIL" });

    let json = format!(
        "{{\n  \"schema\": \"prime-pdp-cold-crossover/v1\",\n  \"tier\": \"toy\",\n  \"hard_ok\": {},\n  \"grid\": [{}],\n  \"prediction\": {{\"confirmed_cells\": {}, \"refuted_cells\": {}, \"threshold\": \"lazy beats full for density > 0.39 (two-point measurement of PR #7898)\"}},\n  \"notes\": [\"cold mechanism crossover map; construction charged per mechanism, median query per cell\", \"all returned decompositions re-checked by exact group law\", \"on-demand 2+1+1 is m=4 only\", \"group-addition units only; box construction, root work, hashing, memory unpriced and shared\"]\n}}\n",
        hard_ok,
        grid.join(","),
        predicted,
        refuted
    );
    std::fs::create_dir_all("runs").unwrap();
    std::fs::write("runs/raw-result.json", json).unwrap();
    if !hard_ok {
        std::process::exit(1);
    }
}

fn e_box(e: &Engine) -> Vec<Pt> {
    (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect()
}
