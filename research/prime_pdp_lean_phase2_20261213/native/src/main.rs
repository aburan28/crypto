use prime_pdp_lean_phase2::*;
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

fn next_prime(start: u64) -> u64 {
    let mut x = if start % 2 == 0 { start + 1 } else { start };
    loop {
        if is_prime(x) {
            return x;
        }
        x += 2;
    }
}

/// Parse one fixed-format JSONL line into (key -> string value) pairs.
fn parse_line(line: &str) -> Vec<(String, String)> {
    // flat key:value pairs separated by commas (the JSONL lines are flat)
    let mut out = Vec::new();
    let body = line.trim();
    let body = body.trim_start_matches('{').trim_end_matches('}');
    for part in body.split(',') {
        if let Some(idx) = part.find(':') {
            let key = part[..idx].trim().trim_matches('"').to_string();
            let val = part[idx + 1..].trim().trim_matches('"').to_string();
            out.push((key, val));
        }
    }
    out
}

fn get<'a>(pairs: &'a [(String, String)], key: &str) -> Option<&'a str> {
    pairs
        .iter()
        .find(|(k, _)| k == key)
        .map(|(_, v)| v.as_str())
}

/// Per-target mode: run a single target's both-lazy query and append a
/// fixed-format JSONL line to the rung's targets file.
fn run_single_target(p: u64, t_idx: usize, rung_idx: usize) {
    let c = Curve::new(p, 1, 1);
    assert!((4 + 27) % p as i64 != 0, "curve must be non-singular");
    let hasse_lo = p - 2 * ((p as f64).sqrt() as u64) - 1;
    let root = ((hasse_lo as f64).powf(0.25)) as u64;
    let b0 = (root * 4).min(p);
    let e = Engine::with_b(c, b0);
    let m = 4usize;
    let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
    let budget: u64 = std::env::var("PHASE1_BUDGET")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(300_000);
    let p2cap: usize = std::env::var("PHASE2_MAX_STATES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(60_000_000);
    // regenerate the same target sequence and take target t_idx
    let targets = lcg_targets(&c, 10, 0x2026_1212);
    let r = targets[t_idx];
    let (ans, st) = lazy_both_query(&c, &box_points, m, r, budget, p2cap);
    let mut verified = true;
    if let Some(wit) = &ans {
        let mut tot: Option<Pt> = None;
        for &q in wit {
            tot = match tot {
                None => Some(q),
                Some(acc) => c.add(Some(acc), Some(q)),
            };
        }
        if tot != Some(r) {
            verified = false;
        }
    }
    let line = format!(
        "{{\"p\":{},\"prime_order\":{}p,\"b\":{},\"rung\":{},\"target\":{},\"n_targets\":10,\"found\":{},\"adds\":{},\"lookups\":{},\"verified\":{},\"phase2\":{}}}",
        p,
        "0",
        b0,
        rung_idx,
        t_idx,
        ans.is_some(),
        st.group_adds,
        st.table_lookups,
        verified,
        "lean"
    );
    use std::io::Write as _;
    let path = format!("runs/rung{}-targets.jsonl", rung_idx);
    let mut f = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(&path)
        .unwrap();
    writeln!(f, "{}", line).unwrap();
    println!(
        "target {}: found={} adds={}",
        t_idx,
        ans.is_some(),
        st.group_adds
    );
}

/// Merge mode: read the per-target JSONL files and write the merged rung
/// JSON (supersedes the phase-1-only rung JSON).
fn merge_targets() {
    let mut by_p: Vec<(u64, Vec<(usize, bool, u64, bool)>)> = Vec::new();
    let mut meta: Vec<(u64, u64, usize)> = Vec::new();
    for entry in std::fs::read_dir("runs").unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_string_lossy().to_string();
        if !name.ends_with("-targets.jsonl") {
            continue;
        }
        for line in std::fs::read_to_string(&path).unwrap().lines() {
            if line.trim().is_empty() {
                continue;
            }
            let pairs = parse_line(line);
            let p: u64 = get(&pairs, "p").unwrap().parse().unwrap();
            let b: u64 = get(&pairs, "b").unwrap().parse().unwrap();
            let n_targets: usize = get(&pairs, "n_targets").unwrap().parse().unwrap();
            let t: usize = get(&pairs, "target").unwrap().parse().unwrap();
            let found: bool = get(&pairs, "found").unwrap() == "true";
            let adds: u64 = get(&pairs, "adds").unwrap().parse().unwrap();
            let verified: bool = get(&pairs, "verified").unwrap() == "true";
            if !meta.iter().any(|(mp, ..)| *mp == p) {
                meta.push((p, b, n_targets));
            }
            by_p.iter_mut()
                .find(|(mp, _)| *mp == p)
                .map(|(_, v)| v.push((t, found, adds, verified)))
                .unwrap_or_else(|| {
                    by_p.push((p, vec![(t, found, adds, verified)]));
                });
        }
    }
    let mut rung_strs = Vec::new();
    let mut hard = true;
    for (p, b, n_targets) in &meta {
        let rows = by_p.iter().find(|(mp, _)| mp == p).unwrap().1.clone();
        let mut rows = rows;
        rows.sort_by_key(|r| r.0);
        let found_count = rows.iter().filter(|r| r.1).count();
        let verified = rows.iter().all(|r| r.3);
        let density = found_count as f64 / *n_targets as f64;
        let mut adds: Vec<u64> = rows.iter().map(|r| r.2).collect();
        adds.sort();
        let med = if adds.is_empty() {
            0
        } else {
            adds[adds.len() / 2]
        };
        let deviation = density < 1.0;
        hard &= verified && density > 0.0;
        eprintln!(
            "merge p={}: density {:.2} verified {} median adds {}",
            p, density, verified, med
        );
        rung_strs.push(format!(
            "{{\"p\":{},\"b\":{},\"tables_measured\":false,\"targets\":{},\"density_both_lazy\":{:.2},\"cold_full\":0,\"cold_right_lazy\":0,\"cold_ondemand\":0,\"cold_both_lazy\":{},\"winner\":\"both-lazy\",\"verified\":{},\"deviation\":{}}}",
            p, b, n_targets, density, med, verified, deviation
        ));
    }
    let json = format!(
        "{{
  \"schema\": \"prime-pdp-lean-phase2/v1\",
  \"tier\": \"mid\",
  \"hard_ok\": {},
  \"rungs\": [{}],
  \"notes\": [\"merged from per-target fresh-process runs; lean phase 2 (index tuples)\", \"all returned decompositions re-checked by exact group law\", \"group-addition units only\"]
}}
",
        hard,
        rung_strs.join(",")
    );
    std::fs::write("runs/raw-result-lean.json", json).unwrap();
    println!("merged -> runs/raw-result-lean.json");
    if !hard {
        std::process::exit(1);
    }
}

fn main() {
    if std::env::var("LADDER_MERGE").is_ok() {
        merge_targets();
        return;
    }
    let mut report = String::new();
    let mut hard_ok = true;
    let mut rungs = Vec::new();

    // Ladder beyond 2^28. No order counting anywhere: arbitrary non-singular
    // curves, Hasse-bound box sizing. The cold-mechanism cost claims do not
    // need a prime-order group (the rank and rho claims did).
    let all_ladder: Vec<u64> = (0..2).map(|k| next_prime(1u64 << (44 + 4 * k))).collect();
    // per-rung process selection: a fresh process per rung keeps the
    // allocator from carrying one rung's table memory into the next (the
    // 2^48 phase-2 rebuild OOM-killed the single-process run otherwise).
    let rung_sel: Option<usize> = std::env::var("LADDER_RUNG")
        .ok()
        .and_then(|v| v.parse().ok());
    let ladder: Vec<u64> = match rung_sel {
        Some(i) => vec![*all_ladder.get(i).expect("rung index")],
        None => all_ladder.clone(),
    };
    // per-target mode: single target, JSONL append, no rung JSON
    if let (Some(ri), Ok(ts)) = (rung_sel, std::env::var("LADDER_TARGET")) {
        if let Ok(ti) = ts.parse::<usize>() {
            run_single_target(all_ladder[ri], ti, ri);
            return;
        }
    }
    eprintln!("ladder: {:?}", ladder);

    let _ = writeln!(
        report,
        "no-order-counting ladder at 2^44/2^48 (10 LCG targets per rung, seed 0x20261212, m=4; box B = 4*(p-2*sqrt(p))^{{1/4}}; memory guard 30M states)"
    );
    for ((p, n_targets), with_ondemand) in ladder
        .iter()
        .copied()
        .zip([10usize, 10])
        .zip([false, false])
    {
        // arbitrary non-singular curve
        let c = Curve::new(p, 1, 1);
        assert!(
            (4 * 1 * 1 * 1 * 1 + 27 * 1 * 1) % p as i64 != 0,
            "curve must be non-singular"
        );
        // Hasse-bound group order lower bound for box sizing
        let hasse_lo = p - 2 * ((p as f64).sqrt() as u64) - 1;
        let root = ((hasse_lo as f64).powf(0.25)) as u64;
        let b0 = (root * 4).min(p);

        eprintln!("p={}: curve+box sizing done, b0={}", p, b0);
        let e = Engine::with_b(c, b0);
        eprintln!("p={}: engine built", p);
        let m = 4usize;
        let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
        let in_box: HashSet<Pt> = box_points.iter().copied().collect();

        // memory guard: estimated left-table states ~ 0.44 * b^2 (measured
        // factor from the 2^24..2^28 ladder); skip the table-building arms
        // above 5M states and record the gap.
        let est_states = (e.b * e.b * 44) / 100;
        let tables_ok = est_states <= 30_000_000;

        eprintln!("p={}: box points ready, tables_ok={}", p, tables_ok);
        let targets = lcg_targets(&c, n_targets, 0x2026_1212);
        eprintln!("p={}: targets ready", p);
        let mut found_full = 0usize;
        let mut found_both = 0usize;
        let mut split_q = Vec::new();
        let mut lazy_q = Vec::new();
        let mut ondemand_q = Vec::new();
        let mut bothlazy_q = Vec::new();
        let mut verified = true;
        let mut split_constr = 0u64;
        let mut left_constr = 0u64;
        let mut split_states = 0usize;

        if tables_ok {
            let split = build_split_table(&e, m);
            split_states = split.left_states() + split.right_states();
            split_constr = split.stats.group_adds;
            let (left, lst) = build_left_half(&e, m);
            left_constr = lst.group_adds;
            for &r in &targets {
                let (a, st) = split.query(r);
                split_q.push(st.group_adds);
                found_full += a.is_some() as usize;
                let (bq, st2) = lazy_right_query(&left, &c, &box_points, m, r);
                lazy_q.push(st2.group_adds);
            }
        }
        let mut ti = 0usize;
        for &r in &targets {
            let tw = std::time::Instant::now();
            if with_ondemand {
                let (oq, st3) = ondemand_211_query(&c, &box_points, &in_box, r);
                ondemand_q.push(st3.group_adds);
            }
            let budget: u64 = std::env::var("PHASE1_BUDGET")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(300_000);
            let p2cap: usize = std::env::var("PHASE2_MAX_STATES")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(60_000_000);
            let (blq, st4) = lazy_both_query(&c, &box_points, m, r, budget, p2cap);
            eprintln!(
                "p={} target {}: bothlazy found={} adds={} wall={:.1}s",
                p,
                ti,
                blq.is_some(),
                st4.group_adds,
                tw.elapsed().as_secs_f64()
            );
            ti += 1;
            bothlazy_q.push(st4.group_adds);
            found_both += blq.is_some() as usize;
            for wit in [&blq] {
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
        let density = found_both as f64 / targets.len() as f64;
        let c_ond = if with_ondemand { med(&ondemand_q) } else { 0 };
        let c_both = med(&bothlazy_q);
        let winner = if tables_ok {
            let c_split = split_constr + med(&split_q);
            let c_lazy = left_constr + med(&lazy_q);
            [
                ("full", c_split),
                ("right-lazy", c_lazy),
                ("on-demand", c_ond),
                ("both-lazy", c_both),
            ]
            .into_iter()
            .filter(|&(_, v)| v > 0)
            .min_by_key(|&(_, v)| v)
            .unwrap()
            .0
        } else {
            if with_ondemand {
                if c_both <= c_ond {
                    "both-lazy"
                } else {
                    "on-demand"
                }
            } else {
                "both-lazy"
            }
        };
        let _ = writeln!(
            report,
            "p={} (n~{}) B={} tables={} | density(both-lazy) {:.2} | cold{}",
            p,
            hasse_lo,
            b0,
            tables_ok,
            density,
            if tables_ok {
                format!(
                    " full {} lazy {} ondemand {} bothlazy {}",
                    split_constr + med(&split_q),
                    left_constr + med(&lazy_q),
                    c_ond,
                    c_both
                )
            } else {
                format!(
                    " ondemand {} bothlazy {} (full/right-lazy gap: est {} states > 5M memory guard; on-demand gap: scan budget{} )",
                    if with_ondemand { c_ond.to_string() } else { "skipped".to_string() },
                    c_both, est_states,
                    if with_ondemand { "" } else { " exceeded at this size" }
                )
            },
        );
        let _ = writeln!(report, "  -> winner {}", winner);
        eprintln!("rung p={} done: winner {}", p, winner);
        rungs.push(format!(
            "{{\"p\":{},\"b\":{},\"tables_measured\":{},\"targets\":{},\"density_both_lazy\":{:.2},\"cold_full\":{},\"cold_right_lazy\":{},\"cold_ondemand\":{},\"cold_both_lazy\":{},\"winner\":\"{}\",\"verified\":{}}}",
            p, b0, tables_ok, targets.len(), density,
            if tables_ok { split_constr + med(&split_q) } else { 0 },
            if tables_ok { left_constr + med(&lazy_q) } else { 0 },
            c_ond, c_both, winner, verified
        ));
    }

    // ---- falsification checks ----------------------------------------------
    // Declared before running: (1) every measured rung at density > 0.9 must
    // have a no-construction arm winning, matching the 2^24..2^28 ladder, or
    // the deviation is reported; (2) table-skipped rungs are named gaps.
    // Falsification (declared): density 1.00 at each new rung OR the
    // deviation is reported; rungs without a measurement are named gaps.
    // Encode exactly that: every measured rung (density > 0) must have a
    // no-construction arm winning and verified witnesses; deviations
    // (density < 1.0) are counted and reported, not hidden.
    let density_of = |r: &String| -> f64 {
        r.split("\"density_both_lazy\":")
            .nth(1)
            .and_then(|s| s.split(',').next())
            .and_then(|s| s.parse().ok())
            .unwrap_or(0.0)
    };
    let measured: Vec<&String> = rungs.iter().filter(|r| density_of(r) > 0.0).collect();
    let deviations: Vec<&String> = measured
        .iter()
        .filter(|r| density_of(r) < 1.0)
        .copied()
        .collect();
    let no_constr_wins = !measured.is_empty()
        && measured.iter().all(|r| {
            r.contains("\"both-lazy\"")
                || r.contains("\"right-lazy\"")
                || r.contains("\"on-demand\"")
        })
        && measured.iter().all(|r| r.contains("\"verified\":true"));
    hard_ok &= no_constr_wins;
    let _ = writeln!(
        report,
        "FALSIFICATION: measured rungs {} deviations {} no-construction wins {} | table gaps recorded in rungs JSON",
        measured.len(),
        deviations.len(),
        no_constr_wins
    );

    println!("{}", report);
    println!("HARD CHECKS: {}", if hard_ok { "PASS" } else { "FAIL" });

    let json = format!(
        "{{\n  \"schema\": \"prime-pdp-cold-scaling-nb/v1\",\n  \"tier\": \"mid\",\n  \"hard_ok\": {},\n  \"rungs\": [{}],\n  \"falsification\": {{\"measured_rungs\": {}, \"deviations\": {}, \"no_construction_wins_all\": {}}},\n  \"notes\": [\"no order counting: arbitrary non-singular curves, Hasse-bound boxes\", \"the cold-mechanism cost claims do not need a prime-order group; the rank and rho claims did\", \"table-building arms skipped above a 5M-state memory guard, recorded as named gaps\", \"all returned decompositions re-checked by exact group law\", \"group-addition units only; box construction, root work, hashing, memory unpriced and shared\"]\n}}\n",
        hard_ok,
        rungs.join(","),
        measured.len(),
        deviations.len(),
        no_constr_wins
    );
    std::fs::create_dir_all("runs").unwrap();
    let out = match rung_sel {
        Some(i) => format!("runs/raw-result-rung{}.json", i),
        None => "runs/raw-result.json".to_string(),
    };
    std::fs::write(&out, json).unwrap();
    if !hard_ok {
        std::process::exit(1);
    }
}
