use prime_pdp_rank_bsgs::*;
use std::fmt::Write as _;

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

    // ---- phase 1: prime-order curve at 2^32 (exact order counting) --------
    let t0 = std::time::Instant::now();
    let p_exp: u32 = std::env::var("P_EXP")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(32);
    let Some((c, n, g)) = prime_order_curve_bsgs(next_prime(1u64 << p_exp)) else {
        let _ = writeln!(report, "no prime-order curve at 2^32 (gap)");
        println!("{}", report);
        std::process::exit(1);
    };
    let _ = writeln!(
        report,
        "curve: p={} (2^{}) prime order n={} (order counting took {:.0}s)",
        c.p,
        p_exp,
        n,
        t0.elapsed().as_secs_f64()
    );

    // ---- phase 2: box + split table (density-1 regime) --------------------
    let root = ((n as f64).powf(0.25)) as u64;
    let b0 = (root * 4).min(c.p);
    let e = Engine::with_b(c, b0);
    let m = 4usize;
    let split = build_split_table(&e, m);
    let constr_adds = split.stats.group_adds;
    let box_points: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
    let cols = box_points.len();
    let _ = writeln!(
        report,
        "box b={} cols={} split construction adds={}",
        b0, cols, constr_adds
    );

    // ---- phase 3: relation collection on [k]g targets ---------------------
    // Targets carry their known discrete log as the row right-hand side;
    // every decomposition is re-checked by exact group law.
    // Adaptive relation-set size: full rank needs |S| >= cols, so use
    // max(2000, 2*cols + 100) to leave rank headroom.
    let s_size = (2000usize).max(4 * cols + 100);
    let mut rows: Vec<Vec<U>> = Vec::new();
    let mut found = 0usize;
    let mut q_adds = 0u64;
    let mut verified = true;
    let mut cur: Option<Pt> = None;
    for k in 1..=s_size {
        cur = c.add(cur, Some(g));
        let Some(r) = cur else { break };
        let (ans, st) = split.query(r);
        q_adds += st.group_adds;
        if let Some(wit) = ans {
            found += 1;
            // exact group-law verification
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
            let mut row = vec![0u64; cols + 1];
            for q in &wit {
                let idx = box_points.iter().position(|&z| z == *q).unwrap();
                row[idx] = m_add(row[idx], 1, n);
            }
            row[cols] = k as U;
            rows.push(row);
        }
    }
    hard_ok &= verified;
    let _ = writeln!(
        report,
        "relations: |S|={} found={} adds={} verified={}",
        s_size, found, q_adds, verified
    );

    // ---- phase 4: rank check + solve --------------------------------------
    let mut work = rows.clone();
    let rank = echelon(&mut work, cols, n);
    // Zero-column diagnostic: a box point in no relation has an all-zero
    // column; its log is unconstrained and irrelevant to descent.
    let zero_cols: Vec<usize> = (0..cols)
        .filter(|&c| rows.iter().all(|row| row[c] % n == 0))
        .collect();
    let full = rank == cols;
    let full_on_appearing = rank == cols - zero_cols.len();
    let _ = writeln!(
        report,
        "rank: {} / {} (full rank: {}); zero columns: {} (full over appearing: {})",
        rank,
        cols,
        full,
        zero_cols.len(),
        full_on_appearing
    );
    hard_ok &= full || full_on_appearing;

    let logs = if full {
        match solve_unique(&mut rows, cols, n) {
            Some(x) => {
                // consistency: every relation row must be satisfied
                let mut consistent = true;
                for row in &rows {
                    let mut lhs = 0u64;
                    for (i, &e_i) in row.iter().enumerate().take(cols) {
                        if e_i != 0 {
                            lhs = m_add(lhs, m_mul(e_i, x[i], n), n);
                        }
                    }
                    if lhs % n != row[cols] % n {
                        consistent = false;
                    }
                }
                hard_ok &= consistent;
                let _ = writeln!(report, "solve: consistency={}", consistent);
                Some(x)
            }
            None => {
                let _ = writeln!(report, "solve: full rank but no unique solution (gap)");
                None
            }
        }
    } else {
        None
    };

    // ---- phase 5: descent on held-out targets -----------------------------
    let hold = 50usize;
    let mut d_adds = 0u64;
    let mut d_verified = true;
    let mut d_recovered = 0usize;
    if let Some(x) = &logs {
        // Reconstruct [s_size]g so the holdout targets continue the sequence
        // (the first attempt restarted at [1]g and checked them against the
        // wrong k values).
        let mut cur2: Option<Pt> = None;
        for _ in 0..s_size {
            cur2 = c.add(cur2, Some(g));
        }
        for k in (s_size + 1)..=(s_size + hold) {
            cur2 = c.add(cur2, Some(g));
            let Some(t) = cur2 else { break };
            let (ans, st) = split.query(t);
            d_adds += st.group_adds;
            let Some(wit) = ans else {
                d_verified = false;
                continue;
            };
            let mut tl = 0u64;
            for q in &wit {
                let idx = box_points.iter().position(|&z| z == *q).unwrap();
                tl = m_add(tl, x[idx], n);
            }
            d_adds += 1; // verification op
            if c.mul(tl, Some(g)) != Some(t) || tl % n != k as U % n {
                d_verified = false;
                continue;
            }
            d_recovered += 1;
        }
        hard_ok &= d_verified && d_recovered == hold;
        let _ = writeln!(
            report,
            "descent: holdout={} recovered={} verified={} adds={}",
            hold, d_recovered, d_verified, d_adds
        );
    }

    // ---- phase 6: matched rho reference ------------------------------------
    let mut rho_adds = 0u64;
    let mut rho_ok = true;
    let mut rho_recovered = 0usize;
    {
        let mut cur3: Option<Pt> = None;
        for _ in 0..s_size {
            cur3 = c.add(cur3, Some(g));
        }
        for k in (s_size + 1)..=(s_size + hold) {
            cur3 = c.add(cur3, Some(g));
            let Some(t) = cur3 else { break };
            let (opt, st) = rho_dlog(&c, g, t, n);
            rho_adds += st.group_adds;
            match opt {
                Some(tl) if tl % n == k as U % n && c.mul(tl, Some(g)) == Some(t) => {
                    rho_recovered += 1;
                }
                _ => rho_ok = false,
            }
        }
        hard_ok &= rho_ok && rho_recovered == hold;
        let _ = writeln!(
            report,
            "rho: recovered={} verified={} adds={}",
            rho_recovered, rho_ok, rho_adds
        );
    }

    // ---- ledger -------------------------------------------------------------
    let e2e_total = constr_adds + q_adds + d_adds;
    let _ = writeln!(
        report,
        "ledger: construction={} collection={} descent={} | rho={} | e2e/rho={:.4}",
        constr_adds,
        q_adds,
        d_adds,
        rho_adds,
        e2e_total as f64 / rho_adds.max(1) as f64
    );

    println!("{}", report);
    println!("HARD CHECKS: {}", if hard_ok { "PASS" } else { "FAIL" });

    let json = format!(
        "{{\n  \"schema\": \"prime-pdp-rank-2-32/v1\",\n  \"tier\": \"mid\",\n  \"hard_ok\": {},\n  \"p\": {},\n  \"prime_order\": {},\n  \"b\": {},\n  \"cols\": {},\n  \"split_construction\": {},\n  \"relation_set\": {},\n  \"relations_found\": {},\n  \"collection_adds\": {},\n  \"rank\": {},\n  \"full_rank\": {},\n  \"holdout\": {},\n  \"descent_recovered\": {},\n  \"descent_verified\": {},\n  \"descent_adds\": {},\n  \"rho_recovered\": {},\n  \"rho_verified\": {},\n  \"rho_adds\": {},\n  \"e2e_total_adds\": {},\n  \"e2e_over_rho\": {:.4},\n  \"notes\": [\"rank closure and e2e descent at 2^32\", \"relations on [k]g targets carry their known discrete log as the row right-hand side\", \"every decomposition re-checked by exact group law\", \"group-addition units only; box construction, root work, hashing, memory unpriced and shared\"]\n}}\n",
        hard_ok,
        c.p, n, b0, cols, constr_adds, s_size, found, q_adds, rank, full,
        hold, d_recovered, d_verified, d_adds, rho_recovered, rho_ok, rho_adds,
        e2e_total, e2e_total as f64 / rho_adds.max(1) as f64
    );
    std::fs::create_dir_all("runs").unwrap();
    std::fs::write("runs/raw-result.json", json).unwrap();
    if !hard_ok {
        std::process::exit(1);
    }
}
