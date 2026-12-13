use prime_pdp_e2e_solve::*;
use std::collections::BTreeSet;
use std::fmt::Write as _;

fn main() {
    let mut report = String::new();
    let mut hard_ok = true;

    // Fixture: the p=4093 prime-order curve of the rank study (whole group
    // is the prime subgroup), box b=30, m=4.
    let (c, n, g) = prime_order_curve(4093).expect("prime-order fixture at p=4093");
    let b0 = 30u64;
    let m = 4usize;
    let e = Engine::with_b(c, b0);
    let f: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
    let cols = f.len();

    // ---- phase 1: construction (split-state table) ------------------------
    let split = build_split_table(&e, m);
    let constr_adds = split.stats.group_adds;

    // ---- phase 2: relation collection on S = [1..200] ---------------------
    // Pre-registered rule: if the relation matrix does not reach full rank,
    // double |S| and repeat; holdout is the complement of the final S.
    let mut s_size = 200usize;
    let mut rows: Vec<Vec<U>> = Vec::new();
    let mut q_adds = 0u64;
    let mut q_lookups = 0u64;
    let mut found = 0usize;
    let mut rank = 0usize;
    let mut verified_rel = true;
    let mut x: Option<Vec<U>> = None;
    loop {
        rows.clear();
        q_adds = 0;
        q_lookups = 0;
        found = 0;
        let mut cur: Option<Pt> = None;
        for k in 1..=s_size {
            cur = c.add(cur, Some(g));
            let Some(r) = cur else { break };
            let (ans, st) = split.query(r);
            q_adds += st.group_adds;
            q_lookups += st.table_lookups;
            if let Some(wit) = ans {
                found += 1;
                let mut row = vec![0u64; cols + 1];
                for q in &wit {
                    let idx = f.iter().position(|&z| z == *q).unwrap();
                    row[idx] = m_add(row[idx], 1, n);
                }
                row[cols] = k as U;
                rows.push(row);
            }
        }
        let mut work = rows.clone();
        let rk = echelon(&mut work, cols, n);
        rank = rk;
        if rank == cols {
            x = solve_unique(&mut rows, cols, n);
            break;
        }
        s_size *= 2;
        assert!(
            (s_size as U) <= n - 1,
            "relation set exhausted without full rank"
        );
    }
    let logs = x.expect("full-rank system must solve uniquely");

    // consistency: every relation row must be satisfied by the solved logs
    for row in &rows {
        let mut lhs = 0u64;
        for (i, &zi) in row.iter().enumerate().take(cols) {
            if zi != 0 {
                lhs = m_add(lhs, m_mul(zi, logs[i], n), n);
            }
        }
        if lhs % n != row[cols] % n {
            verified_rel = false;
        }
    }
    hard_ok &= verified_rel && rank == cols;
    let _ = writeln!(
        report,
        "relation collection: |S|={} found={}/{} rank={}/{} consistency={}",
        s_size, found, s_size, rank, cols, verified_rel
    );

    // ---- phase 3: descent on held-out targets -----------------------------
    let in_s: BTreeSet<U> = (1..=s_size as U).collect();
    let mut holdout = Vec::new();
    let mut cur: Option<Pt> = None;
    for k in 1..n {
        cur = c.add(cur, Some(g));
        let Some(r) = cur else { break };
        if !in_s.contains(&k) {
            holdout.push((k, r));
        }
    }
    let mut d_adds = 0u64;
    let mut d_lookups = 0u64;
    let mut d_verified = true;
    let mut recovered = 0usize;
    for &(k, t) in &holdout {
        let (ans, st) = split.query(t);
        d_adds += st.group_adds;
        d_lookups += st.table_lookups;
        let Some(wit) = ans else {
            d_verified = false;
            continue;
        };
        let mut tl = 0u64;
        for q in &wit {
            let idx = f.iter().position(|&z| z == *q).unwrap();
            tl = m_add(tl, logs[idx], n);
        }
        // verification op, counted as one group-addition equivalent
        d_adds += 1;
        if c.mul(tl, Some(g)) != Some(t) {
            d_verified = false;
            continue;
        }
        if tl % n != k % n {
            d_verified = false;
            continue;
        }
        recovered += 1;
    }
    hard_ok &= d_verified && recovered == holdout.len();
    let _ = writeln!(
        report,
        "descent: holdout={} recovered={} verified={} | adds={} lookups={}",
        holdout.len(),
        recovered,
        d_verified,
        d_adds,
        d_lookups
    );

    // ---- phase 4: matched rho reference on the same held-out targets ------
    let mut rho_adds = 0u64;
    let mut rho_ok = true;
    let mut rho_recovered = 0usize;
    for &(k, t) in &holdout {
        // standard retry: a degenerate collision (b1 == b2 mod n) gives no
        // scalar, so retry from perturbed starts; every attempt is charged.
        let mut solved = false;
        for j in 0..8u64 {
            let (x0, a0, b0) = if j == 0 {
                (Some(g), 1u64, 0u64)
            } else {
                match c.mul(j, Some(g)) {
                    Some(base) => match c.add(Some(base), Some(t)) {
                        Some(p) => (Some(p), j, 1u64),
                        None => (None, j, 1u64),
                    },
                    None => (None, j, 1u64),
                }
            };
            let (opt, st) = rho_dlog_from(&c, g, t, n, x0, a0, b0);
            rho_adds += st.group_adds;
            if let Some(tl) = opt {
                if tl % n == k % n && c.mul(tl, Some(g)) == Some(t) {
                    rho_recovered += 1;
                    solved = true;
                    break;
                }
            }
        }
        if !solved {
            rho_ok = false;
        }
    }
    hard_ok &= rho_ok && rho_recovered == holdout.len();
    let _ = writeln!(
        report,
        "rho reference: recovered={} verified={} adds={}",
        rho_recovered, rho_ok, rho_adds
    );

    // ---- cost ledger ------------------------------------------------------
    // Linear algebra is not counted inside solve_unique/echelon here; report
    // the derived field-operation estimate, labeled.
    let la_ops_derived = (rank as u64) * (rows.len() as u64) * ((cols + 1) as u64);
    let e2e_total = constr_adds + q_adds + d_adds;
    let rho_total = rho_adds;
    let ratio = e2e_total as f64 / rho_total as f64;
    let _ = writeln!(
        report,
        "ledger: construction={} collection={} descent={} | rho={} | e2e/rho={:.3} | linear algebra ~{} field ops (derived)",
        constr_adds, q_adds, d_adds, rho_total, ratio, la_ops_derived
    );
    let _ = writeln!(
        report,
        "cold single target: rho ~ {} adds (sqrt(n) scale); e2e one-time ~ {} adds (warm only)",
        rho_total / holdout.len() as u64,
        e2e_total - d_adds
    );

    println!("{}", report);
    println!("HARD CHECKS: {}", if hard_ok { "PASS" } else { "FAIL" });

    let json = format!(
        "{{\n  \"schema\": \"prime-pdp-e2e-solve/v1\",\n  \"tier\": \"toy\",\n  \"hard_ok\": {},\n  \"fixture\": {{\"p\":4093,\"prime_order\":{},\"b\":{},\"m\":{},\"cols\":{}}},\n  \"relation_set_size\": {},\n  \"relations_found\": {},\n  \"rank\": {},\n  \"consistency\": {},\n  \"holdout_count\": {},\n  \"recovered\": {},\n  \"descent_verified\": {},\n  \"rho_recovered\": {},\n  \"cost\": {{\"construction_adds\":{},\"collection_adds\":{},\"collection_lookups\":{},\"descent_adds\":{},\"descent_lookups\":{},\"rho_adds\":{},\"e2e_total_adds\":{},\"e2e_over_rho\":{:.3},\"linear_algebra_field_ops_derived\":{}}},\n  \"notes\": [\"end-to-end discrete-log recovery from the full-rank split-table relation source\", \"held-out targets are the complement of the relation set S; every recovered scalar checked against [t]g == target and t == k mod n\", \"group-addition units; linear algebra reported as derived field ops; verification counted as one addition equivalent per target\", \"rho reference: deterministic additive-multiplicative walk on the same subgroup and targets\"]\n}}\n",
        hard_ok,
        n, b0, m, cols,
        s_size, found, rank, verified_rel,
        holdout.len(), recovered, d_verified, rho_recovered,
        constr_adds, q_adds, q_lookups, d_adds, d_lookups, rho_total, e2e_total, ratio, la_ops_derived
    );
    std::fs::create_dir_all("runs").unwrap();
    std::fs::write("runs/raw-result.json", json).unwrap();
    if !hard_ok {
        std::process::exit(1);
    }
}
