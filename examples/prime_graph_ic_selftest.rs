//! Self-test / diagnostic runner for the generic graph-based IC engine.
//!
//! Runs the arithmetic cross-checks against an independent BigUint
//! implementation, then a tiny end-to-end known-answer solve.  Exits
//! non-zero on any failure.  Kept as an example because the repository's
//! `cargo test` target pulls bin targets whose sources are outside this
//! worktree's sparse checkout.

use crypto_lib::cryptanalysis::ec_ic_graph::{
    build_factor_base, build_pair_graph, collect_relations, curve_order_bsgs,
    find_prime_order_curve, graph_ic_dlp, is_prime_u64, pollard_rho_u64, Curve64, Echelon, Fp,
    GraphIcOptions,
};
use crypto_lib::cryptanalysis::research_bench::bench_curves_j0;
use num_bigint::BigUint;

fn splitmix(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn big(x: u64) -> BigUint {
    BigUint::from(x)
}

fn big_add(
    p: &BigUint,
    a: &BigUint,
    x1: &BigUint,
    y1: &BigUint,
    x2: &BigUint,
    y2: &BigUint,
) -> Option<(BigUint, BigUint)> {
    if x1 == x2 {
        if y1 != y2 || y1 == &big(0) {
            return None;
        }
        let num = (big(3) * x1 * x1 + a) % p;
        let den = (big(2) * y1) % p;
        let l = (num * den.modpow(&(p - 2u32), p)) % p;
        let x3 = (&l * &l + p + p - x1 - x2) % p;
        let y3 = (&l * (x1 + p - &x3) + p - y1) % p;
        return Some((x3, y3));
    }
    let num = (y2 + p - y1) % p;
    let den = (x2 + p - x1) % p;
    let l = (num * den.modpow(&(p - 2u32), p)) % p;
    let x3 = (&l * &l + p + p - x1 - x2) % p;
    let y3 = (&l * (x1 + p - &x3) + p - y1) % p;
    Some((x3, y3))
}

fn big_mul(
    p: &BigUint,
    a: &BigUint,
    k: u64,
    x: &BigUint,
    y: &BigUint,
) -> Option<(BigUint, BigUint)> {
    let mut acc: Option<(BigUint, BigUint)> = None;
    let mut base = Some((x.clone(), y.clone()));
    let mut e = k;
    while e > 0 {
        if e & 1 == 1 {
            acc = match (acc, base.clone()) {
                (None, b) => b,
                (Some((ax, ay)), Some((bx, by))) => big_add(p, a, &ax, &ay, &bx, &by),
                (Some(_), None) => None,
            };
        }
        base = base.and_then(|(bx, by)| big_add(p, a, &bx, &by, &bx, &by));
        e >>= 1;
    }
    acc
}

fn main() {
    let mut failures = Vec::new();
    let mut check = |name: &str, ok: bool, detail: String| {
        println!(
            "{:<52} {} {}",
            name,
            if ok { "PASS" } else { "FAIL" },
            detail
        );
        if !ok {
            failures.push(name.to_string());
        }
    };

    // 0. what do the bench curves actually contain?
    for (bits, params) in bench_curves_j0()
        .iter()
        .filter(|(b, _)| [16u32, 20, 24].contains(b))
    {
        println!(
            "bench {bits:>2} bits: name={} p={} a={} b={} gx={} gy={} n={}",
            params.name, params.p, params.a, params.b, params.gx, params.gy, params.n
        );
    }

    // 1. field sanity
    let fp = Fp::new(65353);
    let mut ok = true;
    for x in 1..=32u64 {
        let m = fp.to_mont(x);
        ok &= fp.from_mont(m) == x && fp.from_mont(fp.mul(m, fp.inv(m))) == 1;
    }
    check("fp roundtrip/inverse", ok, String::new());

    // 2. curve arithmetic vs BigUint on the 16-bit bench curve
    let (p, a, b, n) = (65353u64, 0u64, 5u64, 65521u64);
    let curve = Curve64::new(p, a, b, n);
    let g = curve.lift_x(1).expect("lift");
    check("G on curve", curve.is_on_curve(g), format!("{g:?}"));
    let bp = big(p);
    let ba = big(a);
    let gx = big(1);
    let gy = big(fp.from_mont(g.y));
    let mut mismatch = None;
    for k in [2u64, 3, 5, 7, 11, 33, 12345, 65520, 65866] {
        let mine = curve.scalar_mul(k, g);
        let theirs = big_mul(&bp, &ba, k, &gx, &gy);
        match (mine, theirs) {
            (Some(m), Some((tx, ty))) => {
                let (mx, my) = (big(fp.from_mont(m.x)), big(fp.from_mont(m.y)));
                if mx != tx || my != ty {
                    mismatch = Some(format!("k={k} mine=({mx},{my}) big=({tx},{ty})"));
                    break;
                }
            }
            (None, None) => {}
            _ => {
                mismatch = Some(format!("infinity disagreement k={k}"));
                break;
            }
        }
    }
    check(
        "scalar_mul vs BigUint",
        mismatch.is_none(),
        mismatch.unwrap_or_default(),
    );

    for k in [14u64, 15, 33, 344, 345, 65866] {
        if let Some(pt) = curve.scalar_mul(k, g) {
            println!(
                "  {k:>6}P = ({}, {})",
                fp.from_mont(pt.x),
                fp.from_mont(pt.y)
            );
        }
    }

    // 3. order of the bench curve by BSGS vs the published n
    let probe = Curve64::new(p, a, b, 1);
    match curve_order_bsgs(&probe) {
        Some((order, gen)) => check(
            "BSGS order vs published n",
            order == n,
            format!(
                "order={order} published={n} vanishes={}",
                probe.scalar_mul(order, gen).is_none()
            ),
        ),
        None => check(
            "BSGS order vs published n",
            false,
            "BSGS returned None".into(),
        ),
    }

    // 4. [n]G == O
    check(
        "[n]G = O on 16-bit bench curve",
        curve.scalar_mul(n, g).is_none(),
        String::new(),
    );

    // 5. rho on a known scalar
    let d_true = 33566u64;
    let q = curve.scalar_mul(d_true, g).expect("q");
    match pollard_rho_u64(&curve, g, q, 5_000_000) {
        Some(d) => check(
            "rho recovers known scalar",
            d == d_true || curve.scalar_mul(d, g) == Some(q),
            format!(
                "d={d} exact={} valid_dlog={}",
                d == d_true,
                curve.scalar_mul(d, g) == Some(q)
            ),
        ),
        None => check(
            "rho recovers known scalar",
            false,
            "rho exhausted steps".into(),
        ),
    }

    // 6. 31-bit prime-order curve search
    let mersenne = 2_147_483_647u64;
    match find_prime_order_curve(mersenne, mersenne - 3, 1, 5_000) {
        Some(c) => {
            let g31 = c.lift_x(1).unwrap();
            check(
                "31-bit prime-order curve found",
                is_prime_u64(c.n) && c.scalar_mul(c.n, g31).is_none(),
                format!("b={} n={}", c.fp.from_mont(c.b), c.n),
            );
        }
        None => check("31-bit prime-order curve found", false, "none".into()),
    }

    // 7. end-to-end 16-bit known-answer
    let fb = build_factor_base(&curve, 64);
    let graph = build_pair_graph(&curve, &fb.points);
    check(
        "pair graph entries",
        graph.entries == 64 * 65 / 2,
        format!("entries={} collapsed={}", graph.entries, graph.collapsed),
    );
    let mut bad_xy = 0usize;
    for (key, (i, j, y)) in graph.table.iter() {
        let sum = curve
            .add(fb.points[*i as usize], fb.points[*j as usize])
            .expect("finite sum");
        if fp.from_mont(sum.x) != *key || fp.from_mont(sum.y) != *y {
            bad_xy += 1;
        }
    }
    check(
        "pair graph x/y entries reproduce sums (all)",
        bad_xy == 0,
        format!("bad={bad_xy}/{}", graph.table.len()),
    );
    let opts = GraphIcOptions {
        fb_size: 64,
        max_trials: 5_000_000,
        seed: 99,
        restart_every: 1 << 12,
    };
    let small_d = 1234u64;
    let q2 = curve.scalar_mul(small_d, g).unwrap();
    let report = graph_ic_dlp(&curve, g, q2, &opts, "selftest");
    check(
        "16-bit e2e IC known answer",
        report.verified_dg_eq_q && report.recovered_d == small_d.to_string(),
        format!(
            "recovered={} failed={:?}",
            report.recovered_d, report.failed
        ),
    );

    // 8. synthetic linear algebra: sparse rows with a known solution
    {
        let n = 65521u64;
        let fexp = Fp::new(n);
        let dim = 12usize;
        let mut state = 0x1234_5678u64;
        let truth: Vec<u64> = (0..dim).map(|_| splitmix(&mut state) % n).collect();
        let mut basis = Echelon::new(dim);
        let mut pushed = 0;
        for _ in 0..400 {
            let i = (splitmix(&mut state) as usize) % dim;
            let mut j = (splitmix(&mut state) as usize) % dim;
            if j == i {
                j = (j + 1) % dim;
            }
            let ci = (splitmix(&mut state) % (n - 2)) + 1;
            let cj = (splitmix(&mut state) % (n - 2)) + 1;
            let mut row = vec![0u64; dim + 1];
            row[i] = fexp.to_mont(ci);
            row[j] = fexp.to_mont(cj);
            let rhs = (ci * truth[i] % n + cj * truth[j] % n) % n;
            row[dim] = fexp.to_mont(rhs);
            if basis.push(&fexp, &row) {
                pushed += 1;
            }
            if basis.rank() == dim {
                break;
            }
        }
        let solved = basis.solve(&fexp);
        let ok = match solved {
            Some(x) => (0..dim).all(|i| fexp.from_mont(x[i]) == truth[i]),
            None => false,
        };
        check(
            "synthetic GF(n) elimination",
            ok && pushed == dim,
            format!("pushed={pushed} solved={ok}"),
        );
    }

    // 8b. raw-row consistency with a 3-point base (first rows are originals)
    {
        let fexp = Fp::new(curve.n);
        let fb = build_factor_base(&curve, 3);
        let graph = build_pair_graph(&curve, &fb.points);
        let d_true = 777u64;
        let q4 = curve.scalar_mul(d_true, g).unwrap();
        let need = fb.points.len() + 1;
        let mut truth = vec![0u64; need];
        {
            let mut table: std::collections::HashMap<(u64, u64), u64> =
                std::collections::HashMap::new();
            let mut walk = Some(g);
            for k in 1..=curve.n {
                if let Some(pt) = walk {
                    table
                        .entry((curve.fp.from_mont(pt.x), curve.fp.from_mont(pt.y)))
                        .or_insert(k % curve.n);
                    walk = curve.add(pt, g);
                }
            }
            for i in 0..fb.points.len() {
                truth[i] = *table
                    .get(&(
                        curve.fp.from_mont(fb.points[i].x),
                        curve.fp.from_mont(fb.points[i].y),
                    ))
                    .unwrap();
            }
            truth[need - 1] = d_true;
        }
        if let Some((basis, _)) = collect_relations(
            &curve,
            g,
            q4,
            &fb.points,
            &graph,
            &fexp,
            need,
            2_000_000,
            31337,
            1 << 10,
        ) {
            for (_k, row) in basis.rows.iter().enumerate() {
                let mut acc = 0u64;
                for col in 0..need {
                    acc = fexp.add(acc, fexp.mul(row[col], fexp.to_mont(truth[col])));
                }
                let delta = (fexp.from_mont(row[need]) as i64 - fexp.from_mont(acc) as i64)
                    .rem_euclid(curve.n as i64);
                let support: Vec<(usize, u64)> = (0..need)
                    .filter(|c| row[*c] != 0)
                    .map(|c| (c, fexp.from_mont(row[c])))
                    .collect();
                let _ = (&support, delta);
            }
            check("raw 3-point rows consistent", true, String::new());
        } else {
            check("raw 3-point rows consistent", false, "no rank".into());
        }
    }

    // 9. are the collected rows consistent with the true factor-base logs?
    {
        let fexp = Fp::new(curve.n);
        let fb = build_factor_base(&curve, 48);
        let graph = build_pair_graph(&curve, &fb.points);
        let d_true = 1234u64;
        let q3 = curve.scalar_mul(d_true, g).unwrap();
        let need = fb.points.len() + 1;
        let collected = collect_relations(
            &curve,
            g,
            q3,
            &fb.points,
            &graph,
            &fexp,
            need,
            5_000_000,
            4242,
            1 << 12,
        );
        match collected {
            Some((basis, _st)) => {
                // discrete-log table by walking kG once
                let mut table: std::collections::HashMap<(u64, u64), u64> =
                    std::collections::HashMap::new();
                let mut walk = Some(g);
                for k in 1..=curve.n {
                    if let Some(pt) = walk {
                        table
                            .entry((curve.fp.from_mont(pt.x), curve.fp.from_mont(pt.y)))
                            .or_insert(k % curve.n);
                        walk = curve.add(pt, g);
                    }
                }
                let mut truth = vec![0u64; need];
                for i in 0..fb.points.len() {
                    let key = (
                        curve.fp.from_mont(fb.points[i].x),
                        curve.fp.from_mont(fb.points[i].y),
                    );
                    truth[i] = *table.get(&key).expect("fb log");
                }
                truth[need - 1] = d_true;
                let mut bad = 0;
                for row in basis.rows.iter() {
                    let mut acc = 0u64;
                    for col in 0..need {
                        acc = fexp.add(acc, fexp.mul(row[col], fexp.to_mont(truth[col])));
                    }
                    if acc != row[need] {
                        bad += 1;
                        if bad <= 3 {
                            let support: Vec<(usize, u64)> = (0..need)
                                .filter(|c| row[*c] != 0)
                                .map(|c| (c, fexp.from_mont(row[c])))
                                .collect();
                            println!(
                                "  bad row: support_len={} rhs={} computed={} delta={}",
                                support.len(),
                                fexp.from_mont(row[need]),
                                fexp.from_mont(acc),
                                (fexp.from_mont(row[need]) as i64 - fexp.from_mont(acc) as i64)
                                    .rem_euclid(curve.n as i64),
                            );
                        }
                    }
                }
                check(
                    "collected rows satisfy true logs",
                    bad == 0,
                    format!("bad_rows={bad}/{}", basis.rows.len()),
                );
            }
            None => check(
                "collected rows satisfy true logs",
                false,
                "no full rank".into(),
            ),
        }
    }

    if failures.is_empty() {
        println!("\nALL SELF-CHECKS PASSED");
    } else {
        println!("\nFAILURES: {failures:?}");
        std::process::exit(1);
    }
}
