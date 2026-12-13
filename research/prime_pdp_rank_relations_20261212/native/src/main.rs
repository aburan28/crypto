use prime_pdp_rank_relations::*;
use std::fmt::Write as _;

/// Build relation rows from subgroup-targeted split-table queries.
/// Returns (found, rows, query_adds, query_lookups, all_verified).
/// Targets are [k]g for k = 1..n, so the right-hand side of each row is the
/// known discrete log k; every witness is re-checked by exact group law.
fn subgroup_relations(
    c: &Curve,
    g: Pt,
    n: U,
    e: &Engine,
    split: &SplitTable,
    f: &[Pt],
    cols: usize,
) -> (usize, Vec<Vec<U>>, u64, u64, bool) {
    let mut found = 0usize;
    let mut rows: Vec<Vec<U>> = Vec::new();
    let mut q_adds = 0u64;
    let mut q_lookups = 0u64;
    let mut verified = true;
    let mut cur: Option<Pt> = None;
    for k in 1..n {
        cur = c.add(cur, Some(g));
        let Some(r) = cur else { break };
        let (ans, st) = split.query(r);
        q_adds += st.group_adds;
        q_lookups += st.table_lookups;
        if let Some(wit) = ans {
            found += 1;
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
                let idx = f.iter().position(|&x| x == *q).unwrap();
                row[idx] = m_add(row[idx], 1, n);
            }
            row[cols] = k;
            rows.push(row);
        }
    }
    (found, rows, q_adds, q_lookups, verified)
}

fn main() {
    let mut report = String::new();
    let mut hard_ok = true;
    let mut structural_json = Vec::new();
    let mut rank_json = Vec::new();
    let mut variant_json = Vec::new();

    // ---- panel 1: structural bottleneck on the small batch curves ---------
    // Rows can only come from decomposable subgroup targets, so rows_used is
    // bounded by the number of subgroup points the table decomposes. On the
    // explicit boxes of the prior studies, measure that count and the actual
    // achieved rank against the factor-base column count.
    for &(p, a, b, b0) in &[
        (101u64, 3i64, 7i64, 11u64),
        (251, 1, 9, 16),
        (1019, 5, 11, 20),
    ] {
        let c = Curve::new(p, a, b);
        let Some((n, g)) = prime_subgroup(&c) else {
            continue;
        };
        let e = Engine::with_b(c, b0);
        let f: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
        let cols = f.len();
        let split = build_split_table(&e, 4);
        let (found, rows, _, _, verified) = subgroup_relations(&c, g, n, &e, &split, &f, cols);
        hard_ok &= verified;
        let mut rank_rows = rows;
        let rank = echelon(&mut rank_rows, cols, n);
        let _ = writeln!(
            report,
            "structural p={} b={}: subgroup n={} cols={} decomposable subgroup targets {} rank {} full_rank={}",
            p, b0, n, cols, found, rank, rank == cols
        );
        structural_json.push(format!(
            "{{\"p\":{},\"b\":{},\"subgroup_order\":{},\"cols\":{},\"decomposable_subgroup_targets\":{},\"rank\":{},\"full_rank\":{}}}",
            p, b0, n, cols, found, rank, rank == cols
        ));
    }

    // ---- panel 2: main fixture, prime-order curve (whole group is ⟨g⟩) ----
    let (c, n, g) = prime_order_curve(4093).expect("prime-order fixture at p=4093");
    let b0 = 30u64;
    let e = Engine::with_b(c, b0);
    let f: Vec<Pt> = (0..e.b).flat_map(|x| e.by_x[x as usize].clone()).collect();
    let cols = f.len();
    let m = 4usize;
    let split = build_split_table(&e, m);
    let (found, mut rows, q_adds, q_lookups, verified) =
        subgroup_relations(&c, g, n, &e, &split, &f, cols);
    hard_ok &= verified;
    // The DP-subset invariant of the split found set is established on this
    // fixture by the split-table study's tests; no second full scan here.
    let mut rank_rows = rows.clone();
    let rank = echelon(&mut rank_rows, cols, n);
    let constr = split.stats.group_adds;
    let _ = writeln!(
        report,
        "rank p=4093 n={} b={} m={}: found={} rows={} cols={} rank={} full_rank={} | adds: construction={} queries={} | lookups={}",
        n, b0, m, found, rows.len(), cols, rank, rank == cols, constr, q_adds, q_lookups
    );
    hard_ok &= rank == cols;
    rank_json.push(format!(
        "{{\"p\":4093,\"prime_order\":{},\"b\":{},\"m\":{},\"cols\":{},\"found\":{},\"rows\":{},\"rank\":{},\"full_rank\":{},\"construction_adds\":{},\"query_adds\":{},\"query_lookups\":{},\"verified\":{}}}",
        n, b0, m, cols, found, rows.len(), rank, rank == cols, constr, q_adds, q_lookups, verified
    ));

    // ---- panel 3: m variants on the same fixture --------------------------
    for &mv in &[3usize, 5] {
        let split_v = build_split_table(&e, mv);
        let (found_v, rows_v, q_adds_v, q_lookups_v, verified_v) =
            subgroup_relations(&c, g, n, &e, &split_v, &f, cols);
        hard_ok &= verified_v;
        let mut rank_rows_v = rows_v.clone();
        let rank_v = echelon(&mut rank_rows_v, cols, n);
        let _ = writeln!(
            report,
            "variant p=4093 m={}: found={} rows={} cols={} rank={} full_rank={} | adds: construction={} queries={} | lookups={}",
            mv,
            found_v,
            rows_v.len(),
            cols,
            rank_v,
            rank_v == cols,
            split_v.stats.group_adds,
            q_adds_v,
            q_lookups_v
        );
        variant_json.push(format!(
            "{{\"p\":4093,\"m\":{},\"cols\":{},\"found\":{},\"rows\":{},\"rank\":{},\"full_rank\":{},\"construction_adds\":{},\"query_adds\":{},\"query_lookups\":{},\"verified\":{}}}",
            mv, cols, found_v, rows_v.len(), rank_v, rank_v == cols,
            split_v.stats.group_adds, q_adds_v, q_lookups_v, verified_v
        ));
    }

    println!("{}", report);
    println!("HARD CHECKS: {}", if hard_ok { "PASS" } else { "FAIL" });

    let json = format!(
        "{{\n  \"schema\": \"prime-pdp-rank-relations/v1\",\n  \"tier\": \"toy\",\n  \"hard_ok\": {},\n  \"structural_panel\": [{}],\n  \"rank_panel\": [{}],\n  \"variant_panel\": [{}],\n  \"notes\": [\"subgroup-targeted relation generation from the split-state table (PR #7887)\", \"targets [k]g carry their known discrete log as the row right-hand side; every witness re-checked by exact group law\", \"group-addition units only; box construction, root work, hashing, memory unpriced and shared by both arms\", \"elimination cost derived as rank x rows x (cols+1) field operations\"]\n}}\n",
        hard_ok,
        structural_json.join(","),
        rank_json.join(","),
        variant_json.join(",")
    );
    std::fs::create_dir_all("runs").unwrap();
    std::fs::write("runs/raw-result.json", json).unwrap();
    if !hard_ok {
        std::process::exit(1);
    }
}
