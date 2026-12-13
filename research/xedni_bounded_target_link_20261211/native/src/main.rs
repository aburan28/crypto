//! Driver for the bounded prescribed-lift target-link prototype.
//!
//! Runs the demonstrations of `lib.rs` in order, prints a human-readable
//! report, and writes `runs/raw-result.json`. Exact arithmetic only; toy
//! tier; no attack, speed, or rho claim.

use std::fmt::Write as _;
use xedni_bounded_target_link::*;

fn main() {
    let mut rep = String::new();
    let mut json = String::new();

    // ------------------------------------------------------------------
    // 1. Hand-verified fixture (IDEA-20261016-3fe347): (A,B)=(5,3),
    //    S=(-1,1), P=2S=(1,3), Q=3S=(-4,2), 3P-2Q=O.
    // ------------------------------------------------------------------
    let curve = RatCurve::new(5, 3);
    let s = Some(RatPt { x: Fract::from_i128(-1), y: Fract::from_i128(1) });
    assert!(curve.on_curve(&s), "S on curve");
    let p = curve.dbl(s.as_ref().unwrap()).unwrap();
    let q = curve.add(&s, &Some(p.clone())).unwrap();
    let f_minus = 5 + 2 * 1 - 2 * 3; // = 1 = c^2, silent event
    let f_plus = 5 + 2 * 1 + 2 * 3; // = 13 = D
    let three_p = curve.mul(3, &Some(p.clone())).unwrap();
    let two_q = curve.mul(2, &Some(q.clone())).unwrap();
    let fixture_ok = three_p == two_q;
    let _ = writeln!(
        rep,
        "[1] fixture (A,B)=(5,3): S=(-1,1) on curve; P=2S=({},{})",
        p.x, p.y
    );
    let _ = writeln!(rep, "    Q=3S=({},{}) on curve; 3P-2Q=O: {}", q.x, q.y, fixture_ok);
    let _ = writeln!(
        rep,
        "    f_minus={} (silent: square c^2, not prime -> lemma inapplicable), f_plus={} (D prime)",
        f_minus, f_plus
    );

    // ------------------------------------------------------------------
    // 2. Bounded dependence search on the fixture, bound 8.
    // ------------------------------------------------------------------
    let found = bounded_dependence_search(&curve, &Some(p.clone()), &Some(q.clone()), 8);
    let prim: Vec<(i64, i64)> =
        found.iter().filter(|t| t.2).map(|t| (t.0, t.1)).collect();
    let _ = writeln!(
        rep,
        "[2] bounded search (bound 8) on (P,Q): {} relations, primitive: {:?}",
        found.len(),
        prim
    );

    // ------------------------------------------------------------------
    // 3. Planted control (H-XEDN-4a5b50 reproduction_check): Q=[2]P must be
    //    recognized as dependent.
    // ------------------------------------------------------------------
    let q2 = curve.mul(2, &Some(p.clone())).unwrap();
    let found2 = bounded_dependence_search(&curve, &Some(p.clone()), &Some(q2), 8);
    let planted_ok = found2.iter().any(|&(a, b, _)| (a == 2 && b == -1) || (a == -2 && b == 1));
    let _ = writeln!(
        rep,
        "[3] planted control Q=[2]P: recognized dependent (2,-1): {}",
        planted_ok
    );

    // ------------------------------------------------------------------
    // 4. Silent-cell generator (G1/G2): enumerate the family, verify each
    //    cell's dependency 3P-2Q=O and the bounded search result.
    // ------------------------------------------------------------------
    let cells = silent_cell_generator(6, 61);
    let mut cell_reports = Vec::new();
    let mut cells_ok = 0usize;
    for cell in cells.iter() {
        let c = RatCurve::new(cell.a, cell.b);
        let sx = if cell.family == 1 { -1 } else { 1 };
        let sp = Some(RatPt { x: Fract::from_i64(sx), y: Fract::from_i64(cell.c) });
        let Some(pp) = c.dbl(sp.as_ref().unwrap()) else { continue };
        let qq = c.add(&sp, &Some(pp.clone())).unwrap();
        let dep = c.mul(3, &Some(pp.clone())) == c.mul(2, &Some(qq.clone()));
        let sr = bounded_dependence_search(&c, &Some(pp.clone()), &Some(qq.clone()), 8);
        let has_rel = sr.iter().any(|&(a, b, _)| a == 3 && b == -2);
        if dep && has_rel {
            cells_ok += 1;
        }
        if cell_reports.len() < 8 {
            cell_reports.push(format!(
                "family{} (A,B,c,s,w)=({},{},{},{},{}) D={} f_minus={} f_plus={} dep={} search(3,-2)={}",
                cell.family, cell.a, cell.b, cell.c, cell.s, cell.w, cell.d,
                cell.f_minus, cell.f_plus, dep, has_rel
            ));
        }
    }
    let _ = writeln!(
        rep,
        "[4] silent-cell generator (c<=6, B<=61): {} cells, {} certified dependent with (3,-2) in bound 8",
        cells.len(),
        cells_ok
    );
    for line in &cell_reports {
        let _ = writeln!(rep, "    {}", line);
    }

    // ------------------------------------------------------------------
    // 5. Lemma-configuration search (H-XEDN-0ea2b6) + negative control:
    //    prescribed pairs with f_plus, f_minus distinct positive primes are
    //    certified independent; the bounded search must find nothing.
    // ------------------------------------------------------------------
    let cfgs = lemma_configs();
    let mut neg_total_relations = 0usize;
    let mut neg_checked = 0usize;
    let mut cfg_lines = Vec::new();
    for cfg in cfgs.iter() {
        let c = RatCurve::new(cfg.a, cfg.b);
        let pp = Some(RatPt {
            x: Fract::from_i64(cfg.s * cfg.s),
            y: Fract::from_i64(cfg.s * cfg.w),
        });
        let mut qs = Vec::new();
        for t in 1..=30 {
            if let Some(qq) = prescribed_q(cfg, t) {
                if c.on_curve(&Some(qq.clone())) {
                    qs.push(qq);
                }
            }
        }
        let mut rels = 0usize;
        for qq in &qs {
            let sr = bounded_dependence_search(&c, &pp, &Some(qq.clone()), 8);
            rels += sr.len();
            neg_checked += 1;
        }
        neg_total_relations += rels;
        if cfg_lines.len() < 6 && !qs.is_empty() {
            cfg_lines.push(format!(
                "(A,B,s,w)=({},{},{},{}) f+={} f-={} prescribed Qs={} relations_found={}",
                cfg.a, cfg.b, cfg.s, cfg.w, cfg.f_plus, cfg.f_minus, qs.len(), rels
            ));
        }
    }
    let _ = writeln!(
        rep,
        "[5] lemma configs found: {} (box s<=8, w<=30, B=+-primes<=13); negative control: {} prescribed (P,Q) pairs checked, {} relations within bound 8 (expect 0)",
        cfgs.len(),
        neg_checked,
        neg_total_relations
    );
    for line in &cfg_lines {
        let _ = writeln!(rep, "    {}", line);
    }

    // ------------------------------------------------------------------
    // 6. F_353 census on the frozen source curve y^2 = x(x^2 - x + 16):
    //    group order, C1 controls, F1, C3, faithful-pair count.
    // ------------------------------------------------------------------
    let fpc = FpCurve::new(353, -1, 16);
    let (n_affine, pts) = enumerate_fp(&fpc);
    let n = n_affine + 1;
    let hist1 = FpPt { x: 9, y: 63 };
    let hist2 = FpPt { x: 17, y: 183 };
    let c1_ok = fpc.on_curve(&hist1) && fpc.on_curve(&hist2)
        && legendre(9, 353) == 1 && legendre(17, 353) == 1
        && legendre(353 - 9, 353) == 1 && legendre(353 - 17, 353) == 1;
    let mut f1_violations = 0u64;
    let mut c3_count = 0u64;
    let mut odd_pts: Vec<FpPt> = Vec::new();
    for pt in pts.iter() {
        let ord = point_order(&fpc, pt, n);
        if pt.y == 0 {
            continue;
        }
        let chi = legendre(pt.x, 353);
        if ord % 2 == 1 {
            odd_pts.push(*pt);
            if chi != 1 {
                f1_violations += 1;
            }
        } else if chi == -1 {
            c3_count += 1;
        }
    }
    // Faithful ordered pairs: both odd order, distinct x (=> P+Q affine),
    // y nonzero already enforced.
    let mut faithful_ordered = 0u64;
    for i in 0..odd_pts.len() {
        for j in 0..odd_pts.len() {
            if i != j && odd_pts[i].x != odd_pts[j].x {
                faithful_ordered += 1;
            }
        }
    }
    // Factor the group order.
    let mut mm = n;
    let mut fac = String::new();
    for d in 2..=(mm as f64).sqrt() as u64 + 1 {
        while mm % d == 0 {
            let _ = write!(fac, "{}", d);
            mm /= d;
            if mm > 1 {
                let _ = write!(fac, " * ");
            }
        }
        if d > mm {
            break;
        }
    }
    if mm > 1 {
        let _ = write!(fac, "{}", mm);
    }
    let _ = writeln!(
        rep,
        "[6] F_353 census on y^2=x(x^2-x+16): #E(F_353) = {} = {}",
        n, fac
    );
    let _ = writeln!(
        rep,
        "    C1 historical pair (9,63),(17,183): on_curve and +-x residues all +1: {}",
        c1_ok
    );
    let _ = writeln!(
        rep,
        "    F1 odd-order points with nonsquare x: {} (expect 0); C3 even-order nonresidue-x points: {} (expect > 0)",
        f1_violations, c3_count
    );
    let _ = writeln!(
        rep,
        "    odd-order affine points: {}; faithful ordered pairs (odd, distinct x): {}",
        odd_pts.len(),
        faithful_ordered
    );

    // ------------------------------------------------------------------
    // 7. Target-link reduction: fixture relation 3P-2Q=O over Q reduced mod
    //    353 (good reduction: delta = 16*B^2*D = 16*9*13 = 1872, and
    //    353 does not divide 1872). Extract m with Q = [m]P over F_353 and
    //    verify.
    // ------------------------------------------------------------------
    let delta_ok = (16u64 * 9 * 13) % 353 != 0;
    let pbar = FpPt { x: 1, y: 3 };
    let qbar = FpPt { x: (353 - 4) as u64, y: 2 };
    let bars_on_curve = fixture_fp().on_curve(&pbar) && fixture_fp().on_curve(&qbar);
    let qord = point_order(&fixture_fp(), &pbar, 100000);
    let mut m: u64 = 0;
    let mut extract_ok = false;
    let mut verify_ok = false;
    if qord > 0 && qord % 2 == 1 {
        // m = 3 * 2^{-1} mod qord (inverse modulo the point order, not mod p)
        let inv2 = FpCurve::new(qord, 0, 0).invmod(2);
        m = (3u64 * inv2) % qord;
        extract_ok = true;
        let lhs = fixture_fp().mul(m, &pbar);
        verify_ok = lhs == Some(qbar);
    }
    // Direct check of the reduced relation 3P = 2Q over F_353.
    let three = fixture_fp().mul(3, &pbar);
    let two = fixture_fp().mul(2, &qbar);
    let reduced_relation_ok = three == two;
    let _ = writeln!(
        rep,
        "[7] target-link reduction (fixture curve mod 353, good reduction: delta=1872 not divisible by 353: {}):",
        delta_ok
    );
    let _ = writeln!(
        rep,
        "    reduced relation 3P = 2Q over F_353: {} (P,Q on curve: {}); ord(P) = {}{}",
        reduced_relation_ok,
        bars_on_curve,
        qord,
        if qord % 2 == 0 { " (even: 2 not invertible; extraction skipped)" } else { "" }
    );
    if extract_ok {
        let _ = writeln!(
            rep,
            "    m = 3*2^-1 mod ord(P) = {}; [m]P = Q verified: {}",
            m, verify_ok
        );
    }

    // ------------------------------------------------------------------
    // 8. JSON result.
    // ------------------------------------------------------------------
    let _ = writeln!(json, "{{");
    let _ = writeln!(json, "  \"schema\": \"xedni-bounded-target-link/v1\",");
    let _ = writeln!(json, "  \"tier\": \"toy\",");
    let _ = writeln!(json, "  \"bound\": 8,");
    let _ = writeln!(
        json,
        "  \"fixture\": {{\"A\": 5, \"B\": 3, \"S\": [-1, 1], \"P\": [{}, {}], \"Q\": [{}, {}], \"f_minus\": {}, \"f_plus\": {}, \"three_P_minus_two_Q_O\": {}}},",
        p.x, p.y, q.x, q.y, f_minus, f_plus, fixture_ok
    );
    let _ = writeln!(
        json,
        "  \"fixture_relations_bound8\": {},",
        found.len()
    );
    let _ = writeln!(json, "  \"planted_control_Q_2P\": {},", planted_ok);
    let _ = writeln!(
        json,
        "  \"silent_cells\": {{\"count\": {}, \"certified_dependent\": {}, \"examples\": [{}]}}",
        cells.len(),
        cells_ok,
        cell_reports
            .iter()
            .map(|s| format!("\"{}\"", s))
            .collect::<Vec<_>>()
            .join(", ")
    );
    let _ = write!(json, ",\n");
    let _ = writeln!(
        json,
        "  \"lemma_configs\": {{\"count\": {}, \"negative_control_pairs_checked\": {}, \"negative_control_relations\": {}, \"examples\": [{}]}}",
        cfgs.len(),
        neg_checked,
        neg_total_relations,
        cfg_lines
            .iter()
            .map(|s| format!("\"{}\"", s))
            .collect::<Vec<_>>()
            .join(", ")
    );
    let _ = write!(json, ",\n");
    let _ = writeln!(
        json,
        "  \"fp353_census\": {{\"group_order\": {}, \"factorization\": \"{}\", \"c1_ok\": {}, \"f1_violations\": {}, \"c3_even_order_nonresidue_x\": {}, \"odd_order_points\": {}, \"faithful_ordered_pairs\": {}}}",
        n, fac, c1_ok, f1_violations, c3_count, odd_pts.len(), faithful_ordered
    );
    let _ = write!(json, ",\n");
    let _ = writeln!(
        json,
        "  \"target_link\": {{\"p\": 353, \"relation\": [3, -2], \"reduced_relation_ok\": {}, \"ord_P\": {}, \"m\": {}, \"verified\": {}, \"extraction\": \"m = 3 * 2^-1 mod ord(P)\"}}",
        reduced_relation_ok, qord, m, verify_ok
    );
    let _ = write!(json, ",\n");
    let _ = writeln!(
        json,
        "  \"notes\": [\"toy tier; synthetic/toy parameters only; no attack, speed, or rho claim\", \"frozen 32-pair corpus (targets.json) stays in the vault; the EXP contract for the frozen-corpus runner is in REPORT.md\"]"
    );
    let _ = writeln!(json, "}}");

    print!("{}", rep);
    println!();
    println!("--- raw-result.json ---");
    println!("{}", json);

    // Write the JSON artifact next to the binary's run dir.
    if let Err(e) = std::fs::create_dir_all("runs") {
        eprintln!("failed to create runs/: {}", e);
    }
    if let Err(e) = std::fs::write("runs/raw-result.json", json.as_bytes()) {
        eprintln!("failed to write runs/raw-result.json: {}", e);
    }

    // Exit nonzero if any hard check failed.
    let hard_ok = fixture_ok
        && planted_ok
        && !cells.is_empty()
        && cells_ok == cells.len()
        && neg_total_relations == 0
        && c1_ok
        && f1_violations == 0
        && c3_count > 0
        && bars_on_curve
        && delta_ok
        && reduced_relation_ok
        && (!extract_ok || verify_ok);
    if !hard_ok {
        eprintln!("HARD CHECK FAILED");
        std::process::exit(1);
    }
    println!("ALL HARD CHECKS PASSED");
}

/// The fixture curve over F_353 (good reduction).
fn fixture_fp() -> FpCurve {
    FpCurve::new(353, 5, 3)
}
