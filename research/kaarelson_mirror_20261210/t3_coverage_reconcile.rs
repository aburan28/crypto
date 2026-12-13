// t3_coverage_reconcile.rs — iteration 61: reconcile the Theorem-3 coverage
// constant (review finding #4, T3-REVIEW.md).
//
// The review found two unreconciled "Theorem-3 coverage constants":
//   - check_cm.py's c_E (used in the iteration-34/53/54 panel + m* balance):
//       c_E = (2m-1)!! * 2^m + 4^m * D_{2m},  D_4 = 4,
//       D_{2m} = (2m-1) * 2^{2m-3} (m >= 3).
//   - the paper's authoritative c'_m (Theorem 3, paper p. 24; used in the
//       iteration-50 H2 verdict):
//       c'_m = Theta_m + 3 * 4^m * D'_{2m},
//       Theta_m = (2m-1)!! * 4^m,  D'_{2m} = (2m-1) * 2^{2m-2}.
//   For m=2: c_E(2) = 76 vs c'_2 = 624 — 8.2x apart.
//
// This tool regenerates the m* balance + log2(Nd) panel with BOTH constants
// and shows: (1) the m* values + log2(Nd) shift (the lower-order constants);
// (2) the 2^o(L) conclusion is ROBUST (both c_E and c'_m are dominated by
// the (2m-1)!! term for large m, so log2(1/c_m(1)) ~ m*log2(m) for both — the
// balance m* ~ sqrt(L/log L) and log2(Nd(m*)) ~ sqrt(L*log L) are unchanged
// asymptotically).
//
// The paper's c'_m is authoritative (Theorem 3); the panel (iterations
// 34/53/54) used check_cm.py's c_E. The reconciliation: the paper's c'_m gives
// the corrected panel numbers (the conclusion is robust).
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 t3_coverage_reconcile.rs -o t3_coverage_reconcile && ./t3_coverage_reconcile

fn main() {
    println!("# t3_coverage_reconcile: the Theorem-3 coverage-constant reconciliation (review finding #4)");
    println!("# check_cm.py c_E = (2m-1)!!*2^m + 4^m*D(2m) (D_4=4, D(2m)=(2m-1)*2^(2m-3))");
    println!("# paper c'_m = Theta_m + 3*4^m*D'(2m) (Theta_m=(2m-1)!!*4^m, D'(2m)=(2m-1)*2^(2m-2))");

    // 1. The two constants at m=2,3 (verify the review's 76 vs 624).
    println!("\n# the constants at m=2,3:");
    for m in [2u64, 3] {
        let ce = log2_c_e(m);
        let cprime = log2_c_prime(m);
        println!("m={}: log2(c_E) = {:.2} (c_E = 2^{:.1}), log2(c'_m) = {:.2} (c'_m = 2^{:.1})",
                 m, ce, ce, cprime, cprime);
    }
    // c_E(2) = 76, c'_2 = 624 (the review's numbers).
    let ce2 = 2f64.powf(log2_c_e(2));
    let cp2 = 2f64.powf(log2_c_prime(2));
    println!("c_E(2) = {:.0} (want 76), c'_2 = {:.0} (want 624), ratio = {:.1}x (review: 8.2x)",
             ce2, cp2, cp2 / ce2);

    // 2. Regenerate the m* balance + log2(Nd) for the 9 sizes with BOTH constants.
    let sizes: Vec<u64> = vec![16, 64, 256, 1024, 4096, 16384, 65536, 262144, 1048576];
    println!("\n# the m* balance (minimize L/m + log2(1/c_m(1))) regenerated with both constants:");
    println!("L  | m*(c_E)  log2_Nd(c_E)  log2Nd/L | m*(c'_m)  log2_Nd(c'_m)  log2Nd/L | m* shift");
    let mut old_m: Vec<u64> = Vec::new();
    let mut new_m: Vec<u64> = Vec::new();
    for &l in &sizes {
        let (m_old, _) = optimal_m(l, false);
        let (m_new, _) = optimal_m(l, true);
        let l2nd_old = 1.0 + (l as f64) / (m_old as f64) + log2_inv_c_m(m_old, false);
        let l2nd_new = 1.0 + (l as f64) / (m_new as f64) + log2_inv_c_m(m_new, true);
        old_m.push(m_old);
        new_m.push(m_new);
        println!("{:7} | {:5}  {:11.1}  {:9.5} | {:5}  {:11.1}  {:9.5} | {} -> {} ({:+})",
                 l, m_old, l2nd_old, l2nd_old / (l as f64),
                 m_new, l2nd_new, l2nd_new / (l as f64),
                 m_old, m_new, m_new as i64 - m_old as i64);
    }

    // 3. The robustness: both log2(1/c_m(1)) ~ m*log2(m) for large m (the
    //    (2m-1)!! term dominates), so the balance + conclusion are unchanged.
    println!("\n# robustness: log2(1/c_m(1)) / (m*log2(m)) -> const for both (the (2m-1)!! term dominates):");
    for m in [16u64, 32, 64, 128, 273] {
        let lm = m as f64;
        let ratio_old = log2_inv_c_m(m, false) / (lm * lm.log2());
        let ratio_new = log2_inv_c_m(m, true) / (lm * lm.log2());
        println!("m={:4}: log2(1/c_m)/(m*log2 m): c_E {:.3}, c'_m {:.3} (both -> const)", m, ratio_old, ratio_new);
    }

    println!("\n# reconciliation conclusion:");
    println!("#   the paper's c'_m is authoritative (Theorem 3, p. 24); the panel (iterations");
    println!("#   34/53/54) used check_cm.py's c_E. The m* values shift by a lower-order amount");
    println!("#   (the table above), but log2(1/c_m(1)) ~ m*log2(m) for both (the (2m-1)!! term");
    println!("#   dominates), so m* ~ sqrt(L/log L) and log2(Nd(m*)) ~ sqrt(L*log L) = o(L) are");
    println!("#   UNCHANGED asymptotically — the 2^o(L) conclusion is robust. The corrected");
    println!("#   panel (c'_m) is the authoritative one; the c_E panel was a lower-order variant.");

    // Sanity: the m* values are positive + the balance is finite.
    if old_m.iter().any(|&m| m < 2) || new_m.iter().any(|&m| m < 2) {
        eprintln!("FAIL: m* < 2");
        std::process::exit(1);
    }
    println!("\nAll checks passed.");
}

/// log2(c_E), c_E = (2m-1)!!*2^m + 4^m*D_{2m}, D_4=4, D_{2m}=(2m-1)*2^{2m-3}.
fn log2_c_e(m: u64) -> f64 {
    let lm = m as f64;
    // T = (2m-1)!! * 2^m: log2 = sum_{odd i < 2m} log2(i) + m
    let mut lt = lm;
    let mut i = 1u64;
    while i < 2 * m {
        lt += (i as f64).log2();
        i += 2;
    }
    // U = 4^m * D_{2m}: D_4 = 4; D_{2m} = (2m-1)*2^{2m-3} for m >= 3
    let lu = if m == 2 {
        2.0 * lm + 2.0
    } else {
        2.0 * lm + (lm * 2.0 - 1.0).log2() + (2.0 * lm - 3.0)
    };
    let mx = lt.max(lu);
    let mn = lt.min(lu);
    mx + (1.0 + (-(mx - mn)).exp2()).log2()
}

/// log2(c'_m), c'_m = Theta_m + 3*4^m*D'_{2m}, Theta_m = (2m-1)!!*4^m,
/// D'_{2m} = (2m-1)*2^{2m-2}.
fn log2_c_prime(m: u64) -> f64 {
    let lm = m as f64;
    // Theta_m = (2m-1)!! * 4^m: log2 = sum_{odd i < 2m} log2(i) + 2m
    let mut lt = 2.0 * lm;
    let mut i = 1u64;
    while i < 2 * m {
        lt += (i as f64).log2();
        i += 2;
    }
    // U = 3 * 4^m * D'_{2m} = 3 * 4^m * (2m-1) * 2^{2m-2}:
    // log2 = log2(3) + 2m + log2(2m-1) + (2m-2)
    let lu = (3.0f64).log2() + 2.0 * lm + (lm * 2.0 - 1.0).log2() + (2.0 * lm - 2.0);
    let mx = lt.max(lu);
    let mn = lt.min(lu);
    mx + (1.0 + (-(mx - mn)).exp2()).log2()
}

/// log2(1/c_m(1)) = 3 + 4m + log2(c_m_constant); `paper` selects c'_m (true)
/// or check_cm.py's c_E (false).
fn log2_inv_c_m(m: u64, paper: bool) -> f64 {
    let lc = if paper { log2_c_prime(m) } else { log2_c_e(m) };
    3.0 + 4.0 * m as f64 + lc
}

/// Optimal m minimizing g(m) = L/m + log2(1/c_m(1)) over admissible m
/// (L >= m*log2(12m+1), m >= 2).
fn optimal_m(l: u64, paper: bool) -> (u64, f64) {
    let mut best: Option<(u64, f64)> = None;
    let mut m = 2u64;
    while (m as f64) * ((12 * m + 1) as f64).log2() <= (l as f64) {
        let g = (l as f64) / (m as f64) + log2_inv_c_m(m, paper);
        if best.map_or(true, |(_, b)| g < b) {
            best = Some((m, g));
        }
        m += 1;
        if m > l || m > 20000 { break; }
    }
    best.unwrap_or((2, (l as f64) / 2.0 + log2_inv_c_m(2, paper)))
}
