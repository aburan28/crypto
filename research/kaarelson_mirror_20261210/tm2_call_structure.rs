// Iteration 34 erratum: conditional engine-route call-count model.
// This calculator does not establish a uniform subexponential ECDLP algorithm.
//
// The call structure (from the v2 Lean statements, upstream_fast_ecdlp/v2/lean/
// ECDLPv2/):
//
//   cap_bound (L116_Chernoff.lean:201): if the oracle accepts at least a
//   fraction c of the presented points at every history and 2*(f+s) <= c*Nd,
//   then P[fewer than f+s of the Nd draws accepted] <= exp(-(f+s)/4).
//   => the sufficient draw count per round is  Nd = 2*(f+s)/c.
//
//   L119_WAlg.lean:7: "draw Nd points; while fewer than f rows are collected
//   the next presented point is planted"; Acc = at least f+s accepted.
//
//   round_failure_leW (L119_WMain.lean): the round-failure budget =
//   non-acceptance + singular planted block + lattice-generation failures,
//   bounded over nu0 rounds and all tags.
//
// The two scalings that set Nd (paper, upstream_fast_ecdlp):
//
//   f ~ X = floor(p^{1/m}) — the relation-lattice target (factor-base size):
//   the coverage side conditions (scripts/coverage/semaev/check_cm.py) give
//   f >= X/2 >= 6m with probability >= 1 - 4/X, sufficient L >= m*log2(12m+1)
//   (so p^{1/m} >= 12m+1). The loop's anchor takes f = X/2 and s = f
//   (Chernoff slack equal to the target), so Nd = 2*(f+s)/c = 2X/c.
//
//   1/c_m(1) = 8 * 16^m * c_E, c_E = (2m-1)!! * 2^m + 4^m * D_{2m},
//   D_4 = 4, D_{2m} = (2m-1)*2^{2m-3} (m >= 3) — the Theorem-3 coverage
//   constant (check_cm.py, CHECKED). Rigorous bound (check_cm.py):
//   log2(1/c_m(1)) <= m*log2(m) + 6m + log2(m) + 6.
//
//   => log2 Nd(m) ~= 1 + log2(X) + log2(1/c_m(1)) ~= L/m + log2(1/c_m(1))
//      (X = floor(2^{L/m}), log2(X) ~= L/m).
//
// Fixed m (paper Theorems 1/4/6, PROVED-paper + reviewed): total p^{2/m+o(1)}
// — the exact f instantiation (X/2 vs X, slack, round count nu0) is
// paper-derived; the loop's anchor below is the cap_bound formula with
// f = X/2, s = f, flagged as such.
//
// Growing-m component model: minimize g(m) = L/m + log2(1/c_m(1)) over
// admissible m (L >= m*log2(12m+1), m >= 2). The balance L/m ~ m*log2(m)
// suggests m* ~ sqrt(L/log L) and an o(L) log call-count under this model.
// The fixed-m Lean theorem does not justify multiplying this growing-m model
// by a per-call cost: its machine and constants may depend on m. A uniform-in-m
// theorem and the remaining ECDLP phases are separate obligations.
//
// This tool computes, natively (Rust):
//   1. log2(1/c_m(1)) at m = 2..4096 (big-quantity via log-space; the
//      (2m-1)!! sum is O(m)); checks the rigorous bound and the two
//      check_cm.py reference values (1/c_2 = 155648, 1/c_3 = 87818240).
//   2. the optimal m*(L) and log2 Nd(m*) at L = 64, 256, 1024, 4096, 16384,
//      65536, 262144 (mirror sizes + finite trend). Decreasing ratios and
//      finite envelopes do not verify a limit.
//   3. the fixed-m reading: log2 Nd at m = 5 (the paper's rho-beating m) for
//      comparison, labelled paper-derived.
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 tm2_call_structure.rs -o tm2_call_structure && ./tm2_call_structure

fn main() {
    println!("# CONDITIONAL call-count model; fixed-m Lean constants are not uniform in m");
    // 1. coverage constant: log2(1/c_m(1)) = 3 + 4m + log2(c_E).
    println!("m  log2_inv_cm  bound(m)  bound_ok");
    let mut bound_fail = 0;
    let mut ref_vals: Vec<(f64, f64)> = Vec::new();
    for m in 2..=4096u64 {
        let (l2c, exact_ok) = log2_inv_c_m(m);
        // rigorous bound (check_cm.py): m*log2(m) + 6m + log2(m) + 6
        let lm = m as f64;
        let bound = lm * lm.log2() + 6.0 * lm + lm.log2() + 6.0;
        let ok = l2c <= bound + 1e-9;
        if !ok { bound_fail += 1; }
        if m <= 16 || m == 32 || m == 64 || m == 128 || m == 256 || m == 512 || m == 1024 || m == 4096 {
            println!("{:5}  {:12.2}  {:12.2}  {}", m, l2c, bound, ok);
        }
        if m == 2 { ref_vals.push((155648.0, 2.0f64.powf(l2c))); }
        if m == 3 { ref_vals.push((87818240.0, 2.0f64.powf(l2c))); }
        let _ = exact_ok;
    }
    println!("bound failures over m=2..4096: {}", bound_fail);
    for (want, got) in ref_vals {
        let rel = ((got - want) / want).abs();
        println!("check_cm.py reference: want {:.0}, got {:.3}, rel err {:.2e} {}",
                 want, got, rel, if rel < 1e-9 { "OK" } else { "MISMATCH" });
    }

    // 2. optimal m and Nd at growing L.
    println!("\nL  m*  log2_X  log2_inv_cm(m*)  log2_Nd  log2Nd/L  env_k1  env_k2  env_k6  env_k12");
    let mut last_ratio: Option<f64> = None;
    let mut decreasing = true;
    for &l in &[64u64, 256, 1024, 4096, 16384, 65536, 262144] {
        let (mstar, _) = optimal_m(l);
        // log2 Nd = 1 + log2(X) + log2(1/c_m), X = floor(2^{L/m})
        let l2x = (l as f64) / (mstar as f64); // log2(floor(2^{L/m})) ~= L/m
        let l2c = log2_inv_c_m(mstar).0;
        let l2nd = 1.0 + l2x + l2c;
        let ratio = l2nd / (l as f64);
        if let Some(p) = last_ratio { if ratio > p + 1e-9 { decreasing = false; } }
        last_ratio = Some(ratio);
        // Finite residual against L/k. No uniform C_k is inferred when m grows.
        let e1 = l2nd - (l as f64) / 1.0;
        let e2 = l2nd - (l as f64) / 2.0;
        let e6 = l2nd - (l as f64) / 6.0;
        let e12 = l2nd - (l as f64) / 12.0;
        println!("{:6}  {:3}  {:8.1}  {:12.1}  {:10.1}  {:8.4}  {:9.1} {:9.1} {:9.1} {:9.1}",
                 l, mstar, l2x, l2c, l2nd, ratio, e1, e2, e6, e12);
    }
    println!("log2(Nd)/L decreasing on displayed finite L values: {}",
             if decreasing { "YES" } else { "NO" });

    // 3. fixed-m reading (paper-derived): m = 5 (the paper's rho-beating m).
    println!("\n# fixed m=5 (paper Theorems 1/4/6: p^{{2/m+o(1)}}; loop anchor Nd = 2X/c_m):");
    println!("L  log2_Nd(m=5)  L/m  ratio_to_rho_log2 = log2Nd - L/2");
    for &l in &[64u64, 256, 1024, 4096, 16384] {
        let l2c = log2_inv_c_m(5).0;
        let l2x = (l as f64) / 5.0;
        let l2nd = 1.0 + l2x + l2c;
        println!("{:6}  {:12.1}  {:6.1}  {:12.1}", l, l2nd, l2x, l2nd - (l as f64) / 2.0);
    }
    if bound_fail > 0 {
        eprintln!("FAIL: coverage bound violated at {} values of m", bound_fail);
        std::process::exit(1);
    }
    println!("\nAll checks passed.");
}

/// log2(c_E) with c_E = (2m-1)!!*2^m + 4^m*D_{2m}, D_4=4, D_{2m}=(2m-1)*2^{2m-3}.
/// Returns (log2(c_E), exact_u128_computation_possible).
fn log2_c_e(m: u64) -> f64 {
    let lm = m as f64;
    // T = (2m-1)!! * 2^m : log2 = sum_{odd i < 2m} log2(i) + m
    let mut lt = m as f64;
    let mut i = 1u64;
    while i < 2 * m {
        lt += (i as f64).log2();
        i += 2;
    }
    // U = 4^m * D_{2m}: D_4 = 4; D_{2m} = (2m-1)*2^{2m-3} for m >= 3
    let lu = if m == 2 {
        2.0 * lm + 2.0 // 4^2 * 4 = 2^4 * 2^2
    } else {
        2.0 * lm + (lm * 2.0 - 1.0).log2() + (2.0 * lm - 3.0)
    };
    // log2(T + U) = max(lt, lu) + log2(1 + 2^{-|lt-lu|})
    let mx = lt.max(lu);
    let mn = lt.min(lu);
    mx + (1.0 + (-(mx - mn)).exp2()).log2()
}

/// log2(1/c_m(1)) = 3 + 4m + log2(c_E); second value = exact-u128 feasible.
fn log2_inv_c_m(m: u64) -> (f64, bool) {
    (3.0 + 4.0 * m as f64 + log2_c_e(m), m <= 8)
}

/// Optimal m minimizing g(m) = L/m + log2(1/c_m(1)) over admissible m
/// (L >= m*log2(12m+1), m >= 2). Brute force over m (admissible m is small:
/// m*log2(12m+1) <= L gives m <= ~L/log L).
fn optimal_m(l: u64) -> (u64, f64) {
    let mut best: Option<(u64, f64)> = None;
    let mut m = 2u64;
    while (m as f64) * ((12 * m + 1) as f64).log2() <= (l as f64) {
        let g = (l as f64) / (m as f64) + log2_inv_c_m(m).0;
        if best.map_or(true, |(_, b)| g < b) {
            best = Some((m, g));
        }
        m += 1;
        if m > l || m > 20000 { break; }
    }
    best.unwrap_or((2, (l as f64) / 2.0 + log2_inv_c_m(2).0))
}
