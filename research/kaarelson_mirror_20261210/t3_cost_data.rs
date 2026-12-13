// t3_cost_data.rs — iteration 53: T3 obligation 2, the full-algorithm cost
// data for the engine route's call-structure component.
//
// The call-structure model is the iteration-34 one (tm2_call_structure.rs,
// kept as frozen evidence; the formulas are reproduced here):
//   log2(1/c_m(1)) = 3 + 4m + log2(c_E),  c_E = (2m-1)!!*2^m + 4^m*D_{2m},
//     D_4 = 4, D_{2m} = (2m-1)*2^{2m-3} (m >= 3)  (check_cm.py, CHECKED);
//   m*(L) = argmin_{admissible m} [L/m + log2(1/c_m(1))]  (admissible:
//     L >= m*log2(12m+1), m >= 2 — the coverage side conditions);
//   log2(Nd(m*)) = 1 + L/m* + log2(1/c_m*)  (Nd = 2X/c, X = floor(2^{L/m}),
//     loop anchor f = X/2, s = f; cap_bound L116_Chernoff.lean:201).
//
// Obligation 2 additions (research/prime_ic_parallel_20261209/
// T3-SUBEXPONENTIAL.md §5.2):
//   1. >= 8 sizes along the family: L = 16, 64, 256, 1024, 4096, 16384,
//      65536, 262144, 1048576 (9 sizes).
//   2. Explicit o(1) treatment: log2(Nd)/L at every size (decreasing -> 0)
//      and the effective exponent in the rho unit r = 2^{L/2}:
//      alpha_eff(L) = log2(Nd)/log2(r) = 2*log2(Nd)/L -> 0.
//   3. Exponential-competitor fit (least squares over the 9 sizes):
//        form A: ln(Nd) = ln(K) + alpha*ln(r)      (SUCCESS_CRITERIA T2 item 4)
//        form B: ln(Nd) = ln(K) + alpha*ln(r) + k*ln(ln r)  (T3 doc obligation 2)
//      with window dependence (fit over growing windows -> alpha decreases:
//      the subexponential trend).
//   4. Holdout: L_h = 1048584 (>= 8 bits above the largest fitted 1048576):
//      the frozen fit's prediction vs the model's exact value; relative error.
//      For a deterministic model the holdout checks extrapolation consistency,
//      not statistical prediction (stated honestly).
//
// Labels: MODEL-DERIVED (paper-derived call structure, evaluated natively),
// NOT measured runtime. The per-call engine cost is 2^o(L) (Lean
// driver_subexp, given the H1 consequence); the total is 2^o(L) (the
// iteration-52 theorem engine_route_subexp, T3_Conditional.lean). This tool
// tests the call-structure component's exponent, the component with the
// closed form.
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 t3_cost_data.rs -o t3_cost_data && ./t3_cost_data

fn main() {
    println!("# T3 obligation 2: engine-route call-structure cost data (MODEL-DERIVED, not runtime)");
    println!("# model: Nd = 2X/c_m at m*(L); log2(Nd) = 1 + L/m* + log2(1/c_m*); r = 2^(L/2) (rho unit)");

    // 1. The size panel: 9 sizes along the family.
    let sizes: Vec<u64> = vec![16, 64, 256, 1024, 4096, 16384, 65536, 262144, 1048576];
    let mut data: Vec<(f64, f64, u64)> = Vec::new(); // (ln r, ln Nd, m*)
    println!("\nL  m*  log2_Nd  log2Nd/L  alpha_eff=2*log2Nd/L");
    let mut last_ratio: Option<f64> = None;
    let mut decreasing = true;
    for &l in &sizes {
        let (mstar, _) = optimal_m(l);
        let l2nd = 1.0 + (l as f64) / (mstar as f64) + log2_inv_c_m(mstar);
        let ratio = l2nd / (l as f64);
        if let Some(p) = last_ratio { if ratio > p + 1e-9 { decreasing = false; } }
        last_ratio = Some(ratio);
        let ln_r = (l as f64) / 2.0 * std::f64::consts::LN_2;
        let ln_nd = l2nd * std::f64::consts::LN_2;
        data.push((ln_r, ln_nd, mstar));
        println!("{:7}  {:3}  {:9.1}  {:9.5}  {:9.5}", l, mstar, l2nd, ratio, 2.0 * ratio);
    }
    println!("log2(Nd)/L decreasing on the 9 displayed sizes: {}",
             if decreasing { "YES" } else { "NO" });

    // 2. Competitor fits (least squares), over all 9 sizes.
    let fit_all = fit_form_a(&data);
    let fitb_all = fit_form_b(&data);
    println!("\n# competitor fits over all 9 sizes (LN unit; r = 2^(L/2)):");
    println!("form A: ln(Nd) = ln(K) + alpha*ln(r):  alpha = {:.5}  K = {:.3e}  max|resid| = {:.2e}",
             fit_all.0, fit_all.1.exp(), fit_all.2);
    println!("form B: + k*ln(ln r):                  alpha = {:.5}  k = {:.5}  K = {:.3e}  max|resid| = {:.2e}",
             fitb_all.0, fitb_all.1, fitb_all.2.exp(), fitb_all.3);

    // 3. Window dependence: fit form A over growing windows (the subexponential
    //    trend: alpha decreases as the window moves to larger L).
    println!("\n# window dependence of the form-A alpha (fit over the largest n sizes):");
    for n in [4usize, 6, 8, 9] {
        let start = data.len() - n;
        let w = fit_form_a(&data[start..]);
        println!("  largest {} sizes (L = {}..{}): alpha = {:.5}  max|resid| = {:.2e}",
                 n, sizes[start], sizes[data.len() - 1], w.0, w.2);
    }

    // 4. Holdout: L_h = 1048584 (>= 8 bits above the largest fitted size).
    let l_h: u64 = 1048576 + 8;
    let (m_h, _) = optimal_m(l_h);
    let l2nd_h = 1.0 + (l_h as f64) / (m_h as f64) + log2_inv_c_m(m_h);
    // The frozen fit (all 9 sizes, form B) predicts log2(Nd(L_h)):
    let ln_r_h = (l_h as f64) / 2.0 * std::f64::consts::LN_2;
    let (alpha_b, k_b, lnk_b, _) = fitb_all;
    let pred_l2nd_h = (lnk_b + alpha_b * ln_r_h + k_b * ln_r_h.ln()) / std::f64::consts::LN_2;
    let rel = ((pred_l2nd_h - l2nd_h) / l2nd_h).abs();
    println!("\n# holdout L_h = {} (>= 8 bits above the largest fitted 1048576):", l_h);
    println!("  model exact: m* = {}  log2_Nd = {:.1}", m_h, l2nd_h);
    println!("  frozen fit (form B) prediction: log2_Nd = {:.1}  rel err = {:.2e}", pred_l2nd_h, rel);
    println!("  (deterministic model: the holdout checks extrapolation consistency,");
    println!("   not statistical prediction — stated honestly)");

    // 5. The composition (the T3 argument), stated.
    println!("\n# composition (T3 argument):");
    println!("#   call structure: log2(Nd(m*)) = o(L) (above; ratio -> 0, alpha_eff -> 0)");
    println!("#   per-call engine cost: 2^o(L) (Lean driver_subexp, given hT/H1)");
    println!("#   total: 2^o(L) (iteration-52 theorem engine_route_subexp, T3_Conditional.lean)");
    println!("#   fixed-m reading: Nd(m) = 2^(L/m + O(1)) (positive exponent L/m — the paper's");
    println!("#   m >= 5 rho-beating reading), NOT 2^o(L); the subexponential conclusion");
    println!("#   needs the growing-m call-structure model (uniformity, obligation 3, open).");
    if !decreasing {
        eprintln!("FAIL: log2(Nd)/L not decreasing on the panel");
        std::process::exit(1);
    }
    println!("\nAll checks passed.");
}

/// log2(c_E) with c_E = (2m-1)!!*2^m + 4^m*D_{2m}, D_4=4, D_{2m}=(2m-1)*2^{2m-3}.
fn log2_c_e(m: u64) -> f64 {
    let lm = m as f64;
    let mut lt = lm; // log2 of 2^m
    let mut i = 1u64;
    while i < 2 * m {
        lt += (i as f64).log2();
        i += 2;
    }
    let lu = if m == 2 {
        2.0 * lm + 2.0
    } else {
        2.0 * lm + (lm * 2.0 - 1.0).log2() + (2.0 * lm - 3.0)
    };
    let mx = lt.max(lu);
    let mn = lt.min(lu);
    mx + (1.0 + (-(mx - mn)).exp2()).log2()
}

/// log2(1/c_m(1)) = 3 + 4m + log2(c_E).
fn log2_inv_c_m(m: u64) -> f64 {
    3.0 + 4.0 * m as f64 + log2_c_e(m)
}

/// Optimal m minimizing g(m) = L/m + log2(1/c_m(1)) over admissible m.
fn optimal_m(l: u64) -> (u64, f64) {
    let mut best: Option<(u64, f64)> = None;
    let mut m = 2u64;
    while (m as f64) * ((12 * m + 1) as f64).log2() <= (l as f64) {
        let g = (l as f64) / (m as f64) + log2_inv_c_m(m);
        if best.map_or(true, |(_, b)| g < b) {
            best = Some((m, g));
        }
        m += 1;
        if m > l || m > 20000 { break; }
    }
    best.unwrap_or((2, (l as f64) / 2.0 + log2_inv_c_m(2)))
}

/// Least-squares fit of y = b0 + b1*x over the data (x = ln r, y = ln Nd).
/// Returns (alpha=b1, K=exp(b0), max|resid|).
fn fit_form_a(data: &[(f64, f64, u64)]) -> (f64, f64, f64) {
    let n = data.len() as f64;
    let sx: f64 = data.iter().map(|d| d.0).sum();
    let sy: f64 = data.iter().map(|d| d.1).sum();
    let sxx: f64 = data.iter().map(|d| d.0 * d.0).sum();
    let sxy: f64 = data.iter().map(|d| d.0 * d.1).sum();
    let det = n * sxx - sx * sx;
    let b1 = (n * sxy - sx * sy) / det;
    let b0 = (sy - b1 * sx) / n;
    let maxr = data.iter()
        .map(|d| ((b0 + b1 * d.0 - d.1)).abs())
        .fold(0.0f64, f64::max);
    (b1, b0, maxr)
}

/// Least-squares fit of y = b0 + b1*x + b2*z over the data, z = ln(ln r).
/// Returns (alpha=b1, k=b2, K=exp(b0), max|resid|).
fn fit_form_b(data: &[(f64, f64, u64)]) -> (f64, f64, f64, f64) {
    // Normal equations for the 3x3 system.
    let mut xtx = [[0.0f64; 3]; 3];
    let mut xty = [0.0f64; 3];
    for d in data {
        let row = [1.0, d.0, d.0.ln()];
        for i in 0..3 {
            xty[i] += row[i] * d.1;
            for j in 0..3 {
                xtx[i][j] += row[i] * row[j];
            }
        }
    }
    let b = solve3(&xtx, &xty);
    let maxr = data.iter()
        .map(|d| (b[0] + b[1] * d.0 + b[2] * d.0.ln() - d.1).abs())
        .fold(0.0f64, f64::max);
    (b[1], b[2], b[0], maxr)
}

/// Gaussian elimination with partial pivoting for a 3x3 system.
fn solve3(a: &[[f64; 3]; 3], y: &[f64; 3]) -> [f64; 3] {
    let mut m: [[f64; 3]; 3] = *a;
    let mut v = *y;
    for col in 0..3 {
        let mut piv = col;
        for r in col + 1..3 {
            if m[r][col].abs() > m[piv][col].abs() { piv = r; }
        }
        if piv != col {
            let tmp = m[col]; m[col] = m[piv]; m[piv] = tmp;
            let tv = v[col]; v[col] = v[piv]; v[piv] = tv;
        }
        for r in col + 1..3 {
            let f = m[r][col] / m[col][col];
            for c in col..3 { m[r][c] -= f * m[col][c]; }
            v[r] -= f * v[col];
        }
    }
    let mut x = [0.0f64; 3];
    for r in (0..3).rev() {
        let mut s = v[r];
        for c in r + 1..3 { s -= m[r][c] * x[c]; }
        x[r] = s / m[r][r];
    }
    x
}
