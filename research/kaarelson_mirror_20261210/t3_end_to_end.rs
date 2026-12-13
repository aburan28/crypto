// t3_end_to_end.rs — iteration 54: T3 obligation 6, the end-to-end phase
// charging for the engine route (paper Theorem 4 algorithm, engine-route
// relation collection), connected to the iteration-52 conditional theorem.
//
// The paper's Theorem 4 algorithm (cyclic group of prime or squarefree order
// n = |E(F_p)|, X = floor(p^{1/m}), kappa = 4, m = m*(L) from the iteration-53
// call-structure model):
//
//   1. Schoof point counting n:            poly(L)          [placeholder L^3]
//   2. factor n (Lenstra-Pomerance):       p^{o(1)}         [placeholder L^0.5]
//   3. factor base on E_u (Euler's crit):  X * polylog p    [2^{L/m} * L^2]
//   4. relation collection:                2N_r/c(4) draws per round,
//      expected O(log log p) rounds;       Nd(m*) draws/round (iteration 53)
//      each oracle call 2^o(L)           per-call 2^o(L) (Lean cc_spec —
//      (cc_spec, driver_subexp); NO closed-form constant — the H1/ETH gap]
//   5. linear algebra (Wiedemann, over     O(m f'2) * polylog p, f' <= 3p^{1/m}
//      <= log2 n primes, extension         [text-faithful: log2(m) + 2*(log2 3 + L/m)
//      fields for small q):                + 2*log2(L)]
//   6. descent / CRT combine:              poly(L)          [placeholder L^3]
//   7. verification [k]P = Q:              one scalar mult  [placeholder L^3]
//
// End-to-end total = the dominant phase; relation collection (Nd * 2^o(L))
// and linear algebra (2^O(sqrt(L log L))) both dominate the placeholders —
// total = 2^o(L) (the iteration-52 theorem engine_route_subexp,
// T3_Conditional.lean: call structure o(L) + per-call 2^o(L)).
//
// Labels: MODEL-DERIVED (paper-derived phases, evaluated natively), NOT
// measured runtime. The per-call oracle cost is 2^o(L) (Lean-stated) with
// no closed-form constant — the H1/ETH gap; the relation-collection total is
// therefore symbolic in that factor. Placeholder constants (Schoof, factoring,
// descent, verification) are labeled; the composition argument is exact.
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 t3_end_to_end.rs -o t3_end_to_end && ./t3_end_to_end

fn main() {
    println!("# T3 obligation 6: engine-route end-to-end phase charging (MODEL-DERIVED, not runtime)");
    println!("# paper Theorem 4 algorithm, m = m*(L) (iteration-53 call-structure model);");
    println!("# per-call oracle cost 2^o(L) (Lean cc_spec — no closed-form constant: the H1/ETH gap)");

    let sizes: Vec<u64> = vec![16, 64, 256, 1024, 4096, 16384, 65536, 262144, 1048576];
    println!("\nL  m*  log2_schoof  log2_factor  log2_facbase  log2_Nd(draws)  log2_linalg  log2_descent  log2_verify  dominant");
    for &l in &sizes {
        let (mstar, _) = optimal_m(l);
        let lm = (l as f64).log2();
        // 1. Schoof: placeholder L^3.
        let schoof = 3.0 * lm;
        // 2. factoring: placeholder L^{1/2} (po(1), Lenstra-Pomerance).
        let factoring = 0.5 * lm;
        // 3. factor base: X * polylog p, X = 2^{L/m}, polylog = L^2.
        let facbase = (l as f64) / (mstar as f64) + 2.0 * lm;
        // 4. relation collection: Nd(m*) draws/round (iteration-53 model);
        //    per-call 2^o(L) (symbolic — H1 gap); rounds O(log log p) = o(1).
        let nd = 1.0 + (l as f64) / (mstar as f64) + log2_inv_c_m(mstar);
        let rounds = (lm).log2().max(0.0); // log2(log2 p) — o(1), negligible
        // 5. linear algebra: O(m f'2) * polylog p, f' <= 3 p^{1/m}.
        let linalg = (mstar as f64).log2() + 2.0 * ((3.0f64).log2() + (l as f64) / (mstar as f64))
            + 2.0 * lm;
        // 6. descent/CRT: placeholder L^3.
        let descent = 3.0 * lm;
        // 7. verification: placeholder L^3 (one scalar mult).
        let verify = 3.0 * lm;
        // Dominant: relation-collection draws (Nd) vs linear algebra vs placeholders.
        let dom = if nd + rounds >= linalg.max(schoof).max(factoring).max(facbase).max(descent).max(verify) {
            "relation-collection draws (x per-call 2^o(L), symbolic)"
        } else {
            "linear algebra"
        };
        println!("{:7}  {:3}  {:11.1}  {:11.1}  {:12.1}  {:15.1}  {:11.1}  {:12.1}  {:11.1}  {}",
                 l, mstar, schoof, factoring, facbase, nd + rounds, linalg, descent, verify, dom);
    }

    println!("\n# composition (the T3 argument, exact):");
    println!("#   relation collection: Nd(m*) = 2^o(L) draws (iteration 53: log2(Nd)/L -> 0);");
    println!("#     per-call oracle cost 2^o(L) (Lean cc_spec/driver_subexp, given hT/H1) —");
    println!("#     no closed-form constant: the H1/ETH gap (native execution of ccCmd needs the");
    println!("#     edge network tabCnt mechanism — scoped, not yet built).");
    println!("#   linear algebra: 2^O(sqrt(L log L)) = 2^o(L) (m* f'2 with f' ~ 2^(L/m*)).");
    println!("#   Schoof/factoring/factor-base/descent/verification: poly(L) = 2^o(L).");
    println!("#   total = 2^o(L) (iteration-52 theorem engine_route_subexp: call structure o(L)");
    println!("#     + per-call 2^o(L) => total 2^o(L)).");
    println!("#   fixed-m reading: Nd(m) = 2^(L/m+O(1)) (positive exponent — the paper's m >= 5");
    println!("#     rho-beating reading); the subexponential total needs the growing-m model");
    println!("#     (uniformity, obligation 3, open).");
    println!("\n# obligation-6 status: relation collection connected (Nd draws x per-call oracle);");
    println!("# exact counting/decomposition = the oracle (Lean cc_spec); linear algebra charged;");
    println!("# descent/verification charged (placeholders); amplification = rounds (inside Nd).");
    println!("# remaining: the per-call closed-form constant (H1/ETH engine), uniformity (oblig. 3),");
    println!("# review (oblig. 7).");

    if optimal_m(16).0 != 2 {
        eprintln!("FAIL: m*(16) != 2");
        std::process::exit(1);
    }
    println!("\nAll checks passed.");
}

/// log2(c_E) with c_E = (2m-1)!!*2^m + 4^m*D_{2m}, D_4=4, D_{2m}=(2m-1)*2^{2m-3}.
fn log2_c_e(m: u64) -> f64 {
    let lm = m as f64;
    let mut lt = lm;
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
