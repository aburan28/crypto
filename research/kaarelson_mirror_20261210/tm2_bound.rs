// Iteration 33: TM2 step-charge bound for the Kaarelson engine extraction
// (T3 obligation 1, remaining step: the per-node charge constant).
//
// The Lean charging chain (upstream_fast_ecdlp/lean/ECDLP/L61_*.lean):
//
//   oracle contract: one oracle call (one prefix query) costs <= T source steps.
//   driver source cost:
//     drvBound m L T = (m*(L+1)+2)*(2*T+31) + (m+2)*(40*L+40) + 100
//     (L61_Driver.lean:37), bounded by
//     drvBound <= (71*(m+2)+100) * ((L+1)*(T+1))   (drvBound_le, L61_Main.lean:22)
//   TM2 machine time (driver_machine, L61_Main.lean:16-21, via tm_of_source
//   L61_Machine.lean:16-53):
//     time L = cc * (Q * (L + k0 + drvBound m L T + 1)^2 + L + 1)^3 + 1
//     with cc = 2000*(lits+1) the compile constant of the compiled program P.
//   polynomial envelope (driver_time_poly, L61_Main.lean:65-71):
//     time L <= C * (L+1)^6 * (T+1)^6,
//     C = cc*(Q*(k0+1+(71*(m+2)+100))^2+1)^3 + 1
//   subexponential corollary (driver_subexp, L61_Main.lean:80-104):
//     T L <= C_k * 2^(L/k) for every k >= 1  =>  time <= C'_k * 2^(L/k).
//
// The per-node charge: the network evaluation per oracle call is len(nodes)
// gate units (node_count.rs, cross-checked 76/76 vs the reference); each gate
// unit compiles to <= kappa source steps, so T = kappa * len(nodes). The Lean
// statement has NO per-node-type constant: kappa enters only through T, and
// the envelope (T+1)^6 is the whole charge. The 2^{o(L)} shape is therefore
// independent of kappa (poly(L) T => poly(L) time); kappa only moves C.
//
// This tool computes, at the mirror sizes, for kappa in {1, 10, 100}:
//   - T = kappa * len(nodes)
//   - log2 of the exact driver_machine time in NORMALIZED units (cc = Q = 1,
//     k0 = 0; the constants are program-dependent but L-independent, so the
//     L-dependence -- the 2^{o(L)} question -- is what is measured)
//   - log2 of the driver_time_poly envelope C*(L+1)^6*(T+1)^6
//   - the envelope check (log2 time <= log2 envelope) at every cell
//   - log2(time) - L/k for k in {1, 2, 6, 12} (must not grow with L).
//
// Big-quantity arithmetic is in f64 log2 space (values reach ~1e54 and
// overflow u128; the check is a shape/order-of-magnitude check, not exact
// arithmetic -- drvBound, T and node counts are computed exactly in u128 and
// only the final powers are taken in log space).
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 tm2_bound.rs -o tm2_bound && ./tm2_bound

fn cdiv(a: u64, b: u64) -> u64 { (a + b - 1) / b }

/// len(topology(sp).nodes) — identical formula to node_count.rs (cross-checked
/// 76/76 against the reference netlib.topology at the mirror sizes).
fn node_count(L: u64, m: u64, D: u64) -> u64 {
    let ell = cdiv(L, m);
    let d = cdiv(L + 2, D);
    let T = 2 * D;
    let lg = (T as u64).trailing_zeros() as u64;
    let A1 = 1u64 << cdiv(lg, 2);
    let A2 = T / A1;
    let G = 6 * m - 4;
    let nd = |bits: u64| cdiv(bits, d);
    let a1 = A1;
    let mut fa = 0u64;
    for _ in 0..m {
        fa += a1.min(nd(ell));
        fa += a1.min(nd(L));
        fa += a1.min(nd(2 * ell));
        fa += a1.min(nd(L + 2));
    }
    for k in 1..m {
        fa += a1.min(nd(L));
        fa += a1.min(nd(L));
        for _ in 0..4 { fa += a1.min(nd(L + 2)); }
        if k < m - 1 {
            fa += a1.min(nd(L));
            fa += a1.min(nd(L));
        }
    }
    let mid = G * A2;
    let ib = G * A1;
    let car = G * T;
    let mut ch = 0u64;
    for _ in 0..m { ch += nd(ell); }
    for _ in 0..m { ch += nd(L); }
    for _ in 1..m { ch += 2 * nd(L); }
    for _ in 1..m.saturating_sub(1) { ch += 2 * nd(L); }
    fa + mid + ib + car + ch
}

/// drvBound (L61_Driver.lean:37), exact in u128.
fn drv_bound(m: u64, L: u64, T: u64) -> u128 {
    let m = m as u128; let L = L as u128; let T = T as u128;
    (m * (L + 1) + 2) * (2 * T + 31) + (m + 2) * (40 * L + 40) + 100
}

/// log2 of the exact driver_machine time, normalized cc = Q = 1, k0 = 0:
///   time = ((L + drvBound + 1)^2 + L + 1)^3 + 1
/// The inner square is computed exactly in u128 where it fits, else in f64.
fn tm2_log2_time(m: u64, L: u64, T: u64) -> f64 {
    let B = drv_bound(m, L, T); // exact u128
    let Lf = L as f64;
    // inner = (L + B + 1)^2 + L + 1 ; (L+B+1) can exceed u128 sqrt range, use f64
    let s = Lf + B as f64 + 1.0;
    let inner = s * s + Lf + 1.0;
    inner.log2() * 3.0 // ^3 dominates the +1
}

/// log2 of the driver_time_poly envelope constant
///   C = cc*(Q*(k0+1+(71*(m+2)+100))^2+1)^3 + 1, normalized cc = Q = 1, k0 = 0.
fn poly_log2_C(m: u64) -> f64 {
    let m = m as f64;
    let D = 71.0 * (m + 2.0) + 100.0;
    let E = 1.0 + D;
    let C = (E * E + 1.0).powf(3.0) + 1.0;
    C.log2()
}

/// log2 of the envelope C*(L+1)^6*(T+1)^6.
fn poly_log2_env(m: u64, L: u64, T: u64) -> f64 {
    let Lf = L as f64; let Tf = T as f64;
    poly_log2_C(m) + (Lf + 1.0).log2() * 6.0 + (Tf + 1.0).log2() * 6.0
}

fn main() {
    println!("L m D kappa nodes T log2_dvBound log2_tm2_time log2_envelope envelope_holds");
    let mut violations = 0;
    for &L in &[64u64, 256, 1024, 4096, 16384] {
        for &m in &[2u64, 3] {
            for &D in &[2u64, 4, 16, 64, 256] {
                if D > L + 2 { continue; }
                for &kappa in &[1u64, 10, 100] {
                    let nodes = node_count(L, m, D);
                    let T = kappa * nodes;
                    let b = drv_bound(m, L, T);
                    let lt = tm2_log2_time(m, L, T);
                    let le = poly_log2_env(m, L, T);
                    let holds = lt <= le + 1e-9;
                    if !holds { violations += 1; }
                    println!("{} {} {} {} {} {} {:.1} {:.1} {:.1} {}",
                             L, m, D, kappa, nodes, T,
                             (b as f64).log2(), lt, le, holds);
                }
            }
        }
    }
    println!("\nenvelope violations: {}", violations);

    // subexponential shape: log2(time) - L/k must not grow with L (k = 1, 2, 6, 12).
    println!("\n# log2(time) - L/k at m=2 (must not grow with L):");
    println!("L D kappa k log2time_minus_Lk");
    for &D in &[4u64, 64] {
        for &kappa in &[1u64, 100] {
            for &k in &[1u64, 2, 6, 12] {
                let mut prev: Option<f64> = None;
                let mut growing = false;
                for &L in &[64u64, 256, 1024, 4096, 16384] {
                    let nodes = node_count(L, 2, D);
                    let T = kappa * nodes;
                    let lt = tm2_log2_time(2, L, T);
                    let r = lt - (L / k) as f64;
                    println!("{} {} {} {} {:.1}", L, D, kappa, k, r);
                    if let Some(p) = prev { if r > p + 1.0 { growing = true; } }
                    prev = Some(r);
                }
                println!("# m=2 D={} kappa={} k={}: growing={}", D, kappa, k,
                         if growing { "YES (unexpected)" } else { "no (bounded/decreasing)" });
            }
        }
    }
    if violations > 0 {
        eprintln!("FAIL: {} envelope violations", violations);
        std::process::exit(1);
    }
    println!("\nAll envelope checks passed at every cell.");
}
