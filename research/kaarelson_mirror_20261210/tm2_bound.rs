// Iteration 33 erratum: conditional driver-bound sensitivity calculator.
// This is not an extracted Kaarelson engine and not a measurement of its TM2
// runtime.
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
// Conditional input used below: T = kappa * len(nodes). The checked Lean
// source does not prove this equation. `T` in L61 is the cost function of a
// `ZSpec`; `len(nodes)` is a separate reference-implementation topology count.
// Therefore the table only evaluates the algebraic consequence of the stated
// equation for fixed m and kappa. It cannot identify an actual per-node charge,
// actual source cost, or actual TM2 runtime.
//
// This tool computes, at the mirror sizes, for kappa in {1, 10, 100}:
//   - T = kappa * len(nodes)
//   - log2 of the exact driver_machine time in NORMALIZED units (cc = Q = 1,
//     k0 = 0; the constants are program-dependent but L-independent for fixed
//     m, so this calculates only a conditional L-dependence)
//   - log2 of the driver_time_poly envelope C*(L+1)^6*(T+1)^6
//   - the envelope check (log2 time <= log2 envelope) at every cell
//   - log2(time) - L/k for k in {1, 2, 6, 12} on the finite panel.
// A decreasing finite panel is consistency evidence only, not an asymptotic
// proof. The Lean theorem supplies the asymptotic implication when its `ZSpec`
// and source-cost hypotheses are actually established.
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
fn node_count(l: u64, m: u64, digits: u64) -> u64 {
    let ell = cdiv(l, m);
    let digit_width = cdiv(l + 2, digits);
    let t = 2 * digits;
    let lg = t.trailing_zeros() as u64;
    let a1 = 1u64 << cdiv(lg, 2);
    let a2 = t / a1;
    let g = 6 * m - 4;
    let nd = |bits: u64| cdiv(bits, digit_width);
    let mut fa = 0u64;
    for _ in 0..m {
        fa += a1.min(nd(ell));
        fa += a1.min(nd(l));
        fa += a1.min(nd(2 * ell));
        fa += a1.min(nd(l + 2));
    }
    for k in 1..m {
        fa += a1.min(nd(l));
        fa += a1.min(nd(l));
        for _ in 0..4 { fa += a1.min(nd(l + 2)); }
        if k < m - 1 {
            fa += a1.min(nd(l));
            fa += a1.min(nd(l));
        }
    }
    let mid = g * a2;
    let ib = g * a1;
    let car = g * t;
    let mut ch = 0u64;
    for _ in 0..m { ch += nd(ell); }
    for _ in 0..m { ch += nd(l); }
    for _ in 1..m { ch += 2 * nd(l); }
    for _ in 1..m.saturating_sub(1) { ch += 2 * nd(l); }
    fa + mid + ib + car + ch
}

/// drvBound (L61_Driver.lean:37), exact in u128.
fn drv_bound(m: u64, l: u64, t: u64) -> u128 {
    let m = m as u128; let l = l as u128; let t = t as u128;
    (m * (l + 1) + 2) * (2 * t + 31) + (m + 2) * (40 * l + 40) + 100
}

/// log2 of the exact driver_machine time, normalized cc = Q = 1, k0 = 0:
///   time = ((L + drvBound + 1)^2 + L + 1)^3 + 1
/// The inner square is computed exactly in u128 where it fits, else in f64.
fn tm2_log2_time(m: u64, l: u64, t: u64) -> f64 {
    let bound = drv_bound(m, l, t); // exact u128
    let l_f64 = l as f64;
    // inner = (L + B + 1)^2 + L + 1 ; (L+B+1) can exceed u128 sqrt range, use f64
    let s = l_f64 + bound as f64 + 1.0;
    let inner = s * s + l_f64 + 1.0;
    inner.log2() * 3.0 // ^3 dominates the +1
}

/// log2 of the driver_time_poly envelope constant
///   C = cc*(Q*(k0+1+(71*(m+2)+100))^2+1)^3 + 1, normalized cc = Q = 1, k0 = 0.
fn poly_log2_c(m: u64) -> f64 {
    let m = m as f64;
    let d = 71.0 * (m + 2.0) + 100.0;
    let e = 1.0 + d;
    let c = (e * e + 1.0).powf(3.0) + 1.0;
    c.log2()
}

/// log2 of the envelope C*(L+1)^6*(T+1)^6.
fn poly_log2_env(m: u64, l: u64, t: u64) -> f64 {
    let l_f64 = l as f64; let t_f64 = t as f64;
    poly_log2_c(m) + (l_f64 + 1.0).log2() * 6.0 + (t_f64 + 1.0).log2() * 6.0
}

fn main() {
    println!("# CONDITIONAL: assumes T = kappa * reference topology count; not an actual TM2 measurement");
    println!("L m D kappa nodes T log2_dvBound log2_tm2_time log2_envelope envelope_holds");
    let mut violations = 0;
    for &l in &[64u64, 256, 1024, 4096, 16384] {
        for &m in &[2u64, 3] {
            for &digits in &[2u64, 4, 16, 64, 256] {
                if digits > l + 2 { continue; }
                for &kappa in &[1u64, 10, 100] {
                    let nodes = node_count(l, m, digits);
                    let t = kappa * nodes;
                    let b = drv_bound(m, l, t);
                    let lt = tm2_log2_time(m, l, t);
                    let le = poly_log2_env(m, l, t);
                    let holds = lt <= le + 1e-9;
                    if !holds { violations += 1; }
                    println!("{} {} {} {} {} {} {:.1} {:.1} {:.1} {}",
                             l, m, digits, kappa, nodes, t,
                             (b as f64).log2(), lt, le, holds);
                }
            }
        }
    }
    println!("\nenvelope violations: {}", violations);

    // Finite consistency diagnostic for k = 1, 2, 6, 12.
    println!("\n# finite log2(time) - L/k diagnostic at m=2:");
    println!("L D kappa k log2time_minus_Lk");
    for &digits in &[4u64, 64] {
        for &kappa in &[1u64, 100] {
            for &k in &[1u64, 2, 6, 12] {
                let mut prev: Option<f64> = None;
                let mut growing = false;
                for &l in &[64u64, 256, 1024, 4096, 16384] {
                    let nodes = node_count(l, 2, digits);
                    let t = kappa * nodes;
                    let lt = tm2_log2_time(2, l, t);
                    let r = lt - (l / k) as f64;
                    println!("{} {} {} {} {:.1}", l, digits, kappa, k, r);
                    if let Some(p) = prev { if r > p + 1.0 { growing = true; } }
                    prev = Some(r);
                }
                println!("# m=2 D={} kappa={} k={}: growing={}", digits, kappa, k,
                         if growing { "YES (unexpected)" } else { "no (bounded/decreasing)" });
            }
        }
    }
    if violations > 0 {
        eprintln!("FAIL: {} envelope violations", violations);
        std::process::exit(1);
    }
    println!("\nAll conditional envelope arithmetic checks passed at every cell.");
}
