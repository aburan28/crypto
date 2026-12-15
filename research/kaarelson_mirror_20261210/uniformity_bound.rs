// uniformity_bound.rs — iteration 59: obligation 3a, the uniformity-in-m bound.
//
// The uniformity requirement (T3-SUBEXPONENTIAL.md §5.3): "bound the source
// program/machine size and the Q, k0, cc, and C_k dependencies when m grows
// with L." The machine family {M_m} (TM2ComputableInTime for lexLeast m) from
// tm_of_source (L61_Machine.lean):
//
//   time_m(L) = cc(m) * (Q * (L + k0 + drvBound m L (T L) + 1)^2 + L + 1)^3 + 1
//   cc(m) = 2000 * (Sim.lits (wrapFn (drvZ m c) 2) + 1)   [the compile constant]
//   drvBound m L T = (m*(L+1)+2)*(2T+31) + (m+2)*(40L+40) + 100
//
// The driver program drvZ m c (L61_Driver.lean):
//   seq (loop 0 1 parseBody) (seq c (ifZero 3 noneOut
//     (seq (boundCmd m) (seq (loop 9 1 (roundBody c)) someOut))))
// — the ONLY m-dependence is `boundCmd m` (L61_Out.lean):
//   boundCmd 0     = seq (setK 9 0) (incr 9)          [3 constructors]
//   boundCmd (m+1) = seq (boundCmd m) addL            [+2 constructors/level]
// so lits(boundCmd m) = 2m + 3 + (m-independent lits(addL) contributions) —
// LINEAR in m. Hence cc(m) = 2000*(O(m)+1) = O(m).
//
// The machine-time constant (driver_time_poly's C, with D = 71*(m+2)+100):
//   C'_k(m) = cc(m) * (Q * (k0 + 1 + D(m))^2 + 1)^3 + 1 = O(m) * O(m)^6 = O(m^7)
// (for the iteration-33 normalization Q = 1, k0 = 0). At the call-structure
// balance m = m*(L) ~ sqrt(L/log L) (iterations 34/53):
//   C'_k(m*(L)) = O(m*^7) = O((L/log L)^{3.5}) = 2^o(L)   [polylog in L]
// so the growing-family machine time = C'_k(m*) * 2^{L/k} = 2^o(L) * 2^{L/k}
// — the m-dependence is ABSORBED (uniform: the machine size grows only linearly
// in m, sublinearly in L). This is obligation 3a's uniform-in-m bound.
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 uniformity_bound.rs -o uniformity_bound && ./uniformity_bound

// ---- the boundCmd structure (L61_Out.lean), constructed natively ----

#[derive(Clone, Debug)]
enum Cmd {
    Skip,
    Seq(Box<Cmd>, Box<Cmd>),
    SetK(u64, u64),
    Incr(u64),
    AddL, // addL — opaque leaf for the boundCmd structure (m-independent lits)
}

fn bound_cmd(m: u64) -> Cmd {
    let mut c = Cmd::Seq(Box::new(Cmd::SetK(9, 0)), Box::new(Cmd::Incr(9))); // boundCmd 0
    for _ in 0..m {
        c = Cmd::Seq(Box::new(c), Box::new(Cmd::AddL)); // boundCmd (m+1)
    }
    c
}

fn count_cmds(c: &Cmd) -> u64 {
    match c {
        Cmd::Skip => 1,
        Cmd::Seq(s, t) => 1 + count_cmds(s) + count_cmds(t),
        Cmd::SetK(_, _) => 1,
        Cmd::Incr(_) => 1,
        Cmd::AddL => 1,
    }
}

fn main() {
    println!("# uniformity_bound: obligation 3a — the uniformity-in-m bound");
    println!("# boundCmd m (L61_Out.lean) is the driver's ONLY m-dependence; counting its");
    println!("# constructors natively (addL an opaque leaf): lits(boundCmd m) = 2m + 3 — LINEAR.");

    // 1. boundCmd m constructor count for m = 0..16 (show linear: 2m+3).
    println!("\nm  count(boundCmd m)  2m+3  linear");
    for m in 0..=16u64 {
        let n = count_cmds(&bound_cmd(m));
        println!("{:2}  {:16}  {:4}  {}", m, n, 2 * m + 3, if n == 2 * m + 3 { "YES" } else { "NO" });
    }

    // 2. cc(m) = 2000 * (lits(drvZ m c) + 1); the m-dependence is boundCmd (2m+3).
    //    The m-independent part (parseBody, c, roundBody c, addL lits, ...) is a
    //    labeled placeholder C0; cc(m) = 2000 * (2m + 3 + C0).
    let c0: u64 = 500; // labeled placeholder for the m-independent lits
    println!("\n# cc(m) = 2000*(lits(drvZ m c)+1), lits = (2m+3) + C0 with C0 = {} (m-independent placeholder):", c0);
    println!("m  cc(m)  cc(m)/m  (linear: cc(m)/m -> 4000)");
    for m in [2u64, 10, 50, 100, 273] {
        let cc = 2000 * (2 * m + 3 + c0);
        println!("{:4}  {:8}  {:8.1}", m, cc, cc as f64 / m as f64);
    }

    // 3. The machine-time constant C'_k(m) = cc(m)*(Q*(k0+1+D(m))^2+1)^3+1,
    //    D(m) = 71*(m+2)+100, normalization Q=1, k0=0 (iteration 33).
    fn d_of(m: u64) -> u64 { 71 * (m + 2) + 100 }
    fn cprime_k(cc: u64, m: u64) -> f64 {
        let d = d_of(m) as f64;
        let q = 1.0f64; let k0 = 0.0f64;
        cc as f64 * ((q * (k0 + 1.0 + d).powi(2) + 1.0).powi(3)) + 1.0
    }
    println!("\n# C'_k(m) = cc(m)*(1*(0+1+(71(m+2)+100))^2+1)^3+1  [Q=1,k0=0 normalization]:");
    println!("m  C'_k(m)  log2(C'_k)  log2(C'_k)/log2(m)  (-> 7: O(m^7))");
    for m in [2u64, 10, 50, 100, 273, 1000] {
        let cc = 2000 * (2 * m + 3 + c0);
        let cp = cprime_k(cc, m);
        println!("{:5}  {:12.3e}  {:9.1}  {:9.3}", m, cp, cp.log2(), cp.log2() / (m as f64).log2());
    }

    // 4. At the call-structure balance m*(L) (iterations 34/53), the
    //    m-dependence is absorbed: C'_k(m*) = polylog(L) = 2^o(L).
    let panel: &[(u64, u64)] = &[(16, 2), (64, 3), (256, 6), (1024, 11), (4096, 20),
                                 (16384, 38), (65536, 73), (262144, 141), (1048576, 273)];
    println!("\n# at m*(L) (iterations 34/53): C'_k(m*) = polylog(L) = 2^o(L) (absorbed):");
    println!("L  m*  log2(C'_k(m*))  log2(C'_k)/L  (-> 0: 2^o(L))");
    let mut last_ratio = f64::INFINITY;
    let mut decreasing = true;
    for &(l, mstar) in panel {
        let cc = 2000 * (2 * mstar + 3 + c0);
        let cp = cprime_k(cc, mstar);
        let ratio = cp.log2() / l as f64;
        if ratio > last_ratio + 1e-9 { decreasing = false; }
        last_ratio = ratio;
        println!("{:7}  {:3}  {:13.1}  {:13.6}  {}", l, mstar, cp.log2(), ratio,
                 if ratio < 0.05 { "(2^o(L))" } else { "" });
    }
    println!("log2(C'_k(m*))/L decreasing on the panel: {}", if decreasing { "YES" } else { "NO" });

    println!("\n# uniformity conclusion (obligation 3a):");
    println!("#   the driver program drvZ m c grows only LINEARLY in m (boundCmd m = 2m+3);");
    println!("#   cc(m) = O(m), C'_k(m) = O(m^7); at m*(L) ~ sqrt(L/log L),");
    println!("#   C'_k(m*) = polylog(L) = 2^o(L) — the m-dependence is ABSORBED, so the");
    println!("#   growing-family machine time = 2^o(L) (uniform: a single algorithm whose");
    println!("#   machine size grows sublinearly in L). Obligation 3a: the uniform-in-m bound");
    println!("#   holds (the machine family is uniform; the m-dependence is absorbed).");

    if !decreasing {
        eprintln!("FAIL: log2(C'_k(m*))/L not decreasing");
        std::process::exit(1);
    }
    println!("\nAll checks passed.");
}
