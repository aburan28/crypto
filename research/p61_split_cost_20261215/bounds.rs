// Exact floors of lower bounds, in units of one table insertion or one probe.
// No curve data, witnesses or full-size allocations are used.
mod signed;

fn cube_floor(x: u128) -> u128 {
    // Values in this ledger have less than 90 bits.
    let (mut lo, mut hi) = (0u128, 1u128 << 30);
    assert!(x < hi.pow(3));
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if mid.pow(3) <= x {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    assert!(lo.pow(3) <= x && x < (lo + 1).pow(3));
    lo
}

fn main() {
    const N: u128 = 2_305_843_010_027_268_529 - 1;
    const B: u128 = 202;
    const NROWS: u128 = B + 1;
    let d = signed::rows(B);
    assert_eq!(d[7], 348_768_274_955_584);
    assert!(d[7] < N);
    println!("method,credits,left_rank,left_capacity,right_capacity,support_cap,online_floor,cold_floor");
    // Minimize M + n*(2N-s+M)/(2M) over real M>0. Round once, downward.
    // With M capped by the right rank, the minimum may be at that endpoint.
    for n in [1, NROWS] {
        for s in [N, d[7]] {
            let twice_c = n * (2 * N - s);
            let floor = ((4 * twice_c).isqrt() + n) / 2;
            println!("static,{n},,,,{s},,{floor}");
        }
    }
    // Here draw generation also costs one unit, but rejecting the input
    // before probing is free. The cube of twice the leading term is 108 n²N/F.
    for f in [1, 2] {
        let floor = (cube_floor(108 * NROWS * NROWS * N / f) + NROWS) / 2;
        println!("routed_draw_F{f},{NROWS},,,,{N},,{floor}");
    }
    let n = NROWS;
    let s = d[7];
    let twice_c = n * (2 * N - s);
    let free_floor = ((4 * twice_c).isqrt() + n) / 2;
    for j in 1..=6 {
        let (left, right) = (d[j], d[7 - j]);
        let probes = (twice_c + n * right) / (2 * right);
        let cold = if 2 * right * right <= twice_c {
            right + probes
        } else {
            free_floor
        };
        assert!(cold >= free_floor);
        println!("static_capped,{n},{j},{left},{right},{s},{probes},{cold}");
        // Exclude all inputs in 7A. The rest must exhaust a literal scan.
        let miss = n * (N - s) * left / s;
        let ordinary = n * (N - s) * signed::binomial(2 * B + j as u128 - 1, j as u128)
            / signed::binomial(2 * B + 6, 7);
        assert!(miss >= ordinary);
        if j == 1 {
            // The first rank is exactly 2B. Coupling the rank-six table
            // with the hit count also charges the setup on small sumsets.
            let floor = (4 * right * n * N * left / s).isqrt() - n * left;
            assert!(floor > free_floor);
            println!("full_cold_first,{n},{j},{left},{right},{s},,{floor}");
        }
        println!("full_miss_signed,{n},{j},{left},{right},{s},{miss},");
        println!("full_miss_ordinary,{n},{j},{left},{right},{s},{ordinary},");
    }
}
