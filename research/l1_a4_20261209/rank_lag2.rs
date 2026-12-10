// Iteration 17: native evaluation-rank measurement, extended.
//
// Changes vs rank_lag.rs (iteration 16):
//   1. Incremental basis: the basis is carried across D; at each degree only
//      the D+1 monomials with e1 + e2 == D are reduced against it. This
//      computes the same rank_D values (rank is rank) but costs O(D) new
//      rows per degree instead of O(D^2), making t = 6 affordable.
//   2. Barrett reduction for the mod-p arithmetic (p < 2^16, products < p^2
//      < 2^16).
//   3. Support compression: every row vanishes off supp(f) (the grid points
//      where f != 0), so columns are restricted to supp(f); rank is unchanged
//      and the plateau target becomes |supp(f)|.
//   4. First-dependent-monomial reporting: the first degree-D monomial whose
//      row reduces to 0 (a syzygy of degree D) is recorded with its (e1, e2).
//
// Methodology cross-check: the incremental curves for t = 2..5 must reproduce
// the fresh-basis-per-D curves of rank_lag.rs (rank_lag_native.txt) exactly.
//
// Pre-registered predictions (before the t=6 run):
//   - first syzygy degree = K - 1 (the law from t=2..5: 3, 7, 15, 31 = 2^t-1)
//   - plateau = K^2 - zeros_f exactly (as at t=2..5)
//   - plateau degree ~ 2.2-2.3 x (K-1), i.e. ~140-145 at t=6
//
// Toy tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 rank_lag2.rs -o rank_lag2 && ./rank_lag2

struct Red {
    p: u64,
    m: u128,
}

impl Red {
    fn new(p: u64) -> Self {
        Red { p, m: (1u128 << 32) / p as u128 }
    }
    // valid for x < p^2
    #[inline]
    fn red(&self, x: u64) -> u64 {
        let q = ((x as u128 * self.m) >> 32) as u64;
        let r = x - q * self.p;
        if r >= self.p { r - self.p } else { r }
    }
}

fn pow_mod(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % m;
        }
        b = b * b % m;
        e >>= 1;
    }
    r
}

fn field_for(t: u32) -> u64 {
    match t {
        2 | 3 | 4 => 17,
        5 => 97,
        6 => 193,
        _ => panic!("t > 6 not configured"),
    }
}

fn is_curve_x(x: u64, a: u64, b: u64, p: u64) -> bool {
    let rhs = (pow_mod(x, 3, p) + a * x % p + b) % p;
    rhs != 0 && pow_mod(rhs, (p - 1) / 2, p) == 1
}

fn f_elim(z1: u64, z2: u64, xr: u64, a: u64, b: u64, p: u64) -> u64 {
    let u1 = (pow_mod(z1, 3, p) + a * z1 % p + b) % p;
    let u2 = (pow_mod(z2, 3, p) + a * z2 % p + b) % p;
    let lhs = ((xr + z1 + z2) % p * ((z2 + p - z1) % p) % p
        * ((z2 + p - z1) % p) % p
        + p - (u1 + u2) % p)
        % p;
    let sq = lhs * lhs % p;
    let prod = 4 * u1 % p * u2 % p;
    (sq + p - prod) % p
}

fn run(t: u32, dmax: u32) {
    run_with(t, field_for(t), dmax)
}

fn run_with(t: u32, p: u64, dmax: u32) {
    let rd = Red::new(p);
    let k = 1u64 << t;
    let mu: Vec<u64> = (1..p).filter(|z| pow_mod(*z, k, p) == 1).collect();
    let (a, b) = (2u64, 3u64);
    assert!((4 * pow_mod(a, 3, p) + 27 * pow_mod(b, 2, p)) % p != 0);
    let xr = if p == 17 && is_curve_x(5, a, b, p) {
        5
    } else {
        (0..p).find(|x| is_curve_x(*x, a, b, p)).expect("no curve point")
    };
    let grid: Vec<(u64, u64)> = mu.iter()
        .flat_map(|z1| mu.iter().map(move |z2| (*z1, *z2)))
        .collect();
    let fv: Vec<u64> = grid.iter()
        .map(|&(z1, z2)| f_elim(z1, z2, xr, a, b, p))
        .collect();
    let zeros_f = fv.iter().filter(|v| **v == 0).count();
    // f(z,z) = 0 identically (Lean: fS3_diag), so the diagonal is in
    // zeros_f; report the off-diagonal count against the K threshold of the
    // iteration-18 conditional theorem
    let diag_zeros = (0..p).filter(|z| {
        pow_mod(*z, k, p) == 1 && f_elim(*z, *z, xr, a, b, p) == 0
    }).count();
    let offdiag_zeros = zeros_f - diag_zeros;
    // support-compressed columns: keep only grid points where f != 0
    let supp: Vec<(u64, u64)> = grid.iter().copied()
        .zip(fv.iter().copied())
        .filter(|(_, f)| *f != 0)
        .map(|((z1, z2), _)| (z1, z2))
        .collect();
    let fv_s: Vec<u64> = supp.iter()
        .map(|&(z1, z2)| f_elim(z1, z2, xr, a, b, p))
        .collect();
    let dim = supp.len();
    assert!(dim == (k * k) as usize - zeros_f);

    // incremental basis over supp-compressed rows
    let mut basis: Vec<Vec<u64>> = Vec::new();
    let mut pivots: Vec<usize> = Vec::new();
    let mut curve: Vec<(u32, usize)> = Vec::new();
    let mut first_dep: Vec<(u32, u32, u32)> = Vec::new(); // (D, e1, e2)
    let mut plateau: Option<usize> = None;
    for d in 0..=dmax {
        let mut rank_added = 0usize;
        // new monomials of total degree exactly d: e1 = 0..d, e2 = d - e1
        // (d = 0 processes the constant monomial, whose row is f itself;
        // omitting it undercounts the rank by 1 until z1^K == 1 restores it)
        for e1 in 0..=d {
            let e2 = d - e1;
            let mut v = vec![0u64; dim];
            for (si, &(z1, z2)) in supp.iter().enumerate() {
                v[si] = rd.red(fv_s[si]
                    * pow_mod(z1, e1 as u64, p) % p
                    * pow_mod(z2, e2 as u64, p));
            }
            for bi in 0..basis.len() {
                let c = v[pivots[bi]];
                if c != 0 {
                    let row = &basis[bi];
                    for j in 0..dim {
                        v[j] = rd.red(v[j] + p - rd.red(c * row[j]));
                    }
                }
            }
            if let Some(piv) = v.iter().position(|x| *x != 0) {
                let inv = pow_mod(v[piv], p - 2, p);
                let mut nb = v.clone();
                for j in 0..dim {
                    nb[j] = nb[j] * inv % p;
                }
                for bi in 0..basis.len() {
                    let c2 = basis[bi][piv];
                    if c2 != 0 {
                        for j in 0..dim {
                            basis[bi][j] = rd.red(basis[bi][j] + p - rd.red(c2 * nb[j]));
                        }
                    }
                }
                basis.push(nb);
                pivots.push(piv);
                rank_added += 1;
            } else {
                first_dep.push((d, e1, e2));
            }
            if basis.len() == dim {
                break;
            }
        }
        let rank = basis.len();
        if d >= 1 {
            curve.push((d, rank));
        }
        if rank == dim {
            plateau = Some(rank);
            break;
        }
        if curve.len() >= 4 {
            let n = curve.len();
            if curve[n - 1].1 == rank && curve[n - 2].1 == rank
                && curve[n - 3].1 == rank && curve[n - 4].1 == rank {
                plateau = Some(rank);
                break;
            }
        }
        let _ = rank_added;
    }
    println!("t={} p={} K={} supp={} zeros_f={} diag_zeros={} offdiag_zeros={} xR={} plateau={:?} first_dep={:?}",
             t, p, k, dim, zeros_f, diag_zeros, offdiag_zeros, xr, plateau,
             first_dep.iter().take(6).collect::<Vec<_>>());
    println!("curve={:?}", curve);
}

fn main() {
    // cross-check degrees against rank_lag_native.txt (iteration 16, fresh
    // basis): t=2..5 must match exactly
    run(2, 12);
    run(3, 16);
    run(4, 30);
    run(5, 62);
    run(6, 160);
    // iteration 18: is the t=4 hypothesis failure (offdiag 20 >= K=16) a
    // p=17=K+1 artifact (grid = full torus)? Run t=4 at larger p.
    run_with(4, 97, 40);
    run_with(4, 193, 40);
    // extra evidence for the conditional theorem at other (t, p)
    run_with(2, 97, 12);
    run_with(3, 97, 16);
}
