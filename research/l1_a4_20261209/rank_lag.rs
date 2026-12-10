// Iteration 16: native (Rust) evaluation-rank measurement of the Kummer
// m = 2 tower system (reduced S_3 in z-coordinates), replacing the Python
// prototype per AGENTS.md "Implementation language: no Python".
//
// Object (same as rank_lag_proposition.py, iterations 12-15):
//   p(t) in {17, 97} with p = 1 mod 2^t;  K = 2^t;
//   mu = {z in F_p^* : z^K = 1};  grid = mu x mu  (K^2 points);
//   f(z1, z2) = [(x3 + x1 + x2)(x2 - x1)^2 - (u1 + u2)]^2 - 4 u1 u2,
//     the x-only S_3 with x_i = z_i, u_i = x_i^3 + a x_i + b, a = 2, b = 3,
//     x3 = xR fixed (xR = 5 at p = 17 to keep the iteration-15 chain, else
//     the first curve x-coordinate);
//   row(monomial z1^e1 z2^e2, e1 + e2 <= D) = (f * z^k)|_grid in F_p^{K^2};
//   rank_D = rank over F_p of {row(k) : e1 + e2 <= D}, computed with correct
//   RREF (explicit pivot array, fresh basis per D - the Python prototype's
//   argmax-based pivot choice could mis-reduce duplicate rows when an
//   exponent reaches K; this version eliminates against the stored pivot).
//
// Also reported per t: zeros_f (grid points where f vanishes; if > 0 the
// rank can never reach K^2), and reach_D = #{(a mod K, b mod K) : a + b <= D}
// (the monomial-span dimension; equals rank_D exactly when f is nowhere
// zero, since multiplication by f is then an automorphism of the function
// space). D_sol = first D with rank_D = K^2.
//
// Toy tier: [pcc:unverified][SCRATCH-UNCERTIFIED]; no claim beyond the table.
// Build/run: rustc -O --edition 2021 rank_lag.rs -o rank_lag && ./rank_lag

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

fn mod_inv(a: u64, p: u64) -> u64 {
    pow_mod(a, p - 2, p)
}

fn field_for(t: u32) -> u64 {
    match t {
        2 | 3 | 4 => 17,
        5 => 97,
        _ => panic!("t > 5 not configured"),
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

fn main() {
    for t in [2u32, 3, 4, 5] {
        let p = field_for(t);
        let k = 1u64 << t;
        let dim = (k * k) as usize;
        let mu: Vec<u64> = (1..p).filter(|z| pow_mod(*z, k, p) == 1).collect();
        let (a, b) = (2u64, 3u64);
        assert!((4 * pow_mod(a, 3, p) + 27 * pow_mod(b, 2, p)) % p != 0,
                "discriminant zero");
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

        let mut curve: Vec<(u32, usize)> = Vec::new();
        let mut d_sol: Option<u32> = None;
        let dmax = 60u32;
        let mut plateau: Option<usize> = None;
        for d in 1..=dmax {
            // rows: evaluations of z^k * f on the grid
            let mut rows: Vec<Vec<u64>> = Vec::new();
            for e1 in 0..=d {
                for e2 in 0..=(d - e1) {
                    let mut v = vec![0u64; dim];
                    for (gi, &(z1, z2)) in grid.iter().enumerate() {
                        v[gi] = fv[gi] * pow_mod(z1, e1 as u64, p) % p
                            * pow_mod(z2, e2 as u64, p) % p;
                    }
                    rows.push(v);
                }
            }
            // correct RREF: explicit pivots, fresh basis per D
            let mut basis: Vec<Vec<u64>> = Vec::new();
            let mut pivots: Vec<usize> = Vec::new();
            for mut v in rows {
                for bi in 0..basis.len() {
                    let c = v[pivots[bi]];
                    if c != 0 {
                        let row = &basis[bi];
                        for j in 0..dim {
                            v[j] = (v[j] + p - c * row[j] % p) % p;
                        }
                    }
                }
                if let Some(piv) = v.iter().position(|x| *x != 0) {
                    let inv = mod_inv(v[piv], p);
                    let mut nb = v.clone();
                    for j in 0..dim {
                        nb[j] = nb[j] * inv % p;
                    }
                    for bi in 0..basis.len() {
                        let c2 = basis[bi][piv];
                        if c2 != 0 {
                            for j in 0..dim {
                                basis[bi][j] =
                                    (basis[bi][j] + p - c2 * nb[j] % p) % p;
                            }
                        }
                    }
                    basis.push(nb);
                    pivots.push(piv);
                }
                if basis.len() == dim {
                    break;
                }
            }
            let rank = basis.len();
            curve.push((d, rank));
            if rank == dim {
                d_sol = Some(d);
                break;
            }
            // plateau detection: four consecutive degrees with equal rank
            // mean the multiplier span has filled supp(f) (rows vanish off
            // supp(f), so the rank can grow no further). Observed curves are
            // strictly increasing up to the plateau, so four-in-a-row is a
            // safe stop; a transient stall would need > 3.
            if curve.len() >= 4 {
                let n = curve.len();
                if curve[n - 1].1 == rank && curve[n - 2].1 == rank
                    && curve[n - 3].1 == rank && curve[n - 4].1 == rank {
                    plateau = Some(rank);
                    break;
                }
            }
        }
        // reach at the final D (monomial-span dimension upper reference)
        let d_final = curve.last().map(|(d, _)| *d).unwrap_or(0);
        let reach: usize = (0..k)
            .map(|a| (0..k)
                .filter(|b| a + *b <= d_final as u64)
                .count())
            .sum();
        println!("t={} p={} K={} dim={} zeros_f={} xR={} D_sol={:?} plateau={:?} reach_at_Dfinal={} curve={:?}",
                 t, p, k, dim, zeros_f, xr, d_sol, plateau, reach, curve);
    }
}
