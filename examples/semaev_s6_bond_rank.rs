//! The decisive `m = 5` bond rank for KB `KN-OPEN-007`: the exact rank of the
//! `2|3` unfolding of `S_6(x_1..x_5; z)` over `F_p`, without materialising the
//! dense `S_6` by the repository's recursive evaluator.
//!
//! The recursion is
//!
//! ```text
//! S_{m+1}(x_1..x_m; z) = Res_X( S_3(x_1,x_2,X), S_m(X, x_3..x_m; z) ),
//! ```
//!
//! so `S_6` is the determinant of the `10 x 10` Sylvester matrix of a quadratic
//! and an octic in `X`.  This runner evaluates that determinant on the grid
//! `{0..16}^5`, interpolates the coefficient tensor, and computes the rank of
//! the `2|3` and `1|4` unfoldings exactly over `F_p`.
//!
//! **Validation chain.** The same determinant path, run one arity lower, must
//! reproduce the module's dense `S_5` coefficient tensor bit for bit (and `S_4`
//! likewise).  Only then is the `S_6` path used; the runner exits non-zero if
//! either check fails.
//!
//! ```text
//! cargo run --release --example semaev_s6_bond_rank -- --json-out /tmp/s6.json
//! ```

use crypto_lib::cryptanalysis::semaev_prime_poly::{interpolate, Curve, Fp, MPoly};
use crypto_lib::hash::sha256::sha256;
use std::time::Instant;

const DOMAIN: &str = "semaev-s6-bond-rank-20261212";

fn stream_seed(name: &str) -> u64 {
    let tag = format!("{DOMAIN}/{name}/v1");
    let d = sha256(tag.as_bytes());
    let mut b = [0u8; 8];
    b.copy_from_slice(&d[..8]);
    u64::from_le_bytes(b)
}

struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// Determinant of a small dense matrix over `F_p` (Gaussian elimination).
fn det_mod(f: Fp, mut m: Vec<Vec<u64>>) -> u64 {
    let n = m.len();
    let mut det = 1u64;
    for col in 0..n {
        let mut piv = None;
        for r in col..n {
            if m[r][col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p) = piv else { return 0 };
        if p != col {
            m.swap(p, col);
            det = f.neg(det);
        }
        let lead = m[col][col];
        det = f.mul(det, lead);
        let inv = f.inv(lead);
        for r in col + 1..n {
            if m[r][col] != 0 {
                let factor = f.mul(m[r][col], inv);
                for c in col..n {
                    m[r][c] = f.sub(m[r][c], f.mul(factor, m[col][c]));
                }
            }
        }
    }
    det
}

/// Rank over `F_p` (row echelon), matrix given row-major.
fn rank_mod(f: Fp, mut m: Vec<Vec<u64>>) -> usize {
    let rows = m.len();
    if rows == 0 {
        return 0;
    }
    let cols = m[0].len();
    let mut rank = 0usize;
    for col in 0..cols {
        let mut piv = None;
        for r in rank..rows {
            if m[r][col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p) = piv else { continue };
        m.swap(rank, p);
        let inv = f.inv(m[rank][col]);
        for c in col..cols {
            m[rank][c] = f.mul(m[rank][c], inv);
        }
        for r in 0..rows {
            if r != rank && m[r][col] != 0 {
                let factor = m[r][col];
                for c in col..cols {
                    m[r][c] = f.sub(m[r][c], f.mul(factor, m[rank][c]));
                }
            }
        }
        rank += 1;
        if rank == rows {
            break;
        }
    }
    rank
}

/// Coefficients (lowest first) in the last argument of `S_3(u, v, X)`.
fn quad_in_last(curve: &Curve, u: u64, v: u64) -> [u64; 3] {
    let nodes = [0u64, 1, 2];
    let vals: Vec<u64> = nodes.iter().map(|&t| curve.s3(u, v, t)).collect();
    let p = interpolate(curve.f, &nodes, &vals);
    [p[0], p[1], p[2]]
}

/// Sylvester resultant of a degree-2 and a degree-`n` polynomial in `X`:
/// `n` rows of the quadratic, 2 rows of the other.
fn sylvester_det(f: Fp, a: &[u64], b: &[u64]) -> u64 {
    let n = b.len() - 1; // degree of b
    let size = 2 + n;
    let mut m = vec![vec![0u64; size]; size];
    for i in 0..n {
        for (k, &c) in a.iter().enumerate() {
            m[i][i + k] = c;
        }
    }
    for j in 0..2 {
        for (k, &c) in b.iter().enumerate() {
            m[n + j][j + k] = c;
        }
    }
    det_mod(f, m)
}

/// `S_{m+1}` coefficient tensor built along the determinant path: the result of
/// `Res_X(S_3(x_1,x_2,X), S_m(X, x_3..x_m; z))` as a Sylvester determinant,
/// evaluated on the full `(2^{m-1}+1)^m` grid and interpolated.  The inner
/// `S_m` is read as a family of `(m-2)`-variable polynomials in `x_3..x_m`
/// (one per power of `X`), so no dense `S_{m+1}` evaluator is used.
fn build_by_sylvester(curve: &Curve, m: usize, z: u64) -> MPoly {
    let f = curve.f;
    let side = (1usize << (m - 1)) + 1;
    let inner = curve.summation_poly(m - 1, z); // S_m, variables (X, x_3..x_m)
    let inner_side = inner.deg + 1;
    let inner_vars = m - 1;
    let sub_deg = 1usize << (m - 2); // degree of S_m in X

    // coefficient of X^k in S_m as a polynomial in the remaining m-2 variables
    let sub_side = inner_side;
    let mut subs: Vec<MPoly> = Vec::with_capacity(sub_deg + 1);
    for k in 0..=sub_deg {
        let vars = inner_vars - 1;
        let mut coeffs = vec![0u64; sub_side.pow(vars as u32)];
        let mut exp = vec![0usize; inner_vars];
        exp[0] = k;
        for idx in 0..coeffs.len() {
            // first of the remaining variables is fastest
            let mut rem = idx;
            for v in (1..inner_vars).rev() {
                exp[v] = rem % sub_side;
                rem /= sub_side;
            }
            let mut ex = exp.clone();
            ex[0] = k;
            coeffs[idx] = inner.coeff(&ex);
        }
        subs.push(MPoly {
            f,
            vars,
            deg: sub_side - 1,
            coeffs,
        });
    }

    // quadratic coefficients S_3(x_1,x_2,X) for every (x_1,x_2) pair
    let mut quads = vec![[0u64; 3]; side * side];
    for x1 in 0..side {
        for x2 in 0..side {
            quads[x2 * side + x1] = quad_in_last(curve, x1 as u64, x2 as u64);
        }
    }

    let mut grid = vec![0u64; side.pow(m as u32)];
    let mut point = vec![0u64; sub_deg + 1];
    let mut coord = vec![0u64; m];
    for idx in 0..grid.len() {
        // first variable fastest
        let mut rem = idx;
        for slot in coord.iter_mut() {
            *slot = (rem % side) as u64;
            rem /= side;
        }
        for (k, sub) in subs.iter().enumerate() {
            point[k] = if sub.vars == 0 {
                sub.coeffs[0]
            } else {
                sub.eval(&coord[2..])
            };
        }
        let key = coord[1] as usize * side + coord[0] as usize;
        grid[idx] = sylvester_det(f, &quads[key], &point);
    }
    MPoly::interpolate_grid(f, m, side - 1, grid)
}

/// Rank of the unfolding of `poly` with the axes in `left` against the rest.
fn unfolding_rank(
    curve: &Curve,
    poly: &MPoly,
    m: usize,
    left_mask: usize,
) -> (usize, usize, usize) {
    let side = poly.deg + 1;
    let dims = vec![side; m];
    let left_axes: Vec<usize> = (0..m).filter(|i| left_mask >> i & 1 == 1).collect();
    let right_axes: Vec<usize> = (0..m).filter(|i| left_mask >> i & 1 == 0).collect();
    let ld: usize = left_axes.iter().map(|&i| dims[i]).product();
    let rd: usize = right_axes.iter().map(|&i| dims[i]).product();
    let mut mat = vec![vec![0u64; rd]; ld];
    let mut exp = vec![0usize; m];
    for (li, row) in mat.iter_mut().enumerate() {
        let mut rem = li;
        for &ax in left_axes.iter().rev() {
            exp[ax] = rem % dims[ax];
            rem /= dims[ax];
        }
        for (ri, cell) in row.iter_mut().enumerate() {
            let mut rem = ri;
            for &ax in right_axes.iter().rev() {
                exp[ax] = rem % dims[ax];
                rem /= dims[ax];
            }
            *cell = poly.coeff(&exp);
        }
    }
    let rank = rank_mod(curve.f, mat);
    (rank, ld.min(rd), ld * rd)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out_path = args
        .iter()
        .position(|a| a == "--json-out")
        .and_then(|i| args.get(i + 1))
        .cloned()
        .unwrap_or_else(|| "semaev_s6_bond_rank.json".to_string());
    let zs: usize = args
        .iter()
        .position(|a| a == "--zs")
        .and_then(|i| args.get(i + 1))
        .and_then(|v| v.parse().ok())
        .unwrap_or(2);
    let ps: Vec<u64> = args
        .iter()
        .position(|a| a == "--ps")
        .and_then(|i| args.get(i + 1))
        .map(|v| v.split(',').filter_map(|s| s.parse().ok()).collect())
        .unwrap_or_else(|| vec![1009]);

    let mut all_rows: Vec<(u64, u64, u64, usize, usize)> = Vec::new();
    let mut all_sym: Vec<(u64, u64, u64, u64)> = Vec::new();
    let mut all_val: Vec<(u64, u64, u64, u64)> = Vec::new();
    for &p in &ps {
        let curve = Curve::new(p, 1, 1);
        let f = curve.f;

        // ---- validation: the determinant path must reproduce the dense tensor ----
        let mut rng = SplitMix64(stream_seed("target"));
        for m in [3usize, 4] {
            let mut z = rng.below(p);
            while f.pow(
                f.add(f.add(f.mul(f.mul(z, z), z), f.mul(curve.a, z)), curve.b),
                (p - 1) / 2,
            ) != 1
            {
                z = rng.below(p);
            }
            let dense = curve.summation_poly(m, z);
            let by_det = build_by_sylvester(&curve, m, z);
            let mut mismatches = 0usize;
            let side = dense.deg + 1;
            let mut exp = vec![0usize; m];
            for idx in 0..side.pow(m as u32) {
                let mut rem = idx;
                for k in (0..m).rev() {
                    exp[k] = rem % side;
                    rem /= side;
                }
                if dense.coeff(&exp) != by_det.coeff(&exp) {
                    mismatches += 1;
                }
            }
            println!(
                "validation m={m} p={p} z={z}: coefficient mismatches {mismatches} of {}",
                side.pow(m as u32)
            );
            all_val.push((p, m as u64, z, mismatches as u64));
            assert_eq!(
                mismatches, 0,
                "determinant path disagrees with the dense builder"
            );
        }

        // ---- S6: the decisive rank ---------------------------------------------
        let mut zs_used = 0usize;
        let mut seen = std::collections::BTreeSet::new();
        while zs_used < zs {
            let z = rng.below(p);
            let rhs = f.add(f.add(f.mul(f.mul(z, z), z), f.mul(curve.a, z)), curve.b);
            if rhs == 0 || !seen.insert(z) || f.pow(rhs, (p - 1) / 2) != 1 {
                continue;
            }
            zs_used += 1;
            let t0 = Instant::now();
            let s6 = build_by_sylvester(&curve, 5, z);
            let build = t0.elapsed();
            // symmetry control: S_{m+1} is symmetric in its summands
            let mut sym_ok = 0usize;
            let mut sym_bad = 0usize;
            {
                let mut r = SplitMix64(stream_seed(&format!("symmetry/z{z}")));
                for _ in 0..8 {
                    let xs: Vec<u64> = (0..5).map(|_| r.below(p)).collect();
                    let v = s6.eval(&xs);
                    let mut perm = xs.clone();
                    perm.swap(0, 4);
                    perm.swap(1, 3);
                    if s6.eval(&perm) == v {
                        sym_ok += 1;
                    } else {
                        sym_bad += 1;
                    }
                }
            }
            println!("S6 p={p} z={z}: symmetry control {sym_ok} ok, {sym_bad} bad");
            all_sym.push((p, z, sym_ok as u64, sym_bad as u64));
            for mask in [3usize, 1] {
                // 2|3 (bits 0,1) and 1|4 (bit 0)
                let t1 = Instant::now();
                let (rank, full, cells) = unfolding_rank(&curve, &s6, 5, mask);
                let rank_time = t1.elapsed();
                all_rows.push((p, z, mask as u64, rank, full));
                println!(
                    "S6 p={p} z={z} mask={mask} rank={rank}/{full} ({} cells) build={:?} rank={:?}",
                    cells, build, rank_time
                );
            }
        }
    }
    // ---- receipt -----------------------------------------------------------
    let mut json = String::from("{\n");
    json.push_str(&format!(
        "  \"lead\": \"crypto-autoresearcher:knowledge/open-problems/KN-OPEN-007.md\",\n  \"runner\": \"examples/semaev_s6_bond_rank.rs\",\n  \"domain\": \"{DOMAIN}\",\n  \"ps\": {:?},\n  \"streams\": {{\"target/v1\": {}}},\n  \"validation\": [",
        ps,
        stream_seed("target")
    ));
    for (i, (p, m, z, mm)) in all_val.iter().enumerate() {
        if i > 0 {
            json.push(',');
        }
        json.push_str(&format!(
            "{{\"p\":{p},\"m\":{m},\"z\":{z},\"coefficient_mismatches\":{mm}}}"
        ));
    }
    json.push_str("],\n  \"symmetry\": [");
    for (i, (p, z, ok, bad)) in all_sym.iter().enumerate() {
        if i > 0 {
            json.push(',');
        }
        json.push_str(&format!(
            "{{\"p\":{p},\"z\":{z},\"ok\":{ok},\"bad\":{bad}}}"
        ));
    }
    json.push_str("],\n  \"rows\": [\n");
    for (i, r) in all_rows.iter().enumerate() {
        json.push_str(&format!(
            "    {{\"p\":{},\"z\":{},\"mask\":{},\"rank\":{},\"full\":{}}}",
            r.0, r.1, r.2, r.3, r.4
        ));
        if i + 1 < all_rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ]\n}\n");
    std::fs::write(&out_path, &json).expect("write receipt");
    println!("receipt: {out_path}");
}
