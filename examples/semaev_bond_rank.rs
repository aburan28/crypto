//! Bond ranks of the recursive Semaev tensors — the native test of KB
//! `KN-OPEN-007` ("do the intermediate bond tensors of the recursive Semaev
//! resultant tree admit low-rank factorizations over `F_p`, with the
//! recall-0.99 bond rank growing with exponent `< 1` in the per-variable
//! degree?").
//!
//! For a fixed target `z = x(Q)` the dense polynomial `S_{m+1}(x_1..x_m; z)`
//! is a coefficient tensor of shape `(d+1)^m` with `d = 2^{m-1}`.  Its tensor
//! train (bond) ranks are exactly the ranks of its bipartite unfoldings.  This
//! runner computes every one of them over `F_p` by Gaussian elimination, for
//! all `2^{m-1}-1` nontrivial bipartitions, and compares each rank with the
//! maximal possible value `min(dim_left, dim_right)`.
//!
//! * A rank **strictly below** the maximum at a bond that a contraction would
//!   use is a real representation deficiency (the positive side of
//!   `KN-OPEN-007`).
//! * Full rank at every bond means rank truncation cannot compress the object
//!   and contraction degenerates to dense elimination (the negative side) at
//!   the tested sizes.
//!
//! Controls: a random tensor of the same shape (expected full rank at every
//! bond) and a planted rank-3 tensor (the routine must return 3) validate the
//! rank routine itself.
//!
//! ```text
//! cargo run --release --example semaev_bond_rank -- --json-out /tmp/bond.json
//! ```

use crypto_lib::cryptanalysis::semaev_prime_poly::{Curve, Fp};
use crypto_lib::hash::sha256::sha256;

const DOMAIN: &str = "semaev-bond-rank-20261212";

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

/// Row-echelon rank over `F_p` (dense `rows × cols`, `mod p` entries).
fn rank_mod(f: Fp, mat: &mut [Vec<u64>]) -> usize {
    let rows = mat.len();
    if rows == 0 {
        return 0;
    }
    let cols = mat[0].len();
    let mut rank = 0usize;
    for col in 0..cols {
        let mut piv = None;
        for r in rank..rows {
            if mat[r][col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p) = piv else { continue };
        mat.swap(rank, p);
        let inv = f.inv(mat[rank][col]);
        for c in col..cols {
            mat[rank][c] = f.mul(mat[rank][c], inv);
        }
        for r in 0..rows {
            if r != rank && mat[r][col] != 0 {
                let factor = mat[r][col];
                for c in col..cols {
                    mat[r][c] = f.sub(mat[r][c], f.mul(factor, mat[rank][c]));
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

/// Split a coefficient tensor of shape `dims` into the unfolding of the axes in
/// `left` against the rest, as a dense matrix.
fn unfold(dims: &[usize], coef: &dyn Fn(&[usize]) -> u64, left_mask: usize) -> Vec<Vec<u64>> {
    let m = dims.len();
    let left_axes: Vec<usize> = (0..m).filter(|i| left_mask >> i & 1 == 1).collect();
    let right_axes: Vec<usize> = (0..m).filter(|i| left_mask >> i & 1 == 0).collect();
    let left_dim: usize = left_axes.iter().map(|&i| dims[i]).product();
    let right_dim: usize = right_axes.iter().map(|&i| dims[i]).product();
    let mut mat = vec![vec![0u64; right_dim]; left_dim];
    let mut exp = vec![0usize; m];
    for (li, lrow) in mat.iter_mut().enumerate() {
        // decode li into the left axes
        let mut rem = li;
        for &ax in left_axes.iter().rev() {
            exp[ax] = rem % dims[ax];
            rem /= dims[ax];
        }
        for (ri, cell) in lrow.iter_mut().enumerate() {
            let mut rem = ri;
            for &ax in right_axes.iter().rev() {
                exp[ax] = rem % dims[ax];
                rem /= dims[ax];
            }
            *cell = coef(&exp);
        }
    }
    mat
}

struct Row {
    label: String,
    p: u64,
    m: usize,
    side: usize,
    mask: usize,
    left_dim: usize,
    right_dim: usize,
    rank: usize,
    full: usize,
    z: u64,
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out_path = args
        .iter()
        .position(|a| a == "--json-out")
        .and_then(|i| args.get(i + 1))
        .cloned()
        .unwrap_or_else(|| "semaev_bond_rank.json".to_string());
    let zs: usize = args
        .iter()
        .position(|a| a == "--zs")
        .and_then(|i| args.get(i + 1))
        .and_then(|v| v.parse().ok())
        .unwrap_or(6);

    let mut rows: Vec<Row> = Vec::new();

    // ---- rank-routine controls -------------------------------------------
    // (a) random 9x9 matrix: expected rank 9 with overwhelming probability;
    // (b) planted rank 3 as an outer product of three random vectors.
    let fp = Fp::new(1009);
    let mut rng = SplitMix64(stream_seed("control/random"));
    let mut rnd = vec![vec![0u64; 9]; 9];
    for r in rnd.iter_mut() {
        for c in r.iter_mut() {
            *c = rng.below(1009);
        }
    }
    let rnd_rank = rank_mod(fp, &mut rnd);
    // proper planted rank-3: three rank-1 terms with independent row and
    // column vectors
    let vecs: Vec<Vec<u64>> = (0..6)
        .map(|_| (0..9).map(|_| rng.below(1009)).collect())
        .collect();
    let mut planted = vec![vec![0u64; 9]; 9];
    for i in 0..9 {
        for j in 0..9 {
            let mut s = 0u64;
            for k in 0..3 {
                s = (s + vecs[2 * k][i] * vecs[2 * k + 1][j]) % 1009;
            }
            planted[i][j] = s;
        }
    }
    let planted_rank = rank_mod(fp, &mut planted);
    println!(
        "controls: random 9x9 rank {} (expect 9); planted rank-3 rank {} (expect 3)",
        rnd_rank, planted_rank
    );
    assert_eq!(rnd_rank, 9, "rank routine failed the random control");
    assert_eq!(planted_rank, 3, "rank routine failed the planted control");

    // ---- Semaev tensors ---------------------------------------------------
    for &p in &[31u64, 127, 1009] {
        let curve = Curve::new(p, 1, 1);
        for m in 2..=4usize {
            let cell_start = std::time::Instant::now();
            // coefficient side: degree d = 2^{m-1} in each variable, so d+1
            let side = (1usize << (m - 1)) + 1;
            let dims = vec![side; m];
            let mut rng = SplitMix64(stream_seed(&format!("target/p{p}/m{m}")));
            let mut seen = std::collections::BTreeSet::new();
            let mut zs_used = 0usize;
            while zs_used < zs {
                let z = rng.below(p);
                // targets must be x-coordinates of curve points: an off-curve
                // z degenerates the polynomial (recorded in RUN.md)
                let rhs = curve.f.add(
                    curve
                        .f
                        .add(curve.f.mul(curve.f.mul(z, z), z), curve.f.mul(curve.a, z)),
                    curve.b,
                );
                if rhs == 0 || !seen.insert(z) {
                    continue;
                }
                if curve.f.pow(rhs, (p - 1) / 2) != 1 {
                    continue;
                }
                zs_used += 1;
                let t0 = std::time::Instant::now();
                let poly = curve.summation_poly(m, z);
                let build_ms = t0.elapsed().as_millis();
                let coef = |e: &[usize]| poly.coeff(e);
                for mask in 1..(1usize << m) - 1 {
                    let left_dim: usize = (0..m)
                        .filter(|i| mask >> i & 1 == 1)
                        .map(|i| dims[i])
                        .product();
                    let right_dim: usize = (0..m)
                        .filter(|i| mask >> i & 1 == 0)
                        .map(|i| dims[i])
                        .product();
                    let mut mat = unfold(&dims, &coef, mask);
                    let rank = rank_mod(curve.f, &mut mat);
                    let _ = build_ms;
                    rows.push(Row {
                        label: "semaev".to_string(),
                        p,
                        m,
                        side,
                        mask,
                        left_dim,
                        right_dim,
                        rank,
                        full: left_dim.min(right_dim),
                        z,
                    });
                }
            }
            eprintln!(
                "p={p} m={m} side={side} zs={zs_used} elapsed={:?}",
                cell_start.elapsed()
            );
        }
    }

    // ---- receipt ----------------------------------------------------------
    let deficits: Vec<&Row> = rows.iter().filter(|r| r.rank < r.full).collect();
    let mut json = String::from("{\n");
    json.push_str(&format!(
        "  \"lead\": \"crypto-autoresearcher:knowledge/open-problems/KN-OPEN-007.md\",\n  \"runner\": \"examples/semaev_bond_rank.rs\",\n  \"domain\": \"{DOMAIN}\",\n  \"streams\": {{\"target/v1\": {},\"control/random/v1\": {}}},\n  \"controls\": {{\"random_9x9_rank\": {},\"planted_rank3\": {}}},\n  \"rows\": [\n",
        stream_seed("target"),
        stream_seed("control/random"),
        rnd_rank,
        planted_rank
    ));
    for (i, r) in rows.iter().enumerate() {
        json.push_str(&format!(
            "    {{\"label\":\"{}\",\"p\":{},\"m\":{},\"side\":{},\"mask\":{},\"left\":{},\"right\":{},\"rank\":{},\"full\":{},\"z\":{}}}",
            r.label, r.p, r.m, r.side, r.mask, r.left_dim, r.right_dim, r.rank, r.full, r.z
        ));
        if i + 1 < rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ]\n}\n");
    std::fs::write(&out_path, &json).expect("write receipt");

    println!(
        "rows: {}  deficient bonds: {}  receipt: {}",
        rows.len(),
        deficits.len(),
        out_path
    );
    for d in &deficits {
        println!(
            "  deficit p={} m={} mask={} dims {}x{} rank {} < {}  z={}",
            d.p, d.m, d.mask, d.left_dim, d.right_dim, d.rank, d.full, d.z
        );
    }
}
