//! Exact rank over `F_r` (r an odd prime < 2^32) by sparse Gaussian elimination with pivots keyed by
//! leading column. Adapted from `linalg.rs` of isogeny-labs/crypto#8170 (with credit) to rows with
//! arbitrary `F_r` coefficients, so that the same elimination computes the rank of the factor-base
//! projection (the independent check on identity I) and of the carrier-augmented matrix `[M_FB | G | Q]`.
use crate::ec::modinv;

/// Sparse row over `F_r`: (column, nonzero value), sorted by column.
pub type SRow = Vec<(usize, u64)>;

/// `dst <- dst - f * src`, both sorted by column; drops zeros.
fn axpy(dst: &SRow, src: &SRow, f: u64, r: u64) -> SRow {
    let mut out: SRow = Vec::with_capacity(dst.len() + src.len());
    let (mut i, mut j) = (0usize, 0usize);
    while i < dst.len() || j < src.len() {
        let take_dst = j >= src.len() || (i < dst.len() && dst[i].0 <= src[j].0);
        let take_src = i >= dst.len() || (j < src.len() && src[j].0 <= dst[i].0);
        if take_dst && take_src {
            let v = (dst[i].1 + r - f * src[j].1 % r) % r;
            if v != 0 {
                out.push((dst[i].0, v));
            }
            i += 1;
            j += 1;
        } else if take_dst {
            out.push(dst[i]);
            i += 1;
        } else {
            let v = (r - f * src[j].1 % r) % r;
            if v != 0 {
                out.push((src[j].0, v));
            }
            j += 1;
        }
    }
    out
}

/// Rank of the matrix over `F_r`, by elimination.
pub fn rank_sparse(rows: &[SRow], r: u64) -> usize {
    let mut pivots: std::collections::HashMap<usize, SRow> = std::collections::HashMap::with_capacity(rows.len());
    let mut rank = 0usize;
    for row in rows {
        let mut cur: SRow = row.iter().filter(|&(_, v)| v % r != 0).map(|&(c, v)| (c, v % r)).collect();
        cur.sort_by_key(|t| t.0);
        while let Some(&(lead, _)) = cur.first() {
            match pivots.get(&lead) {
                Some(p) => {
                    let f = cur[0].1; // p has a leading 1
                    cur = axpy(&cur, p, f, r);
                }
                None => {
                    let inv = modinv(cur[0].1, r);
                    for e in cur.iter_mut() {
                        e.1 = e.1 * inv % r;
                    }
                    pivots.insert(lead, cur);
                    rank += 1;
                    break;
                }
            }
        }
    }
    rank
}

/// `±1` rows of the factor-base projection as sparse rows over `F_r`.
pub fn to_srows(rows: &[crate::harvest::Row], r: u64) -> Vec<SRow> {
    rows.iter()
        .map(|row| {
            let mut v: SRow = row.iter().map(|&(c, s)| (c, if s > 0 { 1u64 } else { r - 1 })).collect();
            v.sort_by_key(|t| t.0);
            v
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::harvest::normalize;

    fn r2(i: usize, si: i8, j: usize, sj: i8) -> crate::harvest::Row {
        normalize(vec![(i, si), (j, sj)])
    }

    #[test]
    fn small_ranks_are_exact() {
        let p = 16493u64;
        let m = to_srows(&[r2(0, 1, 1, -1)], p);
        assert_eq!(rank_sparse(&m, p), 1);
        let m = to_srows(&[r2(0, 1, 1, -1), r2(1, 1, 2, -1), r2(2, 1, 3, -1)], p);
        assert_eq!(rank_sparse(&m, p), 3);
        let m = to_srows(&[r2(0, 1, 1, -1), r2(1, 1, 2, -1), r2(0, 1, 2, -1)], p);
        assert_eq!(rank_sparse(&m, p), 2);
        let m = to_srows(&[r2(0, 1, 1, 1), r2(1, 1, 2, 1), r2(0, 1, 2, 1)], p);
        assert_eq!(rank_sparse(&m, p), 3);
        let m = to_srows(&[r2(0, 1, 1, 1), r2(0, 1, 1, -1)], p);
        assert_eq!(rank_sparse(&m, p), 2);
    }

    #[test]
    fn identity_i_holds_on_random_matrices() {
        use crate::graph::graph_stats;
        use crate::harvest::er_null;
        for &n_cols in &[20usize, 60, 200] {
            for seed in 0..6u64 {
                for &dens in &[0.4f64, 0.9, 1.25, 3.0] {
                    let n_rows = ((n_cols as f64) * dens) as usize;
                    let rows = er_null(n_rows, n_cols, seed * 1000 + n_cols as u64);
                    let g = graph_stats(&rows, n_cols);
                    let rk = rank_sparse(&to_srows(&rows, 16493), 16493);
                    assert_eq!(g.rank_uf, rk, "identity I failed: n_cols={} rows={} seed={}", n_cols, n_rows, seed);
                }
            }
        }
    }

    #[test]
    fn general_coefficients() {
        let p = 16493u64;
        // [[1, 2, 3], [4, 5, 6], [7, 8, 9]] has rank 2
        let m = vec![
            vec![(0, 1u64), (1, 2), (2, 3)],
            vec![(0, 4u64), (1, 5), (2, 6)],
            vec![(0, 7u64), (1, 8), (2, 9)],
        ];
        assert_eq!(rank_sparse(&m, p), 2);
        // unsorted input with a zero entry and an entry equal to r
        let m2 = vec![vec![(2, 3u64), (0, p), (1, 2)], vec![(1, 5u64), (0, 4), (2, 6)]];
        assert_eq!(rank_sparse(&m2, p), 2);
    }
}

#[cfg(test)]
mod tests_dense {
    use super::*;
    use crate::rng::Rng;

    /// Dense Gaussian elimination over `F_r`, the reference for the sparse elimination.
    #[allow(clippy::needless_range_loop)]
    fn rank_dense(rows: &[SRow], r: u64, ncols: usize) -> usize {
        let mut m: Vec<Vec<u64>> = rows
            .iter()
            .map(|row| {
                let mut v = vec![0u64; ncols];
                for &(c, x) in row {
                    v[c] = (v[c] + x) % r;
                }
                v
            })
            .collect();
        let (mut rank, mut col) = (0usize, 0usize);
        let n = m.len();
        while col < ncols && rank < n {
            if let Some(p) = (rank..n).find(|&i| m[i][col] != 0) {
                m.swap(rank, p);
                let inv = modinv(m[rank][col], r);
                for x in m[rank].iter_mut() {
                    *x = *x * inv % r;
                }
                for i in 0..n {
                    if i != rank && m[i][col] != 0 {
                        let f = m[i][col];
                        for j in col..ncols {
                            let piv = m[rank][j];
                            m[i][j] = (m[i][j] + r - f * piv % r) % r;
                        }
                    }
                }
                rank += 1;
            }
            col += 1;
        }
        rank
    }

    /// The sparse elimination agrees with dense elimination on random sparse rows (distinct columns per
    /// row, as every row this crate builds has).
    #[test]
    fn sparse_matches_dense_on_random_rows() {
        let r = 16493u64;
        let mut rng = Rng::new(7);
        for trial in 0..300 {
            let ncols = 2 + rng.below(30) as usize;
            let nrows = 1 + rng.below(40) as usize;
            let rows: Vec<SRow> = (0..nrows)
                .map(|_| {
                    let w = 1 + rng.below(6) as usize;
                    let mut cols: Vec<usize> = (0..ncols).collect();
                    rng.shuffle(&mut cols);
                    let mut v: SRow = cols[..w.min(ncols)].iter().map(|&c| (c, rng.below(r))).collect();
                    v.sort_by_key(|t| t.0);
                    v
                })
                .collect();
            let a = rank_sparse(&rows, r);
            let b = rank_dense(&rows, r, ncols);
            assert_eq!(a, b, "trial {} rows {:?}", trial, rows);
        }
    }
}
