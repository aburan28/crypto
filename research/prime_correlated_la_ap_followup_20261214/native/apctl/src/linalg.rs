//! Exact rank over `F_r` by sparse Gaussian elimination, used as the independent check on identity I.
//!
//! This routine knows nothing about graphs: it reduces each row against the pivots found so far and counts
//! the rows that survive. For weight-2 input the fill-in is bounded (eliminating a column from a weight-2
//! row leaves a weight-<= 2 row), so the elimination is near-linear and can be run on every cell, including
//! the 22-bit rung, instead of the seed-0-only restriction PROTOCOL.md allowed for.
use crate::ec::modinv;
use crate::harvest::Row;
use std::collections::HashMap;

/// Sparse row over `F_r`: (column, nonzero value), sorted by column.
type SRow = Vec<(usize, u64)>;

fn to_srow(row: &Row, r: u64) -> SRow {
    let mut v: SRow = row
        .iter()
        .map(|&(c, s)| (c, if s > 0 { 1u64 } else { r - 1 }))
        .collect();
    v.sort_by_key(|t| t.0);
    v
}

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

/// Rank of the matrix over `F_r` (r an odd prime), by elimination. Independent of `graph::graph_stats`.
pub fn rank_fp(rows: &[Row], r: u64) -> usize {
    // pivots keyed by leading column, each normalized to a leading 1
    let mut pivots: HashMap<usize, SRow> = HashMap::with_capacity(rows.len());
    let mut rank = 0usize;
    for row in rows {
        let mut cur = to_srow(row, r);
        loop {
            let lead = match cur.first() {
                Some(&(c, _)) => c,
                None => break,
            };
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::harvest::normalize;

    fn r2(i: usize, si: i8, j: usize, sj: i8) -> Row {
        normalize(vec![(i, si), (j, sj)])
    }

    #[test]
    fn small_ranks_are_exact() {
        let p = 16493u64;
        assert_eq!(rank_fp(&[r2(0, 1, 1, -1)], p), 1);
        // a balanced path on 4 vertices: rank 3
        assert_eq!(
            rank_fp(&[r2(0, 1, 1, -1), r2(1, 1, 2, -1), r2(2, 1, 3, -1)], p),
            3
        );
        // balanced triangle: rank 2 (the three rows are dependent)
        assert_eq!(
            rank_fp(&[r2(0, 1, 1, -1), r2(1, 1, 2, -1), r2(0, 1, 2, -1)], p),
            2
        );
        // unbalanced triangle: rank 3
        assert_eq!(
            rank_fp(&[r2(0, 1, 1, 1), r2(1, 1, 2, 1), r2(0, 1, 2, 1)], p),
            3
        );
        // parallel edges with opposite sign products: rank 2 (char != 2)
        assert_eq!(rank_fp(&[r2(0, 1, 1, 1), r2(0, 1, 1, -1)], p), 2);
    }

    /// Identity I, checked against elimination on pseudo-random weight-2 matrices.
    #[test]
    fn identity_i_holds_on_random_matrices() {
        use crate::graph::graph_stats;
        use crate::harvest::er_null;
        for &n_cols in &[20usize, 60, 200] {
            for seed in 0..12u64 {
                for &dens in &[0.4f64, 0.9, 1.25, 3.0] {
                    let n_rows = ((n_cols as f64) * dens) as usize;
                    let rows = er_null(n_rows, n_cols, seed * 1000 + n_cols as u64);
                    let g = graph_stats(&rows, n_cols);
                    let rk = rank_fp(&rows, 16493);
                    assert_eq!(
                        g.rank_uf, rk,
                        "identity I failed: n_cols={} rows={} seed={}",
                        n_cols, n_rows, seed
                    );
                }
            }
        }
    }

    /// Rank is invariant under row order, so no statistic here can depend on the probe order by itself.
    #[test]
    fn rank_is_row_order_invariant() {
        use crate::harvest::er_null;
        use crate::rng::Rng;
        let mut rows = er_null(300, 200, 5);
        let a = rank_fp(&rows, 16493);
        Rng::new(42).shuffle(&mut rows);
        assert_eq!(a, rank_fp(&rows, 16493));
    }
}
