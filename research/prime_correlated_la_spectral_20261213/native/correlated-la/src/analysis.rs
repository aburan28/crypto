//! Matrix statistics: 2-core peeling, exact Markowitz structured Gaussian elimination over F_n,
//! power-iteration spectral statistics (f64, spectral statistics ONLY), column-degree dispersion.
use crate::ec::modinv;
use crate::rows::Row;
use std::collections::BTreeMap;

/// Iterative peeling of columns of degree <= 1 together with their row(s). Returns (rows, cols, nnz) of the 2-core.
pub fn peel_2core(rows: &[Row], n_cols: usize) -> (usize, usize, usize) {
    let mut active_rows = vec![true; rows.len()];
    let mut col_deg = vec![0usize; n_cols];
    let mut col_rows: Vec<Vec<usize>> = vec![vec![]; n_cols];
    for (ri, r) in rows.iter().enumerate() {
        for &(c, _) in r {
            col_deg[c] += 1;
            col_rows[c].push(ri);
        }
    }
    let mut active_cols: Vec<bool> = col_deg.iter().map(|&d| d > 0).collect();
    let mut changed = true;
    while changed {
        changed = false;
        for c in 0..n_cols {
            if active_cols[c] && col_deg[c] <= 1 {
                active_cols[c] = false;
                for &ri in &col_rows[c] {
                    if active_rows[ri] {
                        active_rows[ri] = false;
                        for &(cc, _) in &rows[ri] {
                            if col_deg[cc] > 0 {
                                col_deg[cc] -= 1;
                            }
                        }
                        changed = true;
                    }
                }
            }
        }
    }
    let cr = active_rows.iter().filter(|&&b| b).count();
    let cc = active_cols.iter().filter(|&&b| b).count();
    let nnz: usize = rows.iter().enumerate().filter(|(i, _)| active_rows[*i]).map(|(_, r)| r.len()).sum();
    (cr, cc, nnz)
}

pub struct Sge {
    pub rank: usize,
    pub peak_nnz: usize,
    /// multiply-subtract updates: sum over eliminated rows of the pivot-row length (prototype definition)
    pub muls: u64,
    /// number of (row, pivot) eliminations
    pub row_ops: u64,
    /// sum over pivots of the Markowitz score (row_len-1)(col_deg-1) at selection time
    pub markowitz_sum: u64,
}

/// Exact Markowitz SGE over F_n (n prime). Pivot = argmin (row_len-1)(col_deg-1) over nonzero entries of
/// unused rows; ties -> smallest (row, column) in row-major order. Dense storage, sparse accounting.
pub fn markowitz_sge(rows_in: &[Row], n_cols: usize, n: u64) -> Sge {
    let nr = rows_in.len();
    let nc = n_cols;
    let mut d = vec![0u64; nr * nc];
    let mut rowlen = vec![0usize; nr];
    let mut coldeg = vec![0usize; nc];
    for (ri, row) in rows_in.iter().enumerate() {
        for &(c, s) in row {
            d[ri * nc + c] = if s > 0 { 1 } else { n - 1 };
            rowlen[ri] += 1;
            coldeg[c] += 1;
        }
    }
    let mut used = vec![false; nr];
    let mut cur_nnz: usize = rowlen.iter().sum();
    let mut peak = cur_nnz;
    let (mut muls, mut row_ops, mut msum) = (0u64, 0u64, 0u64);
    let mut rank = 0usize;
    loop {
        let mut best: Option<(usize, usize, usize)> = None;
        'scan: for ri in 0..nr {
            if used[ri] || rowlen[ri] == 0 {
                continue;
            }
            let rl = rowlen[ri];
            for c in 0..nc {
                if d[ri * nc + c] != 0 {
                    let score = (rl - 1) * (coldeg[c] - 1);
                    if best.is_none_or(|b| score < b.0) {
                        best = Some((score, ri, c));
                        if score == 0 {
                            break 'scan;
                        }
                    }
                }
            }
        }
        let (score, pr, pc) = match best {
            Some(b) => b,
            None => break,
        };
        used[pr] = true;
        rank += 1;
        msum += score as u64;
        let inv = modinv(d[pr * nc + pc], n);
        let piv: Vec<(usize, u64)> = (0..nc).filter(|&c| d[pr * nc + c] != 0).map(|c| (c, d[pr * nc + c])).collect();
        for &(c, _) in &piv {
            coldeg[c] -= 1; // pivot row leaves the active set
        }
        for ri in 0..nr {
            if used[ri] || d[ri * nc + pc] == 0 {
                continue;
            }
            let fac = d[ri * nc + pc] * inv % n;
            row_ops += 1;
            for &(c, pv) in &piv {
                let prod = fac * pv % n;
                muls += 1;
                let e = d[ri * nc + c];
                let nv = if e >= prod { e - prod } else { e + n - prod };
                if e == 0 && nv != 0 {
                    rowlen[ri] += 1;
                    coldeg[c] += 1;
                    cur_nnz += 1;
                } else if e != 0 && nv == 0 {
                    rowlen[ri] -= 1;
                    coldeg[c] -= 1;
                    cur_nnz -= 1;
                }
                d[ri * nc + c] = nv;
            }
            if cur_nnz > peak {
                peak = cur_nnz;
            }
        }
    }
    Sge { rank, peak_nnz: peak, muls, row_ops, markowitz_sum: msum }
}

/// Reference dense Gauss rank mod n (test oracle).
pub fn dense_rank(rows_in: &[Row], n_cols: usize, n: u64) -> usize {
    let mut a: Vec<Vec<u64>> = rows_in
        .iter()
        .map(|r| {
            let mut v = vec![0u64; n_cols];
            for &(c, s) in r {
                v[c] = if s > 0 { 1 } else { n - 1 };
            }
            v
        })
        .collect();
    let mut rank = 0;
    for c in 0..n_cols {
        let piv = (rank..a.len()).find(|&i| a[i][c] != 0);
        if let Some(pi) = piv {
            a.swap(rank, pi);
            let inv = modinv(a[rank][c], n);
            for i in 0..a.len() {
                if i != rank && a[i][c] != 0 {
                    let f = a[i][c] * inv % n;
                    for j in 0..n_cols {
                        let t = f * a[rank][j] % n;
                        a[i][j] = (a[i][j] + n - t) % n;
                    }
                }
            }
            rank += 1;
        }
    }
    rank
}

pub struct Spectral {
    pub sigma1: f64,
    pub sigma2: f64,
    pub deg_disp: f64,
    pub fiedler_gap: f64,
    pub conv_sigma1: f64,
    pub conv_sigma2: f64,
    pub conv_gap: f64,
}

pub const ITERS_SIGMA: usize = 200;
pub const ITERS_FIEDLER: usize = 400;

fn norm(u: &[f64]) -> f64 {
    u.iter().map(|x| x * x).sum::<f64>().sqrt()
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// f64 power iterations (spectral statistics only; all counts above are exact integers).
pub fn spectral_profile(rows: &[Row], n_cols: usize) -> Spectral {
    let matvec = |x: &[f64], out: &mut [f64]| {
        out.iter_mut().for_each(|o| *o = 0.0);
        for row in rows {
            let mut s = 0.0;
            for &(c, sg) in row {
                s += sg as f64 * x[c];
            }
            for &(c, sg) in row {
                out[c] += sg as f64 * s;
            }
        }
    };
    let mut v: Vec<f64> = (0..n_cols).map(|i| ((i * 7 + 3) % 19) as f64 - 9.0).collect();
    let nv = norm(&v);
    v.iter_mut().for_each(|x| *x /= nv);
    let mut w = vec![0.0; n_cols];
    let (mut s1sq, mut conv1) = (0.0f64, 0.0f64);
    for _ in 0..ITERS_SIGMA {
        matvec(&v, &mut w);
        let ns = norm(&w);
        conv1 = if s1sq > 0.0 { (ns - s1sq).abs() / s1sq } else { 1.0 };
        s1sq = ns;
        if ns == 0.0 {
            break;
        }
        for i in 0..n_cols {
            v[i] = w[i] / ns;
        }
    }
    let mut v2: Vec<f64> = (0..n_cols).map(|i| ((i * 13 + 5) % 23) as f64 - 11.0).collect();
    let (mut s2sq, mut conv2) = (0.0f64, 0.0f64);
    for _ in 0..ITERS_SIGMA {
        let dt = dot(&v2, &v);
        for i in 0..n_cols {
            v2[i] -= dt * v[i];
        }
        let n2 = norm(&v2);
        if n2 == 0.0 {
            break;
        }
        v2.iter_mut().for_each(|x| *x /= n2);
        matvec(&v2, &mut w);
        let dw = dot(&w, &v);
        for i in 0..n_cols {
            w[i] -= dw * v[i];
        }
        let ns = norm(&w);
        conv2 = if s2sq > 0.0 { (ns - s2sq).abs() / s2sq } else { 1.0 };
        s2sq = ns;
        if ns == 0.0 {
            break;
        }
        for i in 0..n_cols {
            v2[i] = w[i] / ns;
        }
    }
    // column degree dispersion (rows per column)
    let mut cdeg = vec![0.0f64; n_cols];
    for row in rows {
        for &(c, _) in row {
            cdeg[c] += 1.0;
        }
    }
    let mean = cdeg.iter().sum::<f64>() / n_cols as f64;
    let var = cdeg.iter().map(|d| (d - mean).powi(2)).sum::<f64>() / n_cols as f64;
    let deg_disp = var / mean.max(1e-9);

    // co-occurrence graph (deterministic adjacency)
    let mut adj: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); n_cols];
    let mut deg = vec![0.0f64; n_cols];
    for row in rows {
        for i in 0..row.len() {
            for j in (i + 1)..row.len() {
                let (a, b) = (row[i].0, row[j].0);
                *adj[a].entry(b).or_insert(0.0) += 1.0;
                *adj[b].entry(a).or_insert(0.0) += 1.0;
                deg[a] += 1.0;
                deg[b] += 1.0;
            }
        }
    }
    let adjv: Vec<Vec<(usize, f64)>> = adj.into_iter().map(|m| m.into_iter().collect()).collect();
    let isd: Vec<f64> = deg.iter().map(|&d| if d > 0.0 { 1.0 / d.sqrt() } else { 0.0 }).collect();
    let mut u0: Vec<f64> = deg.iter().map(|d| d.sqrt()).collect();
    let nu = norm(&u0).max(1e-12);
    u0.iter_mut().for_each(|x| *x /= nu);
    let mut z: Vec<f64> = (0..n_cols).map(|i| if deg[i] > 0.0 { ((i * 17 + 1) % 29) as f64 - 14.0 } else { 0.0 }).collect();
    let (mut mu2, mut convg) = (0.0f64, 0.0f64);
    let mut tz = vec![0.0; n_cols];
    for _ in 0..ITERS_FIEDLER {
        let dt = dot(&z, &u0);
        for i in 0..n_cols {
            z[i] -= dt * u0[i];
        }
        let nz = norm(&z);
        if nz == 0.0 {
            break;
        }
        z.iter_mut().for_each(|x| *x /= nz);
        for i in 0..n_cols {
            let mut s = z[i];
            if isd[i] > 0.0 {
                for &(j, wt) in &adjv[i] {
                    s += isd[i] * wt * isd[j] * z[j];
                }
            }
            tz[i] = s;
        }
        let d2 = dot(&tz, &u0);
        for i in 0..n_cols {
            tz[i] -= d2 * u0[i];
        }
        let ray = dot(&z, &tz);
        let new_mu2 = ray - 1.0;
        convg = (new_mu2 - mu2).abs();
        mu2 = new_mu2;
        let ntz = norm(&tz);
        if ntz == 0.0 {
            break;
        }
        for i in 0..n_cols {
            z[i] = tz[i] / ntz;
        }
    }
    Spectral {
        sigma1: s1sq.sqrt(),
        sigma2: s2sq.sqrt(),
        deg_disp,
        fiedler_gap: 1.0 - mu2,
        conv_sigma1: conv1,
        conv_sigma2: conv2,
        conv_gap: convg,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rows::{er_null, planted, Rng};

    #[test]
    fn sge_rank_equals_dense_rank_random() {
        let n = 16411u64; // prime
        for seed in 0..12u64 {
            let mut rng = Rng(seed + 1);
            let nc = 20 + (rng.below(15) as usize);
            let nr = 10 + (rng.below(40) as usize);
            let w = 2 + (rng.below(3) as usize);
            let rows = er_null(nr, nc, w, seed + 100);
            let s = markowitz_sge(&rows, nc, n);
            assert_eq!(s.rank, dense_rank(&rows, nc, n), "seed {}", seed);
        }
        // signed duplicates / dependent rows
        let rows: Vec<Row> = vec![vec![(0, 1), (1, 1)], vec![(1, 1), (2, 1)], vec![(0, 1), (2, -1)]];
        assert_eq!(markowitz_sge(&rows, 3, 7).rank, dense_rank(&rows, 3, 7));
    }

    #[test]
    fn sge_rank_depends_on_modulus_like_dense() {
        // rows (0,1),(1,1),(0,1)-(1,-1)... triangle with all + signs has rank 3 mod odd n, 2 mod 2
        let rows: Vec<Row> = vec![vec![(0, 1), (1, 1)], vec![(1, 1), (2, 1)], vec![(0, 1), (2, 1)]];
        assert_eq!(markowitz_sge(&rows, 3, 7).rank, 3);
        assert_eq!(dense_rank(&rows, 3, 7), 3);
    }

    #[test]
    fn peeling_planted_pendant() {
        let rows = planted("planted_pendant", 140, 110, 3, 3);
        let (cr, _, _) = peel_2core(&rows, 110);
        assert!(cr <= 140 - 27, "pendant rows must peel: {}", cr);
    }

    #[test]
    fn peeling_hand_example() {
        // columns 0..3; row0={0,1}, row1={1,2}, row2={1,2}; col 0 degree 1 -> peel row0; then col1 deg 2? after peel col1 has deg 2 -> stays
        let rows: Vec<Row> = vec![vec![(0, 1), (1, 1)], vec![(1, 1), (2, 1)], vec![(1, -1), (2, 1)]];
        let (cr, cc, nnz) = peel_2core(&rows, 3);
        assert_eq!((cr, cc, nnz), (2, 2, 4));
    }

    #[test]
    fn positive_control_block_separates_fiedler_gap() {
        // block-diagonal planted matrix has a disconnected co-occurrence graph (gap ~ 0);
        // ER null gap ~ 0.2-0.4 with sd << that. Require >= 3 pooled-sd separation over 10 seeds.
        let (nc, nr, m) = (110usize, 140usize, 3usize);
        let mut g_null = vec![];
        let mut g_blk = vec![];
        for s in 0..10u64 {
            g_null.push(spectral_profile(&er_null(nr, nc, m, 1000 + s), nc).fiedler_gap);
            g_blk.push(spectral_profile(&planted("planted_block", nr, nc, m, 2000 + s), nc).fiedler_gap);
        }
        let (mn, sn) = crate::stats::mean_sd(&g_null);
        let (mb, sb) = crate::stats::mean_sd(&g_blk);
        let d = (mn - mb).abs() / ((sn * sn + sb * sb) / 2.0).sqrt();
        assert!(d >= 3.0, "instrument lacks power: d={} null={}+-{} blk={}+-{}", d, mn, sn, mb, sb);
        assert!(mb < 0.05, "block gap should be ~0: {}", mb);
    }
}
