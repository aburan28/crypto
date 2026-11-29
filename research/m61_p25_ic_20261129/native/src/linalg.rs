//! Dense Gauss-Jordan elimination modulo a prime r (u128 arithmetic).

use crate::group::{mulmod, powmod};

pub struct Elim {
    pub rank: usize,
    /// Zero coefficient rows whose right-hand side is nonzero.
    pub inconsistent: usize,
    /// Solution when rank == ncols.
    pub sol: Option<Vec<u64>>,
}

/// rows: (sparse terms (column, sign), rhs mod r). Solves sum s * x_col = rhs (mod r).
pub fn solve_mod(rows: &[(Vec<(usize, i8)>, u64)], ncols: usize, r: u64) -> Elim {
    let w = ncols + 1;
    let mut m: Vec<Vec<u64>> = rows
        .iter()
        .map(|(terms, rhs)| {
            let mut v = vec![0u64; w];
            for &(c, s) in terms {
                let add = if s > 0 { 1 } else { r - 1 };
                v[c] = (v[c] + add) % r;
            }
            v[ncols] = rhs % r;
            v
        })
        .collect();
    let nr = m.len();
    let mut rank = 0;
    let mut pivcol = Vec::new();
    for col in 0..ncols {
        let Some(pr) = (rank..nr).find(|&q| m[q][col] != 0) else { continue };
        m.swap(rank, pr);
        let inv = powmod(m[rank][col], r - 2, r);
        for c in col..w {
            m[rank][c] = mulmod(m[rank][c], inv, r);
        }
        let prow = m[rank].clone();
        for (q, row) in m.iter_mut().enumerate() {
            if q == rank || row[col] == 0 {
                continue;
            }
            let fct = row[col];
            for c in col..w {
                if prow[c] != 0 {
                    row[c] = (row[c] + r - mulmod(fct, prow[c], r)) % r;
                }
            }
        }
        pivcol.push(col);
        rank += 1;
    }
    let inconsistent = m[rank..].iter().filter(|row| row[ncols] != 0).count();
    let sol = if rank == ncols {
        let mut s = vec![0u64; ncols];
        for (i, &c) in pivcol.iter().enumerate() {
            s[c] = m[i][ncols];
        }
        Some(s)
    } else {
        None
    };
    Elim { rank, inconsistent, sol }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_system() {
        let r = 3541;
        // x0 + x1 = 5, x0 - x1 = 1, x2 = 7, x0 + x1 + x2 = 12
        let rows = vec![
            (vec![(0, 1), (1, 1)], 5),
            (vec![(0, 1), (1, -1)], 1),
            (vec![(2, 1)], 7),
            (vec![(0, 1), (1, 1), (2, 1)], 12),
        ];
        let e = solve_mod(&rows, 3, r);
        assert_eq!(e.rank, 3);
        assert_eq!(e.inconsistent, 0);
        assert_eq!(e.sol.unwrap(), vec![3, 2, 7]);
    }
}
