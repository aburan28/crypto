//! Dense Gauss-Jordan elimination modulo a prime r (u128 arithmetic).

use crate::group::{mulmod, powmod};

pub struct Elim {
    pub rank: usize,
    /// Rows that reduce to a zero coefficient vector with a nonzero right-hand side.
    pub inconsistent: usize,
    /// Solution when rank == ncols.
    pub sol: Option<Vec<u64>>,
}

/// Incremental Gauss-Jordan elimination mod a prime r. The basis is kept in
/// reduced row-echelon form (pivot 1, zeros in every other pivot column), so an
/// incoming weight-w row is reduced with w basis rows; memory is O(B^2)
/// whatever the number of rows pushed.
pub struct Echelon {
    r: u64,
    ncols: usize,
    rows: Vec<Vec<u64>>,
    piv_of_col: Vec<usize>,
    nonpiv: Vec<usize>,
    pub inconsistent: usize,
    pub pushed: usize,
}

const NONE: usize = usize::MAX;

impl Echelon {
    pub fn new(ncols: usize, r: u64) -> Echelon {
        Echelon { r, ncols, rows: Vec::new(), piv_of_col: vec![NONE; ncols], nonpiv: (0..ncols).collect(), inconsistent: 0, pushed: 0 }
    }

    pub fn rank(&self) -> usize {
        self.rows.len()
    }

    /// Push sum s * x_col = rhs (mod r).
    pub fn push(&mut self, terms: &[(usize, i8)], rhs: u64) {
        let r = self.r;
        let w = self.ncols + 1;
        self.pushed += 1;
        // sparse original row
        let mut v: Vec<(usize, u64)> = Vec::with_capacity(terms.len());
        for &(c, s) in terms {
            let add = if s > 0 { 1 } else { r - 1 };
            match v.iter_mut().find(|e| e.0 == c) {
                Some(e) => e.1 = (e.1 + add) % r,
                None => v.push((c, add)),
            }
        }
        // basis rows to subtract (pivot columns in the support)
        let sub: Vec<(usize, u64)> = v.iter().filter(|e| e.1 != 0 && self.piv_of_col[e.0] != NONE).map(|e| (self.piv_of_col[e.0], e.1)).collect();
        let resid = |col: usize, rows: &Vec<Vec<u64>>| -> u64 {
            let mut x = v.iter().find(|e| e.0 == col).map(|e| e.1).unwrap_or(0);
            for &(ri, cf) in &sub {
                let y = rows[ri][col];
                if y != 0 {
                    x = (x + r - mulmod(cf, y, r)) % r;
                }
            }
            x
        };
        let mut c0 = NONE;
        for &c in &self.nonpiv {
            if resid(c, &self.rows) != 0 {
                c0 = c;
                break;
            }
        }
        if c0 == NONE {
            let mut x = rhs % r;
            for &(ri, cf) in &sub {
                x = (x + r - mulmod(cf, self.rows[ri][self.ncols], r)) % r;
            }
            if x != 0 {
                self.inconsistent += 1;
            }
            return;
        }
        let mut nr = vec![0u64; w];
        for &(c, cf) in &v {
            nr[c] = cf;
        }
        nr[self.ncols] = rhs % r;
        for &(ri, cf) in &sub {
            let row = &self.rows[ri];
            for c in 0..w {
                if row[c] != 0 {
                    nr[c] = (nr[c] + r - mulmod(cf, row[c], r)) % r;
                }
            }
        }
        let inv = powmod(nr[c0], r - 2, r);
        for x in nr.iter_mut() {
            if *x != 0 {
                *x = mulmod(*x, inv, r);
            }
        }
        for row in self.rows.iter_mut() {
            let f = row[c0];
            if f == 0 {
                continue;
            }
            for c in 0..w {
                if nr[c] != 0 {
                    row[c] = (row[c] + r - mulmod(f, nr[c], r)) % r;
                }
            }
        }
        self.piv_of_col[c0] = self.rows.len();
        self.rows.push(nr);
        self.nonpiv.retain(|&c| c != c0);
    }

    pub fn result(&self) -> Elim {
        let sol = if self.rank() == self.ncols {
            Some((0..self.ncols).map(|c| self.rows[self.piv_of_col[c]][self.ncols]).collect())
        } else {
            None
        };
        Elim { rank: self.rank(), inconsistent: self.inconsistent, sol }
    }
}

/// rows: (sparse terms (column, sign), rhs mod r). Solves sum s * x_col = rhs (mod r).
pub fn solve_mod(rows: &[(Vec<(usize, i8)>, u64)], ncols: usize, r: u64) -> Elim {
    let mut e = Echelon::new(ncols, r);
    for (terms, rhs) in rows {
        e.push(terms, *rhs);
    }
    e.result()
}

/// Structural rank: size of a maximum matching between rows and columns of the
/// nonzero pattern (Kuhn augmenting paths).
pub fn structural_rank(rows: &[Vec<usize>], ncols: usize) -> usize {
    let mut col_match = vec![usize::MAX; ncols];
    let mut size = 0;
    for r0 in 0..rows.len() {
        let mut visited = vec![false; ncols];
        if augment(r0, rows, &mut col_match, &mut visited) {
            size += 1;
        }
    }
    size
}

fn augment(r: usize, rows: &[Vec<usize>], col_match: &mut [usize], visited: &mut [bool]) -> bool {
    for &c in &rows[r] {
        if visited[c] {
            continue;
        }
        visited[c] = true;
        if col_match[c] == usize::MAX || augment(col_match[c], rows, col_match, visited) {
            col_match[c] = r;
            return true;
        }
    }
    false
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
        // inconsistent row and a rank-deficient system
        let rows2 = vec![(vec![(0, 1), (1, 1)], 5), (vec![(0, -1), (1, -1)], 4)];
        let e2 = solve_mod(&rows2, 3, r);
        assert_eq!(e2.rank, 1);
        assert_eq!(e2.inconsistent, 1);
        assert!(e2.sol.is_none());
    }

    #[test]
    fn structural_rank_small() {
        // rows {0,1},{0,1},{0,1} on 3 columns: matching 2; plus {2}: 3
        let mut rows = vec![vec![0, 1], vec![0, 1], vec![0, 1]];
        assert_eq!(structural_rank(&rows, 3), 2);
        rows.push(vec![2]);
        assert_eq!(structural_rank(&rows, 3), 3);
        // needs an augmenting path: {0,1} then {0}
        assert_eq!(structural_rank(&[vec![0, 1], vec![0]], 2), 2);
    }

    /// Incremental elimination agrees with a straightforward dense reference.
    #[test]
    fn matches_dense_reference() {
        let r = 3541u64;
        let mut s = crate::rng::Xs64::new(4).unwrap();
        for trial in 0..20 {
            let n = 12;
            let m = 8 + trial;
            let rows: Vec<(Vec<(usize, i8)>, u64)> = (0..m)
                .map(|_| {
                    let mut t = Vec::new();
                    while t.len() < 3 {
                        let c = s.below(n as u64) as usize;
                        if !t.iter().any(|e: &(usize, i8)| e.0 == c) {
                            t.push((c, if s.next() >> 63 == 1 { -1 } else { 1 }));
                        }
                    }
                    (t, s.below(r))
                })
                .collect();
            // dense rank reference
            let mut mm: Vec<Vec<u64>> = rows
                .iter()
                .map(|(t, _)| {
                    let mut v = vec![0u64; n];
                    for &(c, sg) in t {
                        v[c] = if sg > 0 { 1 } else { r - 1 };
                    }
                    v
                })
                .collect();
            let mut rank = 0;
            for col in 0..n {
                let Some(p) = (rank..mm.len()).find(|&q| mm[q][col] != 0) else { continue };
                mm.swap(rank, p);
                let inv = powmod(mm[rank][col], r - 2, r);
                let pr: Vec<u64> = mm[rank].iter().map(|&x| mulmod(x, inv, r)).collect();
                for q in 0..mm.len() {
                    if q != rank && mm[q][col] != 0 {
                        let f = mm[q][col];
                        for c in 0..n {
                            mm[q][c] = (mm[q][c] + r - mulmod(f, pr[c], r)) % r;
                        }
                    }
                }
                mm[rank] = pr;
                rank += 1;
            }
            assert_eq!(solve_mod(&rows, n, r).rank, rank);
        }
    }
}
