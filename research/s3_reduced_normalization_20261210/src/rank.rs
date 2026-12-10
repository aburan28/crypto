//! Two mod-p rank routines:
//!
//! - [`frozen_buggy_rank`]: a verbatim transcription of the rank computation
//!   in `research/l1_a4_20261209/toy_macaulay_tower.py` (`rank_upto`, PR
//!   #7622), numpy semantics reproduced with u64 matrices. It OVERCOUNTS at
//!   saturation: it reduces each new row in a single pass against the current
//!   basis rows at their `argmax` positions (which need not be the structural
//!   pivot), never maintains reduced row echelon form (only "clear below"),
//!   and then accepts any row that survives the pass — including rows already
//!   in the span. Tests pin the overcount against the published table.
//!
//! - [`correct_rank`]: full RREF elimination; the trustworthy rank.

/// First index of the maximum entry (numpy `argmax`: first occurrence).
#[inline]
fn argmax(row: &[u64]) -> usize {
    let mut best = 0;
    let mut bestv = row[0];
    for i in 1..row.len() {
        if row[i] > bestv {
            bestv = row[i];
            best = i;
        }
    }
    best
}

/// First index with a nonzero entry (numpy `nonzero(...)[0]`).
#[inline]
fn first_nonzero(row: &[u64]) -> Option<usize> {
    row.iter().position(|&v| v != 0)
}

/// Verbatim transcription of the frozen script's `rank_upto` row reduction.
/// `rows` are already reduced mod p. Returns the (possibly inflated) rank.
pub fn frozen_buggy_rank(rows: &[Vec<u64>], p: u64) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let ncols = rows[0].len();
    let mut basis = vec![vec![0u64; ncols]; ncols];
    let mut nb = 0usize;
    let inv = |x: u64| -> u64 {
        if x == 0 {
            0
        } else {
            // p is prime in our use; extended Euclid below is safe for any p.
            egcd_inv(x, p)
        }
    };
    for r in 0..rows.len() {
        let mut v: Vec<u64> = rows[r].iter().map(|&x| x % p).collect();
        for b in 0..nb {
            let piv = argmax(&basis[b]);
            let c = v[piv];
            if c != 0 {
                for j in 0..ncols {
                    v[j] = (v[j] + p - (c * basis[b][j]) % p) % p;
                }
            }
        }
        if let Some(piv) = first_nonzero(&v) {
            if nb == ncols {
                break;
            }
            let iv = inv(v[piv]);
            for j in 0..ncols {
                basis[nb][j] = (v[j] * iv) % p;
            }
            for b2 in nb + 1..ncols {
                let c2 = basis[b2][piv];
                if c2 != 0 {
                    for j in 0..ncols {
                        basis[b2][j] =
                            (basis[b2][j] + p - (c2 * basis[nb][j]) % p) % p;
                    }
                }
            }
            nb += 1;
        }
        if nb == ncols {
            break;
        }
    }
    nb
}

fn egcd_inv(x: u64, m: u64) -> u64 {
    let mut old_r = x as i64;
    let mut r = m as i64;
    let mut old_s = 1i64;
    let mut s = 0i64;
    while r != 0 {
        let q = old_r / r;
        let t = old_r - q * r;
        old_r = r;
        r = t;
        let t2 = old_s - q * s;
        old_s = s;
        s = t2;
    }
    (((old_s % m as i64) + m as i64) % m as i64) as u64
}

/// Correct rank over F_p by full RREF on the row space.
pub fn correct_rank(rows: &[Vec<u64>], p: u64) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let ncols = rows[0].len();
    let mut m: Vec<Vec<u64>> = rows.iter().map(|r| r.iter().map(|&x| x % p).collect()).collect();
    let mut rank = 0usize;
    let mut prow = 0usize;
    for col in 0..ncols {
        let mut sel = None;
        for r in prow..m.len() {
            if m[r][col] != 0 {
                sel = Some(r);
                break;
            }
        }
        let Some(sel) = sel else { continue };
        m.swap(prow, sel);
        let iv = egcd_inv(m[prow][col], p);
        for j in 0..ncols {
            m[prow][j] = (m[prow][j] * iv) % p;
        }
        for r in 0..m.len() {
            if r != prow && m[r][col] != 0 {
                let c = m[r][col];
                for j in 0..ncols {
                    m[r][j] = (m[r][j] + p - (c * m[prow][j]) % p) % p;
                }
            }
        }
        rank += 1;
        prow += 1;
        if prow == m.len() {
            break;
        }
    }
    rank
}

/// Incremental correct-rank builder: add rows one at a time, full reduction
/// against the maintained RREF basis. `rank()` returns the current rank.
pub struct CorrectRankBuilder {
    p: u64,
    ncols: usize,
    basis: Vec<Vec<u64>>, // rows in RREF, pivot columns strictly increasing
    pivots: Vec<usize>,
}

impl CorrectRankBuilder {
    pub fn new(ncols: usize, p: u64) -> Self {
        CorrectRankBuilder {
            p,
            ncols,
            basis: Vec::new(),
            pivots: Vec::new(),
            }
    }

    pub fn add_row(&mut self, row: &[u64]) {
        let mut v: Vec<u64> = row.iter().map(|&x| x % self.p).collect();
        // Full reduction against the RREF basis: one pass over pivot columns
        // suffices because non-pivot rows are cleared at every pivot.
        for bi in 0..self.basis.len() {
            let piv = self.pivots[bi];
            let c = v[piv];
            if c != 0 {
                for j in 0..self.ncols {
                    v[j] = (v[j] + self.p - (c * self.basis[bi][j]) % self.p) % self.p;
                }
            }
        }
        if let Some(piv) = first_nonzero(&v) {
            let iv = egcd_inv(v[piv], self.p);
            for j in 0..self.ncols {
                v[j] = (v[j] * iv) % self.p;
            }
            // Clear this pivot in existing basis rows (maintain RREF).
            for bi in 0..self.basis.len() {
                let c = self.basis[bi][piv];
                if c != 0 {
                    for j in 0..self.ncols {
                        self.basis[bi][j] =
                            (self.basis[bi][j] + self.p - (c * v[j]) % self.p) % self.p;
                    }
                }
            }
            // Insert keeping pivot order.
            let pos = self.pivots.partition_point(|&x| x < piv);
            self.basis.insert(pos, v);
            self.pivots.insert(pos, piv);
        }
    }

    pub fn rank(&self) -> usize {
        self.basis.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const P: u64 = 17;

    #[test]
    fn correct_rank_known_matrices() {
        // identity
        let id: Vec<Vec<u64>> = (0..4).map(|i| (0..4).map(|j| if i == j { 1 } else { 0 }).collect()).collect();
        assert_eq!(correct_rank(&id, P), 4);
        // zero
        let z = vec![vec![0u64; 4]; 3];
        assert_eq!(correct_rank(&z, P), 0);
        // duplicate rows
        let d = vec![vec![1, 2, 3], vec![1, 2, 3], vec![5, 6, 7]];
        assert_eq!(correct_rank(&d, P), 2);
        // rank 1
        let r = vec![vec![3, 6], vec![9, 18]];
        assert_eq!(correct_rank(&r, P), 1);
        // empty
        assert_eq!(correct_rank(&[], P), 0);
    }

    #[test]
    fn builder_agrees_with_full_rref_on_random_matrices() {
        // Deterministic LCG, no external RNG.
        let mut state = 0x12345678u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) % P
        };
        for _ in 0..200 {
            let nrows = 1 + (next() % 8) as usize;
            let ncols = 1 + (next() % 8) as usize;
            let rows: Vec<Vec<u64>> = (0..nrows)
                .map(|_| (0..ncols).map(|_| next() % P).collect())
                .collect();
            let mut b = CorrectRankBuilder::new(ncols, P);
            for r in &rows {
                b.add_row(r);
            }
            assert_eq!(b.rank(), correct_rank(&rows, P), "builder disagree");
        }
    }

    #[test]
    fn frozen_buggy_never_below_correct_on_random_matrices() {
        let mut state = 0xdeadbeefu64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) % P
        };
        for _ in 0..200 {
            let nrows = 2 + (next() % 10) as usize;
            let ncols = 2 + (next() % 6) as usize;
            let rows: Vec<Vec<u64>> = (0..nrows)
                .map(|_| (0..ncols).map(|_| next() % P).collect())
                .collect();
            let cr = correct_rank(&rows, P);
            let br = frozen_buggy_rank(&rows, P);
            assert!(br >= cr, "buggy rank {br} below correct {cr}");
            assert!(br <= ncols.min(nrows));
        }
    }

    #[test]
    fn buggy_overcounts_a_dependent_row() {
        // Concrete overcount, verified by hand:
        //   A = (1,1,0,0)   -> basis row, pivot col 0
        //   B = (1,2,16,0)  -> reduces to (0,1,16,0), accepted, pivot col 1,
        //                      but its argmax is col 2 (16 > 1)
        //   C = A + basis[1] = (1,2,16,0) = B, dependent.
        // Reduction of C: against basis[0] (pivot col 0) -> (0,1,16,0);
        // against basis[1] at argmax col 2 (c=16) -> (0,2,15,0) != 0 ->
        // accepted although C is in the span. Buggy rank 3, correct rank 2.
        let rows = vec![
            vec![1, 1, 0, 0],
            vec![1, 2, 16, 0],
            vec![1, 2, 16, 0],
        ];
        assert_eq!(correct_rank(&rows, P), 2);
        assert_eq!(frozen_buggy_rank(&rows, P), 3);
    }
}
