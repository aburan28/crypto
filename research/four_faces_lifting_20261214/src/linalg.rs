//! Small exact linear algebra over QQ (BigRational): a square solver and a
//! nullity-1 kernel extractor.  Gaussian elimination in exact arithmetic --
//! everything the lifting linear algebra needs (2x2 slide-17 system, 5x5
//! Weierstrass-indeterminate system, 9x10 cubic kernel).

use num_bigint::BigInt;
use num_rational::BigRational as Rat;
use num_traits::{One, Zero};

pub type Mat = Vec<Vec<Rat>>;

fn rat(i: i64) -> Rat {
    Rat::from(BigInt::from(i))
}

fn rinv(x: &Rat) -> Rat {
    Rat::one() / x.clone()
}

/// Solve M x = rhs for a square M with a unique solution; None if singular.
pub fn solve_square(m: &[Vec<Rat>], rhs: &[Rat]) -> Option<Vec<Rat>> {
    let n = m.len();
    if n == 0 {
        return None;
    }
    assert!(m.iter().all(|r| r.len() == n) && rhs.len() == n);
    // augmented [M | rhs], reduced to reduced row echelon form
    let mut a: Vec<Vec<Rat>> = m
        .iter()
        .zip(rhs.iter())
        .map(|(r, b)| {
            let mut r = r.clone();
            r.push(b.clone());
            r
        })
        .collect();
    let mut row = 0usize;
    for col in 0..n {
        let piv = (row..n).find(|&r| !a[r][col].is_zero())?;
        a.swap(row, piv);
        let s = rinv(&a[row][col]);
        for cell in a[row].iter_mut().skip(col) {
            *cell = cell.clone() * s.clone();
        }
        for r in 0..n {
            if r != row && !a[r][col].is_zero() {
                let f = a[r][col].clone();
                for c in col..=n {
                    let v = a[r][c].clone();
                    a[r][c] = v - f.clone() * a[row][c].clone();
                }
            }
        }
        row += 1;
    }
    if row < n {
        return None; // ran out of pivots => singular
    }
    Some((0..n).map(|r| a[r][n].clone()).collect())
}

/// Kernel generator of an n x m matrix over QQ of nullity exactly 1.
/// Returns None if the nullity is not 1.
pub fn kernel_dim1(m: &[Vec<Rat>]) -> Option<Vec<Rat>> {
    let n = m.len();
    if n == 0 {
        return None;
    }
    let mcols = m[0].len();
    assert!(m.iter().all(|r| r.len() == mcols));
    let mut a = m.to_vec();
    let mut pivots: Vec<usize> = Vec::new();
    let mut row = 0usize;
    for col in 0..mcols {
        let piv = (row..n).find(|&r| !a[r][col].is_zero());
        let Some(pr) = piv else { continue };
        a.swap(row, pr);
        let s = rinv(&a[row][col]);
        for cell in a[row].iter_mut().skip(col) {
            *cell = cell.clone() * s.clone();
        }
        for r in 0..n {
            if r != row && !a[r][col].is_zero() {
                let f = a[r][col].clone();
                for c in col..mcols {
                    let v = a[r][c].clone();
                    a[r][c] = v - f.clone() * a[row][c].clone();
                }
            }
        }
        pivots.push(col);
        row += 1;
    }
    if row != mcols - 1 {
        return None; // nullity != 1
    }
    let free = (0..mcols).find(|c| !pivots.contains(c))?;
    let mut v = vec![Rat::zero(); mcols];
    v[free] = rat(1);
    for (r, &pc) in pivots.iter().enumerate() {
        v[pc] = -a[r][free].clone();
    }
    Some(v)
}

/// 3x3 inverse over QQ (Gauss-Jordan on [M | I]); None if singular.
pub fn inv3(m: &[Vec<Rat>]) -> Option<Vec<Vec<Rat>>> {
    assert!(m.len() == 3 && m.iter().all(|r| r.len() == 3));
    let mut a: Vec<Vec<Rat>> = (0..3)
        .map(|i| {
            let mut row: Vec<Rat> = m[i].clone();
            row.extend((0..3).map(|j| if i == j { rat(1) } else { Rat::zero() }));
            row
        })
        .collect();
    for col in 0..3 {
        let piv = (col..3).find(|&r| !a[r][col].is_zero())?;
        a.swap(col, piv);
        let s = rinv(&a[col][col]);
        for cell in a[col].iter_mut() {
            *cell = cell.clone() * s.clone();
        }
        for r in 0..3 {
            if r != col && !a[r][col].is_zero() {
                let f = a[r][col].clone();
                for c in 0..6 {
                    let v = a[r][c].clone();
                    a[r][c] = v - f.clone() * a[col][c].clone();
                }
            }
        }
    }
    Some(a.iter().map(|r| r[3..].to_vec()).collect())
}