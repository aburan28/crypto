use crate::field::Field;

pub fn determinant(f: Field, a: &[Vec<u64>]) -> Result<u64, String> {
    let n = a.len();
    if n == 0 || a.iter().any(|r| r.len() != n) {
        return Err("determinant needs a nonempty square matrix".into());
    }
    let mut m = a.to_vec();
    let mut det = 1;
    for col in 0..n {
        let mut pivot = col;
        while pivot < n && m[pivot][col] == 0 {
            pivot += 1;
        }
        if pivot == n {
            return Ok(0);
        }
        if pivot != col {
            m.swap(pivot, col);
            det = f.neg(det);
        }
        let pv = m[col][col];
        det = f.mul(det, pv);
        let inv = f.inv(pv)?;
        for row in col + 1..n {
            if m[row][col] == 0 {
                continue;
            }
            let factor = f.mul(m[row][col], inv);
            for j in col..n {
                m[row][j] = f.sub(m[row][j], f.mul(factor, m[col][j]));
            }
        }
    }
    Ok(det)
}

/// Reduced row echelon form and the indices of pivot columns.
pub fn rref(f: Field, a: &[Vec<u64>]) -> Result<(Vec<Vec<u64>>, Vec<usize>), String> {
    if a.is_empty() || a.iter().any(|r| r.len() != a[0].len()) {
        return Err("RREF needs a nonempty rectangular matrix".into());
    }
    let cols = a[0].len();
    let mut m = a.to_vec();
    let mut pivots = Vec::new();
    let mut row = 0;
    for col in 0..cols {
        let mut pivot = row;
        while pivot < m.len() && m[pivot][col] == 0 {
            pivot += 1;
        }
        if pivot == m.len() {
            continue;
        }
        m.swap(row, pivot);
        let inv = f.inv(m[row][col])?;
        for j in col..cols {
            m[row][j] = f.mul(m[row][j], inv);
        }
        for other in 0..m.len() {
            if other == row {
                continue;
            }
            let factor = m[other][col];
            if factor == 0 {
                continue;
            }
            for j in col..cols {
                m[other][j] = f.sub(m[other][j], f.mul(factor, m[row][j]));
            }
        }
        pivots.push(col);
        row += 1;
        if row == m.len() {
            break;
        }
    }
    Ok((m, pivots))
}

pub fn nullspace(f: Field, a: &[Vec<u64>]) -> Result<Vec<Vec<u64>>, String> {
    let (m, pivots) = rref(f, a)?;
    let cols = a[0].len();
    let is_pivot = |c: usize| pivots.contains(&c);
    let mut out = Vec::new();
    for free in 0..cols {
        if is_pivot(free) {
            continue;
        }
        let mut v = vec![0; cols];
        v[free] = 1;
        for (row, &pivot) in pivots.iter().enumerate() {
            v[pivot] = f.neg(m[row][free]);
        }
        out.push(v);
    }
    Ok(out)
}

pub fn mat_vec(f: Field, a: &[Vec<u64>], v: &[u64]) -> Result<Vec<u64>, String> {
    if a.iter().any(|r| r.len() != v.len()) {
        return Err("matrix/vector dimension mismatch".into());
    }
    Ok(a.iter()
        .map(|row| {
            row.iter()
                .zip(v)
                .fold(0, |acc, (&x, &y)| f.add(acc, f.mul(x, y)))
        })
        .collect())
}
