//! Integral relations by subgroup extension. All changes of basis are unimodular.
use super::*;
pub type Row = [i64; 10];
pub type Matrix = [Row; 10];
pub fn dot(a: &Row, b: &Row) -> i64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
pub fn row(a: &Row, g: &Matrix) -> Row {
    g.map(|b| dot(a, &b))
}
pub fn label(a: &Row) -> Label {
    std::array::from_fn(|j| {
        i32::try_from(match j {
            0 => 3 * a[0] - 2 * a[7],
            1..=6 => 3 * a[j] + a[7],
            _ => a[j],
        })
        .unwrap()
    })
}
pub fn gram(lat: &Lattice, n: usize) -> Matrix {
    let v: [Label; 10] = std::array::from_fn(|i| {
        let mut a = [0; 10];
        if i < n {
            a[i] = 1
        }
        label(&a)
    });
    v.map(|x| {
        v.map(|y| {
            let m = lat.height(&plus(&x, &y)) - lat.height(&x) - lat.height(&y);
            assert_eq!(m % 2, 0);
            i64::from(m / 2)
        })
    })
}
pub fn index(q: Pt, p: u64) -> usize {
    if q.inf {
        2 * p as usize
    } else {
        2 * q.x as usize + usize::from(q.y > p / 2)
    }
}
pub struct Kernel {
    pub basis: Matrix,
    pub lifts: Vec<Row>,
    pub size: usize,
    pub ops: usize,
}

pub fn build(n: usize, pts: [Pt; 10], plan: &evaluate::Plan, c: Curve, g: &Matrix) -> Kernel {
    let p = c.f.p;
    let mut lifts = vec![[0; 10]; 2 * p as usize + 1];
    let mut seen = vec![false; lifts.len()];
    let mut list = vec![INF];
    seen[index(INF, p)] = true;
    let mut basis = [[0i64; 10]; 10];
    let (mut det, mut ops) = (1, 0);
    for i in 0..n {
        let m = list.len();
        let mut multiple = INF;
        for k in 1i64.. {
            multiple = plan.add(c, multiple, pts[i]);
            ops += 1;
            let t = index(multiple, p);
            // Newly inserted translates have a positive i-th coordinate.
            if seen[t] && lifts[t][i] == 0 {
                basis[i] = lifts[t].map(|x| -x);
                basis[i][i] = k;
                det *= k as usize;
                break;
            }
            for j in 0..m {
                let q = plan.add(c, multiple, list[j]);
                ops += 1;
                let u = index(q, p);
                assert!(!std::mem::replace(&mut seen[u], true));
                lifts[u] = lifts[index(list[j], p)];
                lifts[u][i] = k;
                list.push(q);
            }
        }
        assert_eq!(list.len(), det);
    }
    reduce(&mut basis, n, g);
    for v in &basis[..n] {
        let q = v
            .iter()
            .zip(pts)
            .fold(INF, |a, (&k, b)| c.add(a, c.mul(k, b)));
        assert_eq!(q, INF);
    }
    Kernel {
        basis,
        lifts,
        size: det,
        ops,
    }
}

// Fraction-free LLL with delta=17/20. d[j] is the leading j-minor.
// t[i][j] / d[j+1] is the Gram-Schmidt coefficient for j < i.
pub(super) fn reduce(b: &mut Matrix, n: usize, g: &Matrix) {
    let mut gram = b.map(|v| row(&v, g)).map(|v| b.map(|w| dot(&v, &w)));
    let mut t = [[0i128; 10]; 10];
    let mut d = [1i128; 11];
    let mut i = 0;
    while i < n {
        for j in 0..=i {
            let mut x = i128::from(gram[i][j]);
            for k in 0..j {
                x = x * d[k + 1] - t[i][k] * t[j][k];
                assert_eq!(x % d[k], 0);
                x /= d[k];
            }
            t[i][j] = x;
        }
        d[i + 1] = t[i][i];
        assert!(d[i + 1] > 0);
        for j in (0..i).rev() {
            let z = (t[i][j] + d[j + 1] / 2).div_euclid(d[j + 1]);
            if z == 0 {
                continue;
            }
            let m = i64::try_from(z).unwrap();
            for k in 0..n {
                b[i][k] -= m * b[j][k];
                gram[i][k] -= m * gram[j][k];
            }
            for r in &mut gram[..n] {
                r[i] -= m * r[j]
            }
            for k in 0..=j {
                t[i][k] -= z * t[j][k]
            }
        }
        if i > 0 && 20 * (d[i + 1] * d[i - 1] + t[i][i - 1].pow(2)) < 17 * d[i].pow(2) {
            gram.swap(i, i - 1);
            for r in &mut gram {
                r.swap(i, i - 1)
            }
            b.swap(i, i - 1);
            i -= 1;
        } else {
            i += 1
        }
    }
}
