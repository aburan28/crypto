use std::collections::BTreeMap;
type Mat = Vec<Vec<i64>>;
fn rank(mut a: Mat, p: i64) -> usize {
    if a.is_empty() {
        return 0;
    }
    let mut k = 0;
    for j in 0..a[0].len() {
        let Some(i) = (k..a.len()).find(|&i| a[i][j] != 0) else {
            continue;
        };
        a.swap(i, k);
        let inv = (1..p).find(|x| x * a[k][j] % p == 1).unwrap();
        for x in &mut a[k][j..] {
            *x = *x * inv % p;
        }
        let (head, tail) = a.split_at_mut(k + 1);
        for row in tail {
            let v = row[j];
            if v != 0 {
                for (x, y) in row[j..].iter_mut().zip(&head[k][j..]) {
                    *x = (*x - v * y).rem_euclid(p);
                }
            }
        }
        k += 1;
    }
    k
}
// Solve d_i z_j=d_j z_i, optionally with z_i in im d_i.
// In the latter case write z_i=d_i t_i and subtract the redundant parameters.
fn cohom(d: &[Mat], parabolic: bool, p: i64) -> usize {
    let n = d[0].len();
    let mut rows = vec![];
    for i in 0..d.len() {
        for j in i + 1..d.len() {
            for a in 0..n {
                let mut row = vec![0; n * d.len()];
                for (s, t, sign) in [(i, j, 1), (j, i, -1)] {
                    for b in 0..n {
                        let m = d[s][a][b];
                        if m == 0 {
                            continue;
                        }
                        if parabolic {
                            for c in 0..n {
                                row[t * n + c] =
                                    (row[t * n + c] + sign * m * d[t][b][c]).rem_euclid(p);
                            }
                        } else {
                            row[t * n + b] = (sign * m).rem_euclid(p);
                        }
                    }
                }
                rows.push(row);
            }
        }
    }
    let total = if parabolic {
        d.iter().map(|a| rank(a.clone(), p)).sum()
    } else {
        n * d.len()
    };
    total - rank(rows, p) - rank(d.concat(), p)
}
fn shears(k: usize) -> usize {
    let p = 1009;
    let mut monoms = vec![[0usize; 6]];
    for _ in 0..k {
        let mut next = vec![];
        for v in monoms {
            for i in 0..6 {
                let mut w = v;
                w[i] += 1;
                next.push(w);
            }
        }
        next.sort();
        next.dedup();
        monoms = next;
    }
    let n = monoms.len();
    let shear = |v: [i64; 3]| {
        let mut a = vec![vec![0; n]; n];
        for (j, m) in monoms.iter().enumerate() {
            let mut poly = BTreeMap::from([([0usize; 6], 1i64)]);
            for i in 0..6 {
                for _ in 0..m[i] {
                    let mut next = BTreeMap::new();
                    for (u, c) in poly {
                        for h in 0..6 {
                            let coeff = if h == i {
                                1
                            } else if h < 3 && i >= 3 {
                                2 * v[h] * v[i - 3]
                            } else {
                                0
                            };
                            if coeff != 0 {
                                let mut w = u;
                                w[h] += 1;
                                let x = next.entry(w).or_insert(0);
                                *x = (*x + coeff * c).rem_euclid(p);
                            }
                        }
                    }
                    poly = next;
                }
            }
            for (u, c) in poly {
                a[monoms.binary_search(&u).unwrap()][j] = c;
            }
            a[j][j] = (a[j][j] - 1).rem_euclid(p);
        }
        a
    };
    let old = [shear([1, 0, 0]), shear([0, 1, 0])];
    let fixed = |i: usize| monoms[i][3] + monoms[i][4] == 0;
    assert_eq!(
        n - rank(old.concat(), p),
        (0..n).filter(|&i| fixed(i)).count()
    );
    let mut dims = vec![];
    for v in [[1, 1, 0], [1, -1, 0], [0, 0, 1]] {
        let a = shear(v);
        let direct = cohom(&[old[0].clone(), old[1].clone(), a.clone()], true, p);
        let outside: Mat = (0..n)
            .filter(|&i| !fixed(i))
            .map(|i| a[i].clone())
            .collect();
        let inside: Mat = a
            .iter()
            .map(|row| (0..n).filter(|&i| fixed(i)).map(|i| row[i]).collect())
            .collect();
        let via_old = rank(a.clone(), p) - rank(outside, p) - rank(inside, p);
        assert_eq!(direct, via_old);
        dims.push(direct);
        let mut twist = a;
        for (i, row) in twist.iter_mut().enumerate() {
            for x in row.iter_mut() {
                *x = 2 * *x % p;
            }
            row[i] = (row[i] + 1) % p;
        }
        assert_eq!(rank(twist, p), n);
    }
    assert_eq!(dims[0], dims[1]);
    assert_eq!(dims[2], 0);
    println!("k={k} rank={n} parabolic H1 (+,-,independent)={dims:?}");
    dims[0]
}
fn product(q: usize) {
    let p = 421i64;
    let root = (2..p)
        .find(|x| (0..q).fold(1, |a, _| a * x % p) == 1)
        .unwrap();
    let n = q * q;
    let mut d = vec![vec![vec![0; n]; n]; 4];
    for j in 0..n {
        for (offset, a, b) in [(0, j % q, 1), (2, j / q, q)] {
            let dest = if a + 1 == q { j - (q - 1) * b } else { j + b };
            d[offset][dest][j] = 1;
            d[offset][j][j] = p - 1;
            d[offset + 1][j][j] = (0..a).fold(1, |v, _| v * root % p) - 1;
        }
    }
    // Each punctured torus retracts to two loops. Only mixed squares are relations.
    let test = |d: &[Mat]| {
        let mut rows = vec![];
        for i in 0..2 {
            for j in 2..4 {
                for k in 0..n {
                    let mut row = vec![0; 4 * n];
                    for h in 0..n {
                        row[j * n + h] = d[i][k][h];
                        row[i * n + h] = (-d[j][k][h]).rem_euclid(p);
                    }
                    rows.push(row);
                }
            }
        }
        4 * n - rank(rows, p) - rank(d.concat(), p)
    };
    assert_eq!(test(&d), 0);
    d[2] = vec![vec![0; n]; n];
    d[3] = d[2].clone();
    assert_eq!(test(&d), n);
    println!("punctured product q={q} H1=0 trivial second factor H1={n}");
}
fn main() {
    assert!((1..=5).map(shears).sum::<usize>() > 0);
    for q in [3, 5, 7] {
        product(q);
    }
}
