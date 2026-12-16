use std::collections::BTreeMap;
type Sparse = BTreeMap<usize, i64>;
const P: i64 = 1009;
fn add(v: &mut Sparse, i: usize, a: i64) {
    let t = (v.get(&i).copied().unwrap_or(0) + a).rem_euclid(P);
    if t == 0 {
        v.remove(&i);
    } else {
        v.insert(i, t);
    }
}
fn monomials(i: usize, n: usize, m: &mut [usize; 6], out: &mut Vec<[usize; 6]>) {
    if i == 5 {
        m[i] = n;
        out.push(*m);
        return;
    }
    for a in 0..=n {
        m[i] = a;
        monomials(i + 1, n - a, m, out);
    }
}
fn check(k: usize, r: usize) -> (usize, usize) {
    let mut m = vec![];
    monomials(0, k, &mut [0; 6], &mut m);
    let n = m.len();
    let mut a = vec![Sparse::new(); n];
    let mut t = a.clone();
    let mut weights = vec![];
    for (i, x) in m.iter().enumerate() {
        let mut w = 0;
        for j in 0..r {
            w += x[2 * j] as i32 - x[2 * j + 1] as i32;
            if x[2 * j + 1] > 0 {
                let mut y = *x;
                y[2 * j + 1] -= 1;
                y[2 * j] += 1;
                let h = m.iter().position(|z| *z == y).unwrap();
                add(&mut a[i], h, x[2 * j + 1] as i64);
                add(&mut t[h], i, x[2 * j + 1] as i64);
            }
        }
        weights.push(w);
    }
    // Each irreducible contributes once in weight zero or one.
    let expected = weights
        .iter()
        .map(|x| weights.iter().filter(|&&y| *x == y || *x == y + 1).count())
        .sum::<usize>();
    let mut pivot = vec![Sparse::new(); n * n];
    let mut rank = 0;
    for i in 0..n {
        for j in 0..n {
            let mut c = Sparse::new();
            for (&x, &v) in &a[i] {
                add(&mut c, x * n + j, v);
            }
            for (&x, &v) in &t[j] {
                add(&mut c, i * n + x, -v);
            }
            while let Some((&l, &b)) = c.first_key_value() {
                if pivot[l].is_empty() {
                    let inv = (1..P).find(|x| x * b % P == 1).unwrap();
                    for v in c.values_mut() {
                        *v = *v * inv % P;
                    }
                    pivot[l] = c;
                    rank += 1;
                    break;
                }
                for (&row, &v) in &pivot[l] {
                    add(&mut c, row, -b * v);
                }
            }
        }
    }
    assert_eq!(n * n - rank, expected);
    if r == 0 {
        assert!(expected * (k + 5) > 5 * n * n);
    } else {
        assert!(expected * (k + 5) <= 5 * n * n);
    }
    (n, expected)
}
fn main() {
    for k in 1..=4 {
        let data: Vec<_> = (0..=3).map(|r| check(k, r)).collect();
        println!("k={k} (dimension,kernel) for ranks 0..3: {data:?}");
    }
    let directions = [[1i64, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, 1, 1]];
    for mask in 1..32 {
        let mut form = [[0i64; 3]; 3];
        for (i, x) in directions.iter().enumerate() {
            if mask & (1 << i) != 0 {
                for j in 0..3 {
                    for h in 0..3 {
                        form[j][h] += (i as i64 + 1) * x[j] * x[h];
                    }
                }
            }
        }
        assert!(form[0][0] + form[1][1] + form[2][2] > 0);
    }
    // The sum and difference squares minus twice the two basis squares cancel.
    for i in 0..2 {
        for j in 0..2 {
            let x = [1i64, 1];
            let y = [1i64, -1];
            assert_eq!(x[i] * x[j] + y[i] * y[j], 2 * i64::from(i == j));
        }
    }
    println!("positive forms=31 signed cancellation=1");
}
