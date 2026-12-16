type V = [i32; 4];
fn pair(a: V, b: V, p: i32) -> i32 {
    (a[0] * b[2] + a[1] * b[3] - a[2] * b[0] - a[3] * b[1]).rem_euclid(p)
}
fn rank(mut m: [V; 4], p: i32) -> u32 {
    let mut r = 0;
    for j in 0..4 {
        let Some(k) = (r..4).find(|&k| m[k][j].rem_euclid(p) != 0) else {
            continue;
        };
        m.swap(k, r);
        for i in r + 1..4 {
            let a = m[i][j];
            for l in j..4 {
                m[i][l] = (m[r][j] * m[i][l] - a * m[r][l]).rem_euclid(p);
            }
        }
        r += 1;
    }
    r as u32
}
fn check(p: i32) {
    let vectors: Vec<V> = (1..p.pow(4))
        .map(|n| std::array::from_fn(|j| n / p.pow(j as u32) % p))
        .collect();
    let lines: Vec<[i32; 6]> = (1..p.pow(6))
        .map(|n| std::array::from_fn(|j| n / p.pow(j as u32) % p))
        .filter(|v: &[i32; 6]| v.iter().find(|&&x| x != 0) == Some(&1))
        .collect();
    let mut count = [0i64; 5];
    let mut total = 0i64;
    let mut exceptions = 0;
    for &a in &vectors {
        for &c in &vectors {
            if pair(a, c, p) != 1 {
                continue;
            }
            let w: Vec<_> = vectors
                .iter()
                .copied()
                .filter(|&v| pair(a, v, p) == 0 && pair(c, v, p) == 0)
                .collect();
            for &b in &w {
                for &d in &w {
                    if pair(b, d, p) != 1 {
                        continue;
                    }
                    let m = [a, b, c, d];
                    let shift = |s: i32| {
                        std::array::from_fn(|i| {
                            std::array::from_fn(|j| m[i][j] + s * i32::from(i == j))
                        })
                    };
                    let r = rank(shift(-1), p);
                    let neg = rank(shift(1), p);
                    let act = |v: &[i32]| -> V {
                        std::array::from_fn(|i| {
                            (m[0][i] * v[0] + m[1][i] * v[1] + m[2][i] * v[2] + m[3][i] * v[3]) % p
                        })
                    };
                    let fixed = vectors.iter().filter(|v| act(&v[..]) == **v).count() as i32;
                    assert_eq!(fixed, p.pow(4 - r) - 1);
                    total += i64::from(fixed);
                    count[r as usize] += 1;
                    let mut lines_fixed = 0;
                    for v in &lines {
                        let y = act(v);
                        let t = if v[4] != 0 || v[5] != 0 {
                            1
                        } else {
                            y[v.iter().position(|&x| x != 0).unwrap()]
                        };
                        if t != 0 && (0..4).all(|i| y[i] == t * v[i] % p) {
                            lines_fixed += 1
                        }
                    }
                    let pts = |n: u32| (p.pow(n) - 1) / (p - 1);
                    let upper = pts(6 - r) + pts(4);
                    assert!(lines_fixed <= upper);
                    if r >= 3 {
                        let good = pts(3) + pts(3);
                        if neg > 0 {
                            assert!(lines_fixed <= good);
                        }
                        if lines_fixed > good {
                            assert_eq!(neg, 0);
                            exceptions += 1;
                        }
                    }
                }
            }
        }
    }
    let order = count.iter().sum::<i64>();
    assert_eq!(order, i64::from(p.pow(4) * (p.pow(4) - 1) * (p.pow(2) - 1)));
    assert_eq!(total, order);
    assert!((count[0] + count[1] + count[2]) * i64::from(p * p - 1) <= total);
    assert_eq!(exceptions, i32::from(p == 3));
    println!(
        "p={p} order={order} fixed sum={total} by rank={count:?} scalar controls={exceptions}"
    );
}
fn main() {
    for p in [2, 3] {
        check(p);
    }
    let q = 7;
    let r = 11;
    let m = [[0, 0, q * r, 0], [0, 0, 0, q], [0, 0, 0, 0], [0, 0, 0, 0]];
    assert_eq!([rank(m, q), rank(m, r), rank(m, 13)], [0, 1, 2]);
    let (a, b) = (q * 13, q * 17);
    assert_eq!(a * b, q * (q * 13 * 17));
    assert!(a * b > q * 13 * 17);
    println!("rank-drop and common-prime controls passed");
}
