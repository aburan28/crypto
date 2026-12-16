type V = [i64; 4];
type Mat = [V; 4];
fn pair(x: V, y: V) -> i64 {
    (x[0] * y[1] - x[1] * y[0] + x[2] * y[3] - x[3] * y[2]).rem_euclid(3)
}
fn rank(mut a: Mat, l: i64) -> usize {
    for (i, v) in a.iter_mut().enumerate() {
        v[i] = (v[i] - l).rem_euclid(3);
    }
    let mut k = 0;
    for j in 0..4 {
        let Some(i) = (k..4).find(|&i| a[i][j] != 0) else {
            continue;
        };
        a.swap(i, k);
        for i in k + 1..4 {
            let t = a[i][j];
            for h in j..4 {
                a[i][h] = (a[i][h] * a[k][j] - a[k][h] * t).rem_euclid(3);
            }
        }
        k += 1;
    }
    k
}
fn lines(n: usize) -> usize {
    (3usize.pow(n as u32) - 1) / 2
}
fn exhaustive() {
    let vs: Vec<V> = (1i64..81)
        .map(|x| std::array::from_fn(|j| x / 3i64.pow(j as u32) % 3))
        .collect();
    let reps: Vec<[i64; 6]> = (1i64..729)
        .map(|x| std::array::from_fn(|j| x / 3i64.pow(j as u32) % 3))
        .filter(|v: &[i64; 6]| v.iter().find(|&&x| x != 0) == Some(&1))
        .collect();
    let mut counts = [0usize; 5];
    let mut max = [0usize; 5];
    for &a in &vs {
        for &b in vs.iter().filter(|&&b| pair(a, b) == 1) {
            let rem: Vec<_> = vs
                .iter()
                .copied()
                .filter(|&c| pair(a, c) == 0 && pair(b, c) == 0)
                .collect();
            for &c in &rem {
                for &d in rem.iter().filter(|&&d| pair(c, d) == 1) {
                    let g = [a, b, c, d];
                    let r = rank(g, 1);
                    let n = lines(6 - r) + lines(4 - rank(g, 2));
                    let actual = reps
                        .iter()
                        .filter(|x| {
                            let mut y = **x;
                            for i in 0..4 {
                                y[i] = (0..4).map(|j| x[j] * g[j][i]).sum::<i64>() % 3;
                            }
                            y == **x || (0..6).all(|i| (y[i] + x[i]) % 3 == 0)
                        })
                        .count();
                    assert_eq!(n, actual);
                    assert!(n <= [364, 121, 80][r.min(2)]);
                    counts[r] += 1;
                    max[r] = max[r].max(n);
                }
            }
        }
    }
    assert_eq!(counts.iter().sum::<usize>(), 51840);
    println!("Sp4(F3) by rank {counts:?} maximum fixed lines {max:?}");
}
type Block = [i128; 4];
fn diag(m: i128, g: Block, h: Block) -> (i128, i128) {
    let tr = |[a, b, c, d]: Block| {
        assert!(a * d - b * c == 1 && [a - 1, b, c, d - 1].iter().all(|x| x % m == 0));
        a + d - 2
    };
    let (s, t) = (tr(g), tr(h));
    let (v, w) = (s + t, s * t);
    assert_eq!(v % (m * m), 0);
    assert_eq!(w % m.pow(4), 0);
    if v.abs() < m * m && w.abs() < m.pow(4) {
        assert_eq!((s, t), (0, 0));
    }
    (v, w)
}
fn main() {
    exhaustive();
    for m in [3i128, 5, 7, 11] {
        let id = [1, 0, 0, 1];
        let u = [1, m, 0, 1];
        let pos = [1 + m * m, m, m, 1];
        let neg = [1 - m * m, m, -m, 1];
        assert_eq!(diag(m, u, id), (0, 0));
        assert_eq!(diag(m, u, u), (0, 0));
        assert_eq!(diag(m, pos, neg), (0, -m.pow(4)));
        assert_eq!(diag(m, pos, id), (m * m, 0));
    }
    let m = 3i128 * 5 * 7 * 11;
    let a = (1..m)
        .find(|x| (x - 1) % 21 == 0 && (x + 1) % 55 == 0)
        .unwrap();
    let d = (1..m * m).find(|x| (a * x - 1) % (m * m) == 0).unwrap();
    let g = [a, m, (a * d - 1) / m, d];
    let tr = 2 * (a + d);
    for (e, q) in [(1, 21), (-1, 55)] {
        assert_eq!(diag(q, g.map(|x| x * e), g.map(|x| x * e)).0, e * tr - 4);
    }
    assert!((tr - 4) % m != 0 && (tr + 4) % m != 0);
    assert_eq!((tr * tr - 16) % (m * m), 0);
    assert!((tr * tr - 16) % m.pow(3) != 0);
    println!("mixed signs m={m} trace={tr} squared modulus divides trace squared minus 16");
}
