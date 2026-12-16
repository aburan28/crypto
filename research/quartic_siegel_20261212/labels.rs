// Synthetic finite line actions. The last two coordinates are fixed.
type Mat = [[i64; 4]; 4];
const ID: Mat = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
fn mul(a: Mat, b: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|k| a[i][k] * b[k][j]).sum()))
}
fn shift(mut a: Mat, t: i64) -> Mat {
    for (i, row) in a.iter_mut().enumerate() {
        row[i] -= t;
    }
    a
}
fn rank(mut a: Mat, p: i64) -> usize {
    let mut h = 0;
    for j in 0..4 {
        if let Some(i) = (h..4).find(|&i| a[i][j] % p != 0) {
            a.swap(h, i);
            for k in h + 1..4 {
                let c = a[k][j];
                for l in 0..4 {
                    a[k][l] = (a[h][j] * a[k][l] - c * a[h][l]).rem_euclid(p);
                }
            }
            h += 1;
        }
    }
    h
}
fn det(a: Mat, mask: usize) -> i64 {
    if mask == 0 {
        return 1;
    }
    let mut s = 1;
    let mut sum = 0;
    for j in 0..4 {
        if mask & (1 << j) != 0 {
            sum += s * a[4 - mask.count_ones() as usize][j] * det(a, mask ^ (1 << j));
            s = -s;
        }
    }
    sum
}
fn trans(i: usize, k: i64) -> Mat {
    let mut m = ID;
    m[i][(i + 2) % 4] = if i < 2 { k } else { -k };
    m
}
fn lines(p: i64) -> Vec<[i64; 6]> {
    let mut v = vec![];
    for i in 0..6 {
        for mut a in 0..p.pow(5 - i) {
            let mut l = [0; 6];
            l[i as usize] = 1;
            for x in &mut l[i as usize + 1..] {
                *x = a % p;
                a /= p;
            }
            v.push(l);
        }
    }
    v
}
fn fixed(m: Mat, l: &[i64; 6], p: i64) -> bool {
    let mut v = *l;
    for i in 0..4 {
        v[i] = (0..4).map(|j| m[i][j] * l[j]).sum::<i64>().rem_euclid(p);
    }
    let t = v[l.iter().position(|&x| x != 0).unwrap()];
    (0..6).all(|i| v[i] == l[i] * t % p)
}
fn main() {
    let mut orbits = 1;
    let mut burn = 0;
    for p in [3i64, 5] {
        let n = |j: usize| (p.pow(j as u32) - 1) / (p - 1);
        let ls = lines(p);
        assert_eq!(ls.len() as i64, n(6));
        let mut mats = vec![ID, shift(ID, 2)];
        for mut v in 0..p.pow(4) {
            let mut digit = || {
                let a = v % p;
                v /= p;
                a
            };
            let (x, a, b, c) = (digit(), digit(), digit(), digit());
            mats.push(mul(
                [[1, 0, a, b], [0, 1, b, c], [0, 0, 1, 0], [0, 0, 0, 1]],
                [[1, x, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, -x, 1]],
            ));
        }
        for i in 0..4 {
            for j in 0..4 {
                mats.push(mul(trans(i, 1), trans(j, 1)));
            }
        }
        for k in [1, p, 15] {
            mats.push(mul(trans(0, k), trans(2, k)));
        }
        let mut hist = [0; 3];
        for &m in &mats {
            let r = rank(shift(m, 1), p);
            let cap = r.min(2);
            hist[cap] += 1;
            let eig: i64 = (1..p)
                .map(|t| n(4 - rank(shift(m, t), p) + if t == 1 { 2 } else { 0 }))
                .sum();
            let f = ls.iter().filter(|l| fixed(m, l, p)).count() as i64;
            assert_eq!(f, eig);
            assert_eq!(f * f, eig.pow(2));
            assert!(f <= 6 * n(6 - cap));
            let tr = (0..4).map(|i| m[i][i]).sum::<i64>() - 4;
            if r <= 1 {
                assert_eq!(tr % p.pow((2 - r) as u32), 0);
                assert_eq!(det(shift(m, 1), 15) % p.pow((4 - r) as u32), 0);
            }
        }
        let direct = |k| ls.iter().filter(|l| fixed(trans(0, k), l, p)).count() as i64;
        assert!(direct(1) > n(4) && direct(p) > n(5));
        let e = if p == 3 { 2 } else { 1 };
        let b = (0..p).map(|k| direct(k).pow(e)).sum::<i64>();
        let expected = n(5).pow(e) + (n(6).pow(e) - n(5).pow(e)) / p;
        assert_eq!(b, p * expected);
        orbits *= expected;
        println!(
            "q={p} matrices={} labels={} rank bins={hist:?} orbits={expected}",
            mats.len(),
            ls.len()
        );
    }
    for k in 0..15 {
        let count = |p| lines(p).iter().filter(|l| fixed(trans(0, k), l, p)).count() as i64;
        burn += count(3).pow(2) * count(5);
        let g = mul(trans(0, k), trans(2, k));
        let mut a = 1;
        let mut b = 1;
        for p in [3, 5] {
            let r = rank(shift(g, 1), p);
            if r == 0 {
                a *= p;
            }
            if r <= 1 {
                b *= p;
            }
        }
        assert_eq!((g[0][0] + g[2][2] - 2) % (a * b), 0);
    }
    assert_eq!(burn, 15 * orbits);
    println!("mixed orbits={orbits}");
}
