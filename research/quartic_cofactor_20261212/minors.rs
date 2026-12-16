type Mat = [[i128; 4]; 4];
const I: Mat = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
const J: Mat = [[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]];
fn mat(f: impl Fn(usize, usize) -> i128) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| f(i, j)))
}
fn transpose(a: Mat) -> Mat {
    mat(|i, j| a[j][i])
}
fn mul(a: Mat, b: Mat) -> Mat {
    mat(|i, j| (0..4).map(|k| a[i][k] * b[k][j]).sum())
}
fn inv(a: Mat) -> Mat {
    let s = mul(mul(J, transpose(a)), J);
    mat(|i, j| -s[i][j])
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn minor(a: Mat, i: usize, j: usize) -> i128 {
    let x: Vec<_> = (0..4).filter(|&r| r != i).collect();
    let y: Vec<_> = (0..4).filter(|&r| r != j).collect();
    (0..3)
        .map(|k| {
            a[x[0]][y[k]]
                * (a[x[1]][y[(k + 1) % 3]] * a[x[2]][y[(k + 2) % 3]]
                    - a[x[1]][y[(k + 2) % 3]] * a[x[2]][y[(k + 1) % 3]])
        })
        .sum()
}
fn rank(mut a: Mat, q: i128) -> usize {
    let mut r = 0;
    for col in 0..4 {
        if let Some(k) = (r..4).find(|&k| a[k][col] % q != 0) {
            a.swap(r, k);
            for i in r + 1..4 {
                let c = a[i][col];
                for j in col..4 {
                    a[i][j] = (a[i][j] * a[r][col] - c * a[r][j]) % q
                }
            }
            r += 1
        }
    }
    r
}
fn shear(v: [i128; 4]) -> Mat {
    let t = mat(|i, j| v[i] * v[j]);
    let h = mul(t, J);
    mat(|i, j| I[i][j] + h[i][j])
}
fn main() {
    let primes = [3, 5, 7, 11, 13, 17];
    let mut count = [0; 5];
    let mut checks = 0;
    let mut rejected = 0;
    let mut mixed = 0;
    for seed in 0..81usize {
        let v = std::array::from_fn(|k| ((seed / 3usize.pow(k as u32)) % 3) as i128 - 1);
        let h = mul(shear(v), shear([1, 0, -1, 0]));
        assert_eq!(mul(h, inv(h)), I);
        assert_eq!(mul(mul(transpose(h), J), h), J);
        for d in [0, 1, 15] {
            let (a, b, c) = (105, 165, 39);
            let base = [
                [1 + a * d, a, 0, 0],
                [d, 1, 0, 0],
                [0, 0, 1 + b * c, b],
                [0, 0, c, 1],
            ];
            let g = mul(mul(h, base), inv(h));
            assert_eq!(mul(g, inv(g)), I);
            let m = mat(|i, j| g[i][j] - I[i][j]);
            let adj = mat(|i, j| minor(m, j, i) * (-1i128).pow((i + j) as u32));
            let det = mul(adj, m)[0][0];
            assert_eq!(det, a * b * c * d);
            assert_eq!(mul(m, adj), mat(|i, j| det * I[i][j]));
            let ranks = primes.map(|p| rank(m, p));
            for r in ranks {
                count[r] += 1
            }
            for (&p, r) in primes.iter().zip(ranks) {
                assert_eq!(det % p.pow(4 - r as u32), 0)
            }
            if d != 0 {
                continue;
            }
            let content = adj.into_iter().flatten().fold(0, gcd);
            assert_eq!(content, a * b * c);
            let w = h.map(|row| row[0]);
            assert_eq!(w.into_iter().fold(0, gcd), 1);
            let ww = mat(|i, j| w[i] * w[j]);
            let dyad = mul(ww, J);
            assert_eq!(adj, mat(|i, j| content * dyad[i][j]));
            assert_eq!(mul(m, dyad), [[0; 4]; 4]);
            assert_eq!(mul(dyad, m), [[0; 4]; 4]);
            if w.iter().filter(|&&x| x != 0).count() > 1 {
                mixed += 1
            }
            let product = |mask: usize, f: fn(usize) -> u32| {
                primes
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| mask >> i & 1 == 1)
                    .map(|(i, p)| p.pow(f(ranks[i])))
                    .product::<i128>()
            };
            let z = |mask| product(mask, |r| u32::from(r <= 2));
            let x = |mask| product(mask, |r| 2u32.saturating_sub(r as u32));
            for l in 0..64 {
                for r in 0..64 {
                    let level = x(l | r);
                    let shared = product(l & r, |_| 1);
                    assert_eq!(content % (z(l | r) * level), 0);
                    assert!(z(l) * z(r) * level <= content * shared);
                    assert!(x(l) * x(r) <= level * shared * shared);
                    if z(l) * z(r) * level > content {
                        rejected += 1
                    }
                    checks += 1;
                }
            }
        }
    }
    assert!(count.iter().all(|&x| x > 0) && rejected > 0 && mixed > 0);
    println!("243 conjugates, local rank histogram {count:?}, mixed primitive directions {mixed}");
    println!("{checks} mask pairs, {rejected} failures without the overlap correction");
}
