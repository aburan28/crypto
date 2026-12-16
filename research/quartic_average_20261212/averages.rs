const Q: [i128; 5] = [7, 11, 13, 17, 19];
fn mul(bits: usize, mut f: impl FnMut(usize, i128) -> i128) -> i128 {
    Q.iter()
        .enumerate()
        .filter(|(i, _)| bits & (1 << i) != 0)
        .map(|(i, &q)| f(i, q))
        .product()
}
fn value(d: usize) -> i128 {
    mul(d, |_, q| q)
}
fn invert(mut sums: [i128; 32]) -> [i128; 32] {
    for j in 0..5 {
        for k in 0..32 {
            if k & (1 << j) == 0 {
                sums[k] -= sums[k | (1 << j)];
            }
        }
    }
    sums
}
fn main() {
    for k in [2u32, 3] {
        let members: Vec<_> = (0usize..32).filter(|m| m.count_ones() == k).collect();
        let multiples: [i128; 32] =
            std::array::from_fn(|h| members.iter().filter(|&&m| m & h == h).count() as i128);
        let mut repeated = false;
        let mut hits = 0;
        for pattern in 0usize..243 {
            let rank = |i: usize| (pattern / 3usize.pow(i as u32) % 3) as u32;
            let mut direct = [0i128; 32];
            let identity = (0..5)
                .filter(|&i| rank(i) == 0)
                .fold(0, |b, i| b | (1 << i));
            for &m in &members {
                for &n in &members {
                    let h = m & n;
                    let mut factor = 1;
                    for (i, &q) in Q.iter().enumerate() {
                        let e = ((m >> i) & 1) + ((n >> i) & 1);
                        let power = 5 - rank(i);
                        let full = q.pow(power * e as u32);
                        for j in 0..=e {
                            assert!(q.pow(power * j as u32) <= full);
                        }
                        factor *= full / q.pow(3 * e as u32);
                    }
                    direct[h] += factor;
                    let (a, b) = (m & identity, n & identity);
                    assert_eq!(value(a) * value(b), value(a | b) * value(a & b));
                    assert!(value(a & b) <= value(h));
                    if a & b != 0 {
                        assert!(value(a) * value(b) > value(a | b));
                        repeated = true;
                    }
                    let once = mul(m | n, |i, q| q.pow(2 - rank(i)));
                    if m == n && once > 1 {
                        assert!(factor > once);
                    }
                    hits += 1;
                }
            }
            // Expand each local factor as 1 + (factor - 1) times the divisibility indicator.
            let weighted = std::array::from_fn(|d| {
                let x: i128 = (0..32)
                    .map(|s| multiples[d | s] * mul(s, |i, q| q.pow(2 - rank(i)) - 1))
                    .sum();
                x * x
            });
            assert_eq!(direct, invert(weighted));
        }
        assert!(repeated);
        for scalar in 0..32 {
            let mut direct = [0i128; 32];
            for &m in &members {
                for &n in &members {
                    let h = m & n;
                    direct[h] += value(h).pow(2) * value(scalar & (m | n));
                    for (i, &q) in Q.iter().enumerate() {
                        let e = ((m >> i) & 1) + ((n >> i) & 1);
                        let charge = |j: usize| {
                            [1, q.pow(3), q.pow(7)][j]
                                / if j != 0 && (scalar >> i) & 1 == 0 {
                                    q
                                } else {
                                    1
                                }
                        };
                        for j in 0..=e {
                            assert!(charge(j) <= charge(e));
                        }
                    }
                }
            }
            let weighted = std::array::from_fn(|d| {
                let x: i128 = (0..32)
                    .filter(|s| s & scalar == *s)
                    .map(|s| multiples[d | s] * mul(s, |_, q| q - 1))
                    .sum();
                x * x
            });
            let exact = invert(weighted);
            for h in 0..32 {
                assert_eq!(direct[h] * value(h & scalar), exact[h] * value(h).pow(2));
            }
        }
        for &m in &members {
            assert_eq!(multiples[m], 1);
            assert!(multiples[m] * value(m) > members.len() as i128);
        }
        println!(
            "k={k} rank-pattern pairs={hits} scalar-mask pairs={} all gcd bins match",
            32 * members.len().pow(2)
        );
    }
}
