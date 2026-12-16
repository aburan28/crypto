fn kernel(f: &[(usize, usize, i64)], d: usize, p: i64) -> usize {
    let mut cols = vec![];
    for dx in [true, false] {
        for i in 0..d {
            for j in 0..d - i {
                let mut v = vec![0i64; 4 * d * d];
                for &(x, y, c) in f {
                    if dx && j + y > 0 {
                        v[(i + x) * 2 * d + j + y - 1] += c * (y as i64 - j as i64);
                    }
                    if !dx && i + x > 0 {
                        v[(i + x - 1) * 2 * d + j + y] += c * (i as i64 - x as i64);
                    }
                }
                cols.push(v);
            }
        }
    }
    let mut rank = 0;
    for r in 0..4 * d * d {
        if let Some(i) = (rank..cols.len()).find(|&i| cols[i][r] % p != 0) {
            cols.swap(i, rank);
            for k in rank + 1..cols.len() {
                let c = cols[k][r];
                for l in r..4 * d * d {
                    cols[k][l] = (cols[k][l] * cols[rank][r] - c * cols[rank][l]).rem_euclid(p);
                }
            }
            rank += 1;
        }
    }
    cols.len() - rank
}
fn planes() {
    let mut pts = vec![];
    for i in 0..4 {
        for mut x in 0..5i64.pow(3 - i) {
            let mut v = [0i64; 4];
            v[i as usize] = 1;
            for y in &mut v[i as usize + 1..] {
                *y = x % 5;
                x /= 5;
            }
            pts.push(v);
        }
    }
    let on = |x: &[i64; 4]| (x[0] * x[3] - x[1] * x[2]) % 5 == 0;
    let mut tangent = 0;
    for h in &pts {
        let n = pts
            .iter()
            .filter(|v| on(v) && h.iter().zip(v.iter()).map(|(a, b)| a * b).sum::<i64>() % 5 == 0)
            .count();
        assert_eq!(n, if on(h) { 11 } else { 6 });
        if n == 11 {
            tangent += 1;
        }
    }
    assert_eq!(tangent, 36);
    println!("quadric planes={} tangent={tangent}", pts.len());
}
fn trees() {
    let mut pairs = 0;
    let mut placements = 0;
    let tails: Vec<_> = (1u32..128).filter(|x| x.count_ones() == 2).collect();
    for &a in &tails {
        for &b in &tails {
            if a >= b || a & b != 0 {
                continue;
            }
            pairs += 1;
            // The new point on either tail, the middle, a node, or a marked section.
            for place in 0..12 {
                let mut edges = vec![];
                for (i, t) in [a, b].into_iter().enumerate() {
                    let follows = place == i || (place >= 5 && t & (1 << (place - 5)) != 0);
                    edges.push(if follows { t | 128 } else { t });
                    if place == 3 + i {
                        edges.push(t | 128);
                    }
                }
                if place >= 5 {
                    edges.push((1 << (place - 5)) | 128);
                }
                assert!(edges.iter().any(|x| x.count_ones() == 2));
                placements += 1;
            }
            assert_eq!((a | 128).count_ones() % 2, 1);
        }
    }
    assert_eq!(pairs, 105);
    println!("two-tail trees={pairs} placements={placements}");
}
fn main() {
    trees();
    planes();
    for p in [101, 1009] {
        let mut log = vec![];
        for d in 1..=6 {
            let f = [(0, 1, 1), (d, 0, 1)];
            assert_eq!(kernel(&f, d, p), 1);
            if d == 1 {
                continue;
            }
            let mut c = vec![1i64];
            for root in 0..d {
                let mut next = vec![0; c.len() + 1];
                for (i, &z) in c.iter().enumerate() {
                    next[i] -= root as i64 * z;
                    next[i + 1] += z;
                }
                c = next;
            }
            let prod: Vec<_> = c.into_iter().enumerate().map(|(i, z)| (i, 0, z)).collect();
            let distinct = kernel(&prod, d, p);
            let repeated = kernel(&[(d, 0, 1)], d, p);
            assert_eq!(distinct, d);
            assert!(repeated >= 2);
            log.push((distinct, repeated));
        }
        println!("p={p} graph kernels=1, (distinct,repeated)={log:?}");
    }
    let small = kernel(&[(3, 0, 1), (0, 1, 1)], 3, 3);
    assert!(small > 1);
    // Homogeneous restriction z*(x+y) drops to a linear polynomial at z=1.
    assert_eq!(kernel(&[(1, 0, 1), (0, 1, 1)], 1, 101), 1);
    println!("small characteristic graph kernel={small}, degree drop detected separately");
}
