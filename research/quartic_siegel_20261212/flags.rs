// Two successive conditional averages, using a common denominator 7^2.
fn torus(a: i64, c: i64) -> bool {
    let mut bins = [[0; 49]; 7];
    for x in 0..7 {
        for z in 0..49 {
            let b = (-x * c).rem_euclid(7);
            let u = (2 * a * z + c * x * x).rem_euclid(49);
            bins[b as usize][u as usize] += 1;
        }
    }
    bins.iter().flatten().all(|&n| n == 1)
}
fn main() {
    for a in 1..=4 {
        for c in 1..=4 {
            assert!(torus(a, c));
        }
    }
    assert!(!torus(0, 1) && !torus(1, 0));
    // S' = X^-1 S X^-t, entry cap 8, determinant cap 21.
    let mut counts = [0; 2];
    for (x, y) in [(0i64, 1i64), (1, 2), (-2, 3)] {
        for c in -10i64..=10 {
            for b in -10i64..=10 {
                let mut hits = 0;
                for a in -10i64..=10 {
                    let u = a * y * y - 2 * x * y * b + x * x * c;
                    let v = b * y - x * c;
                    let det = a * c - b * b;
                    assert_eq!(u * c - v * v, det * y * y);
                    if c.abs() <= 8
                        && v.abs() <= 8 * y
                        && u.abs() <= 8 * y * y
                        && det != 0
                        && det.abs() <= 21
                    {
                        if c == 0 {
                            assert!(b != 0 && b * b <= 21);
                        }
                        hits += 1;
                    }
                }
                assert!(hits <= if c == 0 { 17 } else { 1 + 42 / c.abs() });
                counts[usize::from(c == 0)] += hits;
            }
        }
    }
    assert!(counts[1] > 0);
    println!("regular grids=16 shear hits [nonzero, zero]={counts:?}");
    // Column Gram matrix for wedge by 01+23+45 equals I + omega omega^t.
    let basis: Vec<_> = (0u32..64).filter(|x| x.count_ones() == 2).collect();
    let om = [3, 12, 48];
    let wedge = |x| {
        let mut col = [0i32; 64];
        for u in om {
            if x & u == 0 {
                col[(x | u) as usize] += 1;
            }
        }
        col
    };
    for &i in &basis {
        for &j in &basis {
            let dot = wedge(i)
                .iter()
                .zip(wedge(j))
                .map(|(x, y)| x * y)
                .sum::<i32>();
            assert_eq!(
                dot,
                i32::from(i == j) + i32::from(om.contains(&i) && om.contains(&j))
            );
        }
    }
    let roots = [(1, 0), (0, 1), (1, 1), (2, 1)];
    let sum = roots.iter().fold((0, 0), |(a, b), &(x, y)| (a + x, b + y));
    assert_eq!(sum, (4, 3));
    assert_eq!((sum.0, 2 * sum.1 - sum.0), (4, 2));
    println!(
        "wedge columns={} Gram eigenvalues=1,4 positive root sum={sum:?}",
        basis.len()
    );
}
