fn roots([x, y, z]: [i128; 3]) -> [i128; 9] {
    [
        2 * x,
        2 * y,
        2 * z,
        x + y,
        x - y,
        x + z,
        x - z,
        y + z,
        y - z,
    ]
    .map(i128::abs)
}
fn main() {
    let mut counts = [0usize; 3];
    let mut bad = 0;
    for (r, h, a) in [(14i128, 1i128, 2i128), (25, 2, 3)] {
        let mut strip = [0; 9];
        for i in -r..=r {
            for j in -r..=r {
                for k in -r..=r {
                    let w = roots([i, j, k]);
                    let prod = w.iter().product::<i128>();
                    for (id, &t) in w.iter().enumerate() {
                        if t <= a {
                            strip[id] += t * t;
                            assert!(prod <= t * (2 * r).pow(8));
                        }
                    }
                    let out = *w.iter().min().unwrap() < a;
                    for l in -h..=h {
                        for m in -h..=h {
                            for n in -h..=h {
                                let z = roots([i + l, j + m, k + n]);
                                let next = z.iter().product::<i128>();
                                let near = z.into_iter().filter(|&t| t <= 4 * h).count().min(2);
                                if out {
                                    if near == 1 && next * a > 256 * 4 * h * prod {
                                        bad += 1
                                    }
                                    continue;
                                }
                                counts[near] += 1;
                                match near {
                                    0 => assert!(next <= 512 * prod),
                                    1 => assert!(next * a <= 256 * 4 * h * prod),
                                    _ => assert!(next <= (4 * h).pow(2) * (2 * (r + h)).pow(7)),
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(strip
            .iter()
            .all(|&cost| cost <= (2 * r + 1).pow(2) * (2 * a + 1) * a * a));
    }
    assert!(counts.into_iter().all(|v| v > 0) && bad > 0);
    println!("none, one and multiple close roots {counts:?}, failed single-wall comparisons with cutoff removed={bad}");
    // Exponents of dyadic radii on the three estimates.
    for depth in 1..=30 {
        assert!(18 * depth - 24 * depth <= -6);
        assert!(3 * depth - 24 * depth <= -21);
        assert!(5 * depth - 11 * depth <= -6);
        assert!(18 * depth - 12 * depth > 0);
    }
    for n in 2..=8usize {
        let mut coeff = vec![1i128];
        for t in 1..=24 {
            let mut next = vec![0; coeff.len() + n - 1];
            for i in 0..n {
                for (j, v) in coeff.iter().enumerate() {
                    next[i + j] += v;
                }
            }
            coeff = next;
            if t == 12 || t == 24 {
                assert_eq!(coeff.len(), t * (n - 1) + 1);
                assert_eq!(coeff.iter().sum::<i128>(), (n as i128).pow(t as u32));
                assert!(coeff.iter().all(|&v| v <= coeff[t * (n - 1) / 2]));
            }
        }
    }
    println!("30 tail scales and 14 kernel bandwidth checks");
}
