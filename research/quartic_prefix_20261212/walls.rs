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
    for (h, r) in [(1i128, 14i128), (1, 18), (2, 23)] {
        let mut wall = 0i128;
        let mut away = 0i128;
        let mut mass = 0;
        let s = r + h;
        let mut events = [0; 9];
        for x in -s..=s {
            for y in -s..=s {
                for z in -s..=s {
                    let pt = [x, y, z];
                    let a = roots(pt);
                    let prod = a.iter().product::<i128>();
                    for (i, k) in a.iter().enumerate() {
                        if *k <= 4 * h {
                            events[i] += 1
                        }
                    }
                    if *a.iter().min().unwrap() <= 4 * h {
                        wall += 1;
                        mass += prod * prod;
                        assert!(prod <= 4 * h * (2 * s).pow(8));
                    } else {
                        away += 1;
                        for i in -h..=h {
                            for j in -h..=h {
                                for k in -h..=h {
                                    let b = roots([x + i, y + j, z + k]);
                                    for m in 0..9 {
                                        assert!(a[m] <= 2 * b[m])
                                    }
                                    assert!(prod <= 512 * b.iter().product::<i128>());
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(events
            .iter()
            .all(|&v| v <= (8 * h + 1) * (2 * s + 1).pow(2)));
        assert!(
            wall <= events.iter().sum()
                && mass <= 9 * (8 * h + 1) * (2 * s + 1).pow(2) * (4 * h).pow(2) * (2 * s).pow(16)
        );
        assert!(mass > 0 && away > 0);
        println!("h={h} radius={r} wall={wall} away={away} squared wall product sum={mass}");
    }
    for n in 2..=12usize {
        let mut coeff = vec![1i128];
        for _ in 0..12 {
            let mut next = vec![0; coeff.len() + n - 1];
            for i in 0..n {
                for (j, x) in coeff.iter().enumerate() {
                    next[i + j] += x;
                }
            }
            coeff = next;
        }
        assert_eq!(coeff.len(), 12 * (n - 1) + 1);
        assert_eq!(coeff.iter().sum::<i128>(), (n as i128).pow(12));
        assert_eq!(coeff, coeff.iter().copied().rev().collect::<Vec<_>>());
        let c = coeff[6 * (n - 1)];
        assert!(c * (coeff.len() as i128) >= (n as i128).pow(12));
    }
    for depth in 1..=20 {
        let ratio = 1i128 << depth;
        assert!(ratio.pow(3) < ratio.pow(6));
        assert!(ratio.pow(3) > ratio.pow(2));
    }
    println!("11 kernel convolutions, 20 dyadic tail comparisons");
}
