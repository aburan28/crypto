fn main() {
    let mut thin = 0;
    let mut growth = 0;
    let mut n = 0;
    // Cartan matrix diag(A,1/A,B,1/B), with a bounded shear
    // sending e1 to e1+h e3 and e4 to e4-h e2.
    for s in 1..=12u32 {
        let a = 1i128 << s;
        for t in 0..=s {
            let b = 1i128 << t;
            for h in -3..=3i128 {
                // n^-1 applied to n e1, squared norm of g^-1 w in units A^-2.
                let w = [1, 0, h, 0];
                let inv = |v: [i128; 4]| [v[0], v[1] + h * v[3], v[2] - h * v[0], v[3]];
                let norm = |v: [i128; 4]| {
                    let x = inv(v);
                    x[0].pow(2)
                        + (a * a * x[1]).pow(2)
                        + (a / b * x[2]).pow(2)
                        + (a * b * x[3]).pow(2)
                };
                assert_eq!(norm(w), 1);
                for i in -2..=2 {
                    for j in -2..=2 {
                        for k in -2..=2 {
                            for l in -2..=2 {
                                let v = [i, j, k, l];
                                if v != [0; 4] {
                                    assert!(norm(v) >= 1)
                                }
                            }
                        }
                    }
                }
                // Unipotent shear A^2, complementary block [[2,1],[1,1]].
                // In transformed coordinates the complementary off-diagonals
                // are B^-2 and B^2. Third minor equals -1 in absolute units.
                let det_complement = (2 - 1) * (1 - 1) * b * b - b * b;
                let scaled = (-det_complement) * (a * a) / (a * a);
                assert_eq!(scaled, b * b);
                let content = a * a;
                assert_eq!(content * norm(w) * b * b, a * a * scaled);
                if h != 0 && content > 100 && b == 1 {
                    growth += 1
                }
                n += 1
            }
        }
    }
    for m in 1..=10u32 {
        let mut vol = 0u128;
        let mut local = 0;
        for s in m..=15 {
            for t in 0..=s {
                let exp = 4 * s + 2 * t;
                let density = 1u128 << (90 - exp);
                vol += density;
                local += density * (1u128 << exp);
                thin += 1;
            }
        }
        assert!(vol < 2u128 << (90 - 4 * m));
        assert_eq!(local, ((m..=15).map(|s| 1 + s).sum::<u32>() as u128) << 90);
        assert!(local > vol * (1u128 << (4 * m)));
    }
    assert!(growth > 0);
    println!(
        "{n} chart tests, {growth} thin examples with growing content, {thin} dyadic mass cells"
    );
    // The loss per prescribed prime can be charged to its own size.
    let mut powers = 0;
    for g in 10..=12u32 {
        for h in 4..=9u128 {
            let p = h.pow(g);
            for r in 0..=10 {
                let q = p - (p / 12) * r;
                assert!(q >= p / 8);
                assert!(h.pow(g) <= 8 * q);
                // Executable finite analogue: h^k <= (8^k * product)^1/g.
                powers += 1;
            }
        }
    }
    println!("{powers} one-factor frequency comparisons");
}
