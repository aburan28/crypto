type Form = [i128; 3];
fn dual(a: Form, b: Form) -> i128 {
    a[0] * b[0] + 2 * a[1] * b[1] + a[2] * b[2]
}
fn action(m: [[i128; 2]; 2], z: Form) -> Form {
    let f =
        |[a, b]: [i128; 2], [c, d]: [i128; 2]| a * c * z[0] + (a * d + b * c) * z[1] + b * d * z[2];
    [f(m[0], m[0]), f(m[0], m[1]), f(m[1], m[1])]
}
fn main() {
    let mut pairs = 0;
    let mut singular = 0;
    let mut split = 0;
    let mut flips = 0;
    let mut ratios = 0;
    let ranks = |[x, y, z]: Form| x * z - y * y;
    let axes = |[x, _, z]: Form| x == 0 && z == 0;
    for x in -3i128..=3 {
        for y in -3..=3 {
            for z in -3..=3 {
                let f = [x, y, z];
                if f == [0; 3] {
                    assert!(axes(f) && axes(action([[1, 1], [-1, 1]], f)));
                    continue;
                }
                assert!(!axes(f) || !axes(action([[1, 1], [-1, 1]], f)));
                for (a, b, h) in [
                    (1, 0, 1),
                    (3, 4, 5),
                    (5, 12, 13),
                    (7, -24, 25),
                    (20, 21, 29),
                ] {
                    assert_eq!(a * a + b * b, h * h);
                    let g = action([[a, b], [-b, a]], f);
                    assert_eq!(dual(g, g), h.pow(4) * dual(f, f));
                    assert_eq!(ranks(g), h.pow(4) * ranks(f));
                    if ranks(g) == 0 {
                        singular += 1;
                    }
                    if ranks(g) < 0 {
                        split += 1;
                    }
                    for u in 2i128..=7 {
                        for v in 1..=u {
                            // A=diag(u,1/v). Clear u^2 on the dual and v^2 on the radical.
                            let m = action([[1, 0], [0, u * v]], g);
                            let n = action([[u * v, 0], [0, 1]], [1, -2, 3]);
                            assert_eq!(dual(m, n), (u * v).pow(2) * dual(g, [1, -2, 3]));
                            if g[0] * g[2] != 0 {
                                assert_eq!(
                                    m[0].abs() * g[2].abs() * (u * v).pow(2),
                                    m[2].abs() * g[0].abs()
                                );
                                ratios += 1;
                                if u == v {
                                    let wrong = action([[v, 0], [0, u]], g);
                                    assert_ne!(wrong[0] * g[2] * (u * v).pow(2), wrong[2] * g[0]);
                                    flips += 1;
                                }
                            }
                            pairs += 1;
                        }
                    }
                }
            }
        }
    }
    // The rank-one shift by k has conjugated size k/h^2 at height h.
    for h in 2i128..=32 {
        let mul = |a: [[i128; 2]; 2], b: [[i128; 2]; 2]| -> [[i128; 2]; 2] {
            std::array::from_fn(|i| std::array::from_fn(|j| a[i][0] * b[0][j] + a[i][1] * b[1][j]))
        };
        let count = (1..=2 * h * h)
            .filter(|&k| {
                let a = mul(
                    mul([[1, 0], [0, h * h]], [[1, k], [0, 1]]),
                    [[h * h, 0], [0, 1]],
                );
                let norm: i128 = a.iter().flatten().map(|x| x * x).sum();
                norm <= 3 * h.pow(4)
            })
            .count();
        assert_eq!(count, h.pow(2) as usize);
    }
    println!("pairings={pairs} ratios={ratios} missing-flip failures={flips}");
    println!("rank-one rotations={singular} indefinite rotations={split} cusp multiplicity at height 32 = 1024");
}
