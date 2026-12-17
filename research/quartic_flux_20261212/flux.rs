type Z = i128;
type Form = [Z; 64];
fn sign(i: usize, j: usize) -> Z {
    let n: u32 = (0..6)
        .filter(|k| i & (1 << k) != 0)
        .map(|k| (j & ((1 << k) - 1)).count_ones())
        .sum();
    if n % 2 == 0 {
        1
    } else {
        -1
    }
}
fn add(x: Form, y: Form, t: Z) -> Form {
    std::array::from_fn(|i| x[i] + t * y[i])
}
fn dot(x: &Form, y: &Form) -> Z {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}
fn e(i: usize) -> Form {
    let mut v = [0; 64];
    v[1 << i] = 1;
    v
}
fn wedge(x: &Form, y: &Form) -> Form {
    let mut z = [0; 64];
    for (i, &a) in x.iter().enumerate() {
        if a == 0 {
            continue;
        }
        for (j, &b) in y.iter().enumerate() {
            if b != 0 && i & j == 0 {
                z[i | j] += sign(i, j) * a * b;
            }
        }
    }
    z
}
fn interior(g: &Form, v: &Form) -> Form {
    let mut z = [0; 64];
    for i in 0..6 {
        let k = 1 << i;
        for (j, &a) in v.iter().enumerate() {
            if j & k != 0 {
                z[j ^ k] += sign(k, j ^ k) * g[k] * a;
            }
        }
    }
    z
}
fn det(a: &[Vec<Z>]) -> Z {
    let mut partial = vec![0; 1 << a.len()];
    partial[0] = 1;
    for mask in 0usize..partial.len() - 1 {
        let row = mask.count_ones() as usize;
        for j in 0..a.len() {
            let k = 1 << j;
            if mask & k == 0 {
                let s = if (mask >> (j + 1)).count_ones() % 2 == 0 {
                    1
                } else {
                    -1
                };
                partial[mask | k] += s * partial[mask] * a[row][j];
            }
        }
    }
    *partial.last().unwrap()
}
fn main() {
    let pair = |i, j| wedge(&e(i), &e(j));
    let w = add(add(pair(0, 1), pair(2, 3), 1), pair(4, 5), 1);
    let mut prim = vec![
        add(pair(0, 1), pair(4, 5), -1),
        add(pair(2, 3), pair(4, 5), -1),
    ];
    let mut anti = vec![];
    for i in [0, 2] {
        for j in (i + 2..6).step_by(2) {
            for (b, t) in [(&mut prim, 1), (&mut anti, -1)] {
                b.push(add(pair(i, j), pair(i + 1, j + 1), t));
                b.push(add(pair(i, j + 1), pair(i + 1, j), -t));
            }
        }
    }
    let mut cases = 0;
    for a in 0..=4 {
        for b in 0..=a {
            for c in 0..=4 {
                for d in 0..=c {
                    let g = add(add([0; 64], e(0), a), e(2), b);
                    // All flux values use four times the angular covector.
                    let h = add(add([0; 64], e(1), c), e(3), d);
                    let z = a * c + b * d;
                    let v2 = (a * a + b * b) * (c * c + d * d);
                    let flux =
                        |x: &Form, y: &Form| dot(&interior(&g, &wedge(&w, x)), &wedge(&h, y));
                    assert_eq!(flux(&w, &w), 4 * z);
                    let energy = wedge(&w, &w);
                    assert_eq!(dot(&energy, &energy), 12);
                    if z > 0 {
                        assert_ne!(dot(&energy, &energy), dot(&w, &w));
                    }
                    for basis in [&prim, &anti] {
                        let matrix = |l: Z, scale: Z| {
                            basis
                                .iter()
                                .map(|x| {
                                    basis
                                        .iter()
                                        .map(|y| {
                                            let norm = dot(&wedge(&w, x), &wedge(&w, y));
                                            assert_eq!(norm, dot(x, y));
                                            2 * l * norm - scale * (flux(x, y) + flux(y, x))
                                        })
                                        .collect::<Vec<_>>()
                                })
                                .collect::<Vec<_>>()
                        };
                        let gram = det(&matrix(1, 0));
                        assert!(gram > 0);
                        for l in -4..=4 {
                            let cubic = l * (4 * l * l - 4 * z * l + z * z - v2);
                            let lhs = 16 * det(&matrix(l, 1));
                            if basis.len() == 8 {
                                assert_eq!(
                                    3 * lhs,
                                    gram * cubic.pow(2) * (3 * l * l - 2 * z * l - v2)
                                );
                            } else {
                                assert_eq!(lhs, gram * cubic.pow(2));
                            }
                        }
                        if (a, b, c, d) == (2, 1, 4, 4) && basis.len() == 8 {
                            assert!(det(&matrix(z, 1)) < 0);
                            println!("limiting primitive factor after rescaling: 3x^2 - 6x - 10");
                        }
                    }
                    cases += 1;
                }
            }
        }
    }
    println!(
        "{cases} flux pairs, {} determinant comparisons, trace normalization 12",
        cases * 18
    );
}
