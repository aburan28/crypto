// Prime-order certificate and two small translation matrices. No curve input.
const R: u128 = 2_305_843_010_027_268_529;
const P: u128 = 631;
const FACTORS: [u128; 4] = [2, 3, 7_640_183, 6_287_597_567];
fn power(mut a: u128, mut e: u128, m: u128) -> u128 {
    let mut v = 1;
    while e != 0 {
        if e % 2 == 1 {
            v = v * a % m;
        }
        a = a * a % m;
        e /= 2;
    }
    v
}
fn gcd(mut x: u128, mut y: u128) -> u128 {
    while y != 0 {
        (x, y) = (y, x % y);
    }
    x
}
fn certificate() {
    let mut rem = R - 1;
    for f in FACTORS {
        let mut j = 2;
        while j * j <= f {
            assert_ne!(f % j, 0);
            j += 1;
        }
        assert_eq!(rem % f, 0);
        while rem % f == 0 {
            rem /= f;
        }
    }
    assert_eq!(rem, 1);
    let primitive = (2..10000)
        .find(|&a| {
            power(a, R - 1, R) == 1
                && FACTORS
                    .iter()
                    .all(|&p| gcd(R - 1 + power(a, (R - 1) / p, R), R) == 1)
        })
        .unwrap();
    let mut d = R - 1;
    for f in FACTORS {
        while d % f == 0 && power(P, d / f, R) == 1 {
            d /= f;
        }
    }
    assert_eq!(power(P, d, R), 1);
    assert_eq!(power(primitive, R - 1, R), 1);
    for f in FACTORS {
        if d % f == 0 {
            assert_ne!(power(P, d / f, R), 1);
        }
    }
    let e = (R - 1) / d;
    println!("prime_certificate_base,{primitive}");
    println!("order_631,{d}");
    println!("orbit_count,{e}");
    println!("orbit_exception_num,{}", 7 * e);
    println!("arbitrary_fill_expect_down,{}", R * (P - 7) / (2 * P));
}
fn rank(mut a: Vec<Vec<u128>>) -> usize {
    let n = a.len();
    let mut k = 0;
    for c in 0..n {
        let Some(i) = (k..n).find(|&i| a[i][c] != 0) else {
            continue;
        };
        a.swap(i, k);
        let inv = power(a[k][c], P - 2, P);
        for i in k + 1..n {
            let t = a[i][c] * inv % P;
            for j in c..n {
                a[i][j] = (a[i][j] + P - t * a[k][j] % P) % P;
            }
        }
        k += 1;
    }
    k
}
fn control(n: usize) {
    let z = (2..P)
        .find(|&x| power(x, n as u128, P) == 1 && (1..n).all(|j| power(x, j as u128, P) != 1))
        .unwrap();
    let root: Vec<_> = (0..n).map(|i| power(z, i as u128, P)).collect();
    let labels = [1, n - 1, 2, n - 2];
    let mut checks = 0;
    let mut different = 0;
    for a in 0..P {
        let weights = [a, 2, 3, 4];
        let mut f = vec![0; n];
        f[0] = 1;
        for _ in 0..7 {
            let mut g = vec![0; n];
            for i in 0..n {
                for j in 0..4 {
                    let k = (i + labels[j]) % n;
                    g[k] = (g[k] + f[i] * weights[j]) % P;
                }
            }
            f = g;
        }
        for mixed in [false, true] {
            if mixed {
                for i in 0..4 {
                    let k = 7 * labels[i] % n;
                    f[k] = (f[k] + P - power(weights[i], 7, P)) % P;
                }
            }
            let spectrum: Vec<_> = (0..n)
                .map(|j| (0..n).map(|i| f[i] * root[i * j % n]).sum::<u128>() % P)
                .collect();
            let count = (0..n)
                .filter(|&j| spectrum[j] != spectrum[(j + 1) % n])
                .count();
            for arbitrary in [false, true] {
                let mut matrix = vec![vec![0; n]; n];
                let mut comm = matrix.clone();
                for i in 0..n {
                    for j in 0..n {
                        let delta = if i != j {
                            0
                        } else if arbitrary {
                            1 + i as u128
                        } else {
                            1
                        };
                        matrix[i][j] = (f[(n + i - j) % n] + delta) % P;
                        comm[i][j] = matrix[i][j] * (P + root[i] - root[j]) % P;
                    }
                }
                let k = rank(matrix);
                if !arbitrary {
                    assert_eq!(k, spectrum.iter().filter(|&&x| x != P - 1).count());
                }
                assert_eq!(rank(comm), count);
                assert!(2 * k >= count);
                checks += 1;
                if count != n {
                    different += 1;
                }
            }
        }
    }
    println!("order_{n}_checks,{checks}");
    println!("order_{n}_adjacent_tie_cases,{different}");
}
fn main() {
    println!("quantity,value");
    certificate();
    control(5);
    control(7);
}
