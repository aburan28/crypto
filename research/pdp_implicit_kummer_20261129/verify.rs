//! Deterministic native toy parity check for implicit Kummer columns.
use std::collections::BTreeMap;

fn mul(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 * y as u128) % p as u128) as u64
}

fn pow(mut x: u64, mut e: u64, p: u64, products: &mut u64) -> u64 {
    let mut acc = 1;
    while e != 0 {
        if e & 1 != 0 {
            acc = mul(acc, x, p);
            *products += 1;
        }
        e >>= 1;
        if e != 0 {
            x = mul(x, x, p);
            *products += 1;
        }
    }
    acc
}

fn primitive_root(p: u64, t: u32) -> (u64, u64, u64) {
    let n = 1u64 << t;
    assert_eq!((p - 1) % n, 0);
    let mut products = 0;
    for h in 2..p {
        let z = pow(h, (p - 1) / n, p, &mut products);
        if pow(z, n / 2, p, &mut products) == p - 1 {
            assert_eq!(pow(z, n, p, &mut products), 1);
            return (z, h - 1, products);
        }
    }
    panic!("no primitive root in fixture");
}

fn decode(w: u64, zeta: u64, t: u32, p: u64) -> (Option<u64>, u64) {
    let n = 1u64 << t;
    let mut products = 0;
    if pow(w, n, p, &mut products) != 1 {
        return (None, products);
    }
    let mut residual = w;
    let mut inverse_power = pow(zeta, n - 1, p, &mut products);
    let mut j = 0;
    for k in 0..t {
        let bit_probe = pow(residual, n >> (k + 1), p, &mut products);
        if bit_probe == p - 1 {
            j |= 1 << k;
            residual = mul(residual, inverse_power, p);
            products += 1;
        } else {
            assert_eq!(bit_probe, 1);
        }
        inverse_power = mul(inverse_power, inverse_power, p);
        products += 1;
    }
    assert_eq!(residual, 1);
    assert_eq!(pow(zeta, j, p, &mut products), w);
    (Some(j), products)
}

fn is_prime(n: u64) -> bool {
    n >= 2 && (2..).take_while(|d| d * d <= n).all(|d| n % d != 0)
}

fn curve_rhs(x: u64, a: u64, b: u64, p: u64) -> u64 {
    (mul(mul(x, x, p), x, p) + mul(a, x, p) + b) % p
}

fn check(p: u64, a: u64, b: u64, t: u32, g: u64) -> String {
    assert!(is_prime(p));
    assert_ne!((4 * a * a * a + 27 * b * b) % p, 0);
    assert!(g > 0 && g < p);
    let n = 1u64 << t;
    let (zeta, trials, root_products) = primitive_root(p, t);
    let mut products = 0;
    let g_inv = pow(g, p - 2, p, &mut products);
    assert_eq!(mul(g, g_inv, p), 1);

    // Independent explicit base: sorted coset, then only curve abscissas.
    let mut explicit = Vec::new();
    let mut x = g;
    for j in 0..n {
        explicit.push((x, j));
        x = mul(x, zeta, p);
    }
    assert_eq!(x, g);
    explicit.sort_unstable_by_key(|row| row.0);
    assert!(explicit.windows(2).all(|pair| pair[0].0 != pair[1].0));
    let explicit_by_x: BTreeMap<_, _> = explicit.iter().copied().collect();

    // Brute square table is an exhaustive control oracle, not the proposed decoder.
    let mut roots = vec![None; p as usize];
    for y in 0..p {
        let square = mul(y, y, p) as usize;
        let small = y.min(if y == 0 { 0 } else { p - y });
        roots[square] = Some(small);
    }
    let (mut columns, mut offcurve, mut signs) = (0, 0, 0);
    let mut max_decode_products = 0;
    for x in 0..p {
        let w = mul(x, g_inv, p);
        let (label, used) = decode(w, zeta, t, p);
        max_decode_products = max_decode_products.max(used + 1);
        let explicit_label = explicit_by_x.get(&x).copied();
        assert_eq!(label, explicit_label, "wrong exponent at p={p}, x={x}");
        if let Some(j) = label {
            let rhs = curve_rhs(x, a, b, p);
            if let Some(y) = roots[rhs as usize] {
                assert_eq!(mul(y, y, p), rhs);
                let sign_count = if y == 0 { 1 } else { 2 };
                for sign in 0..sign_count {
                    let signed_y = if sign == 0 { y } else { p - y };
                    let recovered_sign = u64::from(signed_y != y);
                    assert_eq!(recovered_sign, sign);
                    assert_eq!(mul(signed_y, signed_y, p), rhs);
                    assert_eq!(explicit_by_x[&x], j);
                    signs += 1;
                }
                columns += 1;
            } else {
                offcurve += 1;
            }
        }
    }
    assert_eq!(columns + offcurve, n);
    format!(
        "{{\"p\":{p},\"a\":{a},\"b\":{b},\"t\":{t},\"g\":{g},\"n\":{n},\"zeta\":{zeta},\"generator_trials_deterministic\":{trials},\"generator_products\":{root_products},\"g_inverse_products\":{products},\"columns\":{columns},\"signed_points\":{signs},\"offcurve_roots\":{offcurve},\"nonmembers\":{},\"max_decode_products\":{max_decode_products},\"random_streams\":0}}",
        p - n
    )
}

fn main() {
    let cells = [
        (769, 2, 5, 3, 1),
        (769, 2, 5, 5, 2),
        (12289, 2, 28, 4, 1),
        (12289, 2, 28, 7, 2),
    ];
    println!("[");
    for (i, (p, a, b, t, g)) in cells.into_iter().enumerate() {
        let record = check(p, a, b, t, g);
        println!("{}{}", record, if i + 1 == cells.len() { "" } else { "," });
    }
    println!("]");
}
