// Independent reductions of the rational counts before flooring or capping.
// Ordinary column series are powered by squaring. The row polynomial acts
// on the column moments by a transposed convolution, so A^k is never stored.
const AXES: usize = 486;
const LAST: usize = AXES + 1;
const DEG: usize = 7 * LAST;
const MOD1: u64 = 1_000_000_007;
const MOD2: u64 = 1_000_000_009;

fn power<const P: u64>(mut x: u64, mut n: u64) -> u64 {
    let mut y = 1;
    while n != 0 {
        if n & 1 != 0 {
            y = y * x % P;
        }
        x = x * x % P;
        n >>= 1;
    }
    y
}

fn inverse<const P: u64>(x: u64) -> u64 {
    let a = power::<P>(x, P - 2);
    assert_eq!(x * a % P, 1);
    a
}

// For a fixed ordered set of axes, enumerate positive magnitudes with
// total at most seven. Both signs are available on each occupied axis.
fn rows() -> [u64; 8] {
    fn extend(counts: &mut [u64; 8], used: usize, norm: usize) {
        if norm % 2 == 1 && !(used == 1 && norm == 7) {
            counts[used] += 1 << used;
        }
        for size in 1..=7 - norm {
            extend(counts, used + 1, norm + size);
        }
    }
    let mut counts = [0; 8];
    extend(&mut counts, 0, 0);
    assert_eq!(counts[1], 6);
    assert_eq!(counts[7], 128);
    counts
}

// Evaluate the concentration fractions by counting sign choices on the
// extremal patterns. Even lengths use all ones. Odd lengths use one two.
// This reconstructs the constants, without proving their extremality.
fn concentration<const P: u64>(d: usize) -> u64 {
    assert!((3..=8).contains(&d));
    let choices = 1u64 << d;
    let mut zero = 0;
    for signs in 0..choices {
        let mut sum = 0;
        for bit in 0..d {
            let weight = if bit == 0 && d % 2 == 1 { 2 } else { 1 };
            sum += if signs >> bit & 1 == 1 {
                weight
            } else {
                -weight
            };
        }
        if sum == 0 {
            zero += 1;
        }
    }
    if d == 7 {
        assert_eq!(zero * 64, 15 * choices);
    }
    zero * inverse::<P>(choices) % P
}

// z=1/b. For z<=1/2 use the smallest grid value f/64 with
// (2 f/64)^7 >= 2z. The unrestricted support count has weight one.
fn pair_numerator(b: u64) -> u64 {
    if b == 1 {
        return 64;
    }
    (0..=64u64)
        .find(|&f| (2 * f).pow(7) * b >= 2 * 64u64.pow(7))
        .unwrap()
}

fn column_weights<const P: u64>(b: u64) -> [u64; 9] {
    let mut w = [0; 9];
    w[0] = 1;
    w[2] = pair_numerator(b) * inverse::<P>(64) % P;
    let z = inverse::<P>(b);
    for (d, v) in w.iter_mut().enumerate().skip(3) {
        let q = concentration::<P>(d);
        *v = (1 + (b - 1) * q) % P * z % P;
    }
    w
}

fn product<const P: u64>(a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = (a.len() + b.len() - 1).min(DEG + 1);
    // At most DEG+1 products below P^2 enter each u128 accumulator.
    let mut out = vec![0u128; n];
    for (i, &x) in a.iter().enumerate() {
        if x != 0 {
            for (v, &y) in out[i..].iter_mut().zip(b) {
                *v += u128::from(x * y);
            }
        }
    }
    out.into_iter()
        .map(|x| (x % u128::from(P)) as u64)
        .collect()
}

fn column_power<const P: u64>(mut base: Vec<u64>) -> Vec<u64> {
    let mut result = vec![1];
    let mut n = AXES;
    while n != 0 {
        if n & 1 != 0 {
            result = product::<P>(&result, &base);
        }
        n >>= 1;
        if n != 0 {
            base = product::<P>(&base, &base);
        }
    }
    result
}

fn residues<const P: u64>(b: u64) -> Vec<u64> {
    let mut factorial = vec![1; DEG + 1];
    for d in 1..=DEG {
        factorial[d] = factorial[d - 1] * d as u64 % P;
    }
    let mut inv = vec![1; DEG + 1];
    inv[DEG] = inverse::<P>(factorial[DEG]);
    for d in (1..=DEG).rev() {
        inv[d - 1] = inv[d] * d as u64 % P;
    }
    assert_eq!(inv[0], 1);
    let w = column_weights::<P>(b);
    let base = (0..=DEG).map(|d| w[d.min(8)] * inv[d] % P).collect();
    let mut moment = column_power::<P>(base);
    for (v, fact) in moment.iter_mut().zip(factorial) {
        *v = *v * fact % P;
    }
    assert_eq!(moment[0], 1);
    assert_eq!(moment[1], 0);
    assert_eq!(moment[2], AXES as u64 * w[2] % P);

    let mut row = rows();
    for (v, scale) in row.iter_mut().zip(inv) {
        *v = *v * scale % P;
    }
    // After k transposed convolutions entry i holds
    // sum_j [x^j] A^k * (i+j)! [y^(i+j)] B^486.
    // Ascending i is safe because every shift is strictly positive.
    let mut out = vec![0; LAST + 1];
    for k in 1..=LAST {
        for i in 0..=DEG - 7 * k {
            let mut sum = 0;
            for j in 1..=7 {
                sum += row[j] * moment[i + j];
            }
            // Seven products below (10^9+9)^2 fit in u64.
            moment[i] = sum % P;
        }
        out[k] = moment[0] * power::<P>(b, (k - 1) as u64) % P;
    }
    out
}

fn main() {
    assert_eq!([1, 2, 4, 8].map(pair_numerator), [64, 32, 29, 27]);
    println!("method,k,p1,p2");
    for (name, b) in [("support", 1), ("half", 2), ("quarter", 4), ("eighth", 8)] {
        let a = residues::<MOD1>(b);
        let c = residues::<MOD2>(b);
        for k in 2..=LAST {
            println!("{name},{k},{},{}", a[k], c[k]);
        }
    }
}
