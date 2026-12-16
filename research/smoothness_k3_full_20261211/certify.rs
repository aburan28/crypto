//! Verify FLINT's matrix rows against the frozen traces and recover the
//! characteristic polynomial. All reductions below use the modulus p^6.
use std::io::{self, Read};

const P: i128 = 1021;
const MOD: i128 = P.pow(6);
const EXPECTED: [[i128; 6]; 6] = include!("traces.json");

fn divide(value: i128, by: i128) -> i128 {
    // Small divisors coprime to p. Pick the unique divisible representative.
    let residue = value.rem_euclid(MOD);
    let k = (0..by).find(|i| (residue + i * MOD) % by == 0).unwrap();
    (residue + k * MOD) / by
}

fn direct_sum() -> i128 {
    let mut symbol = [-1i128; P as usize];
    symbol[0] = 0;
    for x in 1..P {
        symbol[(x * x % P) as usize] = 1;
    }
    let mut total = 0;
    for t in 0..=P {
        let eval = |coeffs: &[i128]| {
            if t == P {
                *coeffs.last().unwrap()
            } else {
                coeffs
                    .iter()
                    .rev()
                    .fold(0, |acc, c| (acc * t + c).rem_euclid(P))
            }
        };
        let a = eval(&[280, -256, -63, 147, -387]);
        let b = eval(&[-70, 46, 141, -31, 29, 418, -501]);
        let d = eval(&[-319 * 96 * 24, 319 * 120, -319]);
        for x in 0..P {
            total += symbol[(d * (x * x * x + a * x + b)).rem_euclid(P) as usize];
        }
    }
    total
}

fn main() {
    let mut input = String::new();
    io::stdin().read_to_string(&mut input).unwrap();
    let rows: Vec<i128> = input
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(rows, EXPECTED.concat(), "FLINT traces changed");

    // Forward differences expand u*(u^2-1)^m from the sums of odd powers.
    let mut sums = [0; 6];
    for n in 0..6 {
        let mut column = EXPECTED.map(|row| row[n]);
        for (m, c) in [1, -2, 6, -20, 70, -252].into_iter().enumerate() {
            sums[n] = (sums[n] + divide(c * column[0], 4i128.pow(m as u32))) % MOD;
            for i in 0..5 - m {
                column[i] = column[i + 1] - column[i];
            }
        }
    }
    assert_eq!(sums[0], direct_sum());
    println!("Character sums modulo p^6: {sums:?}");
    let mut coeff = [1; 7];
    for n in 1..=6 {
        let convolution = (1..=n)
            .map(|i| coeff[n - i] * sums[i - 1] % MOD)
            .sum::<i128>();
        coeff[n] = divide(-convolution, n as i128);
    }
    let mut plus = coeff[6];
    for (i, c) in coeff[..6].iter_mut().enumerate() {
        plus = (plus + 2 * (*c) * P.pow(6 - i as u32)) % MOD;
        if *c > MOD / 2 {
            *c -= MOD;
        }
        let bound = [1, 12, 66, 220, 495, 792][i] * P.pow(i as u32);
        assert!(c.abs() <= bound && bound < MOD - c.abs());
    }
    assert_ne!(plus, 0);
    assert_eq!(coeff[6], 0);
    println!("Positive sign obstruction: {plus}");
    println!("Centered coefficients through degree six: {coeff:?}");

    // Check p*P(z/p)=(1-z)^3 (1+z) R(z). Negative reciprocity determines
    // the remaining six coefficients. R(1) is nonzero.
    let r = [1021, 1813, 2118, 2723, 3370, 2723, 2118, 1813, 1021];
    let mut expanded = [0i128; 13];
    for (i, a) in r.iter().enumerate() {
        for (j, b) in [1, -2, 0, 2, -1].iter().enumerate() {
            expanded[i + j] += a * b;
        }
    }
    for i in 0..=6 {
        assert_eq!(expanded[i] * P.pow(i as u32), P * coeff[i]);
        assert_eq!(expanded[i], -expanded[12 - i]);
    }
    let product = 2 * r.iter().sum::<i128>();
    assert_eq!(product, 37440);
    let scaled = product / 32;
    let candidates: Vec<_> = (1..=scaled.isqrt())
        .filter(|m| scaled % (m * m) == 0)
        .collect();
    assert_eq!(candidates, [1, 3]);
    let excluded = scaled / 9;
    for x in 0..3i128 {
        for y in 0..3i128 {
            assert_ne!(
                (-4 * x * x + 2 * x * y - 4 * y * y).rem_euclid(3),
                excluded % 3
            );
        }
    }
    assert_eq!(product, 960 * 39);
    println!("Artin-Tate product {product}, determinant {product}, projection bound 39");
}
