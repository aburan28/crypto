// Integer version of the stopped-product conversion on the tiny control.
// With L²=4*36*(41/16)/16=369/16, an integer cost with survival s must
// satisfy s_m + sum_{j<m} ((2j+1)*16/369) s_j >= 1.
const M: usize = 12;
const DEN: u128 = 369;
const UNIT: u128 = DEN.pow(M as u32);
fn coeff(j: usize) -> u128 {
    16 * (2 * j + 1) as u128
}
fn multiply(x: u128, j: usize) -> u128 {
    assert!(x % DEN == 0);
    x / DEN * coeff(j)
}
fn main() {
    let mut s = [0; M + 1];
    let mut w = [0; M + 1];
    let (mut spent, mut later) = (0, 0);
    // Exact common denominator. Include all constraints until the next
    // unit hazard would exceed one. The omitted coefficients are zero.
    assert!(coeff(M - 1) < DEN && coeff(M) > DEN);
    for j in 0..=M {
        s[j] = UNIT - spent;
        if j < M {
            spent += multiply(s[j], j);
        }
        let k = M - j;
        w[k] = UNIT - multiply(later, k);
        later += w[k];
    }
    assert_eq!(later, s.iter().sum::<u128>());
    println!("index,weight,survival,denominator");
    for i in 0..=M {
        let a: u128 = (0..i).map(|j| multiply(s[j], j)).sum();
        let b = multiply(w[i + 1..].iter().sum(), i);
        assert_eq!(s[i] + a, UNIT);
        assert_eq!(w[i] + b, UNIT);
        println!("{i},{},{},{UNIT}", w[i], s[i]);
    }
    assert!(s.windows(2).all(|z| z[0] >= z[1]));
    assert!(s[M] > 0 && coeff(M) * s[M] > DEN * s[M]);
    // A two-point counterexample to inferring the mean from a single
    // unclipped second moment. Cost 100 with mass 1/100 and 1 otherwise.
    assert!(100 * 100 + 99 > 100 * 24 && 100 + 99 < 100 * 2);
    assert!(later > 4 * UNIT && later < 5 * UNIT);
}
