// A field-independent support bound. Exhaust all subspaces through
// dimension three of F_3^6. This tests only the homogeneous monomial lemma,
// which does not require the characteristic bound for signed triples.
const B: usize = 6;
fn binom(n: usize, w: usize) -> usize {
    if w > n {
        return 0;
    }
    (1..=w).fold(1, |a, i| a * (n + 1 - i) / i)
}
fn main() {
    println!("dimension,spaces,weight,total_supports,peak,monomials");
    for t in 1..=3 {
        let mut total = [0; B + 1];
        let mut peak = [0; B + 1];
        let mut spaces = 0;
        for mask in (0usize..1 << B).filter(|m| m.count_ones() as usize == t) {
            let mut base = [[0; B]; 3];
            let mut slots = Vec::new();
            for (i, j) in (0..B).filter(|&j| mask >> j & 1 != 0).enumerate() {
                base[i][j] = 1;
                for k in j + 1..B {
                    if mask >> k & 1 == 0 {
                        slots.push((i, k));
                    }
                }
            }
            for mut n in 0..3usize.pow(slots.len() as u32) {
                spaces += 1;
                for &(i, k) in &slots {
                    base[i][k] = n % 3;
                    n /= 3;
                }
                let mut seen = [false; 1 << B];
                for mut x in 0..3usize.pow(t as u32) {
                    let mut v = [0; B];
                    for row in &base[..t] {
                        for (y, z) in v.iter_mut().zip(row) {
                            *y += x % 3 * z;
                        }
                        x /= 3;
                    }
                    let supp = v.iter().fold(0, |s, a| 2 * s + usize::from(a % 3 != 0));
                    seen[supp] = true;
                }
                let mut counts = [0; B + 1];
                for (s, &yes) in seen.iter().enumerate() {
                    counts[s.count_ones() as usize] += usize::from(yes);
                }
                for w in 0..=B {
                    assert!(counts[w] <= binom(t + w - 1, w));
                    peak[w] = peak[w].max(counts[w]);
                    total[w] += counts[w];
                }
            }
        }
        let numerator = (0..t)
            .map(|i| 3usize.pow((B - i) as u32) - 1)
            .product::<usize>();
        let denominator = (1..=t).map(|i| 3usize.pow(i as u32) - 1).product::<usize>();
        assert_eq!(spaces * denominator, numerator);
        for w in 0..=B {
            println!(
                "{t},{spaces},{w},{},{},{}",
                total[w],
                peak[w],
                binom(t + w - 1, w)
            );
        }
    }
}
