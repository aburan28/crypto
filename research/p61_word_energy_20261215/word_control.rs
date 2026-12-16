// Exhaustive finite control. No external crates, random inputs or field arithmetic.
use std::collections::BTreeMap;

// Find an involution on the combined positions. A position is unmatched while
// its partner equals the length of the combined word.
fn match_positions(signed: &[i32], partner: &mut [usize]) -> bool {
    let len = signed.len();
    let Some(i) = partner.iter().position(|&j| j == len) else {
        return true;
    };
    for j in i + 1..len {
        if partner[j] == len && signed[j] == -signed[i] {
            partner[i] = j;
            partner[j] = i;
            if match_positions(signed, partner) {
                return true;
            }
            partner[j] = len;
            partner[i] = len;
        }
    }
    false
}

fn paired(left: &[i32], right: &[i32]) -> bool {
    let signed: Vec<_> = left
        .iter()
        .copied()
        .chain(right.iter().map(|x| -x))
        .collect();
    let mut partner = vec![signed.len(); signed.len()];
    if !match_positions(&signed, &mut partner) {
        return false;
    }
    for (i, &j) in partner.iter().enumerate() {
        assert_ne!(i, j);
        assert_eq!(partner[j], i);
        assert_eq!(signed[j], -signed[i]);
        assert_ne!(i < left.len(), j < left.len());
    }
    true
}

fn check(m: i32, n: u32) {
    let alphabet: Vec<_> = (1..=m).flat_map(|x| [x, -x]).collect();
    let base = alphabet.len();
    let mut words = Vec::new();
    let mut buckets = BTreeMap::<i32, u64>::new();
    for mut code in 0..base.pow(n) {
        let word: Vec<_> = (0..n)
            .map(|_| {
                let x = alphabet[code % base];
                code /= base;
                x
            })
            .collect();
        if word[0].abs() == word[1].abs() || word.iter().any(|&x| word.contains(&-x)) {
            continue;
        }
        let sum: i32 = word.iter().sum();
        *buckets.entry(sum).or_default() += 1;
        let mut sorted = word.clone();
        sorted.sort_unstable();
        words.push((word, sum, sorted));
    }

    let w = words.len() as u64;
    let s = buckets.len() as u64;
    let (mut d, mut p, mut r) = (0_u64, 0_u64, 0_u64);
    for (left, a, u) in &words {
        for (right, b, v) in &words {
            let matches = paired(left, right);
            assert_eq!(matches, u == v);
            if matches {
                assert_eq!(a, b);
                p += 1;
            } else if a == b {
                r += 1;
            }
            if a == b {
                d += 1;
            }
        }
    }

    let cap = (1..=u64::from(n)).product::<u64>() * w;
    assert_eq!(w, buckets.values().sum::<u64>());
    assert_eq!(d, buckets.values().map(|x| x * x).sum::<u64>());
    assert_eq!(d, p + r);
    assert!(w * w <= s * d);
    assert!(p <= cap);
    assert!(d <= cap + r);
    assert!(w * w <= s * (cap + r));
    if n == 7 {
        assert!(d <= 5040 * (base as u64).pow(7) + r);
    }
    println!("{m},{n},{w},{s},{d},{p},{r},{cap}");
}

fn main() {
    println!("m,n,words,buckets,ordered_collisions,paired,residual,factorial_times_words");
    for m in [2, 3] {
        for n in 2..=4 {
            check(m, n);
        }
    }
    check(2, 7);
}
