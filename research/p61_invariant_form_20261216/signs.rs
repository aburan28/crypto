// Independent finite check of the classification's combinatorial side.
// Each byte is a label. No curve arithmetic or event search is used.
use std::collections::BTreeMap;

fn choose(n: usize, k: usize) -> usize {
    (1..=k).fold(1, |a, j| a * (n + 1 - j) / j)
}

fn count(labels: &[u8; 14], reference: u16) -> (usize, usize) {
    let mut codes = [0_u8; 4096];
    let mut completions = [0_u8; 8192];
    let mut balanced = 0;
    for pattern in 0..1_u16 << 14 {
        let mut totals = [0_i8; 26];
        for (i, &label) in labels.iter().enumerate() {
            totals[(label - b'A') as usize] += if pattern >> i & 1 == 1 { 1 } else { -1 };
        }
        if totals.iter().all(|&n| n == 0) {
            balanced += 1;
            completions[(pattern & 8191) as usize] += 1;
            // Compare with a fixed reference and normalize by the first bit.
            // This binary ordering is one choice of bijection to the 4096 slots.
            let matches = !(pattern ^ reference) & 8191;
            let high = if matches & 1 == 1 { !matches } else { matches };
            let code = ((high >> 1) & 4095) as usize;
            codes[code] += 1;
        }
    }
    assert!(completions.iter().all(|&n| n <= 1));
    assert!(codes.iter().all(|&n| n == 0 || n == 2));
    let classes = codes.iter().filter(|&&n| n == 2).count();
    assert_eq!(classes * 2, balanced);
    (balanced, classes)
}

fn main() {
    println!("labels,multiplicities,sign_vectors,balanced,classes,reference_checks");
    for labels in [
        b"AAAAAAAAAAAAAA",
        b"AAAAAAAABBBBBB",
        b"AAAAAABBBBCCCC",
        b"AABBCCDDEEFFGG",
        b"AAAAAAABBBBBBB",
        b"ABCDEFGHIJKLMN",
    ] {
        let mut freq = BTreeMap::new();
        for label in labels {
            *freq.entry(label).or_insert(0_usize) += 1;
        }
        let prediction: usize = freq
            .values()
            .map(|&n| if n % 2 == 0 { choose(n, n / 2) } else { 0 })
            .product();
        let refs = [0, 1, 0x1555, 0x12cb, 0x2000, 0x3fff];
        for reference in refs {
            assert_eq!(count(labels, reference), (prediction, prediction / 2));
        }
        let signature = freq
            .values()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join("+");
        println!(
            "{},{signature},16384,{prediction},{},{}",
            std::str::from_utf8(labels).unwrap(),
            prediction / 2,
            refs.len()
        );
    }
}
