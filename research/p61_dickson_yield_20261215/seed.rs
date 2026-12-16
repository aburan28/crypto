// Split the single public master into fixed independent blocks, with no PRNG.
fn main() {
    let hex = include_str!("master.hex").trim();
    assert_eq!(hex.len(), 4096);
    assert!(hex
        .bytes()
        .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase()));
    let n = (1..=7u128).fold(1u128, |v, k| v * (971 + k) / k);
    assert!(n < u64::MAX as u128);
    let cutoff = u128::MAX - ((u128::MAX % n + 1) % n);
    let mut seen = std::collections::HashSet::new();
    println!("stream,seed,rank");
    for i in 0..128 {
        let word = &hex[32 * i..32 * i + 32];
        let x = u128::from_str_radix(word, 16).unwrap();
        assert!(x <= cutoff && seen.insert(x), "abort panel at index {}", i);
        let rank = x % n;
        println!("yield/v1/P61/panel/{i},{word},{rank}");
        eprintln!("{rank}ULL,");
    }
}
