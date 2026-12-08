//! Expand two fixed S4 systems to deterministic domain widths.
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, fs};
const SOURCE_HASH: &str = "f524523846a82d694c4f9b743924353fc869b8fc48f9531eb4a198f4e13c48ff";
fn next(s: &mut u64) -> u64 {
    *s = s.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *s;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 2);
    let data = fs::read(&a[1]).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&data)), SOURCE_HASH);
    let text = std::str::from_utf8(&data).unwrap();
    let mut all_seeds = BTreeSet::new();
    for p in [4099u64, 4_294_967_291] {
        let matches: Vec<_> = text
            .lines()
            .filter(|line| {
                let f: Vec<_> = line.split('\t').collect();
                f.len() == 5
                    && f[2] == p.to_string()
                    && f[3].split(';').next().unwrap().split(',').count() == 11
            })
            .collect();
        assert_eq!(matches.len(), 1);
        let f: Vec<_> = matches[0].split('\t').collect();
        let base: Vec<_> = f[3].split(';').collect();
        assert_eq!(base.len(), 3);
        assert!(base.iter().all(|d| *d == base[0]));
        let roots: Vec<u64> = base[0].split(',').map(|s| s.parse().unwrap()).collect();
        assert_eq!(roots.len(), 11);
        assert_eq!(roots.iter().copied().collect::<BTreeSet<_>>().len(), 11);
        for width in [16usize, 32, 48, 58] {
            let key=format!("split-domain-axis-cache-v1|master=bf7491c208e63a5d|prime={p}|width={width}|stream=fixture");
            let digest = Sha256::digest(key.as_bytes());
            let seed = u64::from_be_bytes(digest[..8].try_into().unwrap());
            assert!(all_seeds.insert(seed));
            let mut state = seed;
            let mut domain = roots.clone();
            let mut seen: BTreeSet<_> = domain.iter().copied().collect();
            while domain.len() < width {
                let x = next(&mut state) % p;
                if seen.insert(x) {
                    domain.push(x);
                }
            }
            assert!(width.pow(3) <= 200_000);
            let domain = domain
                .iter()
                .map(u64::to_string)
                .collect::<Vec<_>>()
                .join(",");
            println!("{seed}\tcache\t{p}\t{domain};{domain};{domain}\t{}", f[4]);
        }
    }
}
