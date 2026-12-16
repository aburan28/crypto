// Arithmetic consistency only. No large allocation, no host probes.
fn main() {
    let ledger = include_str!("memory.csv").lines().last().unwrap();
    let a: Vec<u64> = ledger.split(',').map(|n| n.parse().unwrap()).collect();
    let mut samples = include_str!("residency.csv").lines().skip(1);
    assert_eq!(a[0], 1 << 27);
    for (i, name) in ["build", "merge", "online"].iter().enumerate() {
        let (label, data) = samples.next().unwrap().split_once(',').unwrap();
        assert_eq!(label, *name);
        let [bytes, pages, sum, rss, anon, swap, before, low]: [u64; 8] = data
            .split(',').map(|v| v.parse().unwrap()).collect::<Vec<_>>().try_into().unwrap();
        assert_eq!(bytes, a[7+i]);
        assert_eq!(bytes, pages * 4096);
        assert_eq!(2 * sum, pages * (pages + 1));
        assert!(rss >= anon && anon >= bytes && swap == 0);
        assert!(before >= bytes + (1<<30) && low >= (1<<30) && low <= before);
        for x in [rss, anon, before, low] {
            assert_eq!(x % 4096, 0);
        }
    }
    assert!(samples.next().is_none());
}
