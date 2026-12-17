// Fixed differences of the entire public Dickson root set, modulo sign.
// Built with the standalone field helpers and inverse tree of span.rs.
fn abs(x: F) -> F {
    x.min(P - x)
}
fn main() {
    let (x, _) = targets();
    let mut diffs = vec![];
    for (i, &u) in x.iter().enumerate() {
        for &v in &x[..i] {
            diffs.push(abs(sub(u, v)));
        }
    }
    diffs.sort_unstable();
    diffs.dedup();
    assert_ne!(diffs[0], 0);
    let mut total = 0;
    let mut collisions = 0;
    println!("shard,differences,products,duplicate_entries");
    for shard in 0..4 {
        let mut keys = Vec::with_capacity(80_000_000);
        for &v in &diffs {
            let mut u = 0;
            for _ in 1..1024 {
                u = add(u, v);
                let w = abs(u);
                if w >> 58 == shard {
                    keys.push(w);
                }
            }
            assert_eq!(u, mul(1023, v));
        }
        keys.sort_unstable();
        let dup = keys.windows(2).filter(|v| v[0] == v[1]).count();
        println!("{shard},{},{},{dup}", diffs.len(), keys.len());
        total += keys.len();
        collisions += dup;
    }
    assert_eq!(total, diffs.len() * 1023);
    println!("all,{},{total},{collisions}", diffs.len());
}
