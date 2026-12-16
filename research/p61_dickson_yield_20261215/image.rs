// Fixed experiment only. Arithmetic and the two parallel traversal helpers
// come from the pinned #8385 and #8390 sources. The index stores no addresses.
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};
#[cfg(small)]
type Payload = std::sync::atomic::AtomicU64;
#[cfg(not(small))]
type Payload = AtomicU32;
const TINY: bool = cfg!(small);
const BITS: usize = if TINY { 3 } else { 29 };
const WIDTH: usize = 1 << BITS;
const WORKERS: usize = 4;
fn slot(x: u64) -> usize {
    (x as usize) & (WIDTH - 1)
}

struct Inventory {
    offsets: Vec<AtomicU32>,
    high: Vec<Payload>,
}
impl Inventory {
    fn new(a: &[Point]) -> Self {
        let mut offsets = Vec::new();
        offsets.resize_with(WIDTH + 1, AtomicU32::default);
        workers(|worker| {
            let n = visit(a, worker, |x| {
                assert!(x < P);
                offsets[slot(x) + 1].fetch_add(1, Relaxed);
            });
            (n, ())
        });
        // At bucket i, offsets[i+1] moves from start to end on pass two.
        let mut total = 0u32;
        for v in &mut offsets[1..] {
            let n = *v.get_mut();
            *v.get_mut() = total;
            total += n;
        }
        assert_eq!(total, if TINY { 35 } else { 2353329126 });
        let mut high = Vec::new();
        high.resize_with(total as usize, Payload::default);
        workers(|worker| {
            let n = visit(a, worker, |x| {
                let pos = offsets[slot(x) + 1].fetch_add(1, Relaxed);
                high[pos as usize].store((x >> BITS) as _, Relaxed);
            });
            (n, ())
        });
        assert_eq!(offsets[WIDTH].load(Relaxed), total);
        assert!(offsets
            .windows(2)
            .all(|w| w[0].load(Relaxed) <= w[1].load(Relaxed)));
        Self { offsets, high }
    }
    #[inline]
    fn count(&self, x: u64) -> u64 {
        let i = slot(x);
        let l = self.offsets[i].load(Relaxed) as usize;
        let r = self.offsets[i + 1].load(Relaxed) as usize;
        let tag = x >> BITS;
        let mut hits = 0;
        for v in &self.high[l..r] {
            hits += u64::from(v.load(Relaxed) as u64 == tag);
        }
        hits
    }
}
fn choose(n: usize, k: usize) -> u64 {
    (1..=k).fold(1, |v, i| v * ((n - k + i) as u64) / i as u64)
}
fn unrank(mut rank: u64, n: usize) -> [usize; 7] {
    assert!(rank < choose(n + 6, 7));
    let mut t = [0; 7];
    let mut id = 0;
    for (i, letter) in t.iter_mut().enumerate() {
        let k = 6 - i;
        loop {
            let size = choose(n - id + k - 1, k);
            if rank < size {
                break;
            }
            rank -= size;
            id += 1;
            assert!(id < n);
        }
        *letter = id;
    }
    assert_eq!(rank, 0);
    t
}
fn first_split(word: [usize; 7], b: usize) -> [usize; 3] {
    // Remove the four largest IDs with the majority sign. Keep every minority letter.
    let m = word.partition_point(|i| *i < b);
    if m < 4 {
        return word[..3].try_into().unwrap();
    }
    let mut it = word[..m - 4].iter().chain(&word[m..]);
    std::array::from_fn(|_| *it.next().unwrap())
}

#[derive(Debug, PartialEq, Eq)]
struct Observation {
    first: [usize; 3],
    before: u64,
    pairs: u64,
    ties: u64,
}
fn classify(rank: u64, a: &[Point], inv_a: &[Point], all: &Inventory) -> Observation {
    let b = a.len() / 2;
    let word = unrank(rank, 2 * b);
    let point = point_sum(a, &word);
    assert!(point.is_some());
    let first = first_split(word, b);
    let mut buf = vec![0; 2 * b];
    let mut obs = Observation {
        first,
        before: 0,
        pairs: 0,
        ties: 0,
    };
    for minus in [0, 3, 1, 2] {
        let bounds = |pos| if pos < 3 - minus { (0, b) } else { (b, 2 * b) };
        let (i0, i1) = bounds(0);
        let (j0, j1) = bounds(1);
        let (k0, k1) = bounds(2);
        for i in i0..i1 {
            let v = ec_add(point, Some(inv_a[i]));
            for j in j0.max(i)..j1 {
                let w = ec_add(v, Some(inv_a[j]));
                let lo = k0.max(j);
                let done = [i, j] == first[..2] && (lo..k1).contains(&first[2]);
                let hi = if done { first[2] + 1 } else { k1 };
                batch(w, &inv_a[lo..hi], &mut buf[lo..hi]);
                let end = hi - usize::from(done);
                for &x in &buf[lo..end] {
                    obs.pairs += all.count(x)
                }
                obs.before += (end - lo) as u64;
                if done {
                    obs.ties = all.count(buf[end]);
                    assert!(obs.ties > 0);
                    return obs;
                }
            }
        }
    }
    unreachable!()
}
fn main() {
    let mut a = alphabet();
    if TINY {
        a.truncate(4);
    }
    let inv: Vec<_> = a.iter().copied().map(neg).collect();
    a.extend(&inv);
    let inv_a: Vec<_> = a.iter().copied().map(neg).collect();
    let ranks: Vec<u64> = if TINY {
        (0..3432).collect()
    } else {
        include_str!("seeds.csv")
            .lines()
            .skip(1)
            .map(|r| r.rsplit_once(',').unwrap().1.parse().unwrap())
            .collect()
    };
    assert_eq!(ranks.len(), if TINY { 3432 } else { 128 });
    let index = Inventory::new(&a);
    let mut rows = std::thread::scope(|s| {
        let f = |worker: usize| {
            (worker..ranks.len())
                .step_by(WORKERS)
                .map(|id| {
                    let rank = ranks[id];
                    let result = classify(rank, &a, &inv_a, &index);
                    (id, rank, result)
                })
                .collect::<Vec<_>>()
        };
        let jobs: Vec<_> = (0..WORKERS).map(|i| s.spawn(move || f(i))).collect();
        jobs.into_iter()
            .flat_map(|j| j.join().unwrap())
            .collect::<Vec<_>>()
    });
    rows.sort_by_key(|r| r.0);
    println!("id,rank,i,j,k,before,pairs,ties");
    for (slot, (id, rank, o)) in rows.into_iter().enumerate() {
        assert_eq!(slot, id);
        let [i, j, k] = o.first;
        println!(
            "{id},{rank},{i},{j},{k},{},{},{}",
            o.before, o.pairs, o.ties
        );
    }
}
