// Offset arithmetic only. The large layout is priced, never allocated.
use std::mem::size_of;

const N: usize = 256;
const LIMIT: u32 = 1 << 16;
const SHORT: u32 = u32::MAX;

#[repr(C)]
struct Block<const W: usize> {
    base: u32,
    page: u32,
    ends: [u16; W],
}

#[derive(Default)]
struct Checks {
    arrays: u64,
    bins: u64,
    empty: u64,
    wide: u64,
}

impl Checks {
    fn verify<const W: usize>(&mut self, counts: &[u32], threshold: u32) {
        assert_eq!(counts.len() % W, 0);
        assert!((1..=LIMIT).contains(&threshold));
        let k = counts.iter().map(|&n| u64::from(n)).sum::<u64>();
        assert!(k <= u64::from(u32::MAX));
        let mut blocks = Vec::new();
        let mut pages = Vec::new();
        let mut base = 0u32;
        for group in counts.chunks_exact(W) {
            let mut subtotal = 0;
            let ends: [u32; W] = std::array::from_fn(|j| {
                subtotal += group[j];
                subtotal
            });
            let mut block = Block {
                base,
                page: SHORT,
                ends: [0; W],
            };
            if subtotal >= threshold {
                block.page = u32::try_from(pages.len()).unwrap();
                pages.push(ends);
            } else {
                block.ends = ends.map(|x| u16::try_from(x).unwrap());
            }
            blocks.push(block);
            base += subtotal;
        }
        assert_eq!(u64::from(base), k);
        assert!(pages.len() as u64 <= k / u64::from(threshold));
        self.arrays += 1;
        self.wide += pages.len() as u64;

        // The fixture supplies second-pass multiplicities. Subtract all
        // occurrences in one step, including for a single bin of size 2^32-1.
        // Compare against absolute positions computed independently backwards.
        let mut end = k;
        for (i, &n) in counts.iter().enumerate().rev() {
            let block = &mut blocks[i / W];
            let j = i % W;
            let (old, new) = if block.page == SHORT {
                let old = block.ends[j];
                block.ends[j] -= u16::try_from(n).unwrap();
                (u32::from(old), u32::from(block.ends[j]))
            } else {
                let slot = &mut pages[block.page as usize][j];
                let old = *slot;
                *slot -= n;
                (old, *slot)
            };
            assert_eq!(u64::from(block.base + old), end);
            end -= u64::from(n);
            assert_eq!(u64::from(block.base + new), end);
            self.bins += 1;
            self.empty += u64::from(n == 0);
        }
        assert_eq!(end, 0);
    }
}

fn controls() -> (Checks, Checks) {
    // Two three-bin groups. All six entries independently range from 0 to 5.
    let mut small = Checks::default();
    for mut code in 0..6u32.pow(6) {
        let counts: [u32; 6] = std::array::from_fn(|_| {
            let n = code % 6;
            code /= 6;
            n
        });
        small.verify::<3>(&counts, 4);
    }
    let mut full = Checks::default();
    for n in [0, 1, 65534, 65535, 65536, 65537, u32::MAX - 1, u32::MAX] {
        for at in [0, N - 1, N, 2 * N - 1] {
            let mut counts = [0; 2 * N];
            counts[at] = n;
            full.verify::<N>(&counts, LIMIT);
        }
    }
    // Totals 65535, 65536, 0, 65537, 1. No single bin needs a wide page.
    let mut counts = [0; 5 * N];
    for (i, n) in [(0, 65535), (1, 65536), (3, 65537)] {
        counts[i * N] = n / 2;
        counts[(i + 1) * N - 1] = n - n / 2;
    }
    counts[5 * N - 1] = 1;
    full.verify::<N>(&counts, LIMIT);
    assert_eq!((small.arrays, full.arrays, full.wide), (46656, 33, 18));
    (small, full)
}

fn main() {
    let (small, full) = controls();
    let bins = 1u64 << 29;
    let groups = bins / N as u64;
    let k = 3_935_048_030u64;
    let cap = 16u64 << 30;
    let pages = k / u64::from(LIMIT);
    assert!(pages < groups && k <= u64::from(u32::MAX));
    assert_eq!(size_of::<Block<N>>(), 520);
    assert_eq!(size_of::<[u32; N]>(), 1024);
    let fixed = groups * size_of::<Block<N>>() as u64;
    let extra = pages * size_of::<[u32; N]>() as u64;
    let directory = fixed + extra;
    // Count storage is released before allocating the suffix array.
    let counts = 4 * bins;
    let suffix = 4 * k;
    let build = counts + directory;
    let loaded = suffix + directory;
    let peak = build.max(loaded);
    let flat = 4 * (bins + 1) + suffix;
    assert!(peak <= cap && flat > cap);
    println!("bins,groups,k,max_pages,fixed_bytes,extra_bytes,directory_bytes,count_bytes,suffix_bytes,build_bytes,loaded_bytes,peak_bytes,flat_bytes,cap_bytes,margin_bytes,small_arrays,full_arrays,bin_checks,empty_bins,wide_groups");
    println!("{bins},{groups},{k},{pages},{fixed},{extra},{directory},{counts},{suffix},{build},{loaded},{peak},{flat},{cap},{},{},{},{},{},{}",
        cap-peak,small.arrays,full.arrays,small.bins+full.bins,small.empty+full.empty,small.wide+full.wide);
}
