// Fixed allocation model. Only the small controls allocate a sorting pool.
const M: u64 = 2_974_096_502;
const BUCKETS: u64 = 1 << 29;
const PAGE: u64 = 4096;
const RESERVE: u64 = 64 << 20;
const LIMIT: u64 = 27 << 29;

fn pages(bytes: u64) -> u64 {
    bytes.div_ceil(PAGE) * PAGE
}

// One bit per record and one zero per bucket. One directory word per
// nonempty block of at most 512 logical bits. Separate page rounding.
fn auxiliary(bits: u64) -> (u64, u64) {
    (pages(bits.div_ceil(8)), pages(8 * bits.div_ceil(512)))
}

fn peak_words(runs: &[u64]) -> u64 {
    let (mut used, mut peak) = (0, 0);
    for &n in runs {
        peak = peak.max(used + n);
        used += n.div_ceil(2);
    }
    peak
}

// If U words suffice and S_i counts records through run i, then
// S_i <= U + S_(i-1)/2. Iterate from S_0=0 and round only at the end.
fn lower_words(total: u64, k: usize) -> u64 {
    (total << (k - 1)).div_ceil((1 << k) - 1)
}

fn schedule(k: usize, controls: (u64, u64)) {
    let l = 2 * M.div_ceil(2 * ((1 << k) - 1));
    let mut runs: Vec<_> = (1..k).rev().map(|i| l << i).collect();
    runs.push(M - runs.iter().sum::<u64>());
    assert!(runs.iter().all(|&n| n % 2 == 0 && n > 0));
    assert!(runs[k - 1] <= l);

    let lower = lower_words(M, k);
    let words = peak_words(&runs);
    assert_eq!(words, l << (k - 1));
    let pool = pages(8 * words);
    assert!(words >= lower);
    assert_eq!(pool, pages(8 * lower));
    let (mut unary, mut directory) = (0, 0);
    for &n in &runs {
        let (u, d) = auxiliary(n + BUCKETS);
        unary += u;
        directory += d;
    }
    let total = pool + unary + directory + RESERVE;
    if k == 2 {
        assert!(8 * lower > LIMIT);
    } else {
        assert!(total <= LIMIT);
    }
    let margin = total.abs_diff(LIMIT);
    let sign = if total > LIMIT { "-" } else { "" };
    runs.resize(4, 0);
    let [a, b, c, d] = runs[..] else { unreachable!() };
    let (partitions, lengths) = controls;
    println!("{k},{l},{a},{b},{c},{d},{lower},{words},{pool},{unary},{directory},{RESERVE},{total},{LIMIT},{sign}{margin},{partitions},{lengths}");
}

// Sort the occupied slice, then read a pair before overwriting its low
// word. Preserve a separate reference only in this small test. A final odd
// record takes its own word, so the next raw slice is always aligned.
fn check_partition(runs: &[u64]) {
    let total = runs.iter().sum();
    let peak = peak_words(runs);
    assert!(peak >= lower_words(total, runs.len()));
    let mut pool = vec![u64::MAX; peak as usize];
    let mut expected = Vec::new();
    let mut observed = 0;
    const INVALID: u64 = (1 << 61) - 1;
    for &n in runs {
        let start = expected.len();
        let end = start + n as usize;
        observed = observed.max(end);
        let raw = &mut pool[start..end];
        for (i, x) in raw.iter_mut().enumerate() {
            *x = match i % 5 {
                0 => INVALID,
                1 => 0,
                2 => INVALID - 1,
                _ => (i as u64 * 0x1_0123_4567) ^ start as u64,
            };
        }
        raw.sort_unstable();
        for pair in raw.chunks(2) {
            let lo = pair[0] & 0xffff_ffff;
            let hi = pair.get(1).copied().unwrap_or(0) & 0xffff_ffff;
            expected.push(lo + (hi << 32));
        }
        for i in (0..raw.len()).step_by(2) {
            let first = raw[i] as u32;
            let second = raw.get(i + 1).copied().unwrap_or(0) as u32;
            raw[i / 2] = u64::from(first) | (u64::from(second) << 32);
        }
        assert_eq!(&pool[..expected.len()], expected);
    }
    assert_eq!(observed, pool.len());
}

fn partitions(left: u64, prefix: &mut Vec<u64>, k: usize) -> u64 {
    if prefix.len() == k {
        check_partition(prefix);
        return 1;
    }
    let mut count = 0;
    for n in 0..=left {
        prefix.push(n);
        count += partitions(left - n, prefix, k);
        prefix.pop();
    }
    count
}

fn controls() -> (u64, u64) {
    // All ordered lengths including zero, with a combined size at most 24.
    let cases: u64 = (1..=4).map(|k| partitions(24, &mut Vec::new(), k)).sum();
    assert_eq!(cases, 25 + 325 + 2925 + 20475);
    // Independent incremental allocation on the first bit of a new page
    // or the first directory entry beyond the preceding page.
    let last = (1 << 20) + 1;
    let (mut unary, mut directory) = (0, 0);
    for bits in 0..=last {
        if bits > 0 && (bits - 1) % (PAGE * 8) == 0 {
            unary += PAGE;
        }
        if bits > 0 && (bits - 1) % (512 * (PAGE / 8)) == 0 {
            directory += PAGE;
        }
        assert_eq!(auxiliary(bits), (unary, directory));
        assert_eq!(pages(8 * bits.div_ceil(64)), unary);
    }
    (cases, last + 1)
}

fn main() {
    let checks = controls();
    println!("runs,L,n1,n2,n3,n4,pool_lower_words,pool_words,pool_bytes,unary_bytes,directory_bytes,reserve_bytes,total_bytes,limit_bytes,margin_bytes,partition_checks,rounding_checks");
    for k in 2..=4 {
        schedule(k, checks);
    }
}
