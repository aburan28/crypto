// Check the seven saved files embedded at compile time against the fixture.
// No inventory is allocated or replayed. The memory samples are observational.
const FULL: i64 = 2_974_096_502;
const PAGE: i64 = 4096;
const HITS: i64 = 43;
const MISSES: i64 = 4096;

fn fields<const N: usize>(line: &str) -> [i64; N] {
    let mut cells = line.split(',');
    let row = std::array::from_fn(|_| cells.next().unwrap().parse().unwrap());
    assert!(cells.next().is_none());
    row
}

fn ceil(x: i64, unit: i64) -> i64 {
    assert!(x >= 0 && unit > 0);
    (x + unit - 1) / unit
}

fn pages(bytes: i64) -> i64 {
    ceil(bytes, PAGE) * PAGE
}

// Check every row of the page ledger, including the negative two-run margin.
// Return the three-run lengths and its total with the 64 MiB reserve.
fn space() -> ([i64; 3], i64) {
    let mut lines = include_str!("space.csv").lines();
    assert_eq!(lines.next(), Some(concat!(
        "runs,L,n1,n2,n3,n4,pool_lower_words,pool_words,pool_bytes,",
        "unary_bytes,directory_bytes,reserve_bytes,total_bytes,limit_bytes,",
        "margin_bytes,partition_checks,rounding_checks"
    )));
    let mut three = None;
    for k in 2..=4 {
        let row = fields::<17>(lines.next().unwrap());
        let scale = 1i64 << k;
        let base = 2 * ceil(FULL, 2 * (scale - 1));
        let lower = ceil(FULL * scale, 2 * (scale - 1));
        let (mut remaining, mut pool, mut unary, mut directory) = (FULL, 0, 0, 0);
        let mut lengths = [0; 4];
        for i in 0..k {
            let count = remaining.min(base * (scale >> (i + 1)));
            assert!(count > 0 && count % 2 == 0);
            lengths[i as usize] = count;
            pool = pool.max((FULL - remaining) / 2 + count);
            remaining -= count;
            let bits = count + (1 << 29);
            unary += PAGE * ceil(bits, 8 * PAGE);
            directory += PAGE * ceil(bits, 512 * (PAGE / 8));
        }
        assert_eq!(remaining, 0);
        let raw = pages(8 * pool);
        assert_eq!(raw, pages(8 * lower));
        let reserve = 64 << 20;
        let limit = 27 << 29;
        let total = raw + unary + directory + reserve;
        let [a, b, c, d] = lengths;
        assert_eq!(row, [
            k, base, a, b, c, d, lower, pool, raw, unary, directory, reserve,
            total, limit, limit - total, 25 + 325 + 2925 + 20475, (1 << 20) + 2,
        ]);
        assert_eq!(total <= limit, k >= 3);
        if k == 3 {
            three = Some(([a, b, c], total));
        }
    }
    assert!(lines.next().is_none());
    three.unwrap()
}

// Original records are descending within a run. Binary search that virtual
// interval instead of inverting an ID or predicting its duplicate positions.
fn earliest(lengths: [i64; 3], id: i64, value: impl Fn(i64) -> i64) -> (i64, i64) {
    let mut start = 0;
    for (run, length) in lengths.into_iter().enumerate() {
        let at = |offset| value(start + length - 1 - offset);
        let (mut lo, mut hi) = (0, length);
        while lo < hi {
            let mid = (lo + hi) / 2;
            if at(mid) > id { lo = mid + 1; } else { hi = mid; }
        }
        if lo < length && at(lo) == id {
            assert!(lo == 0 || at(lo - 1) > id);
            return (start + lo, run as i64 + 1);
        }
        start += length;
    }
    panic!("absent planned ID {id}");
}

fn receipt(text: &str, lengths: [i64; 3], q: i64) -> i64 {
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some(concat!(
        "inventory,q,raw_words,unary_bytes,directory_bytes,vector_bytes,",
        "queries,hits,run_probes,replayed"
    )));
    let header = fields::<10>(lines.next().unwrap());
    assert_eq!(lines.next(), Some("transaction,id,first_record"));
    let n = lengths.iter().sum::<i64>();
    let [a, b, c] = lengths;
    let raw = a.max(ceil(a, 2) + b).max(ceil(a, 2) + ceil(b, 2) + c);
    let bits = lengths.map(|len| len + (1i64 << q));
    let unary = bits.map(|x| 8 * ceil(x, 64)).iter().sum::<i64>();
    let directory = bits.map(|x| 8 * ceil(x, 512)).iter().sum::<i64>();
    let vector_bytes = raw * 8 + unary + directory;
    let sentinel = (1i64 << (q + 32)) - 1;
    let step = (sentinel - 1) / (n - 1);
    let value = |rank: i64| {
        assert!((0..n).contains(&rank));
        if rank >= n - 2 { return sentinel; }
        if rank == n - 3 { return sentinel - 1; }
        // Each block of 1024 ranks ends with a repeated penultimate ID.
        ((rank / 1024) * 1024 + (rank % 1024).min(1022)) * step
    };
    // All ordinary misses are one above a regular multiple of step.
    // They cannot reach the two reserved tail values. Sentinels cost no probes.
    assert!(step > 2 && (n - 4) * step + 1 < sentinel - 1);
    let mut probes = 3 * HITS * MISSES;
    let special = [0, n - 3, 1023, 1022, a, a + b, a - 1, a + b - 1, 0];
    for j in 0..HITS {
        let rank = if j < special.len() as i64 {
            special[j as usize]
        } else if j == HITS - 1 {
            a + b
        } else {
            j * (n - 4) / HITS
        };
        let id = value(rank);
        assert!(id < sentinel);
        let (first, reads) = earliest(lengths, id, value);
        probes += reads;
        let ordinal = (j + 1) * (MISSES + 2) - 1;
        assert_eq!(fields::<3>(lines.next().unwrap()), [ordinal, id, first]);
    }
    assert!(lines.next().is_none());
    assert_eq!(header, [
        n, q, raw, unary, directory, vector_bytes, HITS * (MISSES + 2), HITS, probes, n,
    ]);
    vector_bytes
}

// Find a record by enumerating the possible wrap counts in its run.
// This uses neither modular inversion nor the producer's search on sorted IDs.
fn permuted_position(lengths: [i64; 3], rank: i64) -> i64 {
    const STRIDE: i64 = 65_537;
    let mut base = 0;
    for len in lengths {
        if rank < base + len {
            let mut found = None;
            for wraps in 0..STRIDE {
                let distance = rank - base + wraps * len;
                if distance % STRIDE == 0 {
                    let offset = distance / STRIDE;
                    assert!((0..len).contains(&offset));
                    assert!(found.replace(base + offset).is_none());
                }
            }
            return found.expect("permutation missed a rank");
        }
        base += len;
    }
    panic!("rank out of range");
}

fn paired(original: &str, permuted: &str, lengths: [i64; 3], q: i64) -> i64 {
    let bytes = receipt(original, lengths, q);
    let mut old = original.lines().skip(1);
    let [n, _, _, _, _, _, queries, hits, probes, replayed] = fields(old.next().unwrap());
    let mut lines = permuted.lines();
    assert_eq!(lines.next(), Some(
        "inventory,sorted_runs,queries,run_probes,hits,replayed,positions_changed"
    ));
    let header = fields::<7>(lines.next().unwrap());
    assert_eq!(lines.next(), old.next());
    let last = (1i64 << (q + 32)) - 2;
    let step = last / (n - 1);
    let mut changes = 0;
    for row in old {
        let [ordinal, id, old_pos] = fields(row);
        let pos = if id == last {
            permuted_position(lengths, n - 3)
        } else {
            assert_eq!(id % step, 0);
            let rank = id / step;
            assert!(rank < n - 3 && rank % 1024 != 1023);
            let first = permuted_position(lengths, rank);
            if rank % 1024 == 1022 && rank + 1 < n - 3 {
                first.min(permuted_position(lengths, rank + 1))
            } else {
                first
            }
        };
        assert_eq!(fields::<3>(lines.next().unwrap()), [ordinal, id, pos]);
        changes += i64::from(pos != old_pos);
    }
    assert!(lines.next().is_none());
    assert_eq!(header, [n, 3, queries, probes, hits, replayed, changes]);
    assert_eq!(changes, HITS);
    bytes
}

fn memory(text: &str, bytes: i64, budget: i64) {
    let mut sample = text.lines();
    assert_eq!(sample.next(), Some("rss_bytes,anonymous_bytes,swap_bytes,headroom_bytes"));
    let [rss, anon, swap, available] = fields::<4>(sample.next().unwrap());
    assert!(sample.next().is_none());
    assert!(bytes <= anon && anon <= rss && rss <= budget);
    assert_eq!((rss % PAGE, anon % PAGE, swap), (0, 0, 0));
    assert!(available >= 1 << 30);
}

fn main() {
    let (runs, budget) = space();
    paired(include_str!("medium.txt"), include_str!("permuted-medium.txt"),
           [40_008, 20_004, 9_991], 13);
    let bytes = paired(include_str!("full.txt"), include_str!("permuted-full.txt"), runs, 29);
    memory(include_str!("resident.csv"), bytes, budget);
    memory(include_str!("permuted-resident.csv"), bytes, budget);
    println!("Checked 4 saved transcripts, 172 hits, 3 space rows and 2 final memory samples.");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[should_panic]
    fn rejects_second_occurrence_of_same_id() {
        let changed = include_str!("full.txt").replacen(",1699482696", ",1699482697", 1);
        receipt(&changed, space().0, 29);
    }

    #[test]
    #[should_panic]
    fn rejects_one_extra_probe() {
        let changed = include_str!("full.txt").replace(",528457,", ",528458,");
        receipt(&changed, space().0, 29);
    }

    #[test]
    #[should_panic]
    fn rejects_swapped_pages() {
        let changed = include_str!("resident.csv").replace(",0,", ",4096,");
        let (runs, budget) = space();
        memory(&changed, receipt(include_str!("full.txt"), runs, 29), budget);
    }

    #[test]
    #[should_panic]
    fn rejects_later_duplicate_in_permuted_run() {
        let runs = [40_008, 20_004, 9_991];
        let later = permuted_position(runs, 1022).max(permuted_position(runs, 1023));
        let changed = include_str!("permuted-medium.txt")
            .replacen(",34150\n", &format!(",{later}\n"), 1);
        paired(include_str!("medium.txt"), &changed, runs, 13);
    }

    #[test]
    #[should_panic]
    fn rejects_original_position_in_permuted_run() {
        let changed = include_str!("permuted-full.txt").replace("4097,0,0\n", "4097,0,1699483719\n");
        paired(include_str!("full.txt"), &changed, space().0, 29);
    }
}
