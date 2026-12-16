// Exhaustive integer controls for the admission coin and ordered replay.
// All IDs are two bits. Zero is invalid but still consumes a transaction draw.
const INVENTORY: usize = 4;
const STREAM: usize = 5;
const NONE: usize = usize::MAX;

fn words(limit: usize) -> Vec<Vec<u8>> {
    let mut all = Vec::new();
    for len in 0..=limit {
        for code in 0..4usize.pow(len as u32) {
            all.push((0..len).map(|i| ((code >> (2 * i)) & 3) as u8).collect());
        }
    }
    all
}

fn admitted(rows: &[u8], selected: usize) -> bool {
    let id = rows[selected];
    id != 0 && !rows[..selected].contains(&id)
}

fn prefix(id: u8) -> u8 {
    1 << (id >> 1)
}

fn screen(rows: &[u8]) -> u8 {
    rows.iter().filter(|&&id| id != 0).fold(0, |f, &id| f | prefix(id))
}

// The reference has no filter or batches. Check every component of every hit.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Hit {
    draw: usize,
    id: u8,
    row: usize,
}

fn direct(rows: &[u8], stream: &[u8]) -> Vec<Hit> {
    let mut hits = Vec::new();
    for (draw, &id) in stream.iter().enumerate() {
        if id != 0 {
            if let Some(row) = rows.iter().position(|&x| x == id) {
                hits.push(Hit { draw, id, row });
            }
        }
    }
    hits
}

#[derive(Clone, Copy)]
struct Policy {
    clock: usize,
    cap: usize,
    quota: usize,
}

// Locate each boundary directly by rank in a fresh window. This reference
// never reads the replay mask, candidate array or counters.
fn physical_end(rows: &[u8], stream: &[u8], p: Policy, reference: &[Hit]) -> usize {
    let Some(last) = reference.get(p.quota - 1) else {
        return stream.len();
    };
    let mut start = 0;
    while start <= last.draw {
        let end = (start + p.clock).min(stream.len());
        let trigger = (start..end)
            .filter(|&i| {
                let id = stream[i];
                id != 0 && rows.iter().any(|&x| x != 0 && x / 2 == id / 2)
            })
            .nth(p.cap - 1);
        start = trigger.map_or(end, |i| i + 1);
    }
    start
}

#[derive(Default)]
struct Stats {
    cases: usize,
    complete: usize,
    split: usize,
    repeated: usize,
    draws: usize,
    positives: usize,
    false_positives: usize,
    hits: usize,
    surplus_hits: usize,
    cap_only: usize,
    clock_only: usize,
    ties: usize,
    partial: usize,
    empty: usize,
    overdraw: usize,
    max_overdraw: usize,
    reordered: usize,
}

fn replay(rows: &[u8], stream: &[u8], p: Policy, reference: &[Hit], stats: &mut Stats) {
    stats.cases += 1;
    let filter = screen(rows);
    let mut batch = Vec::with_capacity(p.cap);
    let mut kept = Vec::with_capacity(p.quota);
    let (mut elapsed, mut consumed, mut resolved) = (0, 0, 0);
    let mut hit_batches = 0;
    for (draw, &id) in stream.iter().enumerate() {
        consumed += 1;
        elapsed += 1;
        if id != 0 && filter & prefix(id) != 0 {
            batch.push(Hit { draw, id, row: NONE });
        }
        let capped = batch.len() == p.cap;
        let timed = elapsed == p.clock;
        assert!(batch.len() <= p.cap && elapsed <= p.clock);
        match (capped, timed) {
            (true, true) => stats.ties += 1,
            (true, false) => stats.cap_only += 1,
            (false, true) => stats.clock_only += 1,
            (false, false) if consumed == stream.len() => stats.partial += 1,
            _ => continue,
        }
        stats.positives += batch.len();
        if batch.is_empty() {
            stats.empty += 1;
        } else {
            // Exact join in inventory order. Never overwrite an earlier row.
            let mut discovery = Vec::with_capacity(p.cap);
            for (row, &item) in rows.iter().enumerate() {
                for slot in &mut batch {
                    if slot.row == NONE && slot.id == item {
                        slot.row = row;
                        discovery.push(*slot);
                    }
                }
            }
            if !discovery.is_empty() {
                hit_batches += 1;
            }
            // Negative control counts batches that discovery order would change.
            if discovery.iter().ne(batch.iter().filter(|x| x.row != NONE)) {
                stats.reordered += 1;
            }
        }
        for slot in batch.drain(..) {
            if slot.row == NONE {
                stats.false_positives += 1;
            } else {
                assert_eq!(reference[resolved], slot);
                resolved += 1;
                if kept.len() < p.quota {
                    kept.push(slot);
                } else {
                    stats.surplus_hits += 1;
                }
            }
        }
        elapsed = 0;
        if kept.len() == p.quota {
            break;
        }
    }
    assert!(batch.is_empty() && elapsed == 0);
    assert_eq!(kept, reference[..reference.len().min(p.quota)]);
    assert_eq!(consumed, physical_end(rows, stream, p, reference));
    assert_eq!(resolved, reference.iter().take_while(|h| h.draw < consumed).count());
    stats.draws += consumed;
    stats.hits += kept.len();
    stats.split += usize::from(hit_batches > 1);
    stats.repeated += usize::from(kept.iter().enumerate()
        .any(|(i, h)| kept[..i].iter().any(|a| a.id == h.id)));
    if kept.len() == p.quota {
        stats.complete += 1;
        let extra = consumed - (reference[p.quota - 1].draw + 1);
        assert!(extra < p.clock);
        stats.overdraw += extra;
        stats.max_overdraw = stats.max_overdraw.max(extra);
    } else {
        assert_eq!(consumed, stream.len());
    }
}

fn main() {
    let inventories = words(INVENTORY);
    let streams = words(STREAM);
    // Enumerate the selected index instead of sampling an admission coin.
    let (mut indices, mut accepted, mut duplicates, mut invalid, mut prefix_errors) =
        (0, 0, 0, 0, 0);
    for rows in &inventories {
        let mut distinct = rows.clone();
        distinct.retain(|&x| x != 0);
        distinct.sort_unstable();
        distinct.dedup();
        let mut count = 0;
        for (i, &id) in rows.iter().enumerate() {
            indices += 1;
            let ok = admitted(rows, i);
            assert_eq!(ok, id != 0 && rows.iter().position(|&x| x == id) == Some(i));
            let prefix_only = id != 0 && screen(&rows[..i]) & prefix(id) == 0;
            prefix_errors += usize::from(ok != prefix_only);
            if ok {
                count += 1;
            } else if id == 0 {
                invalid += 1;
            } else {
                duplicates += 1;
            }
        }
        assert_eq!(count, distinct.len());
        accepted += count;
    }
    assert_eq!(indices, accepted + invalid + duplicates);
    assert!(prefix_errors > 0 && invalid > 0 && duplicates > 0);
    // A prefix collision must not reject the first exact 3 after 2.
    assert!(admitted(&[2, 3], 1) && screen(&[2]) & prefix(3) != 0);
    // Inventory-order emission on this batch would select transaction 1 first.
    let mut control = Stats::default();
    let p = Policy { clock: 3, cap: 3, quota: 1 };
    replay(&[1, 2, 1], &[2, 1, 2], p, &direct(&[1, 2, 1], &[2, 1, 2]), &mut control);
    assert_eq!((control.reordered, control.surplus_hits, control.overdraw), (1, 2, 2));

    println!(concat!(
        "clock,cap,quota,inventories,indices,accepted,duplicates,invalid,prefix_errors,",
        "streams,cases,complete,split,repeated,draws,positives,false_positives,hits,",
        "surplus_hits,cap_only,clock_only,ties,partial,empty,overdraw,max_overdraw,reordered"
    ));
    for (clock, cap, quota) in [(2, 1, 2), (3, 2, 2), (4, 2, 3), (4, 3, 2)] {
        let p = Policy { clock, cap, quota };
        let mut s = Stats::default();
        for rows in &inventories {
            for stream in &streams {
                replay(rows, stream, p, &direct(rows, stream), &mut s);
            }
        }
        assert_eq!(s.cases, inventories.len() * streams.len());
        assert_eq!(s.positives, s.hits + s.surplus_hits + s.false_positives);
        assert!(s.cap_only > 0 && s.clock_only > 0 && s.ties > 0 && s.partial > 0);
        assert!(s.split > 0 && s.repeated > 0 && s.false_positives > 0 && s.empty > 0);
        assert_eq!(s.reordered > 0, cap >= 2);
        assert_eq!(s.surplus_hits > 0, cap > 1);
        assert_eq!(s.max_overdraw > 0, cap > 1);
        let fields = [
            clock, cap, quota, inventories.len(), indices, accepted, duplicates, invalid,
            prefix_errors, streams.len(), s.cases, s.complete, s.split, s.repeated, s.draws,
            s.positives, s.false_positives, s.hits, s.surplus_hits, s.cap_only, s.clock_only,
            s.ties, s.partial, s.empty, s.overdraw, s.max_overdraw, s.reordered,
        ];
        println!("{}", fields.map(|x| x.to_string()).join(","));
    }
}
