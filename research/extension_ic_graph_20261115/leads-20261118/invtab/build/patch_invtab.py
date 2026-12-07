#!/usr/bin/env python3
"""invtab: exact asserted edits to an assembled mini23 tree (argv[1]), after relroots and frobsplit.

Active only with INVTAB=1.
1. The line sieve takes 1/(2a) from a table of (2y)^-1 over F_p, built once per
   run by one batch inversion (charged: 3(p-1) products, 2(p-1) additions, one inversion, and a
   store of 2 words per entry), instead of a Montgomery batch inversion per
   flush (3 products per base step). Each read is charged 2 words (index, load),
   like the sieve's other shared-array reads. The values are the same field
   elements, so every s and every counter is unchanged.
2. The quadratic-pair sieve wrappers take the hits (count >= 5) from the
   sieve's own threshold list instead of copying and scanning all p counters
   (the 6p-word charge). The hits are sorted ascending (k^2 words for k hits),
   which is the order the scan produced.
"""
import sys, pathlib

root = pathlib.Path(sys.argv[1])

def edit(rel, old, new):
    f = root / rel
    s = f.read_text()
    assert s.count(old) == 1, (rel, old[:70])
    f.write_text(s.replace(old, new))

S = "src/cryptanalysis/jv_sieve.rs"

# (1a) the table, built once per thread, charged once
edit(S,
"""/// Forward-difference table of `P` at `x = 0`: `Δ^k P(0)`, `k = 0..deg`.""",
"""/// invtab: `t[y] = (2y)^{-1}` for `y ∈ F_p^×` (`t[0] = 0`), built on first use per `p` by one
/// batch inversion and charged then: `3(p − 1)` products, `2(p − 1)` additions, one inversion, two words per store.
pub fn invtab_half(p: u64) -> std::rc::Rc<Vec<u64>> {
    thread_local! { static RC: std::cell::RefCell<Option<(u64, std::rc::Rc<Vec<u64>>)>> = std::cell::RefCell::new(None); }
    RC.with(|c| {
        if let Some((q, t)) = c.borrow().as_ref() {
            if *q == p { return t.clone(); }
        }
        let n = (p - 1) as usize;
        let mut pre = Vec::with_capacity(n);
        let mut acc = 1u64;
        for y in 1..p {
            pre.push(acc);
            acc = mm(acc, am(y, y, p), p);
        }
        let mut inv = inv_mod(acc, p);
        let mut t = vec![0u64; p as usize];
        for y in (1..p).rev() {
            let i = (y - 1) as usize;
            t[y as usize] = mm(inv, pre[i], p);
            inv = mm(inv, am(y, y, p), p);
        }
        super::jv_bitops::words(2 * (p - 1));
        let rc = std::rc::Rc::new(t);
        *c.borrow_mut() = Some((p, rc.clone()));
        rc
    })
}

/// Forward-difference table of `P` at `x = 0`: `Δ^k P(0)`, `k = 0..deg`.""")

# (1b) the flush uses the table under INVTAB=1
edit(S,
"""        // Montgomery's batch inversion of the 2a's: 3(n−1) products, one inverse
        let n = pending.len();""",
"""        if let Some(tab) = invtab.as_ref() {
            // invtab: 1/(2a) by one table read (index and load) per base step; a = a2/2 is stored
            for &(re, r, a, x) in pending.iter().rev() {
                let inv_a2 = tab[a as usize];
                super::jv_bitops::words(2);
                let s1 = mm(am(re, r, p), inv_a2, p);
                cost.muls += 1;
                bump(s1, ctr, hits, cost);
                if let Some(rr) = rec.as_deref_mut() { if s1 != 0 { rr.pairs.push((s1, x)); super::jv_bitops::words(1); } }
                if r != 0 {
                    let s2 = mm(sm(re, r, p), inv_a2, p);
                    cost.muls += 1;
                    bump(s2, ctr, hits, cost);
                    if let Some(rr) = rec.as_deref_mut() { if s2 != 0 { rr.pairs.push((s2, x)); super::jv_bitops::words(1); } }
                }
            }
            pending.clear();
            return;
        }
        // Montgomery's batch inversion of the 2a's: 3(n−1) products, one inverse
        let n = pending.len();""")

edit(S,
"""                pending.push((re, r, am(a, a, p), x));""",
"""                if invtab.is_some() { pending.push((re, r, a, x)); } else { pending.push((re, r, am(a, a, p), x)); }""")

edit(S,
"""    let mut hits: Vec<u64> = Vec::new();
    // (Re, r, 2a) of the base steps, inverted in batches""",
"""    let mut hits: Vec<u64> = Vec::new();
    let invtab = if std::env::var("INVTAB").as_deref() == Ok("1") { Some(invtab_half(p)) } else { None };
    // (Re, r, 2a) of the base steps, inverted in batches""")

# (2) public threshold entry points
edit(S,
"""/// relroots: every (s, x) bump of a sieved line, and the base abscissae that are roots for every s.""",
"""/// invtab: `sieve_line` with the hit list taken at `minimum` (no counter copy).
pub fn sieve_line_min(
    ring: &FpRing,
    setup: &SieveSetup,
    line: &Line,
    ctr: &mut Counters,
    shared: Option<&SharedB>,
    minimum: u8,
    rec: Option<&mut RootRec>,
) -> (Vec<u64>, SieveCost) {
    if let Some(r) = rec {
        r.pairs.clear();
        r.always.clear();
        sieve_line_threshold(ring, setup, line, ctr, None, shared, minimum, Some(r))
    } else {
        sieve_line_threshold(ring, setup, line, ctr, None, shared, minimum, None)
    }
}

/// relroots: every (s, x) bump of a sieved line, and the base abscissae that are roots for every s.""")

R = "src/run50/jv_extension_deferred_pair_dlp.rs"
edit(R,
"""    assert_eq!(config.setup().m, 9);
    let mut counts = Vec::new();
    let (_, cost) = sieve::sieve_line(ring, config.setup(), line, ctr, Some(&mut counts), shared);""",
"""    assert_eq!(config.setup().m, 9);
    if std::env::var("INVTAB").as_deref() == Ok("1") {
        // invtab: the sieve's own list of s reaching 5, sorted ascending (k^2 words)
        let (mut hits, cost) = sieve::sieve_line_min(ring, config.setup(), line, ctr, shared, 5, None);
        work::words((hits.len() * hits.len()) as u64);
        hits.sort_unstable();
        return (hits, cost);
    }
    let mut counts = Vec::new();
    let (_, cost) = sieve::sieve_line(ring, config.setup(), line, ctr, Some(&mut counts), shared);""")

edit(R,
"""    assert_eq!(config.setup().m, 9);
    let mut counts = Vec::new();
    let _ = sieve::sieve_line_recording(ring, config.setup(), line, ctr, Some(&mut counts), shared, rec);
    work::words(6 * ring.p);
    let hits: Vec<u64> = counts
        .into_iter()
        .enumerate()
        .skip(1)
        .filter_map(|(s, count)| (count >= 5).then_some(s as u64))
        .collect();""",
"""    assert_eq!(config.setup().m, 9);
    let hits: Vec<u64> = if std::env::var("INVTAB").as_deref() == Ok("1") {
        // invtab: the sieve's own list of s reaching 5, sorted ascending (k^2 words)
        let (mut h, _) = sieve::sieve_line_min(ring, config.setup(), line, ctr, shared, 5, Some(&mut *rec));
        work::words((h.len() * h.len()) as u64);
        h.sort_unstable();
        h
    } else {
        let mut counts = Vec::new();
        let _ = sieve::sieve_line_recording(ring, config.setup(), line, ctr, Some(&mut counts), shared, rec);
        work::words(6 * ring.p);
        counts
            .into_iter()
            .enumerate()
            .skip(1)
            .filter_map(|(s, count)| (count >= 5).then_some(s as u64))
            .collect()
    };""")
print("invtab patch applied")
