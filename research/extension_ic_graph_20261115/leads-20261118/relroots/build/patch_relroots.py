"""relroots: exact, asserted edits to the assembled l1c1-cost source tree (SCRATCH/mini23).
With RELROOTS=1, the deferred-pair collector takes each sieve hit's factor-base roots from the
sieve's own bumps instead of re-finding all F_p roots of the degree-9 norm (roots_by_table) and
testing every base abscissa for membership. Without RELROOTS=1 the collector is unchanged.
Every added native step is charged as word events. Usage: python3 -I patch_relroots.py SCRATCH"""
import sys, os
root = os.path.join(sys.argv[1], "mini23", "src")
def patch(rel, edits):
    p = os.path.join(root, rel); s = open(p).read()
    for old, new in edits:
        assert s.count(old) == 1, (rel, old[:80], s.count(old))
        s = s.replace(old, new)
    open(p, "w").write(s)

patch("cryptanalysis/jv_sieve.rs", [
("""    sieve_line_threshold(ring, setup, line, ctr, all_counts, shared, setup.m as u8)
}
""", """    sieve_line_threshold(ring, setup, line, ctr, all_counts, shared, setup.m as u8, None)
}

/// relroots: every (s, x) bump of a sieved line, and the base abscissae that are roots for every s.
#[derive(Default)]
pub struct RootRec {
    pub pairs: Vec<(u64, u64)>,
    pub always: Vec<u64>,
}

/// relroots: `sieve_line`, also recording which base abscissa produced each bump (one word per record).
pub fn sieve_line_recording(
    ring: &FpRing,
    setup: &SieveSetup,
    line: &Line,
    ctr: &mut Counters,
    all_counts: Option<&mut Vec<u8>>,
    shared: Option<&SharedB>,
    rec: &mut RootRec,
) -> (Vec<u64>, SieveCost) {
    rec.pairs.clear();
    rec.always.clear();
    sieve_line_threshold(ring, setup, line, ctr, all_counts, shared, setup.m as u8, Some(rec))
}

impl Counters {
    /// relroots: the count of `s` in the current line (0 if untouched).
    pub fn count_of(&self, s: u64) -> u8 {
        if self.tag[s as usize] == self.id { self.cnt[s as usize] } else { 0 }
    }
}
"""),
("""    shared: Option<&SharedB>,
    minimum: u8,
) -> (Vec<u64>, SieveCost) {""", """    shared: Option<&SharedB>,
    minimum: u8,
    mut rec: Option<&mut RootRec>,
) -> (Vec<u64>, SieveCost) {"""),
("""    let mut pending: Vec<(u64, u64, u64)> = Vec::with_capacity(256);""", """    let mut pending: Vec<(u64, u64, u64, u64)> = Vec::with_capacity(256);"""),
("""    let flush = |pending: &mut Vec<(u64, u64, u64)>,
                 ctr: &mut Counters,
                 hits: &mut Vec<u64>,
                 cost: &mut SieveCost| {""", """    let flush = |pending: &mut Vec<(u64, u64, u64, u64)>,
                 ctr: &mut Counters,
                 hits: &mut Vec<u64>,
                 cost: &mut SieveCost,
                 rec: &mut Option<&mut RootRec>| {"""),
("""        for &(_, _, a2) in pending.iter() {""", """        for &(_, _, a2, _) in pending.iter() {"""),
("""            let (re, r, a2) = pending[i];""", """            let (re, r, a2, x) = pending[i];"""),
("""            bump(s1, ctr, hits, cost);
            if r != 0 {
                let s2 = mm(sm(re, r, p), inv_a2, p);
                cost.muls += 1;
                bump(s2, ctr, hits, cost);
            }""", """            bump(s1, ctr, hits, cost);
            if let Some(rr) = rec.as_deref_mut() { if s1 != 0 { rr.pairs.push((s1, x)); super::jv_bitops::words(1); } }
            if r != 0 {
                let s2 = mm(sm(re, r, p), inv_a2, p);
                cost.muls += 1;
                bump(s2, ctr, hits, cost);
                if let Some(rr) = rec.as_deref_mut() { if s2 != 0 { rr.pairs.push((s2, x)); super::jv_bitops::words(1); } }
            }"""),
("""                    cost.muls += INV_COST + 2;
                    bump(s, &mut *ctr, &mut hits, &mut cost);
                }""", """                    cost.muls += INV_COST + 2;
                    bump(s, &mut *ctr, &mut hits, &mut cost);
                    if let Some(rr) = rec.as_deref_mut() { if s != 0 { rr.pairs.push((s, x)); super::jv_bitops::words(1); } }
                } else if let Some(rr) = rec.as_deref_mut() {
                    // relroots: F(x, s) = A0(x)^2 for every s, a root of every F(., s) when A0(x) = 0
                    let c = ring.eval(&line.a0, x);
                    super::jv_bitops::words(1);
                    if c == 0 { rr.always.push(x); }
                }"""),
("""                pending.push((re, r, am(a, a, p)));
                if pending.len() == 256 {
                    flush(&mut pending, &mut *ctr, &mut hits, &mut cost);
                }""", """                pending.push((re, r, am(a, a, p), x));
                if pending.len() == 256 {
                    flush(&mut pending, &mut *ctr, &mut hits, &mut cost, &mut rec);
                }"""),
("""    flush(&mut pending, ctr, &mut hits, &mut cost);
    cost.muls += ring.muls() - m0;""", """    flush(&mut pending, ctr, &mut hits, &mut cost, &mut rec);
    cost.muls += ring.muls() - m0;"""),
])

patch("cryptanalysis/jv_sieve_two_large_prime.rs", [
("""            shared,
            (self.setup.m - 2) as u8,
        )""", """            shared,
            (self.setup.m - 2) as u8,
            None,
        )"""),
])

patch("run50/jv_extension_deferred_pair_dlp.rs", [
("""type SourceKey = (Vec<(usize, i8)>, Vec<([u64; 6], i8)>);""", """/// relroots: `sieve_line_quadratic_pairs`, plus each hit's base indices (sorted, distinct) from the sieve's bumps.
pub fn sieve_line_quadratic_pairs_roots(
    ring: &FpRing,
    config: &TwoLargePrimeSieve,
    line: &Line,
    ctr: &mut Counters,
    shared: Option<&SharedB>,
    rec: &mut sieve::RootRec,
    base_index: &[usize],
) -> Vec<(u64, Vec<usize>)> {
    assert_eq!(config.setup().m, 9);
    let mut counts = Vec::new();
    let _ = sieve::sieve_line_recording(ring, config.setup(), line, ctr, Some(&mut counts), shared, rec);
    work::words(6 * ring.p);
    let hits: Vec<u64> = counts
        .into_iter()
        .enumerate()
        .skip(1)
        .filter_map(|(s, count)| (count >= 5).then_some(s as u64))
        .collect();
    if hits.is_empty() {
        return Vec::new();
    }
    // one pass over the bumps: a load and a count test each; for a hit, a map lookup and a push
    let mut lists: BTreeMap<u64, Vec<usize>> = hits.iter().map(|&s| (s, Vec::new())).collect();
    work::words(hits.len() as u64 + 2 * rec.pairs.len() as u64);
    for &(s, x) in &rec.pairs {
        if ctr.count_of(s) >= 5 {
            if let Some(v) = lists.get_mut(&s) {
                v.push(base_index[x as usize]);
                work::words(3);
            }
        }
    }
    hits.into_iter()
        .map(|s| {
            let mut v = lists.remove(&s).unwrap_or_default();
            v.extend(rec.always.iter().map(|&x| base_index[x as usize]));
            work::words((v.len() * v.len() + rec.always.len()) as u64);
            v.sort_unstable();
            v.dedup();
            (s, v)
        })
        .collect()
}

type SourceKey = (Vec<(usize, i8)>, Vec<([u64; 6], i8)>);"""),
("""    candidate_with_screen(ctx, ring, config, line, s, extraction, None)
}""", """    candidate_with_screen(ctx, ring, config, line, s, extraction, None, None)
}"""),
("""    mut screening: Option<&mut Screening<'_, '_>>,
) -> Result<(Certificate, Vec<graph_core::LargeTerm>), &'static str> {""", """    mut screening: Option<&mut Screening<'_, '_>>,
    known: Option<&[usize]>,
) -> Result<(Certificate, Vec<graph_core::LargeTerm>), &'static str> {"""),
("""    let roots = ring.roots_by_table(&norm);
    for (i, b) in config.base().iter().enumerate() {
        work::words(2);
        let is_root = {""", """    let roots = if known.is_some() { Vec::new() } else { ring.roots_by_table(&norm) };
    let all: Vec<usize>;
    let order: &[usize] = match known {
        Some(k) => k,
        None => { all = (0..config.base().len()).collect(); &all }
    };
    for &i in order {
        let b = &config.base()[i];
        work::words(2);
        let is_root = if known.is_some() { true } else {"""),
("""    let mut stop = "B budget exhausted".to_string();
    'collect:""", """    let mut stop = "B budget exhausted".to_string();
    let relroots = std::env::var("RELROOTS").as_deref() == Ok("1");
    let mut root_rec = sieve::RootRec::default();
    let base_index: Vec<usize> = if relroots {
        let mut v = vec![usize::MAX; spec.p as usize];
        for (i, b) in config.base().iter().enumerate() { v[b.x as usize] = i; }
        work::words(spec.p + config.base().len() as u64);
        v
    } else {
        Vec::new()
    };
    'collect:"""),
("""                let hits =
                    sieve_line_quadratic_pairs(&ring, &config, &line, &mut ctr, shared.as_ref()).0;
                for s in hits {""", """                let hits: Vec<(u64, Option<Vec<usize>>)> = if relroots {
                    sieve_line_quadratic_pairs_roots(&ring, &config, &line, &mut ctr, shared.as_ref(), &mut root_rec, &base_index)
                        .into_iter().map(|(s, v)| (s, Some(v))).collect()
                } else {
                    sieve_line_quadratic_pairs(&ring, &config, &line, &mut ctr, shared.as_ref()).0
                        .into_iter().map(|s| (s, None)).collect()
                };
                for (s, known) in hits {"""),
("""                            &mut extraction,
                            Some(state),
                        )
                        .ok()
                    } else {
                        candidate(&ctx, &ring, &config, &line, s, &mut extraction).ok()
                    };""", """                            &mut extraction,
                            Some(state),
                            known.as_deref(),
                        )
                        .ok()
                    } else {
                        candidate_with_screen(&ctx, &ring, &config, &line, s, &mut extraction, None, known.as_deref()).ok()
                    };"""),
])
print("relroots patch applied")
