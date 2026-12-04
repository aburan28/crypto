# DEV v4 (apply after backskip.py): REDTEAM F1 and F9.
# (1) Span check. After a pruned step passes the rank check, k combinations of the skipped (pruned) pair
#     rows, with coefficients from the seeded logical stream `nof4-spancheck/v1` (F4_PRUNE_SEED, replay
#     ordinal, step, combination, row), are reduced top-down against the pruned step's echelon form: its
#     reducer rows, its RREF rows (forward rows included), and, for a monomial outside the pruned matrix,
#     the reducer symbolic preprocessing would pick (first alive divisor); a pair-row leading monomial
#     (live or pruned) is `done` and has no reducer, as in the unpruned step. Any nonzero remainder redoes
#     the step with every trace row, as the rank-shortfall redo does. A pruned row outside the span is
#     missed with probability <= p^-k (+ p/2^64 bias) per step. Every check operation is charged:
#     multiply-adds as row ops (dense over the RREF row tail, as add_lazy charges), monomial-table
#     lookups as probes, monomial products, heap moves and reducer searches as words, coefficient draws
#     as rng words. F4_PRUNE>0 requires F4_PRUNE_CHECK (0 disables the check) and, when k>0,
#     F4_PRUNE_SEED (hex u64). The configuration is printed once to stderr.
# (2) F9: rref32_deferred takes BACK_KEEP at entry, so no exit path (deadline included) leaves it set;
#     PRUNE_DONE/PRUNE_DONE_V are cleared right after symbolic preprocessing.
# (3) Logs the full-step rank after every redo (REDTEAM F1/F4).
# (4) PRUNE_OFF (thread-local) turns pruning off for a nested run (shadow.py); every `prune_cert() > 0`
#     gate becomes `prune_on()`.
import sys
fn = sys.argv[1]; s = open(fn).read()
def rep(a, b, cnt=1):
    global s
    assert s.count(a) == cnt, (a[:70], s.count(a)); s = s.replace(a, b)

rep("prune_cert() > 0", "prune_on()", 3)
rep("if prune_cert() == 0 {", "if !prune_on() {")
rep("if prune_cert() == 0 || pending.len()", "if !prune_on() || pending.len()")

rep("""    /// dev counters: (pruned replays, rank fallbacks, certification replays)""",
"""    /// v4: span checks run, span checks failed (each failure redoes its step)
    pub static SPAN_STATS: std::cell::Cell<(u64, u64)> = const { std::cell::Cell::new((0, 0)) };
    /// v4: replays started on this thread (outer runs only); keys the span-check stream
    pub static REPLAY_ORD: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
    /// v4: pruning suspended for a nested run (the shadow replay)
    pub static PRUNE_OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// dev counters: (pruned replays, rank fallbacks, certification replays)""")

rep("""/// The masks to use for this trace, if certified (charged: one word per compared entry).""",
"""pub fn prune_on() -> bool {
    prune_cert() > 0 && !PRUNE_OFF.with(|c| c.get())
}
/// v4: combinations per span check (F4_PRUNE_CHECK; required with F4_PRUNE>0, 0 disables the check).
pub fn prune_check_k() -> usize {
    static N: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *N.get_or_init(|| match std::env::var("F4_PRUNE_CHECK") {
        Ok(v) => v.trim().parse().expect("F4_PRUNE_CHECK: a count"),
        Err(_) => {
            let pr = std::env::var("F4_PRUNE").ok().and_then(|v| v.parse::<usize>().ok()).unwrap_or(0);
            assert!(pr == 0, "F4_PRUNE>0 needs F4_PRUNE_CHECK (0 disables the span check)");
            0
        }
    })
}
/// v4: master of the span-check stream (F4_PRUNE_SEED, hex u64; required when the check is on).
pub fn prune_seed() -> u64 {
    static S: std::sync::OnceLock<u64> = std::sync::OnceLock::new();
    *S.get_or_init(|| {
        let v = std::env::var("F4_PRUNE_SEED").expect("F4_PRUNE_CHECK>0 needs F4_PRUNE_SEED (hex u64)");
        u64::from_str_radix(v.trim().trim_start_matches("0x"), 16).expect("F4_PRUNE_SEED: hex u64")
    })
}
fn prune_announce() {
    static A: std::sync::OnceLock<()> = std::sync::OnceLock::new();
    A.get_or_init(|| {
        let k = prune_check_k();
        let seed = if k > 0 { format!("{:016x}", prune_seed()) } else { "-".into() };
        eprintln!(
            "PRUNE config: F4_PRUNE={} F4_PRUNE_CHECK={} F4_PRUNE_SEED={} F4_PRUNE_SHADOW={} stream=nof4-spancheck/v1",
            prune_cert(), k, seed, std::env::var("F4_PRUNE_SHADOW").unwrap_or_else(|_| "-".into())
        );
    });
}
/// SplitMix64's output function on `z + golden`.
fn sm64(z: u64) -> u64 {
    let mut z = z.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}
/// Stream `nof4-spancheck/v1`: the coefficient of pruned row `i` in combination `j` of step `step` of
/// replay `ord` (1-based, this thread), in [0, p).
fn span_coef(ord: u64, step: u64, j: u64, i: u64, p: u64) -> u64 {
    const DOMAIN: u64 = 0x6e6f_6634_7370_616e; // "nof4span"
    sm64(sm64(sm64(sm64(sm64(prune_seed() ^ DOMAIN) ^ ord) ^ step) ^ j) ^ i) % p
}
/// k accumulators per monomial, with a max-heap of the monomials (grevlex keys).
struct SpanAcc {
    k: usize,
    p: u64,
    slot: PkMap<u128, u32>,
    acc: Vec<u64>,
    heap: std::collections::BinaryHeap<(u128, u128)>,
}
impl SpanAcc {
    /// acc[mono][j] += f[j]·v over `terms`; charged as row ops per nonzero factor and term, a probe
    /// per term and a heap push per new monomial.
    fn add<I: Iterator<Item = (u128, u64)>>(&mut self, pk: &Packed, terms: I, f: &[u64], dense: Option<usize>) {
        let nz: Vec<usize> = (0..self.k).filter(|&j| f[j] != 0).collect();
        if nz.is_empty() {
            return;
        }
        let mut n = 0u64;
        for (mono, v) in terms {
            n += 1;
            let next = self.slot.len() as u32;
            let sl = *self.slot.entry(mono).or_insert(next);
            if sl == next {
                self.acc.extend(std::iter::repeat(0).take(self.k));
                self.heap.push((pk.grevlex_key(mono), mono));
                super::jv_bitops::words(u64::from(usize::BITS - self.heap.len().leading_zeros()) + 1);
            }
            let b = sl as usize * self.k;
            for &j in &nz {
                self.acc[b + j] = (self.acc[b + j] + f[j] * v) % self.p;
            }
        }
        super::jv_bitops::probes(n, 2);
        count_ops(nz.len() * dense.unwrap_or(n as usize));
    }
}
/// v4 span check (see spancheck.py). `true`: every pruned row of this step lies in the span of the
/// pruned step's rows and the reducers the unpruned step would add, up to error p^-k.
#[allow(clippy::too_many_arguments)]
fn prune_span_check(
    pk: Option<&Packed>,
    basis: &[Poly],
    alive: &[bool],
    cols: &[Vec<u32>],
    sparse: &[Vec<(u32, u64)>],
    n_pair_rows: usize,
    free_cols: &[usize],
    rows: &[Vec<u64>],
    pivots: &[usize],
    pruned: &[(usize, Vec<u32>)],
    p: u64,
    step: usize,
) -> bool {
    use super::jv_bitops as jb;
    let k = prune_check_k();
    if k == 0 || pruned.is_empty() {
        return true;
    }
    SPAN_STATS.with(|c| { let mut v = c.get(); v.0 += 1; c.set(v); });
    // no packed monomials: no check, so the step is redone in full
    let Some(pk) = pk else { return false; };
    let ord = REPLAY_ORD.with(|c| c.get());
    let cols_p: Vec<u128> = cols.iter().map(|c| pack(c)).collect();
    jb::words(cols_p.len() as u64);
    // the pruned step's echelon form by leading monomial: reducer rows, then RREF rows
    let mut ech: PkMap<u128, (bool, u32)> = PkMap::default();
    for (kk, r) in sparse[n_pair_rows..].iter().enumerate() {
        ech.insert(cols_p[r[0].0 as usize], (false, kk as u32));
    }
    for (i, &c) in pivots.iter().enumerate() {
        ech.insert(cols_p[free_cols[c]], (true, i as u32));
    }
    jb::probes((sparse.len() - n_pair_rows + pivots.len()) as u64, 2);
    // every pair row's leading monomial, live or pruned, is `done` (no reducer)
    let mut done: PkSet<u128> = PkSet::default();
    for r in &sparse[..n_pair_rows] {
        done.insert(cols_p[r[0].0 as usize]);
    }
    for (idx, m) in pruned {
        if *idx >= basis.len() || *idx >= pk.lms.len() {
            return false;
        }
        done.insert(pk.lms[*idx] + pack(m));
    }
    jb::probes((n_pair_rows + pruned.len()) as u64, 2);
    jb::words(2 * pruned.len() as u64);
    let mut st = SpanAcc { k, p, slot: PkMap::default(), acc: Vec::new(), heap: std::collections::BinaryHeap::new() };
    let mut fac = vec![0u64; k];
    for (i, (idx, m)) in pruned.iter().enumerate() {
        for (j, f) in fac.iter_mut().enumerate() {
            *f = span_coef(ord, step as u64, j as u64, i as u64, p);
        }
        jb::rng_words(k as u64);
        let mp = pack(m);
        jb::words(2 * basis[*idx].len() as u64);
        st.add(pk, pk.terms[*idx].iter().zip(&basis[*idx]).map(|(&e, (_, v))| (e + mp, *v)), &fac, None);
    }
    let alive_idx: Vec<usize> = (0..pk.lms.len().min(alive.len())).filter(|&i| alive[i]).collect();
    jb::words(alive_idx.len() as u64);
    let mut a = vec![0u64; k];
    while let Some((_, mono)) = st.heap.pop() {
        jb::words(u64::from(usize::BITS - (st.heap.len() + 1).leading_zeros()) + 1);
        let b = st.slot[&mono] as usize * k;
        jb::probes(1, 2);
        a.copy_from_slice(&st.acc[b..b + k]);
        if a.iter().all(|&x| x == 0) {
            continue;
        }
        st.acc[b..b + k].iter_mut().for_each(|x| *x = 0);
        jb::probes(1, 2);
        // factors -a_j / lead
        let neg = |lead: u64, a: &[u64], f: &mut [u64]| {
            let inv = if lead == 1 { 1 } else { invmod(lead, p) };
            for (fj, &aj) in f.iter_mut().zip(a) {
                let x = if inv == 1 { aj } else { mulmod(aj, inv, p) };
                *fj = if x == 0 { 0 } else { p - x };
            }
            if inv != 1 {
                count_ops(a.len());
            }
        };
        match ech.get(&mono).copied() {
            Some((false, kk)) => {
                let r = &sparse[n_pair_rows + kk as usize];
                neg(r[0].1 % p, &a, &mut fac);
                st.add(pk, r[1..].iter().map(|&(c, v)| (cols_p[c as usize], v)), &fac, Some(r.len() - 1));
            }
            Some((true, i)) => {
                let row = &rows[i as usize];
                let c0 = pivots[i as usize];
                neg(row[c0] % p, &a, &mut fac);
                jb::words((row.len() - c0) as u64);
                st.add(
                    pk,
                    row[c0 + 1..]
                        .iter()
                        .enumerate()
                        .filter(|(_, &v)| v != 0)
                        .map(|(j, &v)| (cols_p[free_cols[c0 + 1 + j]], v)),
                    &fac,
                    Some(row.len() - c0 - 1),
                );
            }
            None => {
                jb::probes(1, 2);
                if done.contains(&mono) {
                    return false;
                }
                let found = alive_idx.iter().position(|&i| pk.divides(pk.lms[i], mono));
                jb::words(found.map_or(alive_idx.len(), |x| x + 1) as u64);
                let Some(bi) = found.map(|x| alive_idx[x]) else {
                    return false;
                };
                let m = mono - pk.lms[bi];
                neg(basis[bi][0].1 % p, &a, &mut fac);
                jb::words(2 * basis[bi].len() as u64);
                st.add(
                    pk,
                    pk.terms[bi][1..].iter().zip(&basis[bi][1..]).map(|(&e, (_, v))| (e + m, *v)),
                    &fac,
                    Some(basis[bi].len() - 1),
                );
            }
        }
    }
    true
}
/// The masks to use for this trace, if certified (charged: one word per compared entry).""")

rep("""    if !prune_on() {
        return None;
    }
    let key = t as *const F4Trace as usize;""", """    if !prune_on() {
        return None;
    }
    prune_announce();
    let key = t as *const F4Trace as usize;""")

# F9: take BACK_KEEP at entry
rep("""    let simd = lazy_simd_kind();
    let parallel = deferred_parallel();
    let mut known: Vec<(usize, Vec<u32>)> = Vec::new();
    let sources = std::mem::take(rows);""", """    let simd = lazy_simd_kind();
    let parallel = deferred_parallel();
    // v4 (F9): taken at entry, so no exit path leaves a mask for another matrix
    let keep = BACK_KEEP.with(|k| k.borrow_mut().take());
    let mut known: Vec<(usize, Vec<u32>)> = Vec::new();
    let sources = std::mem::take(rows);""")
rep("""    let n_cols = known.first().map_or(0, |(_, r)| r.len());
    let keep = BACK_KEEP.with(|k| k.borrow_mut().take());
    let back = |i: usize| -> Vec<u32> {""", """    let n_cols = known.first().map_or(0, |(_, r)| r.len());
    let back = |i: usize| -> Vec<u32> {""")
rep("""        let n_cols = cols.len();
        let parallel = rows_poly.len() * n_cols > PAR_WORK;
        let tp2 = Instant::now();""", """        // v4 (F9): the pruned leading monomials were consumed by symbolic preprocessing
        PRUNE_DONE.with(|x| x.borrow_mut().clear());
        PRUNE_DONE_V.with(|x| x.borrow_mut().clear());
        let n_cols = cols.len();
        let parallel = rows_poly.len() * n_cols > PAR_WORK;
        let tp2 = Instant::now();""")

rep("""    let mut prune_redo = false;""", """    let mut prune_redo = false;
    let mut redo_at: Option<(usize, usize)> = None;""")
rep("""            if prune_on() {
                if let Some(r) = prune_rank {
                    if pivots.len() != r {
                        PRUNE_STATS.with(|c| { let mut v = c.get(); v.1 += 1; c.set(v); });
                        eprintln!("PRUNE redo: step {} rank {} != recorded {}", replay_step, pivots.len(), r);
                        // nothing of this step is in the basis yet: redo it with every trace row
                        replay_step -= 1;
                        prune_redo = true;
                        continue;
                    }
                } else if prune_active.is_none() {""", """            if prune_on() {
                if let Some((s0, r0)) = redo_at.take() {
                    eprintln!("PRUNE redo-full: step {} rank {} recorded {}", s0, pivots.len(), r0);
                }
                if let Some(r) = prune_rank {
                    if pivots.len() != r {
                        PRUNE_STATS.with(|c| { let mut v = c.get(); v.1 += 1; c.set(v); });
                        eprintln!("PRUNE redo: step {} rank {} != recorded {}", replay_step, pivots.len(), r);
                        // nothing of this step is in the basis yet: redo it with every trace row
                        redo_at = Some((replay_step, r));
                        replay_step -= 1;
                        prune_redo = true;
                        continue;
                    }
                    // v4 (F1): the pruned rows must lie in the span; else redo the step in full
                    if !prune_span_check(
                        packed.as_ref(),
                        &basis,
                        &alive,
                        &cols,
                        &sparse,
                        n_pair_rows,
                        &free_cols,
                        &rows,
                        &pivots,
                        &pruned_rows,
                        p,
                        replay_step,
                    ) {
                        SPAN_STATS.with(|c| { let mut v = c.get(); v.1 += 1; c.set(v); });
                        eprintln!("PRUNE spancheck redo: step {} rank {}", replay_step, r);
                        redo_at = Some((replay_step, r));
                        replay_step -= 1;
                        prune_redo = true;
                        continue;
                    }
                } else if prune_active.is_none() {""")

# replay ordinal (outer runs), keys the span-check stream
rep("""    trace: &F4Trace,
) -> F4Report {
    f4_with_arithmetic(
        input,
        n_vars,
        p,
        opts,
        arithmetic_mode(),
        TraceMode::Replay(trace),
    )
}""", """    trace: &F4Trace,
) -> F4Report {
    REPLAY_ORD.with(|c| c.set(c.get() + 1));
    f4_with_arithmetic(
        input,
        n_vars,
        p,
        opts,
        arithmetic_mode(),
        TraceMode::Replay(trace),
    )
}""")
open(fn, "w").write(s); print("ok")
