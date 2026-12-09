# dev experiment patch for f4_fp.rs (descent round): the reducer-length
# lever's potential — interreduce the reducer echelon basis (the RREF of
# the reducer set: same leading columns, same span, each row minimal at
# the other pivots). Identity: the pair-row remainders are the unique
# quotient representatives (an echelon-basis change does not move them),
# so the survivors, the pivots and the new basis rows are invariant — the
# engine's own echelon-split argument; the trace-mismatch gate and the
# descent outputs check it empirically. The experiment's own cost is
# charged via count_ops (honest accounting). Structure counters:
# IREDUCE_OPS (the interreduction's row-ops), RED_K / RED_TERMS_PRE /
# RED_TERMS_POST (the reducer structure per step, summed).
import sys

fn = sys.argv[1]
s = open(fn).read()


def rep(a, b, cnt=1):
    global s
    assert s.count(a) == cnt, (a[:60], s.count(a))
    s = s.replace(a, b)


# S1: the counters + getters, after the REDUCE_HITS getter.
rep("""pub fn reduce_hits_now() -> u64 {
    REDUCE_HITS.load(AtomicOrdering::Relaxed)
}
""",
    """pub fn reduce_hits_now() -> u64 {
    REDUCE_HITS.load(AtomicOrdering::Relaxed)
}

// dev experiment (descent round): the reducer interreduction's cost and
// the reducer structure.
pub static IREDUCE_OPS: AtomicU64 = AtomicU64::new(0);
pub static RED_K: AtomicU64 = AtomicU64::new(0);
pub static RED_TERMS_PRE: AtomicU64 = AtomicU64::new(0);
pub static RED_TERMS_POST: AtomicU64 = AtomicU64::new(0);

pub fn ireduce_ops_now() -> u64 {
    IREDUCE_OPS.load(AtomicOrdering::Relaxed)
}

pub fn red_k_now() -> u64 {
    RED_K.load(AtomicOrdering::Relaxed)
}

pub fn red_terms_pre_now() -> u64 {
    RED_TERMS_PRE.load(AtomicOrdering::Relaxed)
}

pub fn red_terms_post_now() -> u64 {
    RED_TERMS_POST.load(AtomicOrdering::Relaxed)
}

/// Dev experiment: the RREF of the reducer set. The reducers are echelon
/// (distinct leading columns, ascending); processing them from the
/// rightmost pivot leftward, each reducer's terms at the other (already
/// reduced) pivots are eliminated by subtracting multiples of those
/// reducers — a single pass, because an already-reduced reducer carries no
/// term at any pivot, so the eliminations add no term at a pivot. The
/// leading columns and the span are invariant. Charged via count_ops.
fn interreduce_reducers_dev(reducers: &mut [Vec<(u32, u64)>], p: u64) {
    use std::collections::BTreeMap;
    let k = reducers.len();
    if k < 2 {
        return;
    }
    let mut rows: Vec<BTreeMap<u32, u64>> =
        reducers.iter().map(|r| r.iter().cloned().collect()).collect();
    let mut pivot_of: BTreeMap<u32, usize> = BTreeMap::new();
    for (i, r) in rows.iter().enumerate() {
        if let Some((&c, _)) = r.iter().next() {
            pivot_of.insert(c, i);
        }
    }
    let mut ops = 0usize;
    for i in (0..k).rev() {
        let pivot_cols: Vec<u32> = rows[i]
            .keys()
            .cloned()
            .filter(|&c| matches!(pivot_of.get(&c), Some(&j) if j > i))
            .collect();
        for col in pivot_cols {
            let j = pivot_of[&col];
            let v = rows[i][&col];
            if v == 0 {
                continue;
            }
            let lead = *rows[j].iter().next().unwrap().1;
            let factor = (v as u128 * invmod(lead, p) as u128) % p as u128;
            if factor == 0 {
                continue;
            }
            let neg = (p as u128 - factor) % p as u128;
            let rj: Vec<(u32, u64)> = rows[j].iter().cloned().collect();
            for (cc, cv) in rj {
                let e = rows[i].entry(cc).or_insert(0);
                *e = (*e as u128 + neg * (cv as u128) % p as u128) as u64;
                if *e == 0 {
                    rows[i].remove(&cc);
                }
                ops += 1;
            }
            ops += 1;
        }
    }
    for (i, r) in rows.iter().enumerate() {
        reducers[i] = r.iter().map(|(&c, &v)| (c, v)).collect();
    }
    count_ops(ops);
}
""")

# S2: the call site — interreduce at the split, with the structure counters.
rep("""        let (pair_rows, reducers) = sparse.split_at(n_pair_rows);
        const NONE: u32 = u32::MAX;
        let mut reducer_at = vec![NONE; n_cols];
        for (k, r) in reducers.iter().enumerate() {
            reducer_at[r[0].0 as usize] = k as u32;
        }
""",
    """        let (pair_rows, reducers) = sparse.split_at(n_pair_rows);
        // dev experiment (descent round): the reducer interreduction —
        // the reducer-length lever's potential, measured with its own
        // charged cost. See interreduce_reducers_dev's comment.
        let ired0 = FIELD_OPS.load(AtomicOrdering::Relaxed);
        let red_terms_pre: u64 = reducers.iter().map(|r| r.len() as u64).sum();
        let red_k = reducers.len() as u64;
        interreduce_reducers_dev(reducers, p);
        IREDUCE_OPS.fetch_add(FIELD_OPS.load(AtomicOrdering::Relaxed) - ired0, AtomicOrdering::Relaxed);
        RED_K.fetch_add(red_k, AtomicOrdering::Relaxed);
        RED_TERMS_PRE.fetch_add(red_terms_pre, AtomicOrdering::Relaxed);
        RED_TERMS_POST.fetch_add(reducers.iter().map(|r| r.len() as u64).sum(), AtomicOrdering::Relaxed);
        const NONE: u32 = u32::MAX;
        let mut reducer_at = vec![NONE; n_cols];
        for (k, r) in reducers.iter().enumerate() {
            reducer_at[r[0].0 as usize] = k as u32;
        }
""")

open(fn, "w").write(s)
print("ok")