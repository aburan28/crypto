# DEV prototype for f4_fp.rs: replay without the trace's dead pair rows (F4_PRUNE=K).
# A pair row of a replayed step is dead when it reduces to zero in the step's RREF
# (it lies in the span of the rows before it). After K unpruned replays that match
# the trace and agree on every step's live-row mask and rank, later replays drop the
# dead rows. Each pruned step must reach the recorded rank; otherwise the replay is
# a mismatch and finishes as the existing full F4 run. Same row space => same RREF
# => same basis. All bookkeeping is charged as word ops. Apply after stepstat.py.
import sys
fn=sys.argv[1]; s=open(fn).read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)==cnt,(a[:70],s.count(a)); s=s.replace(a,b)
rep("""fn stepstat_n() -> usize {""","""/// dev (F4_PRUNE): per trace, the live-row masks of its steps
pub struct PruneState {
    pub rows: Vec<Vec<(usize, Vec<u32>)>>,
    pub steps: Vec<(Vec<bool>, usize)>,
    pub builds: usize,
    pub broken: bool,
}
thread_local! {
    pub static PRUNE: std::cell::RefCell<std::collections::HashMap<usize, PruneState>> = std::cell::RefCell::new(std::collections::HashMap::new());
    /// dead source rows (indices into the rows given) of the last `rref32_deferred`
    pub static RREF_DEAD: std::cell::RefCell<Vec<usize>> = const { std::cell::RefCell::new(Vec::new()) };
    /// dev counters: (pruned replays, rank fallbacks, certification replays)
    pub static PRUNE_STATS: std::cell::Cell<(u64, u64, u64)> = const { std::cell::Cell::new((0, 0, 0)) };
}
pub fn prune_cert() -> usize {
    static N: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *N.get_or_init(|| std::env::var("F4_PRUNE").ok().and_then(|v| v.parse().ok()).unwrap_or(0))
}
/// The masks to use for this trace, if certified (charged: one word per compared entry).
fn prune_masks(t: &F4Trace) -> Option<Vec<(Vec<bool>, usize)>> {
    if prune_cert() == 0 {
        return None;
    }
    let key = t as *const F4Trace as usize;
    PRUNE.with(|m| {
        let mut m = m.borrow_mut();
        let st = m.get_mut(&key)?;
        // the address may have been reused by another trace: compare the rows
        let w: u64 = t.steps.iter().map(|s| s.rows.iter().map(|(_, e)| 1 + e.len() as u64).sum::<u64>()).sum();
        super::jv_bitops::words(w);
        let same = st.rows.len() == t.steps.len() && st.rows.iter().zip(&t.steps).all(|(a, b)| *a == b.rows);
        if !same {
            m.remove(&key);
            return None;
        }
        (!st.broken && st.builds >= prune_cert()).then(|| st.steps.clone())
    })
}
fn prune_commit(t: &F4Trace, pending: &[(Vec<bool>, usize)]) {
    if prune_cert() == 0 || pending.len() != t.steps.len() {
        return;
    }
    let key = t as *const F4Trace as usize;
    super::jv_bitops::words(pending.iter().map(|(m, _)| m.len() as u64 + 1).sum());
    PRUNE.with(|m| {
        let mut m = m.borrow_mut();
        let st = m.entry(key).or_insert_with(|| PruneState {
            rows: t.steps.iter().map(|s| s.rows.clone()).collect(),
            steps: pending.to_vec(),
            builds: 0,
            broken: false,
        });
        if st.steps.as_slice() == pending {
            st.builds += 1;
        } else {
            st.broken = true;
        }
    });
    PRUNE_STATS.with(|c| { let mut v = c.get(); v.2 += 1; c.set(v); });
}
fn stepstat_n() -> usize {""")
# rref32_deferred: dead source rows
rep("""    let mut known: Vec<(usize, Vec<u32>)> = Vec::new();
    let sources = std::mem::take(rows);
    let chunk_rows = if parallel { DEFERRED_CHUNK } else { 1 };
    for chunk in sources.chunks(chunk_rows) {""","""    let mut known: Vec<(usize, Vec<u32>)> = Vec::new();
    let sources = std::mem::take(rows);
    let chunk_rows = if parallel { DEFERRED_CHUNK } else { 1 };
    RREF_DEAD.with(|d| d.borrow_mut().clear());
    let mut base = 0usize;
    for chunk in sources.chunks(chunk_rows) {""")
rep("""        let known_before = known.len();
        for (acc, pending) in reduced.iter_mut() {
            if known.len() > known_before {
                // chunk-mates became pivots: clear them, and whatever
                // earlier pivot columns they re-dirtied
                reduce_lazy_by(acc, &known, fp, simd, pending);
            }
            let mut row: Vec<u32> = acc.iter().map(|&v| fp.reduce(v) as u32).collect();
            let Some(c) = row.iter().position(|&v| v != 0) else {
                continue;
            };""","""        let known_before = known.len();
        for (kk, (acc, pending)) in reduced.iter_mut().enumerate() {
            if known.len() > known_before {
                // chunk-mates became pivots: clear them, and whatever
                // earlier pivot columns they re-dirtied
                reduce_lazy_by(acc, &known, fp, simd, pending);
            }
            let mut row: Vec<u32> = acc.iter().map(|&v| fp.reduce(v) as u32).collect();
            let Some(c) = row.iter().position(|&v| v != 0) else {
                RREF_DEAD.with(|d| d.borrow_mut().push(base + kk));
                continue;
            };""")
rep("""            let at = known.partition_point(|(pc, _)| *pc < c);
            known.insert(at, (c, row));
        }
    }""","""            let at = known.partition_point(|(pc, _)| *pc < c);
            known.insert(at, (c, row));
        }
        base += chunk.len();
    }""")
# replay row selection
rep("""        let d;
        let mut selected_len = 0usize;
        if let TraceMode::Replay(t) = &trace {
            // the recorded useful rows of this step stand in for the pairs
            let step = &t.steps[replay_step];
            replay_step += 1;""","""        let d;
        let mut selected_len = 0usize;
        let mut src_pos: Vec<usize> = Vec::new();
        let mut pruned_rows: Vec<(usize, Vec<u32>)> = Vec::new();
        let mut prune_rank: Option<usize> = None;
        if let TraceMode::Replay(t) = &trace {
            if replay_step == 0 && prune_cert() > 0 {
                prune_active = prune_masks(t);
            }
            // the recorded useful rows of this step stand in for the pairs
            let step = &t.steps[replay_step];
            let mask = prune_active.as_ref().and_then(|v| v.get(replay_step)).cloned();
            prune_rank = mask.as_ref().map(|(_, r)| *r);
            replay_step += 1;""")
rep("""            for (idx, m) in &step.rows {
                if *idx >= basis.len() {""","""            for (jpos, (idx, m)) in step.rows.iter().enumerate() {
                if let Some((mk, _)) = &mask {
                    if !mk[jpos] {
                        pruned_rows.push((*idx, m.clone()));
                        continue;
                    }
                }
                if *idx >= basis.len() {""")
rep("""                if seen.insert((*idx, m.clone())) {
                    rows_poly.push((*idx, m.clone()));
                }
            }
        } else {""","""                if seen.insert((*idx, m.clone())) {
                    rows_poly.push((*idx, m.clone()));
                    src_pos.push(jpos);
                }
            }
        } else {""")
# declare prune_active and pending masks before the loop
rep("""    let mut replay_step = 0usize;
    let mut mismatch = false;""","""    let mut replay_step = 0usize;
    let mut mismatch = false;
    let mut prune_active: Option<Vec<(Vec<bool>, usize)>> = None;
    let mut prune_pending: Vec<(Vec<bool>, usize)> = Vec::new();""")
# input_lm: the pruned rows' leading monomials
rep("""        let mut input_lm = vec![false; n_cols];
        for r in &sparse {
            input_lm[r[0].0 as usize] = true;
        }""","""        let mut input_lm = vec![false; n_cols];
        for r in &sparse {
            input_lm[r[0].0 as usize] = true;
        }
        // a pruned row's leading monomial is still an lcm column (not a new pivot)
        for (idx, m) in &pruned_rows {
            if *idx >= basis.len() {
                continue;
            }
            let lm: Vec<u32> = basis[*idx][0].0.iter().zip(m).map(|(x, y)| x + y).collect();
            super::jv_bitops::words(u64::from(usize::BITS - n_cols.leading_zeros()) + 1);
            if let Ok(k) = cols.binary_search_by(|c| cmp_monomial(&lm, c, ord)) {
                input_lm[k] = true;
            }
        }""")
# after the step: masks, rank check
rep("""        match &mut trace {
            TraceMode::Record(t) => {
                // the pair rows that the new pivots are combinations of""","""        if let TraceMode::Replay(t) = &trace {
            if prune_cert() > 0 {
                if let Some(r) = prune_rank {
                    if pivots.len() != r {
                        PRUNE_STATS.with(|c| { let mut v = c.get(); v.1 += 1; c.set(v); });
                        mismatch = true;
                        trace = TraceMode::Off;
                    }
                } else if prune_active.is_none() {
                    let dead = RREF_DEAD.with(|x| x.borrow().clone());
                    let retained: Vec<usize> = (0..n_pair_rows).filter(|&i| useful.get(i).copied().unwrap_or(false)).collect();
                    let mut live = vec![false; n_pair_rows];
                    for &i in &retained { live[i] = true; }
                    for &x in &dead { if let Some(&i) = retained.get(x) { live[i] = false; } }
                    let mut mk = vec![false; t.steps[replay_step - 1].rows.len()];
                    for (i, &jp) in src_pos.iter().enumerate() { if live[i] { mk[jp] = true; } }
                    super::jv_bitops::words(n_pair_rows as u64 + dead.len() as u64);
                    prune_pending.push((mk, pivots.len()));
                }
            }
        }
        match &mut trace {
            TraceMode::Record(t) => {
                // the pair rows that the new pivots are combinations of""")
rep("""                    (true, Some(count)) => {
                        staircase_at_stop = Some(count);
                        break;
                    }""","""                    (true, Some(count)) => {
                        staircase_at_stop = Some(count);
                        if prune_active.is_some() {
                            PRUNE_STATS.with(|c| { let mut v = c.get(); v.0 += 1; c.set(v); });
                        } else if !mismatch {
                            prune_commit(t, &prune_pending);
                        }
                        break;
                    }""")
rep("""            if let Some(count) = staircase_at_most(&lms, n_vars, bound) {
                staircase_at_stop = Some(count);
                if let TraceMode::Record(t) = &mut trace {
                    t.stopped = true;
                }
                break;
            }""","""            if let Some(count) = staircase_at_most(&lms, n_vars, bound) {
                staircase_at_stop = Some(count);
                if let TraceMode::Replay(t) = &trace {
                    if prune_active.is_some() {
                        PRUNE_STATS.with(|c| { let mut v = c.get(); v.0 += 1; c.set(v); });
                    } else if !mismatch && replay_step == t.steps.len() {
                        prune_commit(t, &prune_pending);
                    }
                }
                if let TraceMode::Record(t) = &mut trace {
                    t.stopped = true;
                }
                break;
            }""")
open(fn,"w").write(s); print("ok")
