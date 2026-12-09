# dev instrumentation patch for f4_fp.rs (descent round): the replay's
# reduction split into its two halves at the call sites —
#   REDUCE_OPS: the pair-row reducer pass (the count_ops(row_ops) sites in
#              the three arithmetic paths' reduce_pair_row closures)
#   RREF_OPS:   the rref echelon form of the surviving rows (a FIELD_OPS
#              snapshot difference around each path's rref match — the
#              global atomic, so the parallel rref workers' ops count)
# Uncharged bookkeeping only (the dev precedent: the nagao-early-abort
# lane's prof patches). The interreduction share is already instrumented
# (prof_f4.py's F4PROF) and the record puts it at 1% of the replay.
import sys

fn = sys.argv[1]
s = open(fn).read()


def rep(a, b, cnt=1):
    global s
    assert s.count(a) == cnt, (a, s.count(a))
    s = s.replace(a, b)


# S1: the counters + getters, after count_ops.
rep("""#[inline]
fn count_ops(n: usize) {
    FIELD_OPS.fetch_add(n as u64, AtomicOrdering::Relaxed);
    FIELD_OPS_THREAD.with(|c| c.set(c.get() + n as u64));
    // bitop/v1 (`jv_bitops`, off unless a study turns it on): one row
    // operation is a multiply-subtract
    super::jv_bitops::row_ops(n as u64);
}
""",
    """#[inline]
fn count_ops(n: usize) {
    FIELD_OPS.fetch_add(n as u64, AtomicOrdering::Relaxed);
    FIELD_OPS_THREAD.with(|c| c.set(c.get() + n as u64));
    // bitop/v1 (`jv_bitops`, off unless a study turns it on): one row
    // operation is a multiply-subtract
    super::jv_bitops::row_ops(n as u64);
}

// dev instrumentation (descent round): the reduction's two halves,
// attributed at the call sites.
pub static REDUCE_OPS: AtomicU64 = AtomicU64::new(0);
pub static RREF_OPS: AtomicU64 = AtomicU64::new(0);

pub fn reduce_ops_now() -> u64 {
    REDUCE_OPS.load(AtomicOrdering::Relaxed)
}

pub fn rref_ops_now() -> u64 {
    RREF_OPS.load(AtomicOrdering::Relaxed)
}
""")

# S2: the deferred path's reducer site.
rep("""                count_ops(row_ops);
                Some(
                    free_cols""",
    """                count_ops(row_ops);
                REDUCE_OPS.fetch_add(row_ops as u64, AtomicOrdering::Relaxed);
                Some(
                    free_cols""")

# S3: the narrow path's reducer site.
rep("""                count_ops(row_ops);
                Some(free_cols.iter().map(|&c| acc[c]).collect())
            };
            let reduced: Option<Vec<Vec<u32>>> = if parallel {""",
    """                count_ops(row_ops);
                REDUCE_OPS.fetch_add(row_ops as u64, AtomicOrdering::Relaxed);
                Some(free_cols.iter().map(|&c| acc[c]).collect())
            };
            let reduced: Option<Vec<Vec<u32>>> = if parallel {""")

# S4: the lazy path's early-return reducer site.
rep("""                    count_ops(row_ops);
                    return Some(free_cols.iter().map(|&c| fp.reduce(acc[c])).collect());""",
    """                    count_ops(row_ops);
                    REDUCE_OPS.fetch_add(row_ops as u64, AtomicOrdering::Relaxed);
                    return Some(free_cols.iter().map(|&c| fp.reduce(acc[c])).collect());""")

# S5: the lazy path's main reducer site.
rep("""                count_ops(row_ops);
                Some(free_cols.iter().map(|&c| acc[c]).collect())
            };
            // an in-step snapshot stands in for the reducer pass""",
    """                count_ops(row_ops);
                REDUCE_OPS.fetch_add(row_ops as u64, AtomicOrdering::Relaxed);
                Some(free_cols.iter().map(|&c| acc[c]).collect())
            };
            // an in-step snapshot stands in for the reducer pass""")

# S6: the deferred path's rref wrap.
rep("""                let piv = match &block_classes {
                    Some(cls) => {
                        rref_blocked(&mut rows, cls, |b| rref32_deferred(b, fp32, fp, deadline))
                    }
                    None => rref32_deferred(&mut rows, fp32, fp, deadline),
                };""",
    """                let rref_ops_0 = FIELD_OPS.load(AtomicOrdering::Relaxed);
                let piv = match &block_classes {
                    Some(cls) => {
                        rref_blocked(&mut rows, cls, |b| rref32_deferred(b, fp32, fp, deadline))
                    }
                    None => rref32_deferred(&mut rows, fp32, fp, deadline),
                };
                RREF_OPS.fetch_add(FIELD_OPS.load(AtomicOrdering::Relaxed) - rref_ops_0, AtomicOrdering::Relaxed);""")

# S7: the narrow path's rref wrap.
rep("""                let piv = match &block_classes {
                    Some(cls) => rref_blocked(&mut rows, cls, |b| rref32(b, fp32, deadline)),
                    None => rref32(&mut rows, fp32, deadline),
                };""",
    """                let rref_ops_0 = FIELD_OPS.load(AtomicOrdering::Relaxed);
                let piv = match &block_classes {
                    Some(cls) => rref_blocked(&mut rows, cls, |b| rref32(b, fp32, deadline)),
                    None => rref32(&mut rows, fp32, deadline),
                };
                RREF_OPS.fetch_add(FIELD_OPS.load(AtomicOrdering::Relaxed) - rref_ops_0, AtomicOrdering::Relaxed);""")

# S8: the lazy path's rref wrap.
rep("""                let piv = match &block_classes {
                    Some(cls) => rref_blocked(&mut rows, cls, |b| rref(b, fp, deadline)),""",
    """                let rref_ops_0 = FIELD_OPS.load(AtomicOrdering::Relaxed);
                let piv = match &block_classes {
                    Some(cls) => rref_blocked(&mut rows, cls, |b| rref(b, fp, deadline)),""")
rep("""                        rref_ckpt(&mut rows, fp, deadline, resume_arg, hook)
                    }
                };
                piv.map(|piv| (rows, piv))""",
    """                        rref_ckpt(&mut rows, fp, deadline, resume_arg, hook)
                    }
                };
                RREF_OPS.fetch_add(FIELD_OPS.load(AtomicOrdering::Relaxed) - rref_ops_0, AtomicOrdering::Relaxed);
                piv.map(|piv| (rows, piv))""")

open(fn, "w").write(s)
print("ok")