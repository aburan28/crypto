# DEV v4 (apply after spancheck.py): per-replay reduced-basis hashes and the shadow replay (REDTEAM F1).
# F4_BASIS_HASH=<file>: every outer f4_replay appends one TSV line
#   ord  pruned  rank_redos  span_checks  span_redos  basis_fnv64  shadow_fnv64|-
# where basis_fnv64 is FNV-1a 64 over the returned basis (count, then per polynomial its length and every
# term's exponents and coefficient, little-endian) and the trace_mismatch/inconsistent/timed_out flags.
# F4_PRUNE_SHADOW=1 (needs F4_BASIS_HASH): before each outer replay, the same replay is run once more
# with pruning off (PRUNE_OFF), uncounted (jv_bitops disabled for its duration, the F4 field/native
# counters restored after it), and its hash is the last column. A pruned replay whose two hashes differ
# refutes exactness on that residual. Hashing and the shadow are native diagnostics only: they charge
# nothing, and the outer replay (whose ordinal keys the span-check stream) is the counted one.
import sys
fn = sys.argv[1]; s = open(fn).read()
def rep(a, b, cnt=1):
    global s
    assert s.count(a) == cnt, (a[:70], s.count(a)); s = s.replace(a, b)

rep("""    trace: &F4Trace,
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
}""", """    trace: &F4Trace,
) -> F4Report {
    let hash_out = basis_hash_path();
    let shadow = hash_out.is_some() && std::env::var("F4_PRUNE_SHADOW").as_deref() == Ok("1");
    let sh = shadow.then(|| shadow_replay(input, n_vars, p, opts, trace));
    let st0 = (PRUNE_STATS.with(|c| c.get()), SPAN_STATS.with(|c| c.get()));
    REPLAY_ORD.with(|c| c.set(c.get() + 1));
    let r = f4_with_arithmetic(
        input,
        n_vars,
        p,
        opts,
        arithmetic_mode(),
        TraceMode::Replay(trace),
    );
    if let Some(path) = hash_out {
        let (ps, ss) = (PRUNE_STATS.with(|c| c.get()), SPAN_STATS.with(|c| c.get()));
        let line = format!(
            "{}\\t{}\\t{}\\t{}\\t{}\\t{:016x}\\t{}\\n",
            REPLAY_ORD.with(|c| c.get()),
            ps.0 - st0.0 .0,
            ps.1 - st0.0 .1,
            ss.0 - st0.1 .0,
            ss.1 - st0.1 .1,
            basis_hash(&r),
            sh.map_or("-".to_string(), |h| format!("{h:016x}"))
        );
        use std::io::Write;
        let mut f = std::fs::OpenOptions::new().create(true).append(true).open(path).expect("F4_BASIS_HASH: open");
        f.write_all(line.as_bytes()).expect("F4_BASIS_HASH: write");
    }
    r
}

fn basis_hash_path() -> Option<&'static str> {
    static P: std::sync::OnceLock<Option<String>> = std::sync::OnceLock::new();
    P.get_or_init(|| std::env::var("F4_BASIS_HASH").ok().filter(|v| !v.is_empty())).as_deref()
}

/// FNV-1a 64 over the report's basis and its outcome flags (native, uncharged).
fn basis_hash(r: &F4Report) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |x: u64| {
        for b in x.to_le_bytes() {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    };
    eat(u64::from(r.trace_mismatch) | u64::from(r.inconsistent) << 1 | u64::from(r.timed_out) << 2);
    eat(r.basis.len() as u64);
    for f in &r.basis {
        eat(f.len() as u64);
        for (e, c) in f {
            for &x in e {
                eat(u64::from(x));
            }
            eat(*c);
        }
    }
    h
}

/// The same replay with pruning off and nothing counted; its basis hash.
fn shadow_replay(input: &[Poly], n_vars: usize, p: u64, opts: &F4Options, trace: &F4Trace) -> u64 {
    let on = super::jv_bitops::enabled();
    let fo_t = FIELD_OPS_THREAD.with(|c| c.get());
    let (fo, no, ns, nm) = (
        FIELD_OPS.load(AtomicOrdering::Relaxed),
        NATIVE_OPS.load(AtomicOrdering::Relaxed),
        NATIVE_STAIR.load(AtomicOrdering::Relaxed),
        NORM_OPS.load(AtomicOrdering::Relaxed),
    );
    PROF_SAVE
    super::jv_bitops::enable(false);
    PRUNE_OFF.with(|c| c.set(true));
    let r = f4_with_arithmetic(input, n_vars, p, opts, arithmetic_mode(), TraceMode::Replay(trace));
    PRUNE_OFF.with(|c| c.set(false));
    super::jv_bitops::enable(on);
    FIELD_OPS_THREAD.with(|c| c.set(fo_t));
    FIELD_OPS.fetch_sub(FIELD_OPS.load(AtomicOrdering::Relaxed) - fo, AtomicOrdering::Relaxed);
    NATIVE_OPS.fetch_sub(NATIVE_OPS.load(AtomicOrdering::Relaxed) - no, AtomicOrdering::Relaxed);
    NATIVE_STAIR.fetch_sub(NATIVE_STAIR.load(AtomicOrdering::Relaxed) - ns, AtomicOrdering::Relaxed);
    NORM_OPS.fetch_sub(NORM_OPS.load(AtomicOrdering::Relaxed) - nm, AtomicOrdering::Relaxed);
    PROF_RESTORE
    basis_hash(&r)
}""")
# the dev tree's profiling hook (nagao-early-abort prof_f4.py), when present, is kept as the outer run left it
prof = "pub static F4PROF" in s
s = s.replace("    PROF_SAVE\n", "    let prof = F4PROF.with(|x| x.borrow().clone());\n" if prof else "")
s = s.replace("    PROF_RESTORE\n", "    F4PROF.with(|x| *x.borrow_mut() = prof);\n" if prof else "")
open(fn, "w").write(s); print("ok")
