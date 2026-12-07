# DEV v4 (apply after shadow.py): F4_BACKSKIP=1 enables backskip.py's back-substitution skip in every
# replay without any row pruning (F4_PRUNE unset). The skip needs no certification and no span check:
# rref32_deferred's back(i) reads only the forward rows known[i+1..], so every row it keeps is the same,
# and the rows it skips pivot on a pair row's leading monomial (an lcm column), which F4 discards. The
# shadow replay (PRUNE_OFF) turns it off too. Charged as in backskip.py (one word per free column).
import sys
fn = sys.argv[1]; s = open(fn).read()
def rep(a, b, cnt=1):
    global s
    assert s.count(a) == cnt, (a[:70], s.count(a)); s = s.replace(a, b)
rep("""pub fn prune_on() -> bool {""", """/// v4: back-substitution skip without pruning (F4_BACKSKIP=1).
pub fn backskip_on() -> bool {
    static B: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *B.get_or_init(|| {
        let on = std::env::var("F4_BACKSKIP").as_deref() == Ok("1");
        if on {
            eprintln!("BACKSKIP config: F4_BACKSKIP=1 F4_PRUNE={}", prune_cert());
        }
        on
    }) && !PRUNE_OFF.with(|c| c.get())
}
pub fn prune_on() -> bool {""")
rep("""if matches!(trace, TraceMode::Replay(_)) && prune_on() {
                            super::jv_bitops::words(free_cols.len() as u64);""", """if matches!(trace, TraceMode::Replay(_)) && (prune_on() || backskip_on()) {
                            super::jv_bitops::words(free_cols.len() as u64);""")
open(fn, "w").write(s); print("ok")
