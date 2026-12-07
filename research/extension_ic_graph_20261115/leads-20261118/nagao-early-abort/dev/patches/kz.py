# KZ prototype (dev): with NAGAO_KZ=1, every non-unit column of M_{x_n} is stored compressed
# (its zero entries skipped in the Krylov products). Same sums mod p, so the same sequence.
import sys
fn=sys.argv[1]; s=open(fn).read()
a="""                if 4 * nz > delta {
                    dense_pos.push(j);"""
b="""                if 4 * nz > delta && !kz_on() {
                    dense_pos.push(j);"""
assert s.count(a)==1; s=s.replace(a,b)
a="""fn lmark(name: &'static str) {"""
b="""fn kz_on() -> bool {
    static KZ: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *KZ.get_or_init(|| std::env::var("NAGAO_KZ").map(|v| v == "1").unwrap_or(false))
}
fn lmark(name: &'static str) {"""
assert s.count(a)==1; s=s.replace(a,b)
open(fn,"w").write(s); print("ok")
