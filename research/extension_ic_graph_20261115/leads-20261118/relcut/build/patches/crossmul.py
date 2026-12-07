"""crossmul (CROSSMUL=1): remove the F_{p^2} inversion in the candidate peeling loop.

DEV, not frozen. Every result is [pcc:unverified].

In `candidate_with_screen0` (src/run50/jv_extension_deferred_pair_dlp.rs) each peeled base
abscissa x computes the ordinate y = -a(x)/c(x) and accepts it when y == +-b.y, which costs
one F_{p^2} inversion `f.inv(&den)` per base root. Since den = c(x) != 0 (checked just above),
  y == b.y      <=>  -a(x) == b.y * den
  y == f.neg(b.y) <=> -a(x) == f.neg(b.y) * den
so the sign is decided by one cross-multiplication and no inverse. The computed `sign` and the
`terms` pushed are identical, element for element, so the accepted relation set, the factor base
and the chain are byte-identical. This is exactly the no-inverse form `check_equation` already uses
to re-verify the same binding (a(x) + den*y == 0). bitop/v1 prices one field_inv at 2*bits(p)
field_mul (~20x a mul at p1009), so removing ~1.49M inversions on t0000 is a real algorithmic cut,
not an accounting change; it is paid by every candidate, including the ~69% later refused.

CROSSMUL unset reproduces the frozen peeling path verbatim (same ops, same counts) for PC0 identity.
Usage: python3 -I crossmul.py <mini23 dir>
"""
import sys

path = sys.argv[1] + "/src/run50/jv_extension_deferred_pair_dlp.rs"
s = open(path).read()


def sub(old, new):
    global s
    assert s.count(old) == 1, "crossmul anchor not unique/found:\n" + old
    s = s.replace(old, new)


# 1. once-per-process flag.
sub(
    "pub fn candidate(\n",
    "/// crossmul: CROSSMUL=1, read once per process (DEV).\n"
    "fn crossmul_on() -> bool {\n"
    "    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();\n"
    "    *ON.get_or_init(|| std::env::var(\"CROSSMUL\").as_deref() == Ok(\"1\"))\n"
    "}\n"
    "pub fn candidate(\n",
)

# 2. replace the sign computation. CROSSMUL unset keeps the original inversion path verbatim.
old = """        let y = f.neg(&f.mul(&remainder::eval(f, &a, b.x), &f.inv(&den)));
        let sign = if y == b.y {
            1
        } else if y == f.neg(&b.y) {
            -1
        } else {
            return Err("ordinate mismatch");
        };
        terms.push((i, sign));"""
new = """        let sign = if crossmul_on() {
            // crossmul: y = -a(x)/den, so y == +-b.y  <=>  -a(x) == +-b.y*den (no inverse).
            let lhs = f.neg(&remainder::eval(f, &a, b.x));
            let byden = f.mul(&b.y, &den);
            if lhs == byden {
                1
            } else if lhs == f.neg(&byden) {
                -1
            } else {
                return Err("ordinate mismatch");
            }
        } else {
            let y = f.neg(&f.mul(&remainder::eval(f, &a, b.x), &f.inv(&den)));
            if y == b.y {
                1
            } else if y == f.neg(&b.y) {
                -1
            } else {
                return Err("ordinate mismatch");
            }
        };
        terms.push((i, sign));"""
sub(old, new)

open(path, "w").write(s)
print("crossmul: candidate peeling inversion removed under CROSSMUL=1")
