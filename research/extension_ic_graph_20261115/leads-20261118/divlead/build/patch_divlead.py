"""divlead: polynomial division over F_p without the product that cancels the leading term.

Active only with DIVLEAD=1. In FpRing::divrem every reduction step sets coef = lc(r) / lc(b) and subtracts
coef * b from r. Its top coefficient is lc(r) - coef * lc(b) = 0 exactly (lc(b) * lc(b)^-1 = 1 in F_p), so
the patched step computes only the deg(b) lower products and subtractions and writes the zero directly.
Every quotient and remainder is the same value; one product and one subtraction per step are not done.
Usage: python3 -I patch_divlead.py <mini23 dir>
"""
import sys

path = sys.argv[1] + "/src/cryptanalysis/jv_sieve.rs"
s = open(path).read()


def sub(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)


sub(
    """            q[shift] = coef;
            self.count(b.len() as u64);
            for (i, &bc) in b.iter().enumerate() {
                r[shift + i] = sm(r[shift + i], mm(coef, bc, self.p), self.p);
            }
            r = trim(r);""",
    """            q[shift] = coef;
            if divlead() {
                // divlead: r's top coefficient minus coef * lc(b) is zero exactly
                let db = b.len() - 1;
                self.count(db as u64);
                for (i, &bc) in b.iter().enumerate().take(db) {
                    r[shift + i] = sm(r[shift + i], mm(coef, bc, self.p), self.p);
                }
                debug_assert_eq!(r[shift + db], mm(coef, b[db], self.p), "the leading term cancels");
                r[shift + db] = 0;
            } else {
                self.count(b.len() as u64);
                for (i, &bc) in b.iter().enumerate() {
                    r[shift + i] = sm(r[shift + i], mm(coef, bc, self.p), self.p);
                }
            }
            r = trim(r);""",
)
sub(
    "impl FpRing {\n",
    """/// divlead: DIVLEAD=1, read once per process.
fn divlead() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("DIVLEAD").as_deref() == Ok("1"))
}
impl FpRing {
""",
)
open(path, "w").write(s)
