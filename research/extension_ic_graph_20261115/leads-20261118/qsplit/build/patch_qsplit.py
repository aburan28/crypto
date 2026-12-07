"""qsplit: two identity-preserving changes to the F_p polynomial arithmetic of relation collection.
QSPLIT=1: in the quartic split, t = r^(p+1) mod Q (Q a product of two irreducible quadratics) is an F_p
constant modulo each factor, so t^2 = s t - n (mod Q) for s, n in F_p. s and n are read off t^2 mod Q and
the relation is checked exactly; t^((p-1)/2) is then computed in F_p[T]/(T^2 - sT + n) and returned as
A t + B, the same polynomial as before. If t is constant or the check fails, the original powering runs.
DEGSKIP=1: in line enumeration, after the known roots and quadratics are divided out, every factor of the
rest z has degree >= 3. If no target degree is a + 2b + t (a <= #roots, b <= #quadratics, t in {0, deg z}
or 3..=deg z - 3), no divisor of a target degree exists, no line is produced and no random draw is made;
the Frobenius and distinct-degree search on z are skipped and the coarse factors returned.
Usage: python3 -I patch_qsplit.py <mini23 dir>"""
import sys

path = sys.argv[1] + "/src/cryptanalysis/jv_sieve.rs"
s = open(path).read()


def sub(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)


sub("""fn quadtab() -> bool {""", """fn qsplit() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("QSPLIT").is_ok_and(|v| v == "1"))
}
fn degskip() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("DEGSKIP").is_ok_and(|v| v == "1"))
}
fn quadtab() -> bool {""")
sub("""        let t = self.mulmod(&rp, &rr, m);
        self.powmod(&t, (self.p as u128 - 1) / 2, m)
    }""", """        let t = self.mulmod(&rp, &rr, m);
        if qsplit() {
            if let Some(v) = self.pow_in_quadratic_subalgebra(&t, (self.p as u128 - 1) / 2, m) {
                return v;
            }
        }
        self.powmod(&t, (self.p as u128 - 1) / 2, m)
    }
    /// qsplit: `t^e mod m` for a `t` with `t^2 = s t - n (mod m)`, by powering in `F_p[T]/(T^2 - sT + n)`.
    /// `None` (the caller falls back) if `t` is constant or the relation does not hold exactly.
    pub fn pow_in_quadratic_subalgebra(&self, t: &[u64], mut e: u128, m: &[u64]) -> Option<FpPoly> {
        let p = self.p;
        let t = trim(self.rem(t, m));
        let d = fdeg(&t);
        if d <= 0 {
            return None;
        }
        let t2 = self.rem(&self.sqr(&t), m);
        let lc_inv = self.inv(t[d as usize]);
        let s = mm(*t2.get(d as usize).unwrap_or(&0), lc_inv, p);
        let n = sm(mm(s, t[0], p), *t2.first().unwrap_or(&0), p);
        let rhs = self.sub(&self.scale(&t, s), &[n]);
        super::jv_bitops::words((t2.len() + rhs.len()) as u64);
        if trim(t2) != trim(rhs) {
            return None;
        }
        // (a, b) stands for a T + b, with T^2 = s T - n
        let mul = |x: (u64, u64), y: (u64, u64)| -> (u64, u64) {
            let aa = mm(x.0, y.0, p);
            let a = am(am(mm(aa, s, p), mm(x.0, y.1, p), p), mm(x.1, y.0, p), p);
            let b = sm(mm(x.1, y.1, p), mm(aa, n, p), p);
            (a, b)
        };
        let mut acc = (0u64, 1u64);
        let mut base = (1u64, 0u64);
        while e > 0 {
            if e & 1 == 1 {
                acc = mul(acc, base);
            }
            e >>= 1;
            if e > 0 {
                base = mul(base, base);
            }
        }
        Some(trim(self.add(&self.scale(&t, acc.0), &[acc.1])))
    }""")
sub("""        // no factor of degree 1 or 2 is left: degree 3 to 5 is irreducible
        let mut cols: Vec<FpPoly> = Vec::new();
        if fdeg(&z) >= 6 {""", """        // degskip: every factor of z has degree >= 3, so a divisor of z has degree 0, n or 3..=n-3; if no
        // target is a + 2b + t (a <= #roots, b <= #quadratics, t such a degree) there is no divisor of a
        // target degree, no line and (`need` stays false) no random draw: return the coarse factors.
        if degskip() && fdeg(&z) >= 6 {
            let n = fdeg(&z) as usize;
            let (r, q) = (roots.len(), quads.len());
            super::jv_bitops::words((targets.len() * (r + 1) * (q + 1)) as u64);
            let feasible = targets.iter().any(|&k| {
                (0..=r).any(|a| {
                    (0..=q).any(|b| {
                        let s = a + 2 * b;
                        s <= k && {
                            let t = k - s;
                            t == 0 || t == n || (t >= 3 && t + 3 <= n)
                        }
                    })
                })
            });
            if !feasible {
                for (g, _) in groups {
                    out.push((g, 1));
                }
                out.push((z, 1));
                return out;
            }
        }
        // no factor of degree 1 or 2 is left: degree 3 to 5 is irreducible
        let mut cols: Vec<FpPoly> = Vec::new();
        if fdeg(&z) >= 6 {""")
open(path, "w").write(s)
print("qsplit patch applied")
