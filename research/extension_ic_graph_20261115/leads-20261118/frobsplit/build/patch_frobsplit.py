#!/usr/bin/env python3
"""frobsplit: exact asserted edits to an assembled mini23 tree (argv[1]).

Active only with FROBSPLIT=1. In the quartic split, x^(p^2) and each attempt's
r^((p^2-1)/2) mod T are computed through the Frobenius columns x^(ip) mod T
instead of generic square-and-multiply. The residues are equal, so the split
report (x^p, x^(p^2), draws, gcds, factors) is unchanged.
"""
import sys, pathlib

root = pathlib.Path(sys.argv[1])

def edit(rel, old, new):
    f = root / rel
    s = f.read_text()
    assert s.count(old) == 1, (rel, old[:60])
    f.write_text(s.replace(old, new))

edit("src/cryptanalysis/jv_sieve.rs",
"""    /// Cantor–Zassenhaus on a monic `g` that is a product of distinct""",
"""    /// frobsplit: the Frobenius columns `x^{ip} mod m`, `i < deg m`, from `xp = x^p mod m`
    /// (even powers by squaring, odd ones by a product with `xp`).
    pub fn frob_cols_from(&self, xp: &[u64], m: &[u64]) -> Vec<FpPoly> {
        let n = fdeg(m) as usize;
        let mut cols: Vec<FpPoly> = Vec::with_capacity(n);
        cols.push(vec![1u64]);
        if n > 1 {
            cols.push(xp.to_vec());
        }
        for i in 2..n {
            let next = if i % 2 == 0 {
                self.rem(&self.sqr(&cols[i / 2]), m)
            } else {
                self.mulmod(&cols[i - 1], xp, m)
            };
            cols.push(next);
        }
        cols
    }
    /// frobsplit: `v^p mod m` from the columns, for `v` reduced mod `m`.
    pub fn frob_apply_from(&self, v: &[u64], cols: &[FpPoly], m: &[u64]) -> FpPoly {
        let n = fdeg(m) as usize;
        let mut next = vec![0u64; n];
        for (i, &c) in v.iter().enumerate() {
            if c == 0 {
                continue;
            }
            for (j, &w) in cols[i].iter().enumerate() {
                next[j] = am(next[j], mm(c, w, self.p), self.p);
            }
        }
        trim(next)
    }
    /// frobsplit: `r^((p^2-1)/2) mod m` as `(r^p * r)^((p-1)/2)`.
    pub fn half_p2_power(&self, r: &[u64], cols: &[FpPoly], m: &[u64]) -> FpPoly {
        let rr = trim(self.rem(r, m));
        let rp = self.frob_apply_from(&rr, cols, m);
        let t = self.mulmod(&rp, &rr, m);
        self.powmod(&t, (self.p as u128 - 1) / 2, m)
    }
    /// Cantor–Zassenhaus on a monic `g` that is a product of distinct""")

edit("src/run50/jv_quadratic_pair_relation.rs",
"""    let xp2 = ring.powmod(&xp, ring.p as u128, &normalized);""",
"""    let frob_cols = if std::env::var("FROBSPLIT").as_deref() == Ok("1") {
        Some(ring.frob_cols_from(&xp, &normalized))
    } else {
        None
    };
    let xp2 = match &frob_cols {
        Some(cols) => ring.frob_apply_from(&xp, cols, &normalized),
        None => ring.powmod(&xp, ring.p as u128, &normalized),
    };""")

edit("src/run50/jv_quadratic_pair_relation.rs",
"""        let powered = ring.powmod(&r, exponent, &normalized);""",
"""        let powered = match &frob_cols {
            Some(cols) => ring.half_p2_power(&r, cols, &normalized),
            None => ring.powmod(&r, exponent, &normalized),
        };""")
print("frobsplit patch applied")

# 2. G's distinct-degree factorisation: the same column build (even columns by squaring).
edit("src/cryptanalysis/jv_sieve.rs",
"""        // column i: x^{ip} mod z
        let mut cols: Vec<FpPoly> = Vec::with_capacity(n);
        let mut cur = vec![1u64];
        for _ in 0..n {
            cols.push(cur.clone());
            cur = self.mulmod(&cur, &xp, z);
        }""",
"""        // column i: x^{ip} mod z
        let cols: Vec<FpPoly> = if std::env::var("FROBSPLIT").as_deref() == Ok("1") {
            self.frob_cols_from(&xp, z)
        } else {
            let mut cols: Vec<FpPoly> = Vec::with_capacity(n);
            let mut cur = vec![1u64];
            for _ in 0..n {
                cols.push(cur.clone());
                cur = self.mulmod(&cur, &xp, z);
            }
            cols
        };""")
print("frobsplit column patch applied")
