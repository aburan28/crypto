#!/usr/bin/env python3
"""SHAREDBFAST=1: A's SharedBFast base-restricted rho pre-multiplication
(cube-root goal 3, cut C3; lineage-map/PROTOCOL.md H3).

Ports A's SharedBFast (src/cryptanalysis/jv_sieve_fast_m9.rs:959) into the
assembled chainB tree's sieve: the product N(B)(x)·rho(x) is pre-multiplied
once per multi-line B at the base abscissae (shared_for_b_fast), hoisting
the per-line `mm(n4, rho[x], p)` out of the per-line loop (the exact
multiplication the frozen per-line path charges at jv_sieve.rs's base step,
`let r = mm(n4, setup.rho[x as usize], p); cost.muls += 1;`).

The mechanism is a pure computation optimization:

- the product values are identical (the same mm on the same inputs — the
  shared arrays are built from lines[0], and the lines of one B share
  P₃/N(B), so the per-B product is valid for every line of the B — A's
  SharedBFast argument); the hit sets, the relations, the kernel and every
  output are byte-identical (the IDENTITY gate checks this per target);
- the charge moves, it does not vanish: the build's products are charged
  by mm()'s hook (the same primitive the per-line path charged with), plus
  the base test (one word per x) and the r_base stores (two words per base
  abscissa, matching shared_for_b's store convention); the per-line path
  loses the product and its mirror counter;
- with the flag off, `r_base` is empty and the original path runs with the
  same charges (the flag-off path is behaviourally inert).

The cut applies only where the shared mechanism already fires (multi-line
B's, `found.len() >= 2`); single-line B's keep the per-line path exactly.

Usage: python3 -I patch_sharedbfast.py <mini23 dir>
"""
import sys

root = sys.argv[1]
sieve = root + "/src/cryptanalysis/jv_sieve.rs"
driver = root + "/src/run50/jv_extension_deferred_pair_dlp.rs"


def sub(path, old, new):
    s = open(path).read()
    assert s.count(old) == 1, f"{path}: anchor not unique/found: {old[:70]!r}"
    open(path, "w").write(s.replace(old, new))


# S1: the SharedB struct carries the pre-multiplied product (empty = off).
sub(sieve,
    """pub struct SharedB {
    re: Vec<u64>,
    n4: Vec<u64>,
}
""",
    """pub struct SharedB {
    re: Vec<u64>,
    n4: Vec<u64>,
    /// C3 (SHAREDBFAST=1): `N(B)(x)·rho(x)` pre-multiplied at the base
    /// abscissae once per multi-line B (A's SharedBFast,
    /// jv_sieve_fast_m9.rs:959). Empty = the mechanism is off and the
    /// per-line product path runs with its original charges.
    r_base: Vec<u64>,
}
""")

# S2: the original build leaves the product empty.
sub(sieve,
    """    SharedB {
        re: value_array(ring, &line.p3, adds),
        n4: value_array(ring, &line.p4, adds),
    }
}
""",
    """    SharedB {
        re: value_array(ring, &line.p3, adds),
        n4: value_array(ring, &line.p4, adds),
        r_base: Vec::new(),
    }
}

/// C3 (cube-root goal 3, cut C3; PROTOCOL.md H3): A's SharedBFast — the
/// product `N(B)(x)·rho(x)` pre-multiplied at the base abscissae once per
/// multi-line B, hoisted out of the per-line loop. The products are charged
/// by `mm()`'s hook (the same primitive the per-line path charged with);
/// the base test (one word per x) and the `r_base` stores (two words per
/// base abscissa, shared_for_b's store convention) are charged as word
/// work. The values are the per-line path's values (the lines of one B
/// share P₃/N(B), so the per-B product is valid for every line).
pub fn shared_for_b_fast(
    ring: &FpRing,
    line: &Line,
    setup: &SieveSetup,
    adds: &mut u64,
) -> SharedB {
    let mut sh = shared_for_b(ring, line, adds);
    let p = ring.p;
    let pu = p as usize;
    let mut rb = vec![0u64; pu];
    let mut n = 0u64;
    for x in 0..pu {
        if setup.in_base[x] {
            rb[x] = mm(sh.n4[x], setup.rho[x], p);
            n += 1;
        }
    }
    super::jv_bitops::words(p + 2 * n);
    sh.r_base = rb;
    sh
}
""")

# S3: the per-line base step reads the product when it is built.
sub(sieve,
    """            let a = t2[0];
            let (re, n4) = match shared {
                Some(sh) => {
                    cost.shared_reads += 2;
                    (sh.re[x as usize], sh.n4[x as usize])
                }
                None => (t3[0], t4[0]),
            };
            let r = mm(n4, setup.rho[x as usize], p);
            cost.muls += 1;
""",
    """            let a = t2[0];
            // C3 (SHAREDBFAST=1): with r_base built (shared_for_b_fast), the
            // line reads N(B)(x)·rho(x) directly — the product was hoisted
            // to the per-B build. With r_base empty the original path runs
            // with the same charges.
            let (re, r) = match shared {
                Some(sh) if !sh.r_base.is_empty() => {
                    cost.shared_reads += 2;
                    (sh.re[x as usize], sh.r_base[x as usize])
                }
                Some(sh) => {
                    cost.shared_reads += 2;
                    cost.muls += 1;
                    (sh.re[x as usize], mm(sh.n4[x as usize], setup.rho[x as usize], p))
                }
                None => {
                    cost.muls += 1;
                    (t3[0], mm(t4[0], setup.rho[x as usize], p))
                }
            };
""")

# S4: the driver's flag + the build site.
sub(driver,
    """/// Cold full-base collection, checked homogeneous kernel, verified Nagao
/// descents and protected affine target solve. Spec.d is never read.
pub fn run_extension_deferred_pair_dlp_on(""",
    """// ── C3 (cube-root goal 3, cut C3; PROTOCOL.md H3) ─────────────────────────
// A's SharedBFast base-restricted rho pre-multiplication: N(B)(x)·rho(x)
// hoisted from the per-line loop to the per-B build for the multi-line B's
// (where the shared mechanism already fires).

fn sharedbfast() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("SHAREDBFAST").is_ok_and(|v| v == "1"))
}

/// Cold full-base collection, checked homogeneous kernel, verified Nagao
/// descents and protected affine target solve. Spec.d is never read.
pub fn run_extension_deferred_pair_dlp_on(""")

sub(driver,
    """            let shared = if found.len() >= 2 {
                Some(sieve::shared_for_b(&ring, &found[0], &mut 0))
            } else {
                None
            };
""",
    """            // C3 (SHAREDBFAST=1): the multi-line B's get the pre-multiplied
            // product (shared_for_b_fast); the flag-off path is the original
            // build. The build's products are charged by mm()'s hook inside
            // the relations phase (the same phase the per-line products were
            // charged in).
            let shared = if found.len() >= 2 {
                if sharedbfast() {
                    Some(sieve::shared_for_b_fast(&ring, &found[0], config.setup(), &mut 0))
                } else {
                    Some(sieve::shared_for_b(&ring, &found[0], &mut 0))
                }
            } else {
                None
            };
""")

print("sharedbfast patch applied")