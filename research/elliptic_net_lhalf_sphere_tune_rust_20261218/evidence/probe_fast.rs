// Scratch profiling probe (NOT landed): fast path only.
//
// Runs exactly the ledger's fast-path computation for the F8191 instance of
// `fast_ledger_p8191` (Params::from_n(16), odd_order_instance with the test
// seed, q = [3141 % r] P), then loops recover_order(.., false) + search_log
// so `perf record` sees the fast path instead of the merged sphere grid.
//
// Build:
//   rustc --edition 2021 -C opt-level=3 -g -o probe_fast probe_fast.rs
// Run:
//   ./probe_fast <iterations>
//
// The instance construction helpers below are copied verbatim from
// src/cryptanalysis/elliptic_net_lhalf/fast_tests.rs (private test helpers).

#[path = "/home/adamburan/work/crypto-ecdlp-net-lhalf-i1i2-20261217/src/cryptanalysis/elliptic_net_lhalf.rs"]
mod enl;

use enl::curve::Curve;
use enl::field::{Field, Fp};
use enl::search::{recover_order, search_log, Params};
use std::time::Instant;

// --- copied from fast_tests.rs ---------------------------------------------

/// xorshift64; deterministic and dependency-free.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Rng(seed | 1)
    }
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn below(&mut self, n: u64) -> u64 {
        if n == 0 {
            0
        } else {
            self.next() % n
        }
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 1;
    }
    true
}

/// A point on the short curve over `F_p` above `x`, by Tonelli–Shanks.
fn point_above(curve: &Curve<Fp>, x: u64) -> Option<(Fp, Fp)> {
    let p = curve.a1.p;
    let xf = Fp::new(p, x);
    let y = Fp::new(p, curve.rhs(&xf).to_i64().unwrap() as u64).sqrt()?;
    let pt = (xf, y);
    curve.on_curve(&Some(pt.clone())).then_some(pt)
}

/// The odd block size of a curve order: the order with the powers of 2 and of
/// the characteristic removed.
fn odd_block(count: u64, characteristic: u64) -> u64 {
    let mut odd = count;
    while odd.is_multiple_of(2) {
        odd /= 2;
    }
    while odd.is_multiple_of(characteristic) {
        odd /= characteristic;
    }
    odd
}

/// Order by repeated addition.
fn order_of<F: Field>(curve: &Curve<F>, p: &(F, F)) -> u64 {
    let mut acc = Some(p.clone()); // [n] P
    let mut n = 1u64;
    while let Some(pt) = acc {
        acc = curve.add(&Some(pt), &Some(p.clone()));
        n += 1;
        assert!(n <= 1 << 34, "order search ran away");
    }
    n
}

fn short_curve_opt<F: Field>(ctx: &F, a: i64, b: i64) -> Option<Curve<F>> {
    Curve::new([
        ctx.zero(),
        ctx.zero(),
        ctx.zero(),
        ctx.of_i64(a),
        ctx.of_i64(b),
    ])
}

/// A short curve over `F_p` with a point whose order is odd and lies in
/// `(lo, hi)`; searched deterministically.  Returns the curve, the point, its
/// order and the curve order.
fn odd_order_instance(
    p: u64,
    seed_value: u64,
    lo: u64,
    hi: u64,
) -> (Curve<Fp>, (Fp, Fp), u64, u64) {
    assert!(is_prime(p) && p > 3);
    let ctx = Fp::new(p, 0);
    let mut rng = Rng::new(seed_value);
    loop {
        let a = rng.below(1000) as i64;
        let b = rng.below(1000) as i64;
        let Some(curve) = short_curve_opt(&ctx, a, b) else {
            continue;
        };
        let count = curve.count_points();
        let projected = count / odd_block(count, p);
        for _ in 0..24 {
            let Some(r0) = point_above(&curve, rng.below(p)) else {
                continue;
            };
            let Some(base) = curve.mul_u64(projected, &Some(r0)) else {
                continue;
            };
            let r = order_of(&curve, &base);
            if r > lo && r < hi && !r.is_multiple_of(2) {
                return (curve, base, r, count);
            }
        }
    }
}

// --- the probe --------------------------------------------------------------

fn main() {
    let iters: u64 = std::env::args()
        .nth(1)
        .and_then(|s| s.parse().ok())
        .unwrap_or(1000);

    // fast_ledger_p8191, p = 8191: seed 0x1E66_000A xor 8191, lo =
    // direct_limit() = 544, hi = 4096, q = [3141 % r] P.
    let prm = Params::from_n(16);
    assert_eq!((prm.a, prm.b, prm.g, prm.direct_limit(), prm.j_star), (4, 17, 1, 544, 256));
    let p = 8191u64;
    let (curve, base, r, count) = odd_order_instance(p, 0x1E66_000A ^ p, prm.direct_limit(), 4096);
    let k = 3141 % r;
    let q = curve.mul_u64(k, &Some(base.clone())).unwrap();
    let annihilator = odd_block(count, p);
    eprintln!(
        "instance F{p} r={r} count={count} annihilator={annihilator} k={k} \
         (a={a} b={b} g={g})",
        a = prm.a, b = prm.b, g = prm.g
    );

    let run_once = |curve: &Curve<Fp>, base: &(Fp, Fp), q: &Option<(Fp, Fp)>| {
        let first = recover_order(curve, base, annihilator, &prm, false);
        assert_eq!(first.order, Some(r), "order mismatch");
        let got = search_log(curve, base, q, r, first.k0, annihilator, &prm).log;
        assert_eq!(got, Some(k), "log mismatch");
        (first.k0, got.unwrap())
    };

    // warm-up (page faults, lazy statics, branch predictors)
    for _ in 0..3 {
        run_once(&curve, &base, &Some(q.clone()));
    }

    let t0 = Instant::now();
    let mut sink = 0u64;
    for _ in 0..iters {
        let (k0, log) = run_once(&curve, &base, &Some(q.clone()));
        sink ^= k0 as u64 ^ log;
    }
    let dt = t0.elapsed();
    eprintln!(
        "{iters} iterations in {:.3} ms ({:.4} ms/iter), sink={sink}",
        dt.as_secs_f64() * 1e3,
        dt.as_secs_f64() * 1e3 / iters as f64
    );
}
