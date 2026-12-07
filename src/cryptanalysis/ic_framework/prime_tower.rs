//! `prime-kummer:t=T[,g=G]`: Petit–Kosters–Messeng's factor base for prime
//! curves (PKC 2016, §3) in its Kummer form, as an `ic_framework` plug-in.
//!
//! `L(x) = (x/g)^{2^t} − 1` is the composition of `t` squarings, so its
//! zero set `V = g·μ_{2^t}` has exactly `2^t` elements in `F_p` when
//! `2^t | p − 1` (condition 1 of PKM §3.1) and is the zero set of
//! low-degree maps (condition 2).  The base is every point of the curve
//! whose abscissa is in `V`, both signs, one column an abscissa.  `g`
//! defaults to 1 (`V = μ_{2^t}`).
//!
//! Building it costs `2^t` Legendre symbols and square roots; that work is
//! counted in the factor-base phase (`legendre_symbols`, `sqrt_solves`),
//! as `prime-abscissa`'s is.
//!
//! `prime-isogeny:t=T[,seed=S]` is the same paper's isogeny form, which
//! needs no condition on `p` (PKM note §2.1): `V = x(R' + ⟨Q⟩)` for a
//! point `Q` of order `2^t` on an auxiliary curve `E'/F_p` found by a
//! public-seeded search, the zeros of a chain of `t` Vélu 2-isogeny
//! x-maps.  The search (a residue-class baby-step giant-step filter on
//! every curve tried, Mestre's baby-step giant-step order computation on
//! the survivors) and the build of `⟨Q⟩`, `V` and the chain are group
//! operations on `E'`, a curve over the same field, and are charged to the
//! factor-base phase in the harness's unit; the split by stage and
//! `aux_curves_tried` are recorded as counters.

use super::stages::{FactorBaseBuilder, InstanceCtx, Params};
use crate::cryptanalysis::ic_boundary::{
    CountedGroup, FactorBase, GroupOps, PrimeCurve, PrimeInstance, PrimePoint,
};
use crate::cryptanalysis::residual_walk::pow_mod;

fn mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn mul_counted(a: u64, b: u64, p: u64, count: &mut u64) -> u64 {
    *count += 1;
    mul(a, b, p)
}

fn pow_counted(base: u64, exponent: u64, p: u64, count: &mut u64) -> u64 {
    // residual_walk::pow_mod squares once per bit and multiplies once per set bit.
    *count += u64::from(exponent.count_ones() + (64 - exponent.leading_zeros()));
    pow_mod(base, exponent, p)
}

/// A primitive `2^t`-th root of unity in `F_p`, from the first small
/// base that gives one; `None` when `2^t ∤ p − 1`.
pub fn primitive_two_power_root(p: u64, t: u32) -> Option<u64> {
    if t == 0 || t >= 63 || !(p - 1).is_multiple_of(1u64 << t) {
        return None;
    }
    let e = (p - 1) >> t;
    (2..p.min(1 << 20)).find_map(|h| {
        let z = pow_mod(h, e, p);
        (pow_mod(z, 1u64 << (t - 1), p) != 1).then_some(z)
    })
}

/// The Kummer tower base.
pub struct PrimeKummerBase<'i> {
    pub instance: &'i PrimeInstance,
}

impl FactorBaseBuilder<PrimeCurve> for PrimeKummerBase<'_> {
    fn name(&self) -> &str {
        "prime-kummer"
    }

    fn describe(&self, params: &Params) -> String {
        format!(
            "PKM's Kummer tower: every point with x ∈ g·μ_{{2^t}}, the zeros of (x/g)^(2^t) − 1, t = {}, \
             g = {}, one column an abscissa",
            params.get("t").unwrap_or("?"),
            params.get("g").unwrap_or("1")
        )
    }

    fn parameters(&self) -> &[(&str, &str)] {
        &[
            ("t", "tower height: |V| = 2^t; needs 2^t | p − 1"),
            ("g", "the coset representative, default 1"),
        ]
    }

    fn build(
        &self,
        _ctx: &InstanceCtx<PrimeCurve>,
        params: &Params,
        _ops: &mut GroupOps,
    ) -> Result<FactorBase<PrimePoint>, String> {
        let curve = &self.instance.curve;
        let p = curve.p;
        let t = u32::try_from(params.u64("t")?)
            .map_err(|_| "t must be at most 2^32 − 1".to_string())?;
        let g = params.u64_or("g", 1)? % p;
        if g == 0 {
            return Err("g must be non-zero".into());
        }
        let zeta = primitive_two_power_root(p, t)
            .ok_or_else(|| format!("2^{t} does not divide p − 1 = {}", p - 1))?;
        let mut xs: Vec<u64> = Vec::with_capacity(1 << t);
        let mut z = g;
        for _ in 0..(1u64 << t) {
            xs.push(z);
            z = mul(z, zeta, p);
        }
        xs.sort_unstable();
        lift_abscissae(self.instance, &xs, |columns| {
            format!("Kummer tower t = {t}, g = {g}, {columns} of 2^{t} abscissae on the curve")
        })
    }
}

/// The Dickson / `T_2`-torus 2-power tower base (`prime-dickson:t=T[,lo=L,c_top=C]`):
/// `y_{t-1}² = c_top + 2`, `y_j² = y_{j+1} + 2`, `x = y_0 + lo`.
pub struct PrimeDicksonBase<'i> {
    pub instance: &'i PrimeInstance,
}

impl FactorBaseBuilder<PrimeCurve> for PrimeDicksonBase<'_> {
    fn name(&self) -> &str {
        "prime-dickson"
    }

    fn describe(&self, params: &Params) -> String {
        format!(
            "PKM's Dickson/T2 tower: y_(t-1)^2 = c_top + 2, y_j^2 = y_(j+1) + 2, x = y_0 + lo, \
             t = {}, lo = {}, c_top = {}, one column an abscissa",
            params.get("t").unwrap_or("?"),
            params.get("lo").unwrap_or("0"),
            params.get("c_top").unwrap_or("0"),
        )
    }

    fn parameters(&self) -> &[(&str, &str)] {
        &[
            (
                "t",
                "tower height: |V| = 2^t; needs 2^{t+2} | p ± 1 so the Dickson chain splits in F_p",
            ),
            ("lo", "affine abscissa shift, default 0"),
            ("c_top", "top trace value, default 0 (2-torsion fiber)"),
        ]
    }

    fn build(
        &self,
        _ctx: &InstanceCtx<PrimeCurve>,
        params: &Params,
        _ops: &mut GroupOps,
    ) -> Result<FactorBase<PrimePoint>, String> {
        let p = self.instance.curve.p;
        let t = u32::try_from(params.u64("t")?)
            .map_err(|_| "t must be at most 2^32 − 1".to_string())?;
        let lo = params.u64_or("lo", 0)? % p;
        let c_top = params.u64_or("c_top", 0)? % p;
        let mut xs = super::pkm_semaev::dickson_abscissae(p, t, lo, c_top)?;
        xs.sort_unstable();
        lift_abscissae(self.instance, &xs, |columns| {
            format!(
                "Dickson tower t = {t}, lo = {lo}, c_top = {c_top}, {columns} of 2^{t} abscissae on the curve"
            )
        })
    }
}

/// The base over a sorted abscissa set: every point of the curve whose
/// abscissa is in `xs`, both signs, one column an abscissa.  The
/// Legendre symbols and square roots it takes are counted in the base's
/// phase (`legendre_symbols`, `sqrt_solves`).
fn lift_abscissae(
    instance: &PrimeInstance,
    xs: &[u64],
    describe: impl Fn(usize) -> String,
) -> Result<FactorBase<PrimePoint>, String> {
    let curve = &instance.curve;
    let p = curve.p;
    let (mut points, mut col_of, mut coef_of) = (Vec::new(), Vec::new(), Vec::new());
    let (mut legendre, mut sqrts) = (0u64, 0u64);
    let mut columns = 0usize;
    for &x in xs {
        let rhs = curve.rhs(x);
        legendre += 1;
        if curve.legendre(rhs) < 0 {
            continue;
        }
        sqrts += 1;
        let Some(y) = curve.sqrt(rhs) else { continue };
        let pt = PrimePoint::affine(x, y.min(if y == 0 { 0 } else { p - y }));
        let neg = curve.neg(pt);
        points.push(pt);
        col_of.push(columns);
        coef_of.push(1);
        if neg != pt {
            points.push(neg);
            col_of.push(columns);
            coef_of.push(instance.r - 1);
        }
        columns += 1;
    }
    if columns == 0 {
        return Err("no abscissa of the tower carries a point".into());
    }
    let mut fb = FactorBase::from_column_map(
        describe(columns),
        points,
        col_of,
        coef_of,
        columns,
        |q| curve.key(q),
        |q| curve.key(&curve.neg(*q)),
        |q| q.x,
    )?;
    fb.cost.count("legendre_symbols", legendre);
    fb.cost.count("sqrt_solves", sqrts);
    Ok(fb)
}

// ── `prime-isogeny:t=T[,seed=S]` ────────────────────────────────────

/// SplitMix64: a fixed, version-independent generator, so the
/// auxiliary-curve search is a function of `(p, t, seed)` alone.
struct SplitMix(u64);

impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in `[lo, hi)` by rejection (no modulo bias).
    fn range(&mut self, lo: u64, hi: u64) -> u64 {
        let n = hi - lo;
        let zone = u64::MAX - u64::MAX % n;
        loop {
            let v = self.next();
            if v < zone {
                return lo + v % n;
            }
        }
    }
}

/// One distinct coset tested by the deterministic selector, including rejects.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IsogenyCosetAttempt {
    pub r: PrimePoint,
    pub v: Vec<u64>,
    pub target_columns: usize,
}

/// All work on one auxiliary draw, including singular and capped draws.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IsogenySelectionAttempt {
    pub m: u64,
    pub status: &'static str,
    pub aux: Option<(u64, u64)>,
    pub q: Option<PrimePoint>,
    pub cosets: Vec<IsogenyCosetAttempt>,
    pub x_scanned: u64,
    pub skipped_nonpoints: u64,
    pub skipped_two_r_in_subgroup: u64,
    pub skipped_duplicate_cosets: u64,
}

/// Censored or invalid deterministic selection, with all work done so far.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IsogenySelectionFailure {
    pub reason: String,
    pub cost: IsogenyTowerCost,
}

/// The work of the auxiliary-curve search and the tower build, by kind.
/// Every group operation on `E'` is also on the caller's ledger (and so
/// in the factor-base phase's `S`); these are the same counts split by
/// stage, plus the field work outside the group law.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct IsogenyTowerCost {
    /// Curves `(a', b')` drawn, singular ones included.
    pub curves_tried: u64,
    pub singular: u64,
    /// Curves the residue-class baby-step giant-step proved to have
    /// `2^t ∤ #E'`.
    pub filtered_out: u64,
    /// Curves that passed the filter and had `#E'` computed (Mestre).
    pub orders_computed: u64,
    /// Passed the filter but `2^t ∤ #E'` (the filter's false positive).
    pub filter_false_positives: u64,
    /// `#E'` not determined within the draw limit (rejected).
    pub orders_undetermined: u64,
    /// `2^t | #E'` but the 2-Sylow exponent is below `2^t` (no point of
    /// order `2^t` exists): rejected.
    pub two_sylow_rejected: u64,
    /// Group additions plus doublings of the search (filter and order
    /// computations, every curve tried).
    pub search_gae: u64,
    /// Of which in the order computations of the survivors.
    pub count_gae: u64,
    /// Group additions plus doublings of the build on the accepted curve:
    /// `Q`, `⟨Q⟩`, `R'`, `V`, the kernels of the chain.
    pub build_gae: u64,
    /// Points drawn on auxiliary curves: Legendre symbols and square
    /// roots behind them.
    pub legendre_symbols: u64,
    pub sqrt_solves: u64,
    /// Vélu point evaluations (one inversion each), outside the group law.
    pub velu_evaluations: u64,
    /// Baby-step table entries stored by the searches (memory, not time).
    pub bsgs_table_entries: u64,
    /// Deterministic equal-size selection, including rejected auxiliaries and cosets.
    pub selection_m: u64,
    pub selection_cosets_tested: u64,
    pub selection_x_scanned: u64,
    pub selection_sqrt_calls: u64,
    pub selection_sqrt_muls: u64,
    pub selection_target_legendre: u64,
    /// Direct `prime_tower::mul` calls outside the charged group law and sqrt.
    pub selection_direct_fp_muls: u64,
    /// Multiplications inside `residual_walk::pow_mod` during selection.
    pub selection_pow_fp_muls: u64,
    /// `PrimeCurve::rhs` multiplies three times per selection call.
    pub selection_rhs_fp_muls: u64,
    /// `PrimeCurve::is_on_curve` multiplies four times per finite point.
    pub selection_curve_check_fp_muls: u64,
    /// Direct `prime_tower::mul` calls in the accepted Vélu chain.
    pub velu_direct_fp_muls: u64,
    /// Multiplications inside `residual_walk::pow_mod` in Vélu inversions.
    pub velu_pow_fp_muls: u64,
    pub selection_peak_frontier: u64,
    pub selection_peak_coset_entries: u64,
    /// Per-draw and per-distinct-coset record, retained even for rejects.
    pub selection_trace: Vec<IsogenySelectionAttempt>,
}

/// One 2-isogeny step: kernel abscissa `ξ_j`, `τ_j = 3ξ_j² + a'_j`, and
/// the domain's coefficients.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VeluStep {
    pub xi: u64,
    pub tau: u64,
    pub a: u64,
    pub b: u64,
}

/// The isogeny tower: `V = x(R' + ⟨Q⟩)` on `E' : y² = x³ + a'x + b'`
/// with `Q` of order `2^t`, the chain of Vélu steps, and `c = x(Φ(R'))`.
#[derive(Clone, Debug)]
pub struct IsogenyTower {
    pub p: u64,
    pub t: u32,
    pub aux: PrimeCurve,
    /// Zero only for a halving-selected tower, which never counts #E'.
    pub aux_order: u64,
    pub q: PrimePoint,
    pub r: PrimePoint,
    /// `x(R' + kQ)` for `k = 0 … 2^t − 1`, in that order.
    pub v: Vec<u64>,
    pub steps: Vec<VeluStep>,
    pub c: u64,
    pub cost: IsogenyTowerCost,
}

impl IsogenyTower {
    /// The composed x-map `L = L_t ∘ … ∘ L_1` at `x`, or `None` at a pole.
    pub fn eval(&self, x: u64) -> Option<u64> {
        let p = self.p;
        let mut y = x;
        for s in &self.steps {
            let d = (y + p - s.xi) % p;
            if d == 0 {
                return None;
            }
            y = (y + mul(s.tau, pow_mod(d, p - 2, p), p)) % p;
        }
        Some(y)
    }
}

/// Vélu's 2-isogeny with kernel `(ξ, 0)` on a point.
fn velu_map(pt: PrimePoint, xi: u64, tau: u64, p: u64, cost: &mut IsogenyTowerCost) -> PrimePoint {
    if pt.infinity || pt.x == xi {
        return PrimePoint::INFINITY;
    }
    let d = pow_counted((pt.x + p - xi) % p, p - 2, p, &mut cost.velu_pow_fp_muls);
    let td = mul_counted(tau, d, p, &mut cost.velu_direct_fp_muls);
    let x = (pt.x + td) % p;
    let d2 = mul_counted(d, d, p, &mut cost.velu_direct_fp_muls);
    let td2 = mul_counted(tau, d2, p, &mut cost.velu_direct_fp_muls);
    let y = mul_counted(pt.y, (1 + p - td2) % p, p, &mut cost.velu_direct_fp_muls);
    PrimePoint::affine(x, y)
}

fn random_point(e: &PrimeCurve, rng: &mut SplitMix, cost: &mut IsogenyTowerCost) -> PrimePoint {
    loop {
        let x = rng.range(0, e.p);
        let rhs = e.rhs(x);
        cost.legendre_symbols += 1;
        if e.legendre(rhs) < 0 {
            continue;
        }
        cost.sqrt_solves += 1;
        if let Some(y) = e.sqrt(rhs) {
            let y = if rng.next() & 1 == 1 && y != 0 {
                e.p - y
            } else {
                y
            };
            return PrimePoint::affine(x, y);
        }
    }
}

/// The multiples `k ≡ 0 (mod m)` in `[lo, hi]` with `[k]P = O`, found by
/// baby-step giant-step on `P_m = [m]P` over the index range: `(count,
/// first, spacing)` with `spacing = ord(P_m)` when `count ≥ 2`.  Every
/// group operation is on `ops`.
fn class_hits(
    e: &PrimeCurve,
    pt: PrimePoint,
    m: u64,
    lo: u64,
    hi: u64,
    ops: &mut GroupOps,
    table_entries: &mut u64,
) -> (u64, Option<u64>, Option<u64>) {
    let i0 = lo.div_ceil(m);
    let i1 = hi / m;
    if i1 < i0 {
        return (0, None, None);
    }
    let len = i1 - i0 + 1;
    let pm = e.mul(ops, pt, m);
    if e.is_identity(&pm) {
        return (len, Some(i0 * m), (len > 1).then_some(1));
    }
    // Baby steps j·P_m, j = 1 … w − 1; a repeat (identity) gives ord(P_m)
    // outright, and then the hits are its multiples.
    let w = (len as f64).sqrt().ceil().max(1.0) as u64;
    let mut table: std::collections::HashMap<u64, u64> = std::collections::HashMap::new();
    let mut acc = pm;
    let mut order = None;
    for j in 1..w {
        if e.is_identity(&acc) {
            order = Some(j);
            break;
        }
        table.entry(e.key(&acc)).or_insert(j);
        acc = e.add(ops, acc, pm);
    }
    *table_entries += table.len() as u64;
    let hits_of = |o: u64| {
        let first = i0.div_ceil(o) * o;
        if first > i1 {
            (0, None, None)
        } else {
            let n = (i1 - first) / o + 1;
            (n, Some(first * m), (n > 1).then_some(o))
        }
    };
    if let Some(o) = order {
        return hits_of(o);
    }
    // `acc` is now w·P_m.  Giant steps S_g = (i0 + g·w)·P_m.
    let giant = acc;
    let mut s = e.mul(ops, pm, i0);
    let mut hits: Vec<u64> = Vec::new();
    let mut base = i0;
    while base <= i1 && hits.len() < 2 {
        // S_g + j·P_m = O for j ∈ [0, w): S_g = O, or −S_g = j·P_m.
        if e.is_identity(&s) {
            hits.push(base);
        } else if let Some(&j) = table.get(&e.key(&e.neg(s))) {
            if base + j <= i1 {
                hits.push(base + j);
            }
        }
        base += w;
        if base <= i1 {
            s = e.add(ops, s, giant);
        }
    }
    match hits.as_slice() {
        [] => (0, None, None),
        [h] => (1, Some(h * m), None),
        [h1, h2, ..] => {
            // Two hits: ord(P_m) divides their difference (below `len`),
            // and is what is left after stripping every prime factor q
            // while [o/q]·P_m = O.
            let mut o = h2 - h1;
            let mut rest = o;
            let mut primes = Vec::new();
            let mut q = 2;
            while q * q <= rest {
                if rest.is_multiple_of(q) {
                    primes.push(q);
                    while rest.is_multiple_of(q) {
                        rest /= q;
                    }
                }
                q += 1;
            }
            if rest > 1 {
                primes.push(rest);
            }
            for q in primes {
                while o.is_multiple_of(q) && e.is_identity(&e.mul(ops, pm, o / q)) {
                    o /= q;
                }
            }
            hits_of(o)
        }
    }
}

/// `#E'(F_p)` by Mestre's baby-step giant-step: each point narrows the
/// class of the order modulo `M` until one multiple of `M` is left in
/// the Hasse interval.  `None` after `draws` points.
fn mestre_order(
    e: &PrimeCurve,
    rng: &mut SplitMix,
    lo: u64,
    hi: u64,
    draws: u32,
    ops: &mut GroupOps,
    cost: &mut IsogenyTowerCost,
) -> Option<u64> {
    let mut m = 1u64;
    for _ in 0..draws {
        let pt = random_point(e, rng, cost);
        let (n, first, spacing) = class_hits(e, pt, m, lo, hi, ops, &mut cost.bsgs_table_entries);
        match (n, first, spacing) {
            (1, Some(k), _) => return Some(k),
            (_, _, Some(o)) if n >= 2 => m *= o,
            _ => return None, // cannot happen: #E' is always a hit
        }
    }
    None
}

/// Search, from the public seed, an auxiliary curve `E'/F_p` with a
/// point `Q` of order `2^t`, and build the isogeny tower on it.  Every
/// group operation on `E'` goes on `ops`; the split by stage and the
/// field work are in the returned cost.
///
/// The search draws `(a', b')`, and on each curve
/// 1. *filter*: one random point `P` and a baby-step giant-step over the
///    multiples of `2^t` in the Hasse interval for `[k]P = O`.  No hit
///    proves `2^t ∤ #E'` (`#E'` would be one), and the curve is dropped;
/// 2. *count*: on a hit, `#E'` by Mestre's baby-step giant-step;
/// 3. `Q`: `T = [odd part of #E']P'` has 2-power order `2^b`; when
///    `b ≥ t`, `Q = [2^{b−t}]T` has order exactly `2^t`.  This never
///    rejects a curve that has a point of order `2^t` (the
///    `Z/2 × Z/2^b` case with `b ≥ t` that a direct `[#E'/2^t]P'` draw
///    can miss), and rejects in the `b < t` case, where no such point
///    exists.
///
/// Then `⟨Q⟩` by `2^t − 1` additions, `R'` with `2R' ∉ ⟨Q⟩`,
/// `V = x(R' + ⟨Q⟩)` by `2^t` additions, and the chain: `K_j =
/// [2^{t−1−j}]Q_j` by doublings, `ξ_j = x(K_j)`, `τ_j = 3ξ_j² + a'_j`,
/// `a'_{j+1} = a'_j − 5τ_j`, `b'_{j+1} = b'_j − 7ξ_jτ_j`, `Q_{j+1}`,
/// `R'_{j+1}` by Vélu, and `c = x(Φ(R'))`.
/// Find the lexicographically first order-32 point by four levels of rational
/// halving from all three rational 2-torsion points. The square-root work is
/// native Tonelli–Shanks, not a precomputed table.
fn z2xz8_halving_q32(
    aux: &PrimeCurve,
    aa4: u64,
    bb4: u64,
    ops: &mut GroupOps,
    cost: &mut IsogenyTowerCost,
) -> Option<PrimePoint> {
    let p = aux.p;
    let roots = [0, (p - bb4) % p, (p - aa4) % p];
    let inv3 = pow_counted(3, p - 2, p, &mut cost.selection_pow_fp_muls);
    let reduce = |v: u128| (v % u128::from(p)) as u64;
    let shift = mul_counted(
        reduce(roots.iter().map(|&r| u128::from(r)).sum()),
        inv3,
        p,
        &mut cost.selection_direct_fp_muls,
    );
    let mut frontier: Vec<_> = roots
        .iter()
        .map(|&root| PrimePoint::affine((root + p - shift) % p, 0))
        .collect();
    for _ in 0..4 {
        let mut next = Vec::new();
        for point in &frontier {
            let x = (point.x + shift) % p;
            let mut choices = [[0u64; 2]; 3];
            let mut lengths = [0usize; 3];
            for (i, &root) in roots.iter().enumerate() {
                let z = (x + p - root) % p;
                cost.selection_sqrt_calls += 1;
                let Some(r) = aux.sqrt_counted(z, &mut cost.selection_sqrt_muls) else {
                    break;
                };
                choices[i][0] = r;
                lengths[i] = 1;
                if r != 0 {
                    choices[i][1] = p - r;
                    lengths[i] = 2;
                }
            }
            if lengths.contains(&0) {
                continue;
            }
            for &r1 in &choices[0][..lengths[0]] {
                for &r2 in &choices[1][..lengths[1]] {
                    for &r3 in &choices[2][..lengths[2]] {
                        let r1r2 = mul_counted(r1, r2, p, &mut cost.selection_direct_fp_muls);
                        if mul_counted(r1r2, r3, p, &mut cost.selection_direct_fp_muls)
                            != (p - point.y) % p
                        {
                            continue;
                        }
                        let x12 = mul_counted(r1, r2, p, &mut cost.selection_direct_fp_muls);
                        let r1r3 = mul_counted(r1, r3, p, &mut cost.selection_direct_fp_muls);
                        let r2r3 = mul_counted(r2, r3, p, &mut cost.selection_direct_fp_muls);
                        let new_x = reduce(
                            u128::from(x)
                                + u128::from(x12)
                                + u128::from(r1r3)
                                + u128::from(r2r3)
                                + u128::from(p - shift),
                        );
                        let y12 = mul_counted(
                            reduce(u128::from(r1) + u128::from(r2)),
                            reduce(u128::from(r1) + u128::from(r3)),
                            p,
                            &mut cost.selection_direct_fp_muls,
                        );
                        let y123 = mul_counted(
                            y12,
                            reduce(u128::from(r2) + u128::from(r3)),
                            p,
                            &mut cost.selection_direct_fp_muls,
                        );
                        let new_y = (p - y123) % p;
                        let half = PrimePoint::affine(new_x, new_y);
                        cost.selection_curve_check_fp_muls += 4;
                        if aux.is_on_curve(half) && aux.double(ops, half) == *point {
                            next.push(half);
                        }
                    }
                }
            }
        }
        next.sort_unstable_by_key(|pt| (pt.x, pt.y));
        next.dedup();
        cost.selection_peak_frontier = cost.selection_peak_frontier.max(next.len() as u64);
        frontier = next;
    }
    frontier.into_iter().next()
}

/// Frozen equal-size selector: m = 1..64, then ascending R.x and at most 64
/// distinct cosets per m. A zero aux_order means no group census was needed.
/// The target point and scalar are never consulted; only the public curve is.
// `IsogenySelectionFailure` is a large diagnostic record; boxing it would change
// this public signature for every caller.
#[allow(clippy::result_large_err)]
pub fn z2xz8_equal_size_tower(
    target: &PrimeCurve,
    ops: &mut GroupOps,
) -> Result<IsogenyTower, IsogenySelectionFailure> {
    z2xz8_equal_size_tower_bounded(target, ops, 64, 64)
}

#[allow(clippy::result_large_err)]
fn z2xz8_equal_size_tower_bounded(
    target: &PrimeCurve,
    ops: &mut GroupOps,
    max_m: u64,
    max_cosets: usize,
) -> Result<IsogenyTower, IsogenySelectionFailure> {
    let p = target.p;
    let mut cost = IsogenyTowerCost::default();
    if p < 128 || p % 4 != 1 || p >= (1u64 << 63) {
        return Err(IsogenySelectionFailure {
            reason: "equal-size selector requires 128 <= p < 2^63 and p = 1 mod 4".into(),
            cost,
        });
    }
    let mut interval_size = 0;
    for x in 0..32 {
        cost.selection_target_legendre += 1;
        cost.selection_rhs_fp_muls += 3;
        interval_size += usize::from(target.legendre(target.rhs(x)) >= 0);
    }
    let inv3 = pow_counted(3, p - 2, p, &mut cost.selection_pow_fp_muls);
    let inv27 = pow_counted(27, p - 2, p, &mut cost.selection_pow_fp_muls);
    let reduce = |v: u128| (v % u128::from(p)) as u64;
    let search_before = ops.adds + ops.doubles;
    for m in 1..=max_m {
        cost.curves_tried += 1;
        let mut attempt = IsogenySelectionAttempt {
            m,
            status: "singular",
            aux: None,
            q: None,
            cosets: Vec::new(),
            x_scanned: 0,
            skipped_nonpoints: 0,
            skipped_two_r_in_subgroup: 0,
            skipped_duplicate_cosets: 0,
        };
        let m2 = mul_counted(m, m, p, &mut cost.selection_direct_fp_muls);
        let fa = (m2 + p - 1) % p;
        let fb = mul_counted(2, m, p, &mut cost.selection_direct_fp_muls);
        if fa == 0 || fb == 0 {
            cost.singular += 1;
            cost.selection_trace.push(attempt);
            continue;
        }
        let fa2a = mul_counted(fa, fa, p, &mut cost.selection_direct_fp_muls);
        let fa2b = mul_counted(fa, fa, p, &mut cost.selection_direct_fp_muls);
        let aa4 = mul_counted(fa2a, fa2b, p, &mut cost.selection_direct_fp_muls);
        let fb2a = mul_counted(fb, fb, p, &mut cost.selection_direct_fp_muls);
        let fb2b = mul_counted(fb, fb, p, &mut cost.selection_direct_fp_muls);
        let bb4 = mul_counted(fb2a, fb2b, p, &mut cost.selection_direct_fp_muls);
        if aa4 == bb4 {
            cost.singular += 1;
            cost.selection_trace.push(attempt);
            continue;
        }
        let e2 = (p - bb4) % p;
        let e3 = (p - aa4) % p;
        let s1 = reduce(u128::from(e2) + u128::from(e3));
        let s2 = mul_counted(e2, e3, p, &mut cost.selection_direct_fp_muls);
        let s1sq = mul_counted(s1, s1, p, &mut cost.selection_direct_fp_muls);
        let a_term = mul_counted(s1sq, inv3, p, &mut cost.selection_direct_fp_muls);
        let a = (s2 + p - a_term) % p;
        let b_first = mul_counted(s1, s2, p, &mut cost.selection_direct_fp_muls);
        let b_first = mul_counted(b_first, inv3, p, &mut cost.selection_direct_fp_muls);
        let b_second = mul_counted(s1sq, s1, p, &mut cost.selection_direct_fp_muls);
        let b_second = mul_counted(b_second, inv27, p, &mut cost.selection_direct_fp_muls);
        let b_second = mul_counted(2, b_second, p, &mut cost.selection_direct_fp_muls);
        let b = (b_first + p - b_second) % p;
        let aux = PrimeCurve { p, a, b };
        attempt.aux = Some((a, b));
        attempt.status = "no_32_torsion";
        let Some(q) = z2xz8_halving_q32(&aux, aa4, bb4, ops, &mut cost) else {
            cost.two_sylow_rejected += 1;
            cost.selection_trace.push(attempt);
            continue;
        };
        attempt.q = Some(q);
        if !aux.is_identity(&aux.mul(ops, q, 32)) || aux.is_identity(&aux.mul(ops, q, 16)) {
            attempt.status = "invalid_q";
            cost.selection_trace.push(attempt);
            cost.search_gae = ops.adds + ops.doubles - search_before;
            return Err(IsogenySelectionFailure {
                reason: format!("m = {m}: halving point does not have exact order 32"),
                cost,
            });
        }
        let mut subgroup = std::collections::HashSet::new();
        let mut acc = PrimePoint::INFINITY;
        for _ in 0..32 {
            subgroup.insert(aux.key(&acc));
            acc = aux.add(ops, acc, q);
        }
        let mut seen = std::collections::HashSet::new();
        attempt.status = "cosets_exhausted";
        for x in 0..p {
            cost.selection_x_scanned += 1;
            attempt.x_scanned += 1;
            cost.selection_sqrt_calls += 1;
            cost.selection_rhs_fp_muls += 3;
            let Some(y) = aux.sqrt_counted(aux.rhs(x), &mut cost.selection_sqrt_muls) else {
                attempt.skipped_nonpoints += 1;
                continue;
            };
            let r = PrimePoint::affine(x, y.min((p - y) % p));
            if subgroup.contains(&aux.key(&aux.double(ops, r))) {
                attempt.skipped_two_r_in_subgroup += 1;
                continue;
            }
            let mut v = Vec::with_capacity(32);
            let mut point = r;
            for _ in 0..32 {
                v.push(point.x);
                point = aux.add(ops, point, q);
            }
            v.sort_unstable();
            if v.windows(2).any(|pair| pair[0] == pair[1]) {
                attempt.status = "invalid_coset";
                cost.selection_trace.push(attempt);
                cost.search_gae = ops.adds + ops.doubles - search_before;
                return Err(IsogenySelectionFailure {
                    reason: format!("m = {m}: coset abscissae are not distinct"),
                    cost,
                });
            }
            if !seen.insert(v.clone()) {
                attempt.skipped_duplicate_cosets += 1;
                continue;
            }
            cost.selection_peak_coset_entries =
                cost.selection_peak_coset_entries.max(seen.len() as u64);
            cost.selection_cosets_tested += 1;
            let columns = v
                .iter()
                .filter(|&&z| {
                    cost.selection_target_legendre += 1;
                    cost.selection_rhs_fp_muls += 3;
                    target.legendre(target.rhs(z)) >= 0
                })
                .count();
            attempt.cosets.push(IsogenyCosetAttempt {
                r,
                v,
                target_columns: columns,
            });
            if columns == interval_size {
                attempt.status = "equal_size";
                cost.selection_trace.push(attempt);
                cost.selection_m = m;
                cost.search_gae = ops.adds + ops.doubles - search_before;
                let failure_cost = cost.clone();
                return finish_tower(p, 5, aux, 0, q, Some(r), &mut SplitMix(0), ops, cost)
                    .map_err(|reason| IsogenySelectionFailure {
                        reason,
                        cost: failure_cost,
                    });
            }
            if seen.len() == max_cosets {
                attempt.status = "coset_cap";
                break;
            }
        }
        cost.selection_trace.push(attempt);
    }
    cost.search_gae = ops.adds + ops.doubles - search_before;
    Err(IsogenySelectionFailure {
        reason: format!(
            "no equal-size X1(2,8) coset within m<={max_m} and {max_cosets} cosets per m"
        ),
        cost,
    })
}

pub fn isogeny_tower(
    p: u64,
    t: u32,
    seed: u64,
    family: AuxFamily,
    ops: &mut GroupOps,
) -> Result<IsogenyTower, String> {
    if !(1..=20).contains(&t) {
        return Err(format!("t = {t} is outside 1 … 20"));
    }
    if p < 64 || (1u64 << t) > p / 4 {
        return Err(format!("p = {p} is too small for t = {t}"));
    }
    let two_t = 1u64 << t;
    let w = (4 * p).isqrt();
    let (lo, hi) = (p + 1 - w, p + 1 + w);
    let mut rng = SplitMix(
        p.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (u64::from(t) << 56) ^ seed.rotate_left(17),
    );
    let mut cost = IsogenyTowerCost::default();
    let gae = |o: &GroupOps| o.adds + o.doubles;
    let mut tried_limit = 64 * two_t + 4096;
    let (aux, n, q) = loop {
        if tried_limit == 0 {
            return Err(format!(
                "no auxiliary curve with a point of order 2^{t} found"
            ));
        }
        tried_limit -= 1;
        cost.curves_tried += 1;
        let (a, b) = match family {
            AuxFamily::Any => {
                let a = rng.range(0, p);
                let b = rng.range(1, p);
                let disc = (mul(4, mul(mul(a, a, p), a, p), p) + mul(27, mul(b, b, p), p)) % p;
                if disc == 0 {
                    cost.singular += 1;
                    continue;
                }
                (a, b)
            }
            // The genus-0 family `X₁(2, 8)` (the `z2xz8` family of
            // `two_sylow_search`): Legendre roots `(0, −B⁴, −A⁴)` for
            // `A = m² − 1`, `B = 2m`, `m` drawn at random. The singularity
            // check also catches `C = m² + 1 = 0` when −1 is a square:
            // then `A⁴ = B⁴`. The Pythagorean construction has an order-4
            // point divisible by 2 over any odd field; no condition on
            // p mod 4 is needed by this generic group-law search.
            AuxFamily::Z2xZ8 => {
                let m = rng.range(1, p);
                let m2 = mul(m, m, p);
                let fa = (m2 + p - 1) % p;
                let fb = mul(2, m, p);
                if fa == 0 || fb == 0 {
                    cost.singular += 1;
                    continue;
                }
                let fa4 = mul(mul(fa, fa, p), mul(fa, fa, p), p);
                let fb4 = mul(mul(fb, fb, p), mul(fb, fb, p), p);
                if fa4 == fb4 {
                    cost.singular += 1;
                    continue;
                }
                let e2 = (p - fb4) % p;
                let e3 = (p - fa4) % p;
                let s1 = (e2 + e3) % p;
                let s2 = mul(e2, e3, p);
                let inv3 = pow_mod(3, p - 2, p);
                let inv27 = pow_mod(27, p - 2, p);
                let s1sq = mul(s1, s1, p);
                let a = (s2 + p - mul(s1sq, inv3, p)) % p;
                let t1 = mul(mul(2, mul(s1sq, s1, p), p), inv27, p);
                let t2 = mul(mul(s1, s2, p), inv3, p);
                let b = (t2 + p - t1) % p;
                (a, b)
            }
        };
        let e = PrimeCurve { p, a, b };
        let before = gae(ops);
        let pt = random_point(&e, &mut rng, &mut cost);
        let (hits, _, _) = class_hits(&e, pt, two_t, lo, hi, ops, &mut cost.bsgs_table_entries);
        if hits == 0 {
            cost.filtered_out += 1;
            cost.search_gae += gae(ops) - before;
            continue;
        }
        let count_before = gae(ops);
        cost.orders_computed += 1;
        let order = mestre_order(&e, &mut rng, lo, hi, 16, ops, &mut cost);
        cost.count_gae += gae(ops) - count_before;
        cost.search_gae += gae(ops) - before;
        let Some(n) = order else {
            cost.orders_undetermined += 1;
            continue;
        };
        if !n.is_multiple_of(two_t) {
            cost.filter_false_positives += 1;
            continue;
        }
        let build_before = gae(ops);
        // A point of order 2^t exists iff the 2-Sylow exponent is at least
        // 2^t.  T = [odd part of n]P' has 2-power order 2^b (b = the exponent
        // with probability at least 1/2 per draw); find b by doubling, then
        // Q = [2^{b−t}]T.  Unlike a direct [n/2^t]P' draw, this cannot miss a
        // point of order 2^t on a Z/2 × Z/2^b curve with b ≥ t.
        let odd = n >> n.trailing_zeros();
        let mut q = None;
        for _ in 0..8 {
            let t0 = e.mul(ops, random_point(&e, &mut rng, &mut cost), odd);
            let mut order_bits = 0u32;
            let mut cur = t0;
            while !e.is_identity(&cur) {
                cur = e.double(ops, cur);
                order_bits += 1;
            }
            if order_bits >= t {
                let mut cand = t0;
                for _ in 0..(order_bits - t) {
                    cand = e.double(ops, cand);
                }
                q = Some(cand);
                break;
            }
        }
        cost.build_gae += gae(ops) - build_before;
        match q {
            Some(q) => break (e, n, q),
            None => cost.two_sylow_rejected += 1,
        }
    };
    finish_tower(p, t, aux, n, q, None, &mut rng, ops, cost)
}

/// The build on an accepted auxiliary curve, shared by the searched
/// (ordinary) and the supersingular towers: `⟨Q⟩` by `2^t − 1`
/// additions, `R'` with `2R' ∉ ⟨Q⟩`, `V = x(R' + ⟨Q⟩)` by `2^t`
/// additions, and the Vélu chain with `c = x(Φ(R'))`.
#[allow(clippy::too_many_arguments)]
fn finish_tower(
    p: u64,
    t: u32,
    aux: PrimeCurve,
    n: u64,
    q: PrimePoint,
    selected_r: Option<PrimePoint>,
    rng: &mut SplitMix,
    ops: &mut GroupOps,
    mut cost: IsogenyTowerCost,
) -> Result<IsogenyTower, String> {
    let two_t = 1u64 << t;
    let gae = |o: &GroupOps| o.adds + o.doubles;
    let build_before = gae(ops);
    if q.infinity || !aux.is_on_curve(q) {
        return Err("Q is not an affine point on the auxiliary curve".into());
    }
    // ⟨Q⟩ by successive additions.
    let mut multiples = Vec::with_capacity(two_t as usize);
    multiples.push(PrimePoint::INFINITY);
    let mut acc = q;
    for _ in 1..two_t {
        multiples.push(acc);
        acc = aux.add(ops, acc, q);
    }
    if !aux.is_identity(&acc) {
        return Err("Q does not have order 2^t".into());
    }
    let keys: std::collections::HashSet<u64> = multiples.iter().map(|m| aux.key(m)).collect();
    let valid_r = |r: PrimePoint, ops: &mut GroupOps, cost: &mut IsogenyTowerCost| {
        if !r.infinity {
            cost.selection_curve_check_fp_muls += 4;
        }
        !r.infinity && aux.is_on_curve(r) && !keys.contains(&aux.key(&aux.double(ops, r)))
    };
    let r0 = if let Some(r) = selected_r {
        if !valid_r(r, ops, &mut cost) {
            return Err("selected R is not a valid distinct-abscissa coset".into());
        }
        r
    } else {
        loop {
            let r = random_point(&aux, rng, &mut cost);
            if valid_r(r, ops, &mut cost) {
                break r;
            }
        }
    };
    let v: Vec<u64> = multiples
        .iter()
        .map(|&m| aux.add(ops, r0, m))
        .map(|pt| pt.x)
        .collect();
    // The chain.
    let (mut aj, mut bj) = (aux.a, aux.b);
    let (mut qj, mut rj) = (q, r0);
    let mut steps = Vec::with_capacity(t as usize);
    for j in 0..t {
        let cj = PrimeCurve { p, a: aj, b: bj };
        let mut kj = qj;
        for _ in 0..(t - 1 - j) {
            kj = cj.double(ops, kj);
        }
        if kj.infinity || kj.y != 0 {
            return Err(format!("step {j}: the kernel point is not 2-torsion"));
        }
        let xi = kj.x;
        let xi2 = mul_counted(xi, xi, p, &mut cost.velu_direct_fp_muls);
        let tau_term = mul_counted(3, xi2, p, &mut cost.velu_direct_fp_muls);
        let tau = (tau_term + aj) % p;
        steps.push(VeluStep {
            xi,
            tau,
            a: aj,
            b: bj,
        });
        qj = velu_map(qj, xi, tau, p, &mut cost);
        rj = velu_map(rj, xi, tau, p, &mut cost);
        cost.velu_evaluations += 2;
        let a_term = mul_counted(5, tau, p, &mut cost.velu_direct_fp_muls);
        aj = (aj + p - a_term) % p;
        let xi_tau = mul_counted(xi, tau, p, &mut cost.velu_direct_fp_muls);
        let b_term = mul_counted(7, xi_tau, p, &mut cost.velu_direct_fp_muls);
        bj = (bj + p - b_term) % p;
        let next = PrimeCurve { p, a: aj, b: bj };
        if !qj.infinity {
            cost.selection_curve_check_fp_muls += 4;
        }
        if !rj.infinity {
            cost.selection_curve_check_fp_muls += 4;
        }
        if !next.is_on_curve(qj) || !next.is_on_curve(rj) {
            return Err(format!("step {j}: a Vélu image is off the codomain"));
        }
    }
    cost.build_gae += gae(ops) - build_before;
    let tower = IsogenyTower {
        p,
        t,
        aux,
        aux_order: n,
        q,
        r: r0,
        v,
        steps,
        c: rj.x,
        cost,
    };
    let mut distinct = tower.v.clone();
    distinct.sort_unstable();
    distinct.dedup();
    if distinct.len() != two_t as usize {
        return Err(format!("|V| = {} ≠ 2^{t}", distinct.len()));
    }
    Ok(tower)
}

// ── The draw family of the ordinary search ───────────────────────────

/// Which family the seeded ordinary search draws its auxiliary curves
/// from.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum AuxFamily {
    /// Every curve `(a', b')` (the original search).
    #[default]
    Any,
    /// The genus-0 modular curve `X₁(2, 8)` (the `z2xz8` family of
    /// `two_sylow_search`): every draw's 2-Sylow exponent is at least
    /// `2³` over any odd field. The generic residue filter benefits from
    /// this known torsion; the exact acceptance probability depends on p.
    Z2xZ8,
}

impl AuxFamily {
    /// The `family=` parameter value: `any` (default) or `z2xz8`.
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "any" => Ok(AuxFamily::Any),
            "z2xz8" => Ok(AuxFamily::Z2xZ8),
            _ => Err(format!("family = {s:?} is not one of any, z2xz8")),
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            AuxFamily::Any => "any",
            AuxFamily::Z2xZ8 => "z2xz8",
        }
    }
}

// ── Supersingular auxiliary curves (`aux=supersingular`) ─────────────

/// Which auxiliary curve the isogeny tower is built on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AuxKind {
    /// A curve found by the seeded search of [`isogeny_tower`].
    Ordinary,
    /// `y² = x³ + x` (`j = 1728`), supersingular for `p ≡ 3 (mod 4)`;
    /// one rational 2-torsion point, so the 2-Sylow subgroup is cyclic of
    /// order `2^{v₂(p+1)}`.
    SsJ1728,
    /// `y² = x³ − x`, its other quartic twist class (`−1` is a non-square
    /// for `p ≡ 3 mod 4`); full rational 2-torsion, 2-Sylow
    /// `Z/2 × Z/2^{v₂(p+1)−1}`.
    SsJ1728Twist,
    /// `y² = x³ + 1` (`j = 0`), supersingular for `p ≡ 2 (mod 3)`; one
    /// rational 2-torsion point (cubing is a bijection), cyclic 2-Sylow.
    SsJ0,
    /// `y² = x³ + d³` for the least non-square `d`, the quadratic twist of
    /// [`AuxKind::SsJ0`].
    SsJ0Twist,
}

impl AuxKind {
    /// The `aux=` parameter value: `ordinary` (default), `supersingular`
    /// (`ss-j1728` when `p ≡ 3 mod 4`, else `ss-j0` when `p ≡ 2 mod 3`),
    /// or one of `ss-j1728`, `ss-j1728-twist`, `ss-j0`, `ss-j0-twist`.
    pub fn parse(s: &str, p: u64) -> Result<Self, String> {
        Ok(match s {
            "ordinary" => AuxKind::Ordinary,
            "supersingular" => {
                if p % 4 == 3 {
                    AuxKind::SsJ1728
                } else if p % 3 == 2 {
                    AuxKind::SsJ0
                } else {
                    return Err(format!(
                        "aux=supersingular needs p ≡ 3 (mod 4) or p ≡ 2 (mod 3); p = {p}"
                    ));
                }
            }
            "ss-j1728" => AuxKind::SsJ1728,
            "ss-j1728-twist" => AuxKind::SsJ1728Twist,
            "ss-j0" => AuxKind::SsJ0,
            "ss-j0-twist" => AuxKind::SsJ0Twist,
            _ => return Err(format!("unknown aux = {s}")),
        })
    }

    pub fn name(self) -> &'static str {
        match self {
            AuxKind::Ordinary => "ordinary",
            AuxKind::SsJ1728 => "ss-j1728",
            AuxKind::SsJ1728Twist => "ss-j1728-twist",
            AuxKind::SsJ0 => "ss-j0",
            AuxKind::SsJ0Twist => "ss-j0-twist",
        }
    }
}

/// The supersingular auxiliary curve of `kind` over `F_p`, after the
/// condition on `p` that makes it supersingular (Deuring: `j = 1728` iff
/// `p ≡ 3 mod 4`, `j = 0` iff `p ≡ 2 mod 3`). Its order is `p + 1`
/// (`p > 3`); the tests count it at small `p`.
pub fn supersingular_aux(p: u64, kind: AuxKind) -> Result<PrimeCurve, String> {
    let need = |ok: bool, what: &str| {
        if ok {
            Ok(())
        } else {
            Err(format!(
                "{} is not supersingular at p = {p} ({what})",
                kind.name()
            ))
        }
    };
    match kind {
        AuxKind::Ordinary => Err("not a supersingular kind".into()),
        AuxKind::SsJ1728 | AuxKind::SsJ1728Twist => {
            need(p % 4 == 3, "needs p ≡ 3 mod 4")?;
            let a = if kind == AuxKind::SsJ1728 { 1 } else { p - 1 };
            Ok(PrimeCurve { p, a, b: 0 })
        }
        AuxKind::SsJ0 | AuxKind::SsJ0Twist => {
            need(p % 3 == 2 && p > 3, "needs p ≡ 2 mod 3")?;
            let b = if kind == AuxKind::SsJ0 {
                1
            } else {
                let e = PrimeCurve { p, a: 0, b: 1 };
                let d = (2..p).find(|&d| e.legendre(d) < 0).ok_or("no non-square")?;
                mul(mul(d, d, p), d, p)
            };
            Ok(PrimeCurve { p, a: 0, b })
        }
    }
}

/// The isogeny tower on a supersingular auxiliary curve: no search and
/// no point count (`#E' = p + 1`). `Q` is drawn as `[2^{k−t}]·[n₀]P`
/// for random `P`, where `n₀` is the odd part of `p + 1` and `2^k` the
/// order of `[n₀]P`, until `k ≥ t`; every group operation of that draw
/// and of the build is charged to `ops` (`build_gae`), and
/// `curves_tried = 1`. The rest is [`isogeny_tower`]'s build.
pub fn supersingular_tower(
    p: u64,
    t: u32,
    seed: u64,
    kind: AuxKind,
    ops: &mut GroupOps,
) -> Result<IsogenyTower, String> {
    if !(1..=20).contains(&t) {
        return Err(format!("t = {t} is outside 1 … 20"));
    }
    if p < 64 || (1u64 << t) > p / 4 {
        return Err(format!("p = {p} is too small for t = {t}"));
    }
    let aux = supersingular_aux(p, kind)?;
    let n = p + 1;
    let v = n.trailing_zeros();
    let odd = n >> v;
    if v < t {
        return Err(format!(
            "v₂(p + 1) = {v} < t = {t}: {} has no point of order 2^{t}",
            kind.name()
        ));
    }
    let mut rng = SplitMix(
        p.wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ (u64::from(t) << 56)
            ^ seed.rotate_left(17)
            ^ 0x5353_0000_0000_0000,
    );
    let mut cost = IsogenyTowerCost {
        curves_tried: 1,
        ..Default::default()
    };
    let gae = |o: &GroupOps| o.adds + o.doubles;
    let before = gae(ops);
    let mut q = None;
    for _ in 0..64 {
        let q0 = aux.mul(ops, random_point(&aux, &mut rng, &mut cost), odd);
        // k = log₂ ord(q0), by doubling (at most v doublings).
        let mut k = 0u32;
        let mut acc = q0;
        while !aux.is_identity(&acc) && k <= v {
            acc = aux.double(ops, acc);
            k += 1;
        }
        if k >= t {
            let mut c = q0;
            for _ in 0..k - t {
                c = aux.double(ops, c);
            }
            q = Some(c);
            break;
        }
        cost.two_sylow_rejected += 1;
    }
    cost.build_gae += gae(ops) - before;
    let q = q.ok_or_else(|| format!("no point of order 2^{t} on {} in 64 draws", kind.name()))?;
    finish_tower(p, t, aux, n, q, None, &mut rng, ops, cost)
}

/// The isogeny tower base: every point of the curve whose abscissa is in
/// `V = x(R' + ⟨Q⟩)`, both signs, one column an abscissa.
pub struct PrimeIsogenyBase<'i> {
    pub instance: &'i PrimeInstance,
}

/// Use a tower already constructed for the decomposition oracle.  The
/// construction ledger is transferred to the factor-base phase exactly once.
pub struct PrebuiltPrimeIsogenyBase<'i> {
    pub instance: &'i PrimeInstance,
    pub tower: &'i IsogenyTower,
    pub tower_ops: GroupOps,
    pub tower_wall_ns: u64,
    pub seed: u64,
}

impl FactorBaseBuilder<PrimeCurve> for PrebuiltPrimeIsogenyBase<'_> {
    fn name(&self) -> &str {
        "prime-isogeny"
    }

    fn describe(&self, params: &Params) -> String {
        PrimeIsogenyBase {
            instance: self.instance,
        }
        .describe(params)
    }

    fn parameters(&self) -> &[(&str, &str)] {
        &[
            ("t", "tower height: |V| = 2^t; no condition on p"),
            ("seed", "public seed of the auxiliary-curve search, default 0"),
            (
                "aux",
                "ordinary (default: the charged search), supersingular (y² = x³ + x when p ≡ 3 mod 4, \
                 else y² = x³ + 1 when p ≡ 2 mod 3; #E' = p + 1, no search), ss-j1728, \
                 ss-j1728-twist, ss-j0, ss-j0-twist",
            ),
        ]
    }

    fn build(
        &self,
        _ctx: &InstanceCtx<PrimeCurve>,
        params: &Params,
        ops: &mut GroupOps,
    ) -> Result<FactorBase<PrimePoint>, String> {
        let p = self.instance.curve.p;
        let t = params.u64("t")? as u32;
        let seed = params.u64_or("seed", 0)?;
        let kind = AuxKind::parse(params.get("aux").unwrap_or("ordinary"), p)?;
        if kind != AuxKind::Ordinary || self.tower.p != p || self.tower.t != t || self.seed != seed
        {
            return Err("prebuilt isogeny tower does not match factor-base parameters".into());
        }
        let mut fb = build_isogeny_base(self.instance, self.tower, kind, t, seed)?;
        fb.cost.wall_ns = fb.cost.wall_ns.saturating_add(self.tower_wall_ns);
        ops.merge(self.tower_ops);
        Ok(fb)
    }
}

fn build_isogeny_base(
    instance: &PrimeInstance,
    tower: &IsogenyTower,
    kind: AuxKind,
    t: u32,
    seed: u64,
) -> Result<FactorBase<PrimePoint>, String> {
    let mut xs = tower.v.clone();
    xs.sort_unstable();
    let (aa, ab, an, tried) = (
        tower.aux.a,
        tower.aux.b,
        tower.aux_order,
        tower.cost.curves_tried,
    );
    let mut fb = lift_abscissae(instance, &xs, |columns| {
        if kind == AuxKind::Ordinary && an == 0 {
            format!(
                "isogeny tower t = {t}, equal-size X1(2,8) selection, E' = (a' {aa}, b' {ab}), \
                 #E' not computed, {tried} auxiliary curves tried, {columns} of 2^{t} abscissae on the curve"
            )
        } else if kind == AuxKind::Ordinary {
            format!(
                "isogeny tower t = {t}, seed = {seed}, E' = (a' {aa}, b' {ab}), #E' = {an}, \
                 {tried} auxiliary curves tried, {columns} of 2^{t} abscissae on the curve"
            )
        } else {
            format!(
                "isogeny tower t = {t}, seed = {seed}, supersingular E' = {} (a' {aa}, b' {ab}), \
                 #E' = p + 1 = {an}, no search, {columns} of 2^{t} abscissae on the curve",
                kind.name()
            )
        }
    })?;
    let c = &tower.cost;
    fb.cost.count("legendre_symbols", c.legendre_symbols);
    fb.cost.count("sqrt_solves", c.sqrt_solves);
    for (name, v) in [
        ("aux_curves_tried", c.curves_tried),
        ("aux_curves_singular", c.singular),
        ("aux_curves_filtered_out", c.filtered_out),
        ("aux_orders_computed", c.orders_computed),
        ("aux_filter_false_positives", c.filter_false_positives),
        ("aux_orders_undetermined", c.orders_undetermined),
        ("aux_two_sylow_rejected", c.two_sylow_rejected),
        ("aux_search_gae", c.search_gae),
        ("aux_count_gae", c.count_gae),
        ("aux_tower_build_gae", c.build_gae),
        ("aux_legendre_symbols", c.legendre_symbols),
        ("aux_sqrt_solves", c.sqrt_solves),
        ("aux_bsgs_table_entries", c.bsgs_table_entries),
        ("aux_selection_m", c.selection_m),
        ("aux_selection_cosets_tested", c.selection_cosets_tested),
        ("aux_selection_x_scanned", c.selection_x_scanned),
        ("aux_selection_sqrt_calls", c.selection_sqrt_calls),
        ("aux_selection_sqrt_muls", c.selection_sqrt_muls),
        ("aux_selection_target_legendre", c.selection_target_legendre),
        (
            "aux_selection_direct_fp_muls_uncharged",
            c.selection_direct_fp_muls,
        ),
        (
            "aux_selection_pow_fp_muls_uncharged",
            c.selection_pow_fp_muls,
        ),
        (
            "aux_selection_rhs_fp_muls_uncharged",
            c.selection_rhs_fp_muls,
        ),
        (
            "aux_selection_curve_check_fp_muls_uncharged",
            c.selection_curve_check_fp_muls,
        ),
        ("aux_velu_direct_fp_muls_uncharged", c.velu_direct_fp_muls),
        ("aux_velu_pow_fp_muls_uncharged", c.velu_pow_fp_muls),
        ("aux_selection_peak_frontier", c.selection_peak_frontier),
        (
            "aux_selection_peak_coset_entries",
            c.selection_peak_coset_entries,
        ),
        ("velu_evaluations_uncharged", c.velu_evaluations),
    ] {
        fb.cost.count(name, v);
    }
    if kind != AuxKind::Ordinary {
        fb.cost.count("aux_supersingular", 1);
    }
    Ok(fb)
}

impl FactorBaseBuilder<PrimeCurve> for PrimeIsogenyBase<'_> {
    fn name(&self) -> &str {
        "prime-isogeny"
    }

    fn describe(&self, params: &Params) -> String {
        if params.get("selection") == Some("equal-size") {
            return "PKM X1(2,8) isogeny tower with deterministic halving and \
                first equal-size coset search (m<=64, <=64 distinct cosets per m); \
                search is charged to the factor-base phase"
                .into();
        }
        match params.get("aux") {
            None | Some("ordinary") => format!(
                "PKM's isogeny tower: every point with x ∈ x(R' + ⟨Q⟩) for Q of order 2^t on a searched \
                 auxiliary curve, the zeros of a chain of t Vélu 2-isogeny x-maps, t = {}, seed = {}; \
                 the search is charged to the factor-base phase",
                params.get("t").unwrap_or("?"),
                params.get("seed").unwrap_or("0")
            ),
            Some(aux) => format!(
                "PKM's isogeny tower on a supersingular auxiliary curve ({aux}, #E' = p + 1, no \
                 search): every point with x ∈ x(R' + ⟨Q⟩) for Q of order 2^t, the zeros of a chain \
                 of t Vélu 2-isogeny x-maps, t = {}, seed = {}; drawing Q and the build are charged \
                 to the factor-base phase",
                params.get("t").unwrap_or("?"),
                params.get("seed").unwrap_or("0")
            ),
        }
    }

    fn parameters(&self) -> &[(&str, &str)] {
        &[
            ("t", "tower height: |V| = 2^t; no condition on p"),
            (
                "seed",
                "public seed of the auxiliary-curve search, default 0",
            ),
            (
                "aux",
                "ordinary (default: the charged search), supersingular (y² = x³ + x when p ≡ 3 mod 4, \
                  else y² = x³ + 1 when p ≡ 2 mod 3; #E' = p + 1, no search), ss-j1728, \
                  ss-j1728-twist, ss-j0, ss-j0-twist",
            ),
            (
                "family",
                "ordinary search only: any (default, every curve) or z2xz8 (the X₁(2, 8) family; \
                  every nonsingular draw has 2-Sylow exponent at least 2³)",
            ),
            ("selection", "seeded (default) or equal-size (X1(2,8), t=5, seed=0, p=1 mod 4)"),
        ]
    }

    fn build(
        &self,
        _ctx: &InstanceCtx<PrimeCurve>,
        params: &Params,
        ops: &mut GroupOps,
    ) -> Result<FactorBase<PrimePoint>, String> {
        let p = self.instance.curve.p;
        let t = u32::try_from(params.u64("t")?)
            .map_err(|_| "t must be at most 2^32 − 1".to_string())?;
        let seed = params.u64_or("seed", 0)?;
        let kind = AuxKind::parse(params.get("aux").unwrap_or("ordinary"), p)?;
        let family = AuxFamily::parse(params.get("family").unwrap_or("any"))?;
        let selection = params.get("selection").unwrap_or("seeded");
        let mut aux_ops = GroupOps::default();
        let tower = if selection == "equal-size" {
            if kind != AuxKind::Ordinary || family != AuxFamily::Z2xZ8 || t != 5 || seed != 0 {
                return Err(
                    "equal-size selection requires ordinary aux, family=z2xz8, t=5, seed=0".into(),
                );
            }
            z2xz8_equal_size_tower(&self.instance.curve, &mut aux_ops)
                .map_err(|failure| failure.reason)?
        } else if selection != "seeded" {
            return Err(format!("unknown isogeny selection {selection:?}"));
        } else if kind == AuxKind::Ordinary {
            isogeny_tower(p, t, seed, family, &mut aux_ops)?
        } else {
            supersingular_tower(p, t, seed, kind, &mut aux_ops)?
        };
        let fb = build_isogeny_base(self.instance, &tower, kind, t, seed)?;
        ops.merge(aux_ops);
        Ok(fb)
    }
}

/// Parsed spec for `prime-mixed-isogeny` / `pkm-mixed`.
pub struct MixedSpec {
    pub degrees: Vec<u64>,
    pub s: u64,
    pub seed: u64,
    pub max_curves: u64,
    pub require_x: Option<u64>,
    /// Search `[1]G … [k]G` for a point whose abscissa lies in the coset.
    pub known_k: Option<u64>,
}

pub fn mixed_spec(params: &Params) -> Result<MixedSpec, String> {
    let spec = params.get("degrees").unwrap_or("");
    let degrees: Vec<u64> = spec
        .split([',', ';'])
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>())
        .collect::<Result<_, _>>()
        .map_err(|_| format!("degrees must be a comma list of primes, not `{spec}`"))?;
    if degrees.len() < 2 {
        return Err("degrees needs at least two steps, e.g. degrees=3;5;7".into());
    }
    let s = degrees
        .iter()
        .try_fold(1u64, |acc, &q| acc.checked_mul(q))
        .ok_or("S overflows u64")?;
    Ok(MixedSpec {
        degrees,
        s,
        seed: params.u64_or("seed", 0)?,
        max_curves: params.u64_or("max_curves", 400_000)?,
        require_x: params.get("require_x").and_then(|v| v.parse::<u64>().ok()),
        known_k: params.get("known_k").and_then(|v| v.parse::<u64>().ok()),
    })
}

/// Deterministic mixed chain. `require_x` retries the coset (the seed that
/// `isogeny_tower_on` draws `R'` from) until `x` lies in the zero set — the
/// way a known column is placed inside the base. Returns the seed actually
/// used so the base and the oracle build the same chain.
/// A factor-base column whose logarithm is known before the run: the abscissa
/// `x`, the log of the column's canonical point, and which multiple of `G`.
#[derive(Clone, Copy, Debug)]
pub struct KnownCol {
    pub x: u64,
    pub log: u64,
    pub k: u64,
}

pub fn mixed_chain(
    curve: &PrimeCurve,
    g: PrimePoint,
    r: u64,
    spec: &MixedSpec,
) -> Result<
    (
        crate::cryptanalysis::pkm_smooth_tower::SmoothTower,
        Vec<KnownCol>,
    ),
    String,
> {
    use crate::cryptanalysis::ic_boundary::GroupOps;
    use crate::cryptanalysis::pkm_smooth_tower as st;
    let p = curve.p;
    let found = st::search_aux_exact(p, spec.s, spec.seed, spec.max_curves)?;
    let aux = st::Curve {
        p: found.aux.p,
        a: found.aux.a,
        b: found.aux.b,
    };

    // A required abscissa retries the coset; the known-column search does not,
    // because the multiples are matched against one fixed zero set.
    let draws = if spec.require_x.is_some() { 4096 } else { 1 };
    let mut last = String::new();
    for k in 0..draws {
        let used = spec.seed.wrapping_add(k);
        let tower = st::isogeny_tower_on(
            aux,
            found.order,
            found.q,
            &spec.degrees,
            used,
            found.curves_tried,
        )?;
        if let Some(x) = spec.require_x {
            if !tower.v.contains(&x) {
                last = format!("x = {x} not in V");
                continue;
            }
        }
        tower.verify()?;

        // Every [k]G whose abscissa lies in this V is a column with a known log.
        let kmax = spec.known_k.unwrap_or(0);
        let mut known: Vec<KnownCol> = Vec::new();
        if kmax > 0 && !g.infinity {
            let in_v: std::collections::HashSet<u64> = tower.v.iter().copied().collect();
            let mut ops = GroupOps::default();
            let mut acc = g;
            let mut seen: std::collections::HashSet<u64> = std::collections::HashSet::new();
            for kk in 1..=kmax {
                if !curve.is_identity(&acc) && in_v.contains(&acc.x) {
                    if let Some(y) = curve.sqrt(curve.rhs(acc.x)) {
                        if seen.insert(acc.x) {
                            let canon = y.min(p - y);
                            let log = if canon == acc.y { kk } else { r - kk };
                            known.push(KnownCol {
                                x: acc.x,
                                log,
                                k: kk,
                            });
                        }
                    }
                }
                acc = curve.add(&mut ops, acc, g);
            }
        }
        return Ok((tower, known));
    }
    Err(format!(
        "no coset in {draws} draws has the required abscissa ({last})"
    ))
}

/// The base over a **mixed-degree** Vélu chain:
/// `prime-mixed-isogeny:degrees=3;5;7[,seed=S][,max_curves=C]`.
///
/// `S = ∏ degrees`; `pkm_smooth_tower::search_aux_exact` finds `E'/F_p` with a
/// point `Q` of order `S`, `isogeny_tower_on` builds the chain and
/// `V = x(R' + ⟨Q⟩)` of exactly `S` abscissae (PKM §3.4 with `B > 2`), and the
/// base is every point of the curve above an abscissa of `V`, one column each.
/// The auxiliary search and the chain build are recorded as counters and are
/// not charged to `ops` in this cut, which the base's description says.
pub struct PrimeMixedIsogenyBase<'i> {
    pub instance: &'i PrimeInstance,
    /// Known columns found by `build`, reused by `known_column_logs` so the
    /// multiple search is paid once.
    pub known: std::cell::RefCell<Option<Vec<KnownCol>>>,
}

impl<'i> PrimeMixedIsogenyBase<'i> {
    pub fn new(instance: &'i PrimeInstance) -> Self {
        Self {
            instance,
            known: std::cell::RefCell::new(None),
        }
    }
}

impl FactorBaseBuilder<PrimeCurve> for PrimeMixedIsogenyBase<'_> {
    fn name(&self) -> &str {
        "prime-mixed-isogeny"
    }

    fn describe(&self, params: &Params) -> String {
        format!(
            "mixed-degree Vélu chain degrees={}{} (aux search and chain build uncharged)",
            params.get("degrees").unwrap_or("?"),
            if params.get("require_x").is_some() {
                ", coset chosen so require_x is in V"
            } else {
                ""
            }
        )
    }

    fn build(
        &self,
        ctx: &InstanceCtx<PrimeCurve>,
        params: &Params,
        ops: &mut GroupOps,
    ) -> Result<FactorBase<PrimePoint>, String> {
        let curve = &self.instance.curve;
        let spec = mixed_spec(params)?;
        // The multiple search is group additions: charge them to the base.
        ops.adds += spec.known_k.unwrap_or(0);
        let (tower, known) = mixed_chain(curve, ctx.generator, ctx.r, &spec)?;
        let (s, seed) = (spec.s, spec.seed);
        let mut xs = tower.v.clone();
        xs.sort_unstable();
        let degrees_text = params.get("degrees").unwrap_or("?").to_string();
        let mut fb = lift_abscissae(self.instance, &xs, |columns| {
            format!(
                "mixed Vélu chain {degrees_text} (S = {s}, seed = {seed}), {columns} of {s} \
                 abscissae on the curve"
            )
        })?;
        fb.cost.count("tower_levels", spec.degrees.len() as u64);
        fb.cost.count("chain_degree", s);
        if let Some(kc) = known.first() {
            fb.cost.count("known_column_k", kc.k);
        }
        fb.cost.count("known_columns", known.len() as u64);
        *self.known.borrow_mut() = Some(known);
        Ok(fb)
    }

    fn known_column_logs(
        &self,
        ctx: &InstanceCtx<PrimeCurve>,
        params: &Params,
    ) -> Result<Vec<(usize, u64)>, String> {
        let spec = mixed_spec(params)?;
        if spec.known_k.unwrap_or(0) == 0 && spec.require_x.is_none() {
            return Ok(Vec::new());
        }
        let curve = &self.instance.curve;
        let cached = self.known.borrow().clone();
        let (tower, known) = match cached {
            Some(k) => (mixed_chain(curve, ctx.generator, ctx.r, &spec)?.0, k),
            None => mixed_chain(curve, ctx.generator, ctx.r, &spec)?,
        };
        if known.is_empty() {
            return Ok(Vec::new());
        }
        let mut xs = tower.v.clone();
        xs.sort_unstable();
        let mut col_of: Vec<(u64, usize)> = Vec::new();
        let mut col = 0usize;
        for &v in &xs {
            if curve.legendre(curve.rhs(v)) < 0 {
                continue;
            }
            col_of.push((v, col));
            col += 1;
        }
        let mut out = Vec::new();
        for kc in known {
            if let Some(&(_, c)) = col_of.iter().find(|&&(x, _)| x == kc.x) {
                out.push((c, kc.log));
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ic_boundary::prime_instance_for;

    #[test]
    fn the_tower_is_the_two_power_roots_of_unity() {
        // 2013265921 = 15·2^27 + 1, the PKM rounds' p₁.
        let p = 2_013_265_921u64;
        let z = primitive_two_power_root(p, 10).unwrap();
        assert_eq!(pow_mod(z, 1 << 10, p), 1);
        assert_ne!(pow_mod(z, 1 << 9, p), 1);
        assert!(primitive_two_power_root(p, 28).is_none());
    }

    #[test]
    fn the_base_holds_exactly_the_tower_points() {
        // Any small prime curve with 2^t | p − 1 for some t ≥ 2.
        let mut seed = 1;
        let (inst, t) = loop {
            let inst = prime_instance_for(16, seed);
            let t = (inst.curve.p - 1).trailing_zeros().min(6);
            if t >= 3 {
                break (inst, t);
            }
            seed += 1;
        };
        let ctx = InstanceCtx {
            group: &inst.curve,
            generator: inst.generator_point(),
            target: inst.generator_point(),
            r: inst.r,
            cofactor: inst.cofactor,
            group_order: inst.group_order,
            name: inst.name.clone(),
            field_degree: None,
        };
        let (_, params) = Params::parse_spec(&format!("prime-kummer:t={t}")).unwrap();
        let fb = PrimeKummerBase { instance: &inst }
            .build(&ctx, &params, &mut GroupOps::default())
            .unwrap();
        let p = inst.curve.p;
        for q in &fb.points {
            assert!(inst.curve.is_on_curve(*q));
            assert_eq!(pow_mod(q.x, 1 << t, p), 1, "abscissa outside μ_2^t");
        }
        assert!(fb.abscissae <= 1 << t);
    }

    #[test]
    fn the_isogeny_tower_has_exactly_two_to_the_t_roots() {
        // A prime with v₂(p − 1) = 1, where no Kummer tower exists, and
        // one with deeper 2-adicity: the isogeny tower needs neither.
        for (p, t) in [(16_411u64, 5u32), (40_961, 6), (65_519, 4)] {
            let mut ops = GroupOps::default();
            let tower = isogeny_tower(p, t, 7, AuxFamily::Any, &mut ops).unwrap();
            assert_eq!(tower.v.len(), 1 << t);
            let mut v = tower.v.clone();
            v.sort_unstable();
            v.dedup();
            assert_eq!(v.len(), 1 << t, "|V| = 2^t, distinct");
            for &x in &tower.v {
                assert_eq!(tower.eval(x), Some(tower.c), "x = {x} is not a root");
            }
            // And nothing else is: L(x) = c has exactly the 2^t roots V.
            let roots = (0..p).filter(|&x| tower.eval(x) == Some(tower.c)).count();
            assert_eq!(roots, 1 << t, "p = {p}");
            assert_eq!(tower.steps.len(), t as usize);
            assert_eq!(tower.aux_order, tower.aux.point_count(), "Mestre order");
            assert!(tower.aux_order.is_multiple_of(1 << t));
            // The charge: every group operation of the search and build is
            // on the ledger, and the split adds up to it.
            let c = &tower.cost;
            assert_eq!(ops.adds + ops.doubles, c.search_gae + c.build_gae);
            assert!(c.curves_tried >= 1 && c.search_gae > 0 && c.build_gae > 0);
            assert_eq!(
                c.curves_tried,
                1 + c.singular
                    + c.filtered_out
                    + c.filter_false_positives
                    + c.orders_undetermined
                    + c.two_sylow_rejected
            );
            // Deterministic in (p, t, seed); another seed, another curve.
            let again = isogeny_tower(p, t, 7, AuxFamily::Any, &mut GroupOps::default()).unwrap();
            assert_eq!(again.v, tower.v);
            assert_eq!(again.cost, tower.cost);
            let other = isogeny_tower(p, t, 8, AuxFamily::Any, &mut GroupOps::default()).unwrap();
            assert_ne!(
                (other.aux.a, other.aux.b, other.r),
                (tower.aux.a, tower.aux.b, tower.r)
            );
        }
    }

    #[test]
    fn the_z2xz8_family_tries_fewer_curves_at_p_three_mod_four() {
        // p = 65,519 is 3 mod 4; the Hasse window holds several multiples
        // of 2^6. This retains the old seeded comparison.
        let p = 65_519u64;
        let t = 6u32;
        let any = isogeny_tower(p, t, 5, AuxFamily::Any, &mut GroupOps::default()).unwrap();
        let fam = isogeny_tower(p, t, 5, AuxFamily::Z2xZ8, &mut GroupOps::default()).unwrap();
        assert_eq!(fam.v.len(), 1 << t);
        let mut v = fam.v.clone();
        v.sort_unstable();
        v.dedup();
        assert_eq!(v.len(), 1 << t, "|V| = 2^t, distinct");
        for &x in &fam.v {
            assert_eq!(fam.eval(x), Some(fam.c), "x = {x} is not a root");
        }
        // The family guarantees a point of order 8 on every curve drawn,
        // so 8 | #E' — checked against the exhaustive point count — and
        // the search tries fewer curves than the any-family search at the
        // same seed (the Haar models give 2^{3−t} against 2^{−t}).
        assert!(fam.aux_order.is_multiple_of(8));
        assert_eq!(fam.aux_order, fam.aux.point_count());
        assert!(
            fam.cost.curves_tried < any.cost.curves_tried,
            "z2xz8 tried {} curves, any tried {}",
            fam.cost.curves_tried,
            any.cost.curves_tried
        );
        // Deterministic in (p, t, seed, family).
        let again = isogeny_tower(p, t, 5, AuxFamily::Z2xZ8, &mut GroupOps::default()).unwrap();
        assert_eq!(again.v, fam.v);
        assert_eq!(again.cost, fam.cost);
    }

    #[test]
    fn the_z2xz8_family_builds_degree32_at_p_one_mod_four() {
        for p in [769u64, 881, 929, 5_569, 5_857, 5_953] {
            assert_eq!(p % 4, 1);
            let tower = isogeny_tower(p, 5, 0, AuxFamily::Z2xZ8, &mut GroupOps::default()).unwrap();
            assert_eq!(tower.aux_order, tower.aux.point_count());
            assert_eq!(tower.v.len(), 32);
            let mut distinct = tower.v.clone();
            distinct.sort_unstable();
            distinct.dedup();
            assert_eq!(distinct.len(), 32);
            for &x in &tower.v {
                assert_eq!(tower.eval(x), Some(tower.c));
            }
            assert!(tower
                .aux
                .is_identity(&tower.aux.mul(&mut GroupOps::default(), tower.q, 32)));
            assert!(!tower
                .aux
                .is_identity(&tower.aux.mul(&mut GroupOps::default(), tower.q, 16)));
        }
    }

    #[test]
    fn the_six_halving_selected_cosets_replay_through_native_velu() {
        // Frozen selection: z2xz8_halving_selection_20261128.json, SHA-256
        // 59f800a5405e151b6ee217b46f159728de525bed4fab4d1ef717224e6846048f.
        // Tuples: p, auxiliary a/b, Q, R, target b, target columns, sorted V.
        let cases = [
            (
                769,
                597,
                549,
                (11, 96),
                (5, 382),
                1,
                16,
                [
                    5, 56, 58, 95, 96, 120, 149, 187, 230, 232, 253, 264, 275, 349, 368, 415, 455,
                    486, 504, 506, 519, 524, 530, 558, 561, 598, 606, 649, 663, 665, 693, 736,
                ],
            ),
            (
                881,
                458,
                149,
                (9, 338),
                (27, 414),
                13,
                20,
                [
                    27, 65, 69, 70, 74, 112, 126, 258, 306, 319, 329, 335, 376, 395, 416, 428, 499,
                    505, 506, 530, 533, 596, 628, 641, 729, 774, 780, 838, 839, 848, 862, 878,
                ],
            ),
            (
                929,
                884,
                928,
                (12, 46),
                (21, 297),
                6,
                20,
                [
                    21, 136, 153, 234, 253, 275, 278, 309, 314, 317, 319, 350, 355, 398, 406, 461,
                    481, 482, 548, 554, 591, 650, 731, 737, 751, 771, 783, 809, 846, 848, 865, 883,
                ],
            ),
            (
                5_569,
                1_443,
                4_671,
                (31, 2_694),
                (13, 1_954),
                3,
                17,
                [
                    13, 392, 563, 606, 735, 779, 908, 948, 962, 1050, 1073, 1198, 1565, 1612, 2876,
                    3381, 3619, 3769, 3789, 3793, 3864, 4465, 4473, 4519, 4821, 4925, 4957, 4979,
                    5227, 5262, 5547, 5549,
                ],
            ),
            (
                5_857,
                3_813,
                4_897,
                (27, 396),
                (29, 2_488),
                23,
                17,
                [
                    29, 73, 135, 315, 415, 487, 785, 954, 1012, 1264, 1426, 1868, 1922, 1948, 2282,
                    2615, 3059, 3241, 3440, 3684, 3722, 3830, 4151, 4289, 4451, 4621, 4658, 4950,
                    5115, 5360, 5620, 5690,
                ],
            ),
            (
                5_953,
                2_522,
                4_027,
                (364, 2_652),
                (6, 917),
                19,
                20,
                [
                    6, 19, 157, 583, 706, 969, 978, 1150, 1378, 1588, 1855, 1988, 1995, 2262, 2315,
                    2342, 2465, 2495, 2565, 2628, 2866, 3027, 3192, 3230, 4230, 4527, 4804, 5458,
                    5476, 5516, 5777, 5913,
                ],
            ),
        ];
        for (p, a, b, (qx, qy), (rx, ry), target_b, expected_columns, expected_v) in cases {
            let aux = PrimeCurve { p, a, b };
            let q = PrimePoint::affine(qx, qy);
            let r = PrimePoint::affine(rx, ry);
            let n = aux.point_count();
            let tower = finish_tower(
                p,
                5,
                aux,
                n,
                q,
                Some(r),
                &mut SplitMix(0),
                &mut GroupOps::default(),
                IsogenyTowerCost::default(),
            )
            .unwrap();
            assert_eq!(tower.q, q);
            assert_eq!(tower.r, r);
            let mut v = tower.v.clone();
            v.sort_unstable();
            assert_eq!(v, expected_v);
            assert!(v.iter().all(|&x| tower.eval(x) == Some(tower.c)));
            let target = PrimeCurve {
                p,
                a: 1,
                b: target_b,
            };
            let columns = v
                .iter()
                .filter(|&&x| target.legendre(target.rhs(x)) >= 0)
                .count();
            assert_eq!(columns, expected_columns);
            let interval = (0..32)
                .filter(|&x| target.legendre(target.rhs(x)) >= 0)
                .count();
            assert_eq!(columns, interval);
            let selected = z2xz8_equal_size_tower(&target, &mut GroupOps::default()).unwrap();
            assert_eq!((selected.q, selected.r), (q, r));
            assert_eq!(
                selected
                    .v
                    .iter()
                    .copied()
                    .collect::<std::collections::HashSet<_>>()
                    .len(),
                32
            );
            assert_eq!(selected.aux_order, 0);
            assert_eq!(
                selected.cost.curves_tried,
                match p {
                    769 => 4,
                    881 => 7,
                    929 => 9,
                    5_569 => 2,
                    5_857 => 4,
                    5_953 => 10,
                    _ => unreachable!(),
                }
            );
            assert_eq!(
                selected.cost.selection_cosets_tested,
                match p {
                    769 => 2,
                    881 => 11,
                    929 => 8,
                    5_569 => 10,
                    5_857 => 15,
                    5_953 => 3,
                    _ => unreachable!(),
                }
            );
            assert!(selected.cost.selection_sqrt_calls > 0);
            assert!(selected.cost.selection_sqrt_muls > 0);
            assert!(selected.cost.selection_direct_fp_muls > 0);
            assert!(selected.cost.selection_pow_fp_muls > 0);
            assert_eq!(
                selected.cost.selection_rhs_fp_muls,
                3 * (32
                    + selected.cost.selection_x_scanned
                    + 32 * selected.cost.selection_cosets_tested)
            );
            assert!(selected.cost.selection_curve_check_fp_muls > 0);
            assert!(selected.cost.velu_direct_fp_muls > 0);
            assert!(selected.cost.velu_pow_fp_muls > 0);
            assert!(selected.cost.selection_peak_frontier > 0);
            assert!(selected.cost.selection_peak_coset_entries > 0);
            assert_eq!(
                selected.cost.selection_trace.len() as u64,
                selected.cost.curves_tried
            );
            assert_eq!(
                selected
                    .cost
                    .selection_trace
                    .iter()
                    .map(|a| a.cosets.len())
                    .sum::<usize>() as u64,
                selected.cost.selection_cosets_tested,
            );
            let trace = selected
                .cost
                .selection_trace
                .iter()
                .map(|a| {
                    serde_json::json!({
                        "m": a.m, "status": a.status, "aux": a.aux,
                        "q": a.q.map(|q| [q.x, q.y]),
                        "x_scanned": a.x_scanned,
                        "skipped_nonpoints": a.skipped_nonpoints,
                        "skipped_two_r_in_subgroup": a.skipped_two_r_in_subgroup,
                        "skipped_duplicate_cosets": a.skipped_duplicate_cosets,
                        "cosets": a.cosets.iter().map(|c| serde_json::json!({
                            "r": [c.r.x, c.r.y], "v": c.v, "abscissae": c.target_columns,
                        })).collect::<Vec<_>>(),
                    })
                })
                .collect::<Vec<_>>();
            eprintln!(
                "PKM_TRACE {}",
                serde_json::json!({"p": p, "attempts": trace})
            );
            eprintln!(
                "PKM_SELECT p={p} m={} draws={} cosets={} x_scanned={} sqrt_calls={} sqrt_muls={} target_legendre={} search_gae={} build_gae={} peak_frontier={} peak_cosets={}",
                selected.cost.selection_m,
                selected.cost.curves_tried,
                selected.cost.selection_cosets_tested,
                selected.cost.selection_x_scanned,
                selected.cost.selection_sqrt_calls,
                selected.cost.selection_sqrt_muls,
                selected.cost.selection_target_legendre,
                selected.cost.search_gae,
                selected.cost.build_gae,
                selected.cost.selection_peak_frontier,
                selected.cost.selection_peak_coset_entries,
            );
            let mut selected_v = selected.v;
            selected_v.sort_unstable();
            assert_eq!(selected_v, expected_v);
        }
    }

    #[test]
    fn equal_size_selector_retains_censored_work() {
        let target = PrimeCurve { p: 769, a: 1, b: 1 };
        let mut ops = GroupOps::default();
        let failure = z2xz8_equal_size_tower_bounded(&target, &mut ops, 4, 1).unwrap_err();
        assert!(failure.reason.contains("no equal-size"));
        assert_eq!(failure.cost.curves_tried, 4);
        assert_eq!(failure.cost.selection_cosets_tested, 1);
        assert_eq!(failure.cost.selection_trace.len(), 4);
        assert_eq!(failure.cost.selection_trace[0].status, "singular");
        assert_eq!(failure.cost.selection_trace[3].status, "coset_cap");
        assert_eq!(failure.cost.selection_trace[3].cosets.len(), 1);
        assert_eq!(failure.cost.search_gae, ops.adds + ops.doubles);
        assert!(failure.cost.selection_sqrt_muls > 0);
    }

    #[test]
    fn mestre_orders_agree_with_point_counting() {
        let p = 10_007u64;
        let mut rng = SplitMix(3);
        let w = (4 * p).isqrt();
        let mut cost = IsogenyTowerCost::default();
        let mut done = 0;
        while done < 40 {
            let e = PrimeCurve {
                p,
                a: rng.range(0, p),
                b: rng.range(1, p),
            };
            let disc =
                (mul(4, mul(mul(e.a, e.a, p), e.a, p), p) + mul(27, mul(e.b, e.b, p), p)) % p;
            if disc == 0 {
                continue;
            }
            let mut ops = GroupOps::default();
            let n = e.point_count();
            if let Some(m) =
                mestre_order(&e, &mut rng, p + 1 - w, p + 1 + w, 16, &mut ops, &mut cost)
            {
                assert_eq!(m, n);
            }
            // The filter never drops a curve whose order is a multiple.
            for t in 1..6u32 {
                let pt = random_point(&e, &mut rng, &mut cost);
                let (hits, _, _) =
                    class_hits(&e, pt, 1 << t, p + 1 - w, p + 1 + w, &mut ops, &mut 0);
                if n.is_multiple_of(1 << t) {
                    assert!(hits >= 1);
                }
            }
            done += 1;
        }
    }

    #[test]
    fn the_isogeny_base_holds_exactly_the_tower_points_that_lift() {
        let inst = prime_instance_for(16, 3);
        let ctx = InstanceCtx {
            group: &inst.curve,
            generator: inst.generator_point(),
            target: inst.generator_point(),
            r: inst.r,
            cofactor: inst.cofactor,
            group_order: inst.group_order,
            name: inst.name.clone(),
            field_degree: None,
        };
        let t = 5;
        let (_, params) = Params::parse_spec(&format!("prime-isogeny:t={t},seed=2")).unwrap();
        let mut ops = GroupOps::default();
        let fb = PrimeIsogenyBase { instance: &inst }
            .build(&ctx, &params, &mut ops)
            .unwrap();
        let p = inst.curve.p;
        let mut tower_ops = GroupOps::default();
        let tower = isogeny_tower(p, t, 2, AuxFamily::Any, &mut tower_ops).unwrap();
        let mut prebuilt_ops = GroupOps::default();
        let prebuilt = PrebuiltPrimeIsogenyBase {
            instance: &inst,
            tower: &tower,
            tower_ops,
            tower_wall_ns: 7,
            seed: 2,
        }
        .build(&ctx, &params, &mut prebuilt_ops)
        .unwrap();
        assert_eq!(prebuilt.abscissa_list, fb.abscissa_list);
        assert_eq!(prebuilt.points, fb.points);
        assert_eq!(
            prebuilt.cost.get("aux_search_gae"),
            fb.cost.get("aux_search_gae")
        );
        assert_eq!(prebuilt_ops, ops);
        assert!(prebuilt.cost.wall_ns >= 7);
        let lifting: Vec<u64> = {
            let mut v: Vec<u64> = tower
                .v
                .iter()
                .copied()
                .filter(|&x| inst.curve.legendre(inst.curve.rhs(x)) >= 0)
                .collect();
            v.sort_unstable();
            v
        };
        assert_eq!(
            fb.abscissa_list, lifting,
            "the base's x-set is V ∩ x(E(F_p))"
        );
        for q in &fb.points {
            assert!(inst.curve.is_on_curve(*q));
        }
        assert_eq!(fb.columns, lifting.len());
        // The search is charged on the build's ledger and recorded apart.
        assert_eq!(
            ops.adds + ops.doubles,
            fb.cost.get("aux_search_gae") + fb.cost.get("aux_tower_build_gae")
        );
        assert!(fb.cost.get("aux_curves_tried") >= 1);
        assert!(PrimeIsogenyBase { instance: &inst }
            .build(
                &ctx,
                &Params::parse_spec("prime-isogeny:t=40").unwrap().1,
                &mut ops
            )
            .is_err());
    }

    /// `p` prime, by trial division (test helper).
    fn is_prime(n: u64) -> bool {
        n >= 2
            && (2..)
                .take_while(|d| d * d <= n)
                .all(|d| !n.is_multiple_of(d))
    }

    /// `L(x)` over `BigUint`, written independently of [`IsogenyTower::eval`].
    fn big_eval(p: u64, steps: &[VeluStep], x: u64) -> Option<u64> {
        use num_bigint::BigUint;
        use num_traits::Zero;
        let pb = BigUint::from(p);
        let mut y = BigUint::from(x);
        for s in steps {
            let d = (&y + &pb - BigUint::from(s.xi)) % &pb;
            if d.is_zero() {
                return None;
            }
            let inv = d.modpow(&(&pb - 2u32), &pb);
            y = (&y + BigUint::from(s.tau) * inv) % &pb;
        }
        Some(y.to_u64_digits().first().copied().unwrap_or(0))
    }

    #[test]
    fn supersingular_aux_curves_have_p_plus_one_points() {
        let primes: Vec<u64> = (67..3000u64).filter(|&p| is_prime(p)).collect();
        let mut checked = 0;
        for &p in &primes {
            for kind in [
                AuxKind::SsJ1728,
                AuxKind::SsJ1728Twist,
                AuxKind::SsJ0,
                AuxKind::SsJ0Twist,
            ] {
                match supersingular_aux(p, kind) {
                    Ok(e) => {
                        assert_eq!(e.point_count(), p + 1, "{kind:?} at p = {p}");
                        checked += 1;
                    }
                    Err(_) => {
                        // Refused exactly when the curve is ordinary.
                        let e = match kind {
                            AuxKind::SsJ1728 => PrimeCurve { p, a: 1, b: 0 },
                            AuxKind::SsJ0 => PrimeCurve { p, a: 0, b: 1 },
                            _ => continue,
                        };
                        assert_ne!(e.point_count(), p + 1, "{kind:?} refused at p = {p}");
                    }
                }
            }
        }
        assert!(checked > 600);
        assert_eq!(
            AuxKind::parse("supersingular", 14_680_063),
            Ok(AuxKind::SsJ1728)
        );
        assert_eq!(
            AuxKind::parse("supersingular", 786_433),
            Err("aux=supersingular needs p ≡ 3 (mod 4) or p ≡ 2 (mod 3); p = 786433".into())
        );
        assert_eq!(
            AuxKind::parse("supersingular", 786_437).unwrap(),
            AuxKind::SsJ0
        );
    }

    #[test]
    fn the_supersingular_tower_has_exactly_two_to_the_t_roots() {
        use crate::cryptanalysis::two_sylow_search::big_double;
        use num_bigint::BigUint;
        // p ≡ 3 mod 4 with v₂(p + 1) ≥ t + 1, some also ≡ 2 mod 3.
        let cases: Vec<(u64, u32)> = (400..40_000u64)
            .filter(|&p| is_prime(p) && p % 4 == 3 && (p + 1).trailing_zeros() >= 5)
            .take(12)
            .map(|p| (p, ((p + 1).trailing_zeros() - 1).min(6)))
            .collect();
        assert!(cases.len() >= 10);
        let mut towers = 0;
        for (p, t) in cases {
            for kind in [
                AuxKind::SsJ1728,
                AuxKind::SsJ1728Twist,
                AuxKind::SsJ0,
                AuxKind::SsJ0Twist,
            ] {
                if supersingular_aux(p, kind).is_err() {
                    continue;
                }
                let mut ops = GroupOps::default();
                let tower = supersingular_tower(p, t, 3, kind, &mut ops).unwrap();
                towers += 1;
                assert_eq!(tower.aux_order, p + 1);
                assert_eq!(tower.aux.point_count(), p + 1, "{kind:?} p = {p}");
                let mut v = tower.v.clone();
                v.sort_unstable();
                v.dedup();
                assert_eq!(v.len(), 1 << t, "|V| = 2^t, distinct");
                for &x in &tower.v {
                    assert_eq!(tower.eval(x), Some(tower.c));
                    assert_eq!(big_eval(p, &tower.steps, x), Some(tower.c), "BigUint L(x)");
                }
                let roots: Vec<u64> = (0..p).filter(|&x| tower.eval(x) == Some(tower.c)).collect();
                assert_eq!(roots, v, "the roots of L(x) = c are exactly V (p = {p})");
                // Q has order exactly 2^t, over BigUint.
                let (pb, ab) = (BigUint::from(p), BigUint::from(tower.aux.a));
                let mut q = Some((BigUint::from(tower.q.x), BigUint::from(tower.q.y)));
                for i in 1..t {
                    q = big_double(&pb, &ab, &q);
                    assert!(q.is_some(), "[2^{i}]Q = O");
                }
                assert!(big_double(&pb, &ab, &q).is_none(), "[2^t]Q ≠ O");
                // The charge: one curve, no search, every operation in the build.
                let c = &tower.cost;
                assert_eq!(c.curves_tried, 1);
                assert_eq!(c.search_gae, 0);
                assert_eq!(ops.adds + ops.doubles, c.build_gae);
                let again = supersingular_tower(p, t, 3, kind, &mut GroupOps::default()).unwrap();
                assert_eq!(again.v, tower.v);
            }
        }
        assert!(towers >= 24);
        // No point of order 2^t beyond the 2-Sylow subgroup.
        let p = 14_680_063u64; // 7·2^21 − 1
        assert!(supersingular_tower(p, 20, 0, AuxKind::SsJ1728, &mut GroupOps::default()).is_ok());
        assert!(
            supersingular_tower(p, 20, 0, AuxKind::SsJ1728Twist, &mut GroupOps::default()).is_ok()
        );
    }

    #[test]
    fn the_supersingular_base_holds_exactly_the_tower_points_that_lift() {
        // A prime-order instance over a prime with v₂(p + 1) ≥ 6.
        let mut seed = 1;
        let inst = loop {
            let inst = crate::cryptanalysis::ic_boundary::find_prime_order_curve(16, seed);
            if inst.curve.p % 4 == 3 && (inst.curve.p + 1).trailing_zeros() >= 6 {
                break inst;
            }
            seed += 1;
            assert!(seed < 20_000, "no instance found");
        };
        let ctx = InstanceCtx {
            group: &inst.curve,
            generator: inst.generator_point(),
            target: inst.generator_point(),
            r: inst.r,
            cofactor: inst.cofactor,
            group_order: inst.group_order,
            name: inst.name.clone(),
            field_degree: None,
        };
        let t = 5;
        let (_, params) =
            Params::parse_spec(&format!("prime-isogeny:t={t},seed=2,aux=supersingular")).unwrap();
        let mut ops = GroupOps::default();
        let fb = PrimeIsogenyBase { instance: &inst }
            .build(&ctx, &params, &mut ops)
            .unwrap();
        let p = inst.curve.p;
        let tower =
            supersingular_tower(p, t, 2, AuxKind::SsJ1728, &mut GroupOps::default()).unwrap();
        let mut lifting: Vec<u64> = tower
            .v
            .iter()
            .copied()
            .filter(|&x| inst.curve.legendre(inst.curve.rhs(x)) >= 0)
            .collect();
        lifting.sort_unstable();
        assert_eq!(fb.abscissa_list, lifting);
        assert_eq!(ops.adds + ops.doubles, fb.cost.get("aux_tower_build_gae"));
        assert_eq!(fb.cost.get("aux_search_gae"), 0);
        assert_eq!(fb.cost.get("aux_supersingular"), 1);
        // The ordinary default is unchanged by the option.
        let (_, ord) = Params::parse_spec(&format!("prime-isogeny:t={t},seed=2")).unwrap();
        let (_, ord2) =
            Params::parse_spec(&format!("prime-isogeny:t={t},seed=2,aux=ordinary")).unwrap();
        let a = PrimeIsogenyBase { instance: &inst }
            .build(&ctx, &ord, &mut GroupOps::default())
            .unwrap();
        let b = PrimeIsogenyBase { instance: &inst }
            .build(&ctx, &ord2, &mut GroupOps::default())
            .unwrap();
        assert_eq!(a.abscissa_list, b.abscissa_list);
        assert_eq!(a.cost.get("aux_supersingular"), 0);
    }
}
