// Vendored subset of src/cryptanalysis/glv_invariant_base.rs (root finding over F_p, verbatim lines 96-110, 1073-1453).
use rand::rngs::StdRng; use rand::{Rng, SeedableRng}; use serde::Serialize;
use crate::cryptanalysis::residual_walk::{inv_mod, is_prime_u64, pow_mod, sqrt_mod};
pub fn mulm(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}
pub fn addm(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}
pub fn subm(a: u64, b: u64, m: u64) -> u64 {
    addm(a % m, m - b % m, m)
}
fn negm(a: u64, m: u64) -> u64 {
    subm(0, a, m)
}

/// The multiplicative order of `lambda` modulo the prime `r`, by
/// factoring `r − 1` with trial division.  `r < 2^62`.
fn poly_trim(mut v: Vec<u64>) -> Vec<u64> {
    while v.last() == Some(&0) {
        v.pop();
    }
    v
}

/// Field operations performed by the shared rational-root finder.
///
/// An observer is called before each represented operation.  This lets a
/// caller refuse work without confusing that refusal with the root finder's
/// cooperative deadline.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RootFieldOperation {
    Multiplication,
    Addition,
    Inversion,
}

#[inline]
fn root_mul<E>(
    a: u64,
    b: u64,
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<u64, E> {
    observe(RootFieldOperation::Multiplication)?;
    Ok(mulm(a, b, p))
}

#[inline]
fn root_add<E>(
    a: u64,
    b: u64,
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<u64, E> {
    observe(RootFieldOperation::Addition)?;
    Ok(addm(a, b, p))
}

#[inline]
fn root_sub<E>(
    a: u64,
    b: u64,
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<u64, E> {
    observe(RootFieldOperation::Addition)?;
    Ok(subm(a, b, p))
}

#[inline]
fn root_neg<E>(
    a: u64,
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<u64, E> {
    observe(RootFieldOperation::Addition)?;
    Ok(negm(a, p))
}

#[inline]
fn root_inv<E>(
    a: u64,
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<u64, E> {
    observe(RootFieldOperation::Inversion)?;
    Ok(inv_mod(a, p))
}

fn poly_mul_observed<E>(
    a: &[u64],
    b: &[u64],
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<Vec<u64>, E> {
    if a.is_empty() || b.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            let product = root_mul(x, y, p, observe)?;
            out[i + j] = root_add(out[i + j], product, p, observe)?;
        }
    }
    Ok(poly_trim(out))
}

fn poly_rem_observed<E>(
    a: &[u64],
    m: &[u64],
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<Vec<u64>, E> {
    let mut a = a.to_vec();
    let dm = m.len() - 1;
    let inv_lead = root_inv(m[dm], p, observe)?;
    while a.len() > dm {
        let da = a.len() - 1;
        let c = root_mul(a[da], inv_lead, p, observe)?;
        if c != 0 {
            for k in 0..=dm {
                let product = root_mul(c, m[k], p, observe)?;
                a[da - dm + k] = root_sub(a[da - dm + k], product, p, observe)?;
            }
        }
        a.pop();
        a = poly_trim(a);
    }
    Ok(a)
}

fn poly_gcd_observed<E>(
    a: &[u64],
    b: &[u64],
    p: u64,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<Vec<u64>, E> {
    let (mut a, mut b) = (poly_trim(a.to_vec()), poly_trim(b.to_vec()));
    while !b.is_empty() {
        let r = poly_rem_observed(&a, &b, p, observe)?;
        a = b;
        b = r;
    }
    if let Some(&lead) = a.last() {
        let inv = root_inv(lead, p, observe)?;
        for c in &mut a {
            *c = root_mul(*c, inv, p, observe)?;
        }
    }
    Ok(a)
}

/// `base^e mod m`.
fn poly_powmod_observed<E>(
    base: &[u64],
    mut e: u64,
    m: &[u64],
    p: u64,
    deadline: Option<std::time::Instant>,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<Option<Vec<u64>>, E> {
    let mut acc = vec![1u64];
    let mut b = poly_rem_observed(base, m, p, observe)?;
    while e > 0 {
        if deadline.is_some_and(|d| std::time::Instant::now() >= d) {
            return Ok(None);
        }
        if e & 1 == 1 {
            let product = poly_mul_observed(&acc, &b, p, observe)?;
            acc = poly_rem_observed(&product, m, p, observe)?;
        }
        let square = poly_mul_observed(&b, &b, p, observe)?;
        b = poly_rem_observed(&square, m, p, observe)?;
        e >>= 1;
    }
    Ok(Some(acc))
}

#[cfg(test)]
fn poly_mul(a: &[u64], b: &[u64], p: u64, muls: &mut u64) -> Vec<u64> {
    let mut observe = |operation| {
        if operation == RootFieldOperation::Multiplication {
            *muls += 1;
        }
        Ok::<(), std::convert::Infallible>(())
    };
    match poly_mul_observed(a, b, p, &mut observe) {
        Ok(product) => product,
        Err(never) => match never {},
    }
}

/// The roots in `F_p` of a polynomial (coefficients low to high), by
/// `gcd(x^p − x, f)` and Cantor–Zassenhaus splitting.  Deterministic
/// in `seed`.
pub fn poly_roots_fp(f: &[u64], p: u64, seed: u64) -> Vec<u64> {
    let mut muls = 0u64;
    poly_roots_fp_counted(f, p, seed, &mut muls)
}

/// [`poly_roots_fp`] with its `F_p` multiplications added to `muls`.
pub fn poly_roots_fp_counted(f: &[u64], p: u64, seed: u64, muls: &mut u64) -> Vec<u64> {
    poly_roots_fp_counted_until(f, p, seed, muls, None)
        .expect("root extraction without a deadline cannot time out")
}

/// The same exact rational roots, or `None` when the shared deadline expires.
/// In particular, an interrupted randomized split is never an empty root set.
/// Requires a prime modulus. The arithmetic and deterministic split stream are
/// shared with [`poly_roots_fp_counted`]; counts before cancellation are kept.
pub fn poly_roots_fp_counted_until(
    f: &[u64],
    p: u64,
    seed: u64,
    muls: &mut u64,
    deadline: Option<std::time::Instant>,
) -> Option<Vec<u64>> {
    let mut observe = |operation| {
        if operation == RootFieldOperation::Multiplication {
            *muls += 1;
        }
        Ok::<(), std::convert::Infallible>(())
    };
    match poly_roots_fp_observed_until(f, p, seed, deadline, &mut observe) {
        Ok(roots) => roots,
        Err(never) => match never {},
    }
}

/// The same deterministic rational-root extraction with a fallible operation
/// observer.  The observer runs immediately before every field multiplication,
/// addition/subtraction, and inversion.  Its error is returned distinctly from
/// `Ok(None)`, which means only that the cooperative deadline expired.
pub(crate) fn poly_roots_fp_observed_until<E>(
    f: &[u64],
    p: u64,
    seed: u64,
    deadline: Option<std::time::Instant>,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<Option<Vec<u64>>, E> {
    let mut roots = Vec::new();
    match poly_roots_fp_observed_into_until(f, p, seed, deadline, &mut roots, observe)? {
        Some(()) => Ok(Some(roots)),
        None => Ok(None),
    }
}

/// Caller-owned output for the observed rational-root kernel.
///
/// The accounted F4 visitor uses this boundary to allocate the result under
/// its call token *before* the kernel writes it, and then carries the same
/// owner across filtering and traversal.  The ordinary `Vec` implementation
/// below preserves the public root APIs.  Polynomial workspace inside the
/// kernel remains a separate storage-policy migration.
pub(crate) trait RootOutput<E> {
    fn try_push_root(&mut self, root: u64) -> Result<(), E>;
    fn try_store_only_root(&mut self, root: u64) -> Result<(), E>;
    fn sort_unstable_dedup(&mut self);
}

impl<E> RootOutput<E> for Vec<u64> {
    fn try_push_root(&mut self, root: u64) -> Result<(), E> {
        self.push(root);
        Ok(())
    }

    fn try_store_only_root(&mut self, root: u64) -> Result<(), E> {
        debug_assert!(self.is_empty());
        *self = vec![root];
        Ok(())
    }

    fn sort_unstable_dedup(&mut self) {
        self.sort_unstable();
        self.dedup();
    }
}

/// The observed root kernel with storage supplied by the caller for the final
/// result. `output` must be empty on entry. `Ok(None)` may leave a partial
/// output, which the caller must discard; `Err` has the same requirement.
pub(crate) fn poly_roots_fp_observed_into_until<E>(
    f: &[u64],
    p: u64,
    seed: u64,
    deadline: Option<std::time::Instant>,
    output: &mut impl RootOutput<E>,
    observe: &mut impl FnMut(RootFieldOperation) -> Result<(), E>,
) -> Result<Option<()>, E> {
    let expired = || deadline.is_some_and(|d| std::time::Instant::now() >= d);
    if expired() {
        return Ok(None);
    }
    let f = poly_trim(f.to_vec());
    if f.len() <= 1 {
        return Ok(Some(()));
    }
    if p == 2 {
        for x in 0..2 {
            let mut value = 0;
            for &coefficient in f.iter().rev() {
                value = root_mul(value, x, p, observe)?;
                value = root_add(value, coefficient, p, observe)?;
            }
            if value == 0 {
                output.try_push_root(x)?;
            }
        }
        return Ok(Some(()));
    }
    if f.len() == 2 {
        let inverse = root_inv(f[1], p, observe)?;
        let scaled = root_mul(f[0], inverse, p, observe)?;
        output.try_store_only_root(root_neg(scaled, p, observe)?)?;
        return Ok(Some(()));
    }
    // x^p − x mod f
    let Some(xp) = poly_powmod_observed(&[0, 1], p, &f, p, deadline, observe)? else {
        return Ok(None);
    };
    let mut xp_minus_x = xp;
    if xp_minus_x.len() < 2 {
        xp_minus_x.resize(2, 0);
    }
    xp_minus_x[1] = root_sub(xp_minus_x[1], 1, p, observe)?;
    let g = poly_gcd_observed(&f, &poly_trim(xp_minus_x), p, observe)?;
    let mut rng = StdRng::seed_from_u64(seed ^ 0x524F_4F54);
    let mut stack = vec![g];
    while let Some(h) = stack.pop() {
        if expired() {
            return Ok(None);
        }
        match h.len() {
            0 | 1 => {}
            2 => {
                let inverse = root_inv(h[1], p, observe)?;
                let scaled = root_mul(h[0], inverse, p, observe)?;
                output.try_push_root(root_neg(scaled, p, observe)?)?;
            }
            _ => {
                // Split h with gcd((x + δ)^((p−1)/2) − 1, h).
                let delta = rng.gen_range(0..p);
                let Some(mut s) =
                    poly_powmod_observed(&[delta, 1], (p - 1) / 2, &h, p, deadline, observe)?
                else {
                    return Ok(None);
                };
                if s.is_empty() {
                    s.push(0);
                }
                s[0] = root_sub(s[0], 1, p, observe)?;
                let d = poly_gcd_observed(&h, &poly_trim(s), p, observe)?;
                if d.len() <= 1 || d.len() == h.len() {
                    stack.push(h);
                    continue;
                }
                let mut q = h.clone();
                // h / d by long division (exact).
                let mut quotient = vec![0u64; h.len() - d.len() + 1];
                let inv_lead = root_inv(*d.last().unwrap(), p, observe)?;
                while q.len() >= d.len() && !q.is_empty() {
                    let dq = q.len() - 1;
                    let c = root_mul(q[dq], inv_lead, p, observe)?;
                    quotient[dq - (d.len() - 1)] = c;
                    for k in 0..d.len() {
                        let product = root_mul(c, d[k], p, observe)?;
                        q[dq - (d.len() - 1) + k] =
                            root_sub(q[dq - (d.len() - 1) + k], product, p, observe)?;
                    }
                    q.pop();
                    q = poly_trim(q);
                }
                stack.push(d);
                stack.push(poly_trim(quotient));
            }
        }
    }
    output.sort_unstable_dedup();
    if expired() {
        Ok(None)
    } else {
        Ok(Some(()))
    }
}

