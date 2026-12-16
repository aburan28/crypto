//! Optional ordered storage for the original exhaustive native reduction.
//! Arithmetic, first-divisor choice, counters and refusal points stay explicit.

use super::*;
use certified_relations::native_frontier::OrderedFrontier;

fn checked_degree(m: &[u32], arity: usize) -> Option<u32> {
    if m.len() != arity {
        return None;
    }
    m.iter()
        .try_fold(0u32, |sum, exponent| sum.checked_add(*exponent))
}

pub(super) fn eligible(f: &Poly, basis: &[Poly], p: u64, opts: &F4Options) -> bool {
    if !matches!(p, 2147483647 | 9007199254740881)
        || opts.order != Ordering::Grevlex
        || visit_accounting_active()
        || crate::cryptanalysis::jv_bitops::enabled()
    {
        return false;
    }
    let Some((first, _)) = basis.first().and_then(|g| g.first()) else {
        return false;
    };
    let arity = first.len();
    if arity == 0 || f.iter().any(|(m, _)| checked_degree(m, arity).is_none()) {
        return false;
    }
    // Lower terms have no greater degree than the leading term. Thus every
    // shifted term has degree <= the current leading degree; the comparator's
    // original u32 degree sums stay in the checked domain throughout reduction.
    basis.iter().all(|g| {
        let Some(degree) = g.first().and_then(|(m, _)| checked_degree(m, arity)) else {
            return false;
        };
        g.iter()
            .all(|(m, _)| checked_degree(m, arity).is_some_and(|d| d <= degree))
    })
}

fn original_grevlex(a: &[u32], b: &[u32]) -> std::cmp::Ordering {
    cmp_monomial(a, b, Ordering::Grevlex)
}

pub(super) fn reduces_to_zero(
    f: &Poly,
    basis: &[Poly],
    p: u64,
    opts: &F4Options,
    stats: &mut TraceStats,
) -> bool {
    stats.certification_reductions += 1;
    let mut work = OrderedFrontier::new(original_grevlex);
    for (m, c) in f {
        let v = work.coefficient_mut(m.clone());
        *v = (*v + c) % p;
    }
    let mut steps = 0usize;
    while !work.is_empty() {
        if expired(opts) || steps >= 1_000_000 || work.len() > 100_000 {
            return false;
        }
        let (m, c) = work.pop_leading().unwrap();
        if c == 0 {
            continue;
        }
        steps += 1;
        stats.certification_term_steps += 1;
        // BEGIN native symbolic observation: the original predicate runs once.
        #[cfg(feature = "relation-native-symbolic-inventory")]
        let selected = basis.iter().find(|g| divides(&g[0].0, &m));
        #[cfg(feature = "relation-native-symbolic-inventory")]
        if relation_native_symbolic_inventory::is_collecting() {
            let choice = selected.map(|g| {
                (
                    basis.iter().position(|v| std::ptr::eq(v, g)).unwrap(),
                    g.len() - 1,
                )
            });
            relation_native_symbolic_inventory::record_lookup(&m, choice);
        }
        #[cfg(feature = "relation-native-symbolic-inventory")]
        let Some(g) = selected
        else {
            return false;
        };
        // END native symbolic observation
        #[cfg(not(feature = "relation-native-symbolic-inventory"))]
        let Some(g) = basis.iter().find(|g| divides(&g[0].0, &m)) else {
            return false;
        };
        for (e, gc) in &g[1..] {
            let shifted: Option<Vec<u32>> = e
                .iter()
                .zip(&m)
                .zip(&g[0].0)
                .map(|((x, a), b)| x.checked_add(a - b))
                .collect();
            let Some(shifted) = shifted else {
                return false;
            };
            #[cfg(feature = "relation-native-symbolic-inventory")]
            relation_native_symbolic_inventory::record_completed_shift();
            let v = work.coefficient_mut(shifted);
            *v = (*v + mulmod(p - c, *gc, p)) % p;
            stats.certification_multiplications += 1;
        }
    }
    true
}
