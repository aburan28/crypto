//! `prime-abscissa-known`: the standard interval factor base plus known
//! columns.
//!
//! The known-column construction is base-agnostic: any factor base whose
//! columns are abscissae can carry the logarithms of the multiples `[k]G`
//! whose abscissae lie in it. This wrapper builds the ordinary
//! `prime-abscissa` base and adds a `known_column_logs` hook that enters those
//! multiples, so the lever can be measured on the repository's default prime
//! base rather than only on the PKM chain.
//!
//! Parameters: those of `prime-abscissa`, plus `known_k` (default 0, off).

use std::collections::HashSet;

use super::plugins::PrimeAbscissaBase;
use super::stages::{DecompositionOracle, InstanceCtx, Params};
use crate::cryptanalysis::ic_boundary::{
    CountedGroup, FactorBase, GroupOps, PrimeCurve, PrimePoint,
};

pub struct PrimeAbscissaKnownBase<'i> {
    pub inner: PrimeAbscissaBase<'i>,
}

impl PrimeAbscissaKnownBase<'_> {
    /// The abscissae `prime-abscissa` would select for these parameters:
    /// `[1, below)` filtered to carriers, or the `size` smallest carriers.
    fn abscissae(&self, params: &Params) -> Result<Vec<u64>, String> {
        let curve = &self.inner.instance.curve;
        let carrier = |x: u64| curve.legendre(curve.rhs(x)) >= 0;
        if let Some(below) = params.get("below") {
            let below: u64 = below
                .parse()
                .map_err(|_| "below must be an unsigned integer".to_string())?;
            return Ok((1..below).filter(|&x| carrier(x)).collect());
        }
        let size = if params.get("size") == Some("auto") {
            let scale: f64 = params
                .get("scale")
                .map_or(Ok(0.5), |v| v.parse::<f64>().map_err(|_| "scale".to_string()))?;
            ((scale * (self.inner.instance.r as f64).cbrt()).round() as usize).max(4)
        } else {
            params
                .get("size")
                .ok_or("prime-abscissa-known: size= or below= is required")?
                .parse::<usize>()
                .map_err(|_| "size must be a positive integer".to_string())?
        };
        Ok((1..curve.p).filter(|&x| carrier(x)).take(size).collect())
    }
}

impl super::stages::FactorBaseBuilder<PrimeCurve> for PrimeAbscissaKnownBase<'_> {
    fn name(&self) -> &str {
        "prime-abscissa-known"
    }

    fn describe(&self, params: &Params) -> String {
        format!(
            "{} + known columns (known_k={})",
            self.inner.describe(params),
            params.get("known_k").unwrap_or("0")
        )
    }

    fn parameters(&self) -> &[(&str, &str)] {
        &[(
            "known_k",
            "enter every [k]G, k <= known_k, whose abscissa is in the base as a column with a \
             known logarithm; default 0 (off)",
        )]
    }

    fn build(
        &self,
        ctx: &InstanceCtx<PrimeCurve>,
        params: &Params,
        ops: &mut GroupOps,
    ) -> Result<FactorBase<PrimePoint>, String> {
        // The multiple search is group additions; charge it to the base.
        ops.adds += params
            .get("known_k")
            .and_then(|v| v.parse::<u64>().ok())
            .unwrap_or(0);
        self.inner.build(ctx, params, ops)
    }

    fn known_column_logs(
        &self,
        ctx: &InstanceCtx<PrimeCurve>,
        params: &Params,
    ) -> Result<Vec<(usize, u64)>, String> {
        let kmax = params
            .get("known_k")
            .and_then(|v| v.parse::<u64>().ok())
            .unwrap_or(0);
        if kmax == 0 {
            return Ok(Vec::new());
        }
        let xs = self.abscissae(params)?;
        let set: HashSet<u64> = xs.iter().copied().collect();
        let curve = &self.inner.instance.curve;
        let g = ctx.generator;
        if g.infinity {
            return Ok(Vec::new());
        }
        let mut ops = GroupOps::default();
        let mut acc = g;
        let mut seen: HashSet<u64> = HashSet::new();
        let mut out = Vec::new();
        for k in 1..=kmax {
            if !curve.is_identity(&acc) && set.contains(&acc.x) && seen.insert(acc.x) {
                let Some(y) = curve.sqrt(curve.rhs(acc.x)) else {
                    acc = curve.add(&mut ops, acc, g);
                    continue;
                };
                let canon = y.min(curve.p - y);
                let log = if canon == acc.y { k } else { ctx.r - k };
                if let Some(col) = xs.iter().position(|&x| x == acc.x) {
                    out.push((col, log));
                }
            }
            acc = curve.add(&mut ops, acc, g);
        }
        Ok(out)
    }
}

/// Silence the unused-import lint when the oracle trait is only referenced in
/// doc comments; the hook above is the whole point of this type.
#[allow(dead_code)]
fn _trait_in_scope(_: &dyn DecompositionOracle<PrimeCurve>) {}
