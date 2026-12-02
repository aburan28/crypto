//! Bounded generic factor-base IC: random-x subgroup points, signed two-sum
//! decomposition, and incremental linear algebra over the chosen prime order.
//! It has no access to planted logarithms and claims no asymptotic improvement.
use crate::contracts::{addmod, invmod, mulmod, CountedGroup, GroupOps};
use crate::mont::Mont;
use crate::prime_mont4::{Point, PrimeMont4};
use num_bigint::BigUint;
use num_traits::One;
use rand::{rngs::StdRng, Rng, RngCore, SeedableRng};
use serde::Serialize;
use serde_json::{json, Value};
use std::{collections::BTreeMap, time::Instant};

#[derive(Default, Serialize)]
pub struct Outcome {
    pub cofactor_bits: u64,
    pub cofactor_decimal: String,
    pub recovered: Option<u64>,
    pub verified: bool,
    pub reason: String,
    pub setup: GroupOps,
    pub search: GroupOps,
    pub verification: GroupOps,
    pub trials: u64,
    pub relations: u64,
    pub rank: usize,
    pub factor_base_size: usize,
    pub wall_ns: u64,
    pub native: BTreeMap<String, u64>,
    pub witnesses: Vec<Value>,
}
fn charge(c: &mut BTreeMap<String, u64>, key: &str, n: u64) {
    *c.entry(key.to_owned()).or_default() += n;
}
fn sub(a: u64, b: u64, r: u64) -> u64 {
    addmod(a, if b == 0 { 0 } else { r - b }, r)
}
fn insert_row(
    basis: &mut [Option<Vec<u64>>],
    mut row: Vec<u64>,
    r: u64,
    native: &mut BTreeMap<String, u64>,
) -> Result<bool, String> {
    let n = basis.len();
    for c in 0..n {
        if row[c] == 0 {
            continue;
        }
        if let Some(pivot) = &basis[c] {
            let factor = row[c];
            for j in c..=n {
                row[j] = sub(row[j], mulmod(factor, pivot[j], r), r);
                charge(native, "LA_modular_multiply_subtracts", 1);
            }
        } else {
            let inverse = invmod(row[c], r).ok_or("nonunit matrix pivot")?;
            charge(native, "LA_modular_inversions", 1);
            for item in &mut row[c..=n] {
                *item = mulmod(*item, inverse, r);
                charge(native, "LA_normalization_multiplications", 1);
            }
            basis[c] = Some(row);
            return Ok(true);
        }
    }
    if row[n] != 0 {
        return Err("inconsistent relation row".into());
    }
    Ok(false)
}
fn start(g: &PrimeMont4, target: Point, rng: &mut StdRng, ops: &mut GroupOps) -> (Point, u64, u64) {
    let a = rng.gen_range(1..g.r);
    let b = rng.gen_range(1..g.r);
    let ag = g.mul(ops, g.generator, a);
    let bq = g.mul(ops, target, b);
    (g.add(ops, ag, bq), a, b)
}
pub fn solve(
    g: &PrimeMont4,
    target: Point,
    seed: u64,
    size: usize,
    cap: u64,
) -> Result<Outcome, String> {
    if (&g.p % 4u8) != BigUint::from(3u8) || size < 2 || size as u64 > (g.r - 1) / 2 {
        return Err("IC sampler requires p=3 mod4 and 2<=B<=(r-1)/2".into());
    }
    let cofactor = &g.group_order / g.r;
    let clock = Instant::now();
    let mut out = Outcome::default();
    out.cofactor_bits = cofactor.bits();
    out.cofactor_decimal = cofactor.to_string();
    let mut rng = StdRng::seed_from_u64(seed);
    let f = Mont::<4>::new(&g.p).ok_or("sampler field")?;
    let aa = f.enter(&g.a).unwrap();
    let bb = f.enter(&g.b).unwrap();
    let exponent = (&g.p + BigUint::one()) / 4u8;
    let mut base = vec![g.generator];
    let mut negatives = vec![g.neg(g.generator)];
    let mut table = BTreeMap::new();
    table.insert(g.generator, (0usize, 1u64));
    table.insert(negatives[0], (0, g.r - 1));
    charge(&mut out.native, "factor_base_negations", 1);
    for _ in 0..size * 128 {
        if base.len() == size {
            break;
        }
        charge(&mut out.native, "sampled_x_candidates", 1);
        let mut bytes = [0u8; 32];
        rng.fill_bytes(&mut bytes);
        let x = BigUint::from_bytes_le(&bytes) % &g.p;
        let xm = f.enter(&x).unwrap();
        let rhs = f.add(&f.add(&f.mul(&f.mul(&xm, &xm), &xm), &f.mul(&aa, &xm)), &bb);
        let ym = f.pow(&rhs, &exponent);
        charge(&mut out.native, "sqrt_exponentiations", 1);
        if f.mul(&ym, &ym) != rhs {
            continue;
        }
        let y = f.leave(&ym);
        let point = g.point(&x, &y)?;
        charge(&mut out.native, "sampler_membership_checks", 1);
        let point = crate::wide::mul(g, &mut out.setup, point, &cofactor);
        charge(&mut out.native, "cofactor_projections", 1);
        if g.is_identity(&point) || table.contains_key(&point) {
            continue;
        }
        if !g.is_identity(&g.mul(&mut out.setup, point, g.r)) {
            return Err("projected point not in subgroup".into());
        }
        charge(&mut out.native, "subgroup_order_checks", 1);
        let negative = g.neg(point);
        charge(&mut out.native, "factor_base_negations", 1);
        let index = base.len();
        table.insert(point, (index, 1));
        table.insert(negative, (index, g.r - 1));
        base.push(point);
        negatives.push(negative);
    }
    out.factor_base_size = base.len();
    if base.len() != size {
        out.reason = "factor-base-budget-exhausted".into();
        out.wall_ns = clock.elapsed().as_nanos() as u64;
        return Ok(out);
    }
    let columns = size + 1;
    let mut basis = vec![None; columns];
    let mut anchor = vec![0u64; columns + 1];
    anchor[0] = 1;
    anchor[columns] = 1;
    basis[0] = Some(anchor);
    out.rank = 1;
    let mut jumps = Vec::new();
    for _ in 0..16 {
        let a = rng.gen_range(1..g.r);
        let b = rng.gen_range(1..g.r);
        let ag = g.mul(&mut out.setup, g.generator, a);
        let bq = g.mul(&mut out.setup, target, b);
        jumps.push((g.add(&mut out.setup, ag, bq), a, b));
    }
    let (mut state, mut a, mut b) = start(g, target, &mut rng, &mut out.search);
    for trial in 0..cap {
        out.trials = trial + 1;
        let j = crate::canonical::splitmix64(g.key(&state)) as usize % jumps.len();
        state = g.add(&mut out.search, state, jumps[j].0);
        a = addmod(a, jumps[j].1, g.r);
        b = addmod(b, jumps[j].2, g.r);
        if g.is_identity(&state) {
            charge(&mut out.native, "identity_walk_restarts", 1);
            (state, a, b) = start(g, target, &mut rng, &mut out.search);
            continue;
        }
        let mut decomposition = None;
        for (i, negative) in negatives.iter().enumerate() {
            let difference = g.add(&mut out.search, state, *negative);
            charge(&mut out.native, "two_sum_table_lookups", 1);
            if let Some(&(j, sign)) = table.get(&difference) {
                decomposition = Some((i, j, sign));
                break;
            }
        }
        if let Some((i, j, sign)) = decomposition {
            let signed = if sign == 1 { base[j] } else { negatives[j] };
            if g.add(&mut out.verification, base[i], signed) != state {
                return Err("relation witness failed".into());
            }
            out.relations += 1;
            let mut row = vec![0u64; columns + 1];
            row[i] = addmod(row[i], 1, g.r);
            row[j] = addmod(row[j], sign, g.r);
            row[size] = if b == 0 { 0 } else { g.r - b };
            row[columns] = a;
            out.witnesses.push(json!({"a":a,"b":b,"i":i,"j":j,"sign_j":if sign==1 {1} else {-1},"Pi":g.encode(base[i]),"Pj":g.encode(base[j]),"R":g.encode(state)}));
            if insert_row(&mut basis, row, g.r, &mut out.native)? {
                out.rank += 1;
            }
            if let Some(row) = &basis[size] {
                let d = row[columns];
                out.recovered = Some(d);
                out.verified = g.mul(&mut out.verification, g.generator, d) == target;
                out.reason = if out.verified {
                    "recovered"
                } else {
                    "invalid-recovery"
                }
                .into();
                break;
            }
        }
    }
    if out.reason.is_empty() {
        out.reason = "relation-budget-exhausted".into();
    }
    out.wall_ns = clock.elapsed().as_nanos() as u64;
    Ok(out)
}
