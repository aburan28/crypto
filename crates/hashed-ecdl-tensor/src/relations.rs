//! Relation languages for the width comparison, all built by the same encoder
//! so that one thing changes at a time:
//!
//! * `GroupLawHash`: Bochum Lemma 11 with two hashed factor bases (m = 2, derived
//!   last slot), the crate's own decomposition language;
//! * `GroupLawSmallX`: the same group-law relation `A1 + A2 = R` with the
//!   small-x factor base `x < 2^l` (membership is free: the high bits are
//!   constant zero), the prime-field index-calculus convention;
//! * `SemaevS3SmallX`: Semaev's third summation polynomial `S3(x1, x2, x_R) = 0`
//!   on small-x abscissae, no ordinates and no curve equation (m = 2);
//! * `ChainedS3SmallX`: `S3(x1, x2, t) = 0` and `S3(t, x3, x_R) = 0` with one
//!   free intermediate abscissa `t` (m = 3), the sparse form of `S4`.
//!
//! Each builder returns the finished Boolean network; `accepts` evaluates it on
//! its free input bits through the built-in witness program, and `semaev_s3`
//! is the direct field evaluation used to check the gadget.

use crate::curve::{Curve, Point};
use crate::encoding::{Encoder, Multiplier, PointWords};
use crate::network::{Bit, Network, Word};
use crate::reduction::{decomposition_network_with_multiplier, FactorBase};
use crate::treewidth::PrimalGraph;
use crate::{invalid, BigUint, Meter, Result};
use num_traits::{One, ToPrimitive, Zero};

/// The relation a network encodes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Relation {
    /// Hashed group-law decomposition, m = 2.
    GroupLawHash,
    /// Group law with the small-x factor base, m = 2.
    GroupLawSmallX,
    /// Semaev S3 with the small-x factor base, m = 2.
    SemaevS3SmallX,
    /// Chained S3 (sparse S4) with the small-x factor base, m = 3.
    ChainedS3SmallX,
    /// NEQ witness control (model-split experiment X1): pure combinatorial,
    /// independent of the curve. Terminal language `{(x, y) : x != y}` on
    /// full-width words, realised through a guessed differencing index.
    NeqWitness,
    /// Schoolbook product b x b (X3 baseline): `X * Y = Z`, full width.
    ProductBB,
    /// Schoolbook product b x b/2 (X3): the widest gate of the Thue gadget.
    ProductBH,
    /// Schoolbook product b/2 x b/2 (X3): the Thue first-stage product.
    ProductHH,
    /// Unsigned skeleton of the Thue reconstruction identity (X3 exp 2):
    /// `a1*b1*c2 + a2*b2*c1 + q*p = Z` over the integers, nested schoolbook
    /// grids (w x w, then 2w x w, w = b/2 + 2) and ripple adders. The sign
    /// bookkeeping of the exact identity `a1 b1 c2 - a2 b2 c1 = q p` adds
    /// only narrow ripple structure; this measures the wide gate skeleton.
    ThueSkel,
    /// Constant-multiplier gate G_c: `z = c*y mod p`, X8 (delphi a1 Lemma A).
    /// Generic constant c = (p-1)/3.
    ConstMultRand,
    /// G_c with c = 1 (reduction only).
    ConstMultOne,
    /// G_c with c = 2 (shift + reduction).
    ConstMultTwo,
    /// G_c with c = p-1, i.e. z = -y mod p, built as the canonical negation.
    ConstMultNeg,
    /// CF-LIN shape calibration (X7, delphi a1): a constant-folded
    /// 125-monomial polynomial with S4's monomial shape (per-variable degree
    /// <= 4 in three small-x variables) but GENERIC coefficients. NOT S4 —
    /// a calibration object with no b x b product of unknowns and no x c
    /// gate with a free b-bit operand.
    CfLinShape,
    /// X-only differential addition with the small-x factor base, m = 2:
    /// `x_R x_D (x2-x1)^2 = (x1 x2 - a)^2 - 4b(x1+x2)`, no ordinates in the
    /// sum, no inversion. `D` is a free auxiliary difference point.
    XOnlySmallX,
    /// The same x-only relation with a hashed x-coordinate factor base
    /// `H(x) = alpha*x + beta mod s < tau`.
    XOnlyHash,
    /// Semaev S3 with all three abscissae free and small: the universal
    /// three-term relation `P1 + P2 + P3 = O`. This is the object for which
    /// the separator-rank bound gives `tw >= b/3`.
    S3Universal,
    /// Chained S3 with three blocks: a four-term small-x relation (sparse S5
    /// with the target). Tests whether chaining grows the width with m.
    ChainedS4SmallX,
    /// Chained S3 with four blocks: a five-term small-x relation.
    ChainedS5SmallX,
    /// The x-only relation with the auxiliary difference point also drawn
    /// from the small-x factor base (a three-term small-x relation).
    XOnlySmallD,
}

impl Relation {
    /// Every relation, in report order.
    pub const ALL: [Relation; 20] = [
        Relation::GroupLawHash,
        Relation::GroupLawSmallX,
        Relation::SemaevS3SmallX,
        Relation::ChainedS3SmallX,
        Relation::NeqWitness,
        Relation::ProductBB,
        Relation::ProductBH,
        Relation::ProductHH,
        Relation::ThueSkel,
        Relation::ConstMultRand,
        Relation::ConstMultOne,
        Relation::ConstMultTwo,
        Relation::ConstMultNeg,
        Relation::CfLinShape,
        Relation::XOnlySmallX,
        Relation::XOnlyHash,
        Relation::S3Universal,
        Relation::ChainedS4SmallX,
        Relation::ChainedS5SmallX,
        Relation::XOnlySmallD,
    ];

    /// Stable name.
    pub fn name(self) -> &'static str {
        match self {
            Self::GroupLawHash => "grouplaw-hash",
            Self::GroupLawSmallX => "grouplaw-smallx",
            Self::SemaevS3SmallX => "semaev-s3-smallx",
            Self::ChainedS3SmallX => "chained-s3-smallx",
            Self::NeqWitness => "neq-witness",
            Self::ProductBB => "prod-bb",
            Self::ProductBH => "prod-bh",
            Self::ProductHH => "prod-hh",
            Self::ThueSkel => "thue-skel",
            Self::ConstMultRand => "cm-rand",
            Self::ConstMultOne => "cm-one",
            Self::ConstMultTwo => "cm-two",
            Self::ConstMultNeg => "cm-neg",
            Self::CfLinShape => "cf-lin-shape",
            Self::XOnlySmallX => "xonly-smallx",
            Self::XOnlyHash => "xonly-hash",
            Self::S3Universal => "s3-universal",
            Self::ChainedS4SmallX => "chained-s4-smallx",
            Self::ChainedS5SmallX => "chained-s5-smallx",
            Self::XOnlySmallD => "xonly-smalld",
        }
    }

    /// Parse a stable name.
    pub fn parse(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|r| r.name() == name)
    }

    /// Number of factor-base summands.
    pub fn slots(self) -> usize {
        match self {
            Self::ChainedS3SmallX | Self::S3Universal => 3,
            Self::ChainedS4SmallX => 4,
            Self::ChainedS5SmallX => 5,
            _ => 2,
        }
    }

    /// Whether the language uses hashed factor bases.
    pub fn uses_hash(self) -> bool {
        matches!(self, Self::GroupLawHash | Self::XOnlyHash)
    }

    /// Free abscissa bits per slot for the small-x base, `ceil(width / m)`.
    /// The NEQ witness has full-width terminals and no factor base; the value
    /// is cosmetic (the target is unused).
    pub fn low_bits(self, width: usize) -> usize {
        match self {
            Self::NeqWitness => width,
            Self::ProductBB | Self::ProductBH | Self::ProductHH | Self::ThueSkel => width,
            Self::ConstMultRand | Self::ConstMultOne | Self::ConstMultTwo | Self::ConstMultNeg => width,
            Self::CfLinShape => width.div_ceil(4),
            _ => width.div_ceil(self.slots()),
        }
    }
}

fn affine_x(target: &Point) -> Result<&BigUint> {
    match target {
        Point::Affine { x, .. } => Ok(x),
        Point::Infinity => Err(invalid("target must be affine")),
    }
}

/// Bochum's language with the chosen multiplier gadget.
pub fn group_law_hash(
    curve: &Curve,
    bases: &[FactorBase],
    target: &Point,
    multiplier: Multiplier,
    meter: &mut Meter,
) -> Result<Network> {
    decomposition_network_with_multiplier(curve, bases, target, multiplier, meter)
}

/// `A1 + A2 = R` with `A1` a free small-x point and `A2 = R - A1` derived and
/// held to the small-x base. Free bits: `low_bits` of `x1`, then `y1`.
pub fn group_law_small_x(
    curve: &Curve,
    low_bits: usize,
    target: &Point,
    multiplier: Multiplier,
    meter: &mut Meter,
) -> Result<Network> {
    if !curve.in_subgroup(target, meter)? {
        return Err(invalid("target outside the subgroup"));
    }
    let width = curve.modulus().bits() as usize;
    let mut encoder = Encoder::new();
    encoder.set_multiplier(multiplier);
    let first = encoder.input_point_small_x(curve, low_bits, meter)?;
    let negated = PointWords {
        infinity: first.infinity.clone(),
        x: first.x.clone(),
        y: encoder.modular_subtract(
            &Encoder::constant(width, &BigUint::zero())?,
            &first.y,
            curve.modulus(),
            meter,
        )?,
    };
    let second = encoder.point_add(
        curve,
        &Encoder::constant_point(curve, target)?,
        &negated,
        meter,
    )?;
    encoder.assert_small_x(&second, low_bits, meter)?;
    encoder.finish(meter)
}

/// `S3(x1, x2, x_R) = 0` on two free small-x abscissae. Free bits: `low_bits`
/// of `x1`, then `low_bits` of `x2`.
pub fn semaev_s3_small_x(
    curve: &Curve,
    low_bits: usize,
    target: &Point,
    multiplier: Multiplier,
    meter: &mut Meter,
) -> Result<Network> {
    let width = curve.modulus().bits() as usize;
    let target_x = Encoder::constant(width, affine_x(target)?)?;
    let mut encoder = Encoder::new();
    encoder.set_multiplier(multiplier);
    let x1 = encoder.input_small_x(curve, low_bits, meter)?;
    let x2 = encoder.input_small_x(curve, low_bits, meter)?;
    encoder.semaev_s3_zero(curve, &x1, &x2, &target_x, meter)?;
    encoder.finish(meter)
}

/// `S3(x1, x2, t) = 0` and `S3(t, x3, x_R) = 0` on three free small-x
/// abscissae and one free field-width intermediate `t`. Free bits: `low_bits`
/// of `x1`, `x2`, `x3`, then the `width` bits of `t`.
pub fn chained_s3_small_x(
    curve: &Curve,
    low_bits: usize,
    target: &Point,
    multiplier: Multiplier,
    meter: &mut Meter,
) -> Result<Network> {
    let width = curve.modulus().bits() as usize;
    let target_x = Encoder::constant(width, affine_x(target)?)?;
    let mut encoder = Encoder::new();
    encoder.set_multiplier(multiplier);
    let x1 = encoder.input_small_x(curve, low_bits, meter)?;
    let x2 = encoder.input_small_x(curve, low_bits, meter)?;
    let x3 = encoder.input_small_x(curve, low_bits, meter)?;
    let t = encoder.input_word(width, meter)?;
    encoder.semaev_s3_zero(curve, &x1, &x2, &t, meter)?;
    encoder.semaev_s3_zero(curve, &t, &x3, &target_x, meter)?;
    encoder.finish(meter)
}

/// Signal layout of the NEQ witness network, for the certified signal-scope
/// tree decomposition (X1).
#[derive(Clone, Debug)]
pub struct NeqLayout {
    /// Terminal width `b`.
    pub width: usize,
    /// Witness index bits `k = ceil(log2 b)`.
    pub index_bits: usize,
    /// Total signals: `2b + k + b` (x, y, index, carried witness bits).
    pub variables: usize,
    /// Factor scopes over signals: one per position, plus the closing bit.
    pub scopes: Vec<Vec<u32>>,
    /// Certified path bags: `{i_0..i_{k-1}, x_j, y_j, c_{j-1}, c_j}`.
    pub bags: Vec<Vec<u32>>,
}

fn signal_of(word: &Word) -> u32 {
    match word.0.first() {
        Some(Bit::Signal(index)) => *index as u32,
        _ => unreachable!("expected a signal bit"),
    }
}

/// NEQ witness network (model-split control, X1). Terminals: `x`, `y`, two
/// free `width`-bit words (marked interface). Witness: a
/// `k = ceil(log2 width)`-bit index plus a uniquely determined carry chain
/// `c_j = c_{j-1} OR (index = j AND x_j != y_j)`; the network accepts iff
/// `c_{width-1}`. The terminal language is exactly `{(x, y) : x != y}` — a
/// matrix of rank `2^width` over the natural split — realised at certified
/// treewidth `k + 3` (see `neq_signal_certification`).
pub fn neq_witness_with_layout(width: usize, meter: &mut Meter) -> Result<(Network, NeqLayout)> {
    if width < 2 {
        return Err(invalid("neq witness needs at least 2 bits"));
    }
    let index_bits = (1usize..)
        .find(|&k| (1usize << k) >= width)
        .expect("width >= 2");
    let mut encoder = Encoder::new();
    let x = encoder.input_word(width, meter)?;
    let y = encoder.input_word(width, meter)?;
    encoder.mark_interface(&x, meter)?;
    encoder.mark_interface(&y, meter)?;
    let index = encoder.input_word(index_bits, meter)?;
    let index_signals: Vec<u32> = (0..index_bits)
        .map(|l| signal_of(&Encoder::slice(&index, l, 1)))
        .collect();
    let mut scopes: Vec<Vec<u32>> = Vec::with_capacity(width + 1);
    let mut bags: Vec<Vec<u32>> = Vec::with_capacity(width);
    let mut previous: Option<Word> = None;
    for j in 0..width {
        let carry = encoder.input_word(1, meter)?;
        let xj = Encoder::slice(&x, j, 1);
        let yj = Encoder::slice(&y, j, 1);
        let position = j as u64;
        let has_previous = previous.is_some();
        let mut words = vec![index.clone(), xj, yj];
        if let Some(prev) = &previous {
            words.push(prev.clone());
        }
        words.push(carry.clone());
        encoder.constraint(&words, move |v, _| {
            let i = v[0].to_u64().unwrap_or(u64::MAX);
            let bit = |w: &BigUint| !w.is_zero();
            let differs = bit(&v[1]) != bit(&v[2]);
            let hit = i == position && differs;
            let carried = if has_previous { bit(&v[3]) } else { false };
            let current = bit(&v[v.len() - 1]);
            Ok(current == (carried || hit))
        }, meter)?;
        // Scope: index bits, x_j, y_j, c_{j-1}, c_j.
        let mut scope = index_signals.clone();
        scope.push(signal_of(&Encoder::slice(&x, j, 1)));
        scope.push(signal_of(&Encoder::slice(&y, j, 1)));
        if j > 0 {
            scope.push(signal_of(&previous.clone().unwrap()));
        }
        scope.push(signal_of(&carry));
        scopes.push(scope);
        // Bag: the same set (the hub index bits sit in every bag).
        bags.push(scopes.last().cloned().unwrap());
        previous = Some(carry);
    }
    let last = previous.expect("width >= 2");
    encoder.assert_equal(&last, &Encoder::constant(1, &BigUint::one())?, meter)?;
    scopes.push(vec![signal_of(&last)]);
    let network = encoder.finish(meter)?;
    let variables = 2 * width + index_bits + width;
    Ok((
        network,
        NeqLayout {
            width,
            index_bits,
            variables,
            scopes,
            bags,
        },
    ))
}

/// Schoolbook product witness (X3): terminals X (left bits), Y (right
/// bits), Z (left + right bits), constraint `X * Y = Z` under the exact
/// schoolbook grid. Pure combinatorial; measures the width of the widest
/// gate class the Thue-relayed chain would use.
pub fn product_witness(left: usize, right: usize, meter: &mut Meter) -> Result<Network> {
    if left == 0 || right == 0 {
        return Err(invalid("empty product operand"));
    }
    let mut encoder = Encoder::new();
    let x = encoder.input_word(left, meter)?;
    let y = encoder.input_word(right, meter)?;
    let z = encoder.input_word(left + right, meter)?;
    encoder.mark_interface(&x, meter)?;
    encoder.mark_interface(&y, meter)?;
    encoder.mark_interface(&z, meter)?;
    let product = encoder.schoolbook_multiply(&x, &y, meter)?;
    encoder.assert_equal(&product, &z, meter)?;
    encoder.finish(meter)
}

/// Unsigned skeleton of the Thue reconstruction identity (X3 exp 2).
/// Free inputs: a1, a2, b1, b2, c1, c2 of `w = b/2 + 2` bits, `q` of
/// `w + 2` bits, and `Z` of the full sum width; constraint
/// `a1*b1*c2 + a2*b2*c1 + q*p = Z` over the integers, built from nested
/// schoolbook grids (`w x w` then `2w x w`, so the widest gate is the
/// `prod-bh` class) and two ripple adders. `p` is the curve modulus, a
/// constant row operand (linear map, folded rows).
pub fn thue_skeleton(width: usize, p: &BigUint, meter: &mut Meter) -> Result<Network> {
    let w = width.div_ceil(2) + 2;
    let q_bits = w + 2;
    let total = 3 * w + 4; // >= 3w and >= q_bits + width
    let mut encoder = Encoder::new();
    let mut operands = Vec::with_capacity(6);
    for _ in 0..6 {
        let word = encoder.input_word(w, meter)?;
        encoder.mark_interface(&word, meter)?;
        operands.push(word);
    }
    let q = encoder.input_word(q_bits, meter)?;
    encoder.mark_interface(&q, meter)?;
    let p_word = Encoder::constant(width, p)?;
    let t1 = encoder.schoolbook_multiply(&operands[0], &operands[1], meter)?;
    let u1 = encoder.schoolbook_multiply(&t1, &operands[4], meter)?; // c2
    let t2 = encoder.schoolbook_multiply(&operands[2], &operands[3], meter)?;
    let u2 = encoder.schoolbook_multiply(&t2, &operands[5], meter)?; // c1
    let qp = encoder.schoolbook_multiply(&q, &p_word, meter)?;
    let u1p = Encoder::pad(&u1, total)?;
    let u2p = Encoder::pad(&u2, total)?;
    let qpp = Encoder::pad(&qp, total)?;
    let s1 = encoder.integer_add(&u1p, &u2p, meter)?;
    let s1p = Encoder::pad(&s1, total + 1)?;
    let qpp2 = Encoder::pad(&qpp, total + 1)?;
    let s2 = encoder.integer_add(&s1p, &qpp2, meter)?;
    let z = encoder.input_word(total + 2, meter)?;
    encoder.mark_interface(&z, meter)?;
    let s2p = Encoder::pad(&s2, total + 2)?;
    encoder.assert_equal(&s2p, &z, meter)?;
    encoder.finish(meter)
}

/// Constant-multiplier gate G_c (X8, delphi a1 Lemma A): terminals y, z
/// (b bits each, marked interface), constraint `z = c*y mod p` under the
/// encoder's canonical modular circuit (folded constant rows, free
/// quotient witness, equality). `kind`: 0 = generic c = (p-1)/3,
/// 1 = c = 1, 2 = c = 2, 3 = c = p-1 built as the canonical negation
/// `z = 0 - y mod p`.
pub fn const_mult(
    width: usize,
    p: &BigUint,
    kind: u8,
    multiplier: Multiplier,
    meter: &mut Meter,
) -> Result<Network> {
    let mut encoder = Encoder::new();
    encoder.set_multiplier(multiplier);
    let y = encoder.input_word(width, meter)?;
    let z = encoder.input_word(width, meter)?;
    encoder.mark_interface(&y, meter)?;
    encoder.mark_interface(&z, meter)?;
    if kind == 3 {
        let zero = Encoder::constant(width, &BigUint::zero())?;
        let negated = encoder.modular_subtract(&zero, &y, p, meter)?;
        encoder.assert_equal(&negated, &z, meter)?;
    } else {
        let c: BigUint = match kind {
            0 => (p - 1u32) / 3u32,
            1 => BigUint::one(),
            _ => BigUint::from(2u32),
        };
        let c_word = Encoder::constant(width, &c)?;
        let product = encoder.modular_multiply(&y, &c_word, p, meter)?;
        encoder.assert_equal(&product, &z, meter)?;
    }
    encoder.finish(meter)
}

/// CF-LIN shape calibration (X7, delphi a1). Three free small-x words
/// (`low = ceil(b/4)` bits each, marked interface); the polynomial
/// `sum_{d in [0,4]^3 \ {0}} c_d * x1^d1 x2^d2 x3^d3` over F_p with
/// generic deterministic coefficients `c_d` (derived from p; NOT S4's
/// coefficients). Every product is between a canonical word and a
/// small-x word or a constant, so no gate multiplies two free b-bit
/// values; the result is accumulated by a chain of modular additions
/// (the "adder grid") and tested for zero. Predicted width ~ b + O(1)
/// (the grid), used to calibrate the harness metric.
pub fn cf_lin_shape(
    width: usize,
    p: &BigUint,
    multiplier: Multiplier,
    meter: &mut Meter,
) -> Result<Network> {
    let low = width.div_ceil(4);
    let mut encoder = Encoder::new();
    encoder.set_multiplier(multiplier);
    let mut xs = Vec::with_capacity(3);
    for _ in 0..3 {
        let x = encoder.input_word(low, meter)?;
        encoder.mark_interface(&x, meter)?;
        xs.push(x);
    }
    // Canonical full-width copies of the small-x words (high bits zero).
    let full: Vec<Word> = xs.iter().map(|x| Encoder::pad(x, width).unwrap()).collect();
    let mut acc = Encoder::constant(width, &BigUint::zero())?;
    let one = BigUint::one();
    for d1 in 0u32..=4 {
        for d2 in 0u32..=4 {
            for d3 in 0u32..=4 {
                if d1 == 0 && d2 == 0 && d3 == 0 {
                    continue;
                }
                // Generic coefficient from p and the exponents.
                let c = (p - 1u32) / (7u32 + 3u32 * d1 + 5u32 * d2 + 11u32 * d3);
                let mut mon = Encoder::constant(width, &one)?;
                for (d, f) in [(d1, &full[0]), (d2, &full[1]), (d3, &full[2])] {
                    for _ in 0..d {
                        mon = encoder.modular_multiply(&mon, f, p, meter)?;
                    }
                }
                let c_word = Encoder::constant(width, &c)?;
                let term = encoder.modular_multiply(&mon, &c_word, p, meter)?;
                acc = encoder.modular_add(&acc, &term, p, meter)?;
            }
        }
    }
    let zero = encoder.zero_test(&acc, meter)?;
    encoder.assert_equal(&zero, &Encoder::constant(1, &one)?, meter)?;
    encoder.finish(meter)
}

/// NEQ witness network, layout discarded.
pub fn neq_witness(width: usize, meter: &mut Meter) -> Result<Network> {
    Ok(neq_witness_with_layout(width, meter)?.0)
}

/// The signal-scope primal graph of the NEQ witness network and a certified
/// path decomposition of it (X1): every factor scope is one bag, the bags
/// form a path, and the hub (index bits) lies in every bag. Width
/// `index_bits + 3`.
pub fn neq_signal_certification(layout: &NeqLayout) -> (PrimalGraph, String, usize) {
    let graph = PrimalGraph::from_scopes(layout.variables, &layout.scopes);
    let width = layout.bags.iter().map(Vec::len).max().unwrap_or(1) - 1;
    let mut td = String::new();
    td.push_str(&format!(
        "s td {} {} {}\n",
        layout.bags.len(),
        width,
        layout.variables
    ));
    for (id, bag) in layout.bags.iter().enumerate() {
        let members: Vec<String> = bag.iter().map(|&v| (v + 1).to_string()).collect();
        td.push_str(&format!("b {} {}\n", id + 1, members.join(" ")));
    }
    for id in 1..layout.bags.len() {
        td.push_str(&format!("{} {}\n", id, id + 1));
    }
    (graph, td, width)
}

/// X-only differential addition with an affine hash on the abscissa:
/// `H(x) = alpha*x + beta mod s < tau`, `s` prime in `[2p,4p)`.
pub fn xonly_hash(
    curve: &Curve,
    target: &Point,
    multiplier: Multiplier,
    meter: &mut Meter,
) -> Result<Network> {
    if !curve.in_subgroup(target, meter)? {
        return Err(invalid("target outside the subgroup"));
    }
    let width = curve.modulus().bits() as usize;
    let mut encoder = Encoder::new();
    encoder.set_multiplier(multiplier);
    let a1 = encoder.input_point(curve, false, meter)?;
    let a2 = encoder.input_point(curve, false, meter)?;
    let difference = encoder.input_point(curve, false, meter)?;
    let p = curve.modulus().clone();
    let s = next_prime(&(BigUint::from(2u32) * &p))?;
    let alpha = (&s - BigUint::from(1u32)) / BigUint::from(2u32);
    let beta = BigUint::from(1u32);
    let b_size = BigUint::from(2u32).pow((width as u32) / 2);
    let tau = (&b_size * &s) / &p + BigUint::from(1u32);
    let sw = s.bits() as usize;
    let alpha_c = Encoder::constant(sw, &alpha)?;
    let beta_c = Encoder::constant(sw, &beta)?;
    let tau_c = Encoder::constant(sw, &tau)?;
    for x in [&a1.x, &a2.x] {
        let xp = Encoder::pad(x, sw)?;
        let hx = encoder.modular_multiply(&alpha_c, &xp, &s, meter)?;
        let h = encoder.modular_add(&hx, &beta_c, &s, meter)?;
        let lt = encoder.less_than(&h, &tau_c, meter)?;
        encoder.assert_equal(&lt, &Encoder::constant(1, &BigUint::from(1u32))?, meter)?;
    }
    let xr = match target {
        Point::Affine { x, .. } => x,
        Point::Infinity => return Err(invalid("target must be affine")),
    };
    let xr = Encoder::constant(width, xr)?;
    let q = curve.modulus().clone();
    let t1 = encoder.modular_multiply(&a1.x, &a2.x, &q, meter)?;
    let a_const = Encoder::constant(width, curve.a())?;
    let t2 = encoder.modular_subtract(&t1, &a_const, &q, meter)?;
    let t3 = encoder.modular_multiply(&t2, &t2, &q, meter)?;
    let s_sum = encoder.modular_add(&a1.x, &a2.x, &q, meter)?;
    let four_b = (BigUint::from(4u32) * curve.b()) % curve.modulus();
    let four_b = Encoder::constant(width, &four_b)?;
    let t4 = encoder.modular_multiply(&four_b, &s_sum, &q, meter)?;
    let rhs = encoder.modular_subtract(&t3, &t4, &q, meter)?;
    let dx = encoder.modular_subtract(&a2.x, &a1.x, &q, meter)?;
    let d2 = encoder.modular_multiply(&dx, &dx, &q, meter)?;
    let lhs = encoder.modular_multiply(&xr, &difference.x, &q, meter)?;
    let lhs = encoder.modular_multiply(&lhs, &d2, &q, meter)?;
    encoder.assert_equal(&lhs, &rhs, meter)?;
    encoder.finish(meter)
}

fn next_prime(start: &BigUint) -> Result<BigUint> {
    let two = BigUint::from(2u32);
    let mut n = start.clone();
    if (&n % &two).is_zero() {
        n += BigUint::from(1u32);
    }
    loop {
        if is_prime_big(&n) {
            return Ok(n);
        }
        n += &two;
    }
}

fn is_prime_big(n: &BigUint) -> bool {
    let two = BigUint::from(2u32);
    if *n < two {
        return false;
    }
    for q in [2u32, 3, 5, 7, 11, 13] {
        let qb = BigUint::from(q);
        if *n == qb {
            return true;
        }
        if (n % &qb).is_zero() {
            return false;
        }
    }
    let mut d = BigUint::from(3u32);
    loop {
        let sq = &d * &d;
        if sq > *n {
            break;
        }
        if (n % &d).is_zero() {
            return false;
        }
        d += &two;
    }
    true
}

/// X-only differential addition: `A1 + A2 = R` checked through
/// `x_R x_D (x2-x1)^2 = (x1 x2 - a)^2 - 4b(x1+x2)` with a free auxiliary
/// difference point `D`. No ordinates enter the sum and no inversion is used.
pub fn xonly_small_x(
    curve: &Curve,
    low_bits: usize,
    target: &Point,
    multiplier: Multiplier,
    meter: &mut Meter,
) -> Result<Network> {
    xonly_small(curve, low_bits, target, multiplier, false, meter)
}

/// `xonly_small_x` with the difference point also in the small-x base.
pub fn xonly_small_d(
    curve: &Curve,
    low_bits: usize,
    target: &Point,
    multiplier: Multiplier,
    meter: &mut Meter,
) -> Result<Network> {
    xonly_small(curve, low_bits, target, multiplier, true, meter)
}

fn xonly_small(
    curve: &Curve,
    low_bits: usize,
    target: &Point,
    multiplier: Multiplier,
    small_difference: bool,
    meter: &mut Meter,
) -> Result<Network> {
    if !curve.in_subgroup(target, meter)? {
        return Err(invalid("target outside the subgroup"));
    }
    let width = curve.modulus().bits() as usize;
    let mut encoder = Encoder::new();
    encoder.set_multiplier(multiplier);
    let a1 = encoder.input_point_small_x(curve, low_bits, meter)?;
    let a2 = encoder.input_point_small_x(curve, low_bits, meter)?;
    let difference = if small_difference {
        encoder.input_point_small_x(curve, low_bits, meter)?
    } else {
        encoder.input_point(curve, false, meter)?
    };
    let xr = match target {
        Point::Affine { x, .. } => x,
        Point::Infinity => return Err(invalid("target must be affine")),
    };
    let xr = Encoder::constant(width, xr)?;
    let q = curve.modulus().clone();
    let t1 = encoder.modular_multiply(&a1.x, &a2.x, &q, meter)?;
    let a_const = Encoder::constant(width, curve.a())?;
    let t2 = encoder.modular_subtract(&t1, &a_const, &q, meter)?;
    let t3 = encoder.modular_multiply(&t2, &t2, &q, meter)?;
    let s = encoder.modular_add(&a1.x, &a2.x, &q, meter)?;
    let four_b = (BigUint::from(4u32) * curve.b()) % curve.modulus();
    let four_b = Encoder::constant(width, &four_b)?;
    let t4 = encoder.modular_multiply(&four_b, &s, &q, meter)?;
    let rhs = encoder.modular_subtract(&t3, &t4, &q, meter)?;
    let dx = encoder.modular_subtract(&a2.x, &a1.x, &q, meter)?;
    let d2 = encoder.modular_multiply(&dx, &dx, &q, meter)?;
    let lhs = encoder.modular_multiply(&xr, &difference.x, &q, meter)?;
    let lhs = encoder.modular_multiply(&lhs, &d2, &q, meter)?;
    encoder.assert_equal(&lhs, &rhs, meter)?;
    encoder.finish(meter)
}

/// Semaev S3 with all three abscissae free and small: the universal
/// three-term relation `P1 + P2 + P3 = O` over the small-x factor base.
/// Chained S3 with `blocks` blocks: `blocks + 1` small abscissae and
/// `blocks - 1` free intermediate buses. Relation: the first block ties
/// `x1 + x2 = t1`, each later block consumes one more small x, and the last
/// block is tied to the target.
pub fn chained_blocks(
    curve: &Curve,
    low_bits: usize,
    target: &Point,
    multiplier: Multiplier,
    blocks: usize,
    meter: &mut Meter,
) -> Result<Network> {
    let width = curve.modulus().bits() as usize;
    let target_x = Encoder::constant(width, affine_x(target)?)?;
    let mut encoder = Encoder::new();
    encoder.set_multiplier(multiplier);
    let mut xs = Vec::with_capacity(blocks + 1);
    for _ in 0..=blocks {
        xs.push(encoder.input_small_x(curve, low_bits, meter)?);
    }
    let mut ts = Vec::with_capacity(blocks.saturating_sub(1));
    for _ in 0..blocks.saturating_sub(1) {
        ts.push(encoder.input_word(width, meter)?);
    }
    encoder.semaev_s3_zero(curve, &xs[0], &xs[1], &ts[0], meter)?;
    for i in 1..blocks.saturating_sub(1) {
        encoder.semaev_s3_zero(curve, &ts[i - 1], &xs[i + 1], &ts[i], meter)?;
    }
    encoder.semaev_s3_zero(curve, &ts[blocks - 2], &xs[blocks], &target_x, meter)?;
    encoder.finish(meter)
}

/// Semaev S3 with all three abscissae free and small (the universal
/// three-term relation `P1 + P2 + P3 = O`).
pub fn semaev_s3_universal(
    curve: &Curve,
    low_bits: usize,
    multiplier: Multiplier,
    meter: &mut Meter,
) -> Result<Network> {
    let mut encoder = Encoder::new();
    encoder.set_multiplier(multiplier);
    let x1 = encoder.input_small_x(curve, low_bits, meter)?;
    let x2 = encoder.input_small_x(curve, low_bits, meter)?;
    let x3 = encoder.input_small_x(curve, low_bits, meter)?;
    encoder.semaev_s3_zero(curve, &x1, &x2, &x3, meter)?;
    encoder.finish(meter)
}

/// Build the named relation. `bases` is used by `GroupLawHash` only.
pub fn build(
    relation: Relation,
    curve: &Curve,
    bases: &[FactorBase],
    target: &Point,
    multiplier: Multiplier,
    meter: &mut Meter,
) -> Result<Network> {
    let width = curve.modulus().bits() as usize;
    let low_bits = relation.low_bits(width);
    match relation {
        Relation::GroupLawHash => group_law_hash(curve, bases, target, multiplier, meter),
        Relation::GroupLawSmallX => group_law_small_x(curve, low_bits, target, multiplier, meter),
        Relation::SemaevS3SmallX => semaev_s3_small_x(curve, low_bits, target, multiplier, meter),
        Relation::ChainedS3SmallX => chained_s3_small_x(curve, low_bits, target, multiplier, meter),
        Relation::NeqWitness => neq_witness(width, meter),
        Relation::ProductBB => product_witness(width, width, meter),
        Relation::ProductBH => product_witness(width, width.div_ceil(2), meter),
        Relation::ProductHH => product_witness(width.div_ceil(2), width.div_ceil(2), meter),
        Relation::ThueSkel => thue_skeleton(width, curve.modulus(), meter),
        Relation::ConstMultRand => const_mult(width, curve.modulus(), 0, multiplier, meter),
        Relation::ConstMultOne => const_mult(width, curve.modulus(), 1, multiplier, meter),
        Relation::ConstMultTwo => const_mult(width, curve.modulus(), 2, multiplier, meter),
        Relation::ConstMultNeg => const_mult(width, curve.modulus(), 3, multiplier, meter),
        Relation::CfLinShape => cf_lin_shape(width, curve.modulus(), multiplier, meter),
        Relation::XOnlySmallX => xonly_small_x(curve, low_bits, target, multiplier, meter),
        Relation::XOnlyHash => xonly_hash(curve, target, multiplier, meter),
        Relation::S3Universal => semaev_s3_universal(curve, low_bits, multiplier, meter),
        Relation::ChainedS4SmallX => chained_blocks(curve, low_bits, target, multiplier, 3, meter),
        Relation::ChainedS5SmallX => chained_blocks(curve, low_bits, target, multiplier, 4, meter),
        Relation::XOnlySmallD => xonly_small_d(curve, low_bits, target, multiplier, meter),
    }
}

/// Direct field evaluation of Semaev's third summation polynomial for
/// `y^2 = x^3 + a x + b`, reduced into `[0, p)`.
pub fn semaev_s3(curve: &Curve, x1: &BigUint, x2: &BigUint, x3: &BigUint) -> BigUint {
    let p = curve.modulus();
    let a = curve.a();
    let b = curve.b();
    let sub = |u: &BigUint, v: &BigUint| (u + p - v % p) % p;
    let difference = sub(x1, x2);
    let term1 = &difference * &difference % p * x3 % p * x3 % p;
    let sum = (x1 + x2) % p;
    let product = x1 * x2 % p;
    let inner = (&sum * ((&product + a) % p) % p + (b << 1)) % p;
    let term2 = (inner * x3 % p) << 1;
    let product_minus_a = sub(&product, a);
    let term3 = &product_minus_a * &product_minus_a % p;
    let term4 = (b << 2) % p * &sum % p;
    let positive = (term1 + term3) % p;
    let negative = (term2 + term4) % p;
    sub(&positive, &negative)
}

/// Little-endian bits of a value.
pub fn bits_of(value: &BigUint, width: usize) -> Vec<bool> {
    (0..width).map(|i| value.bit(i as u64)).collect()
}

/// Whether the network accepts the full assignment determined by these free
/// input bits (through the built-in witness program and an independent
/// evaluation of every vertex).
pub fn accepts(network: &Network, bits: &[bool], meter: &mut Meter) -> Result<bool> {
    match network.witness_from_input_bits(bits, meter)? {
        Some(assignment) => network.evaluate(&assignment, meter),
        None => Ok(false),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reduction::HashSeed;
    use crate::Limits;

    fn meter() -> Meter {
        Meter::new(Limits {
            steps: 2_000_000_000,
            vector: 1 << 26,
            bits: 1 << 24,
        })
    }

    fn curve17(meter: &mut Meter) -> Curve {
        Curve::new(
            BigUint::from(17u8),
            BigUint::from(2u8),
            BigUint::from(2u8),
            BigUint::from(19u8),
            Point::Affine {
                x: BigUint::from(5u8),
                y: BigUint::from(1u8),
            },
            meter,
        )
        .unwrap()
    }

    fn affine_points(curve: &Curve, meter: &mut Meter) -> Vec<Point> {
        let p = curve.modulus();
        let mut points = Vec::new();
        for x in 0..17u8 {
            for y in 0..17u8 {
                let point = Point::Affine {
                    x: BigUint::from(x),
                    y: BigUint::from(y),
                };
                if curve.contains(&point) {
                    points.push(point);
                }
            }
        }
        assert_eq!(points.len(), 18);
        assert!(p.bits() == 5);
        let _ = meter;
        points
    }

    fn xy(point: &Point) -> (BigUint, BigUint) {
        match point {
            Point::Affine { x, y } => (x.clone(), y.clone()),
            Point::Infinity => panic!("affine expected"),
        }
    }

    #[test]
    fn direct_s3_vanishes_exactly_on_sums_and_differences() {
        let mut meter = meter();
        let curve = curve17(&mut meter);
        let points = affine_points(&curve, &mut meter);
        let mut checked = 0;
        for p1 in &points {
            for p2 in &points {
                let (x1, _) = xy(p1);
                let (x2, _) = xy(p2);
                if x1 == x2 {
                    continue;
                }
                let sum = curve.add(p1, p2, &mut meter).unwrap();
                let difference = curve
                    .add(p1, &curve.negate(p2).unwrap(), &mut meter)
                    .unwrap();
                let (xs, _) = xy(&sum);
                let (xd, _) = xy(&difference);
                assert!(semaev_s3(&curve, &x1, &x2, &xs).is_zero());
                assert!(semaev_s3(&curve, &x1, &x2, &xd).is_zero());
                let roots = (0..17u8)
                    .filter(|&x| semaev_s3(&curve, &x1, &x2, &BigUint::from(x)).is_zero())
                    .count();
                assert!(roots <= 2);
                checked += 1;
            }
        }
        assert!(checked > 200);
    }

    fn small_x_points(curve: &Curve, low_bits: usize, meter: &mut Meter) -> Vec<Point> {
        affine_points(curve, meter)
            .into_iter()
            .filter(|point| xy(point).0 < (BigUint::from(1u8) << low_bits))
            .collect()
    }

    #[test]
    fn s3_gadget_matches_direct_evaluation_for_both_multipliers() {
        let mut meter = meter();
        let curve = curve17(&mut meter);
        let low_bits = 2;
        let small = small_x_points(&curve, low_bits, &mut meter);
        let target = curve.add(&small[0], &small[2], &mut meter).unwrap();
        let target_x = xy(&target).0;
        let mut arities = Vec::new();
        for multiplier in [Multiplier::Fourier, Multiplier::Schoolbook] {
            let network =
                semaev_s3_small_x(&curve, low_bits, &target, multiplier, &mut meter).unwrap();
            assert_eq!(network.input_bit_count(), Some(2 * low_bits));
            arities.push(network.maximum_degree());
            let mut positives = 0;
            for x1 in 0..4u8 {
                for x2 in 0..4u8 {
                    let mut bits = bits_of(&BigUint::from(x1), low_bits);
                    bits.extend(bits_of(&BigUint::from(x2), low_bits));
                    let accepted = accepts(&network, &bits, &mut meter).unwrap();
                    let expected =
                        semaev_s3(&curve, &BigUint::from(x1), &BigUint::from(x2), &target_x)
                            .is_zero();
                    assert_eq!(accepted, expected, "{multiplier:?} x1={x1} x2={x2}");
                    positives += usize::from(accepted);
                }
            }
            assert!(positives >= 1);
        }
        assert!(arities[0] > arities[1], "{arities:?}");
        assert!(arities[1] <= 8, "{arities:?}");
    }

    #[test]
    fn group_law_small_x_matches_direct_count() {
        let mut meter = meter();
        let curve = curve17(&mut meter);
        let low_bits = 2;
        let small = small_x_points(&curve, low_bits, &mut meter);
        let target = curve.add(&small[0], &small[2], &mut meter).unwrap();
        let bound = BigUint::from(1u8) << low_bits;
        for multiplier in [Multiplier::Fourier, Multiplier::Schoolbook] {
            let network =
                group_law_small_x(&curve, low_bits, &target, multiplier, &mut meter).unwrap();
            assert_eq!(network.input_bit_count(), Some(low_bits + 5));
            let mut positives = 0;
            for point in &small {
                let (x, y) = xy(point);
                let mut bits = bits_of(&x, low_bits);
                bits.extend(bits_of(&y, 5));
                let accepted = accepts(&network, &bits, &mut meter).unwrap();
                let other = curve
                    .add(&target, &curve.negate(point).unwrap(), &mut meter)
                    .unwrap();
                let expected = matches!(&other, Point::Affine { x, .. } if x < &bound);
                assert_eq!(accepted, expected, "{multiplier:?} {point:?}");
                positives += usize::from(accepted);
            }
            assert!(positives >= 1);
            // Off-curve inputs are rejected.
            let mut bits = bits_of(&BigUint::from(1u8), low_bits);
            bits.extend(bits_of(&BigUint::from(3u8), 5));
            assert!(!accepts(&network, &bits, &mut meter).unwrap());
        }
    }

    #[test]
    fn chained_s3_matches_direct_evaluation() {
        let mut meter = meter();
        let curve = curve17(&mut meter);
        let low_bits = 2;
        let small = small_x_points(&curve, low_bits, &mut meter);
        let partial = curve.add(&small[0], &small[2], &mut meter).unwrap();
        let target = curve.add(&partial, &small[3], &mut meter).unwrap();
        let target_x = xy(&target).0;
        let network = chained_s3_small_x(
            &curve,
            low_bits,
            &target,
            Multiplier::Schoolbook,
            &mut meter,
        )
        .unwrap();
        assert_eq!(network.input_bit_count(), Some(3 * low_bits + 5));
        let mut positives = 0;
        for x1 in 0..4u8 {
            for x2 in 0..4u8 {
                for x3 in 0..4u8 {
                    for t in 0..17u8 {
                        let mut bits = bits_of(&BigUint::from(x1), low_bits);
                        bits.extend(bits_of(&BigUint::from(x2), low_bits));
                        bits.extend(bits_of(&BigUint::from(x3), low_bits));
                        bits.extend(bits_of(&BigUint::from(t), 5));
                        let accepted = accepts(&network, &bits, &mut meter).unwrap();
                        let expected = semaev_s3(
                            &curve,
                            &BigUint::from(x1),
                            &BigUint::from(x2),
                            &BigUint::from(t),
                        )
                        .is_zero()
                            && semaev_s3(&curve, &BigUint::from(t), &BigUint::from(x3), &target_x)
                                .is_zero();
                        assert_eq!(accepted, expected, "x1={x1} x2={x2} x3={x3} t={t}");
                        positives += usize::from(accepted);
                    }
                }
            }
        }
        assert!(positives >= 1);
    }

    #[test]
    fn hashed_language_is_multiplier_independent() {
        let mut meter = meter();
        let curve = curve17(&mut meter);
        let points = affine_points(&curve, &mut meter);
        let prime = BigUint::from(37u8);
        let bases = vec![
            FactorBase::new(
                &curve,
                prime.clone(),
                BigUint::from(20u8),
                HashSeed {
                    alpha: BigUint::from(3u8),
                    beta: BigUint::from(1u8),
                },
                &mut meter,
            )
            .unwrap(),
            FactorBase::new(
                &curve,
                prime,
                BigUint::from(20u8),
                HashSeed {
                    alpha: BigUint::from(5u8),
                    beta: BigUint::from(2u8),
                },
                &mut meter,
            )
            .unwrap(),
        ];
        let members: Vec<Vec<&Point>> = bases
            .iter()
            .map(|base| {
                points
                    .iter()
                    .filter(|point| base.contains(&curve, point, &mut meter).unwrap())
                    .collect()
            })
            .collect();
        assert!(!members[0].is_empty() && !members[1].is_empty());
        let target = curve.add(members[0][0], members[1][0], &mut meter).unwrap();
        let mut acceptance = Vec::new();
        for multiplier in [Multiplier::Fourier, Multiplier::Schoolbook] {
            let network = group_law_hash(&curve, &bases, &target, multiplier, &mut meter).unwrap();
            assert_eq!(network.input_bit_count(), Some(10));
            let accepted: Vec<bool> = points
                .iter()
                .map(|point| {
                    let (x, y) = xy(point);
                    let mut bits = bits_of(&x, 5);
                    bits.extend(bits_of(&y, 5));
                    accepts(&network, &bits, &mut meter).unwrap()
                })
                .collect();
            let expected: Vec<bool> = points
                .iter()
                .map(|point| {
                    let other = curve
                        .add(&target, &curve.negate(point).unwrap(), &mut meter)
                        .unwrap();
                    bases[0].contains(&curve, point, &mut meter).unwrap()
                        && bases[1].contains(&curve, &other, &mut meter).unwrap()
                })
                .collect();
            assert_eq!(accepted, expected, "{multiplier:?}");
            assert!(accepted.iter().any(|&a| a));
            acceptance.push(accepted);
        }
        assert_eq!(acceptance[0], acceptance[1]);
    }

    #[test]
    fn names_round_trip() {
        for relation in Relation::ALL {
            assert_eq!(Relation::parse(relation.name()), Some(relation));
        }
        assert_eq!(Relation::parse("nope"), None);
        assert_eq!(Relation::ChainedS3SmallX.low_bits(8), 3);
        assert_eq!(Relation::SemaevS3SmallX.low_bits(9), 5);
    }
}
