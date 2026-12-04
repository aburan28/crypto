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
//!   free intermediate abscissa `t` (m = 3), the sparse form of `S4`;
//! * `ProdModQ*`, `ProdCrt*`, `ProdBatch*`: small-gate circuits for the
//!   Monte-Carlo product check mod q, its exact CRT cascade and the batched
//!   modular product (delphi a5 / a4 escape classes).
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
    /// Monte-Carlo product check modulo q = 3 (delphi a5 escape class 1):
    /// terminals `x, y, z` (b bits); accept iff `(x*y - z) mod q == 0` over
    /// the integers. Small-gate circuit: digit folds, k-bit schoolbook
    /// product, mod-q reduction, subtraction, zero test.
    ProdModQ3,
    /// `prod-modq-3` with q = 7.
    ProdModQ7,
    /// `prod-modq-3` with q = 251.
    ProdModQ251,
    /// `prod-modq-3` with q = 65537.
    ProdModQ65537,
    /// CRT cascade of mod-q checks sharing the terminals (exact product
    /// check): every odd prime from 3 until the product exceeds the 2b-bit
    /// range `(2^b - 1)^2`.
    ProdCrtSmall,
    /// CRT cascade with four medium primes of `ceil(b/2) + 1` bits.
    ProdCrtMedium,
    /// CRT cascade with two ~b-bit primes (b+1 bits, so Q > 2^{2b}).
    ProdCrtTwo,
    /// Batched modular product with J = 1 target and no selector (A4
    /// Lemma 4(i) baseline): `x*y ≡ z_0 (mod p)`.
    ProdBatch1,
    /// Batched modular product with J = 4 targets and a 2-bit selector.
    ProdBatch4,
    /// Batched modular product with J = 16 targets and a 4-bit selector.
    ProdBatch16,
    /// Batched modular product with J = 64 targets and a 6-bit selector.
    ProdBatch64,
}

impl Relation {
    /// Every relation, in report order.
    pub const ALL: [Relation; 25] = [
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
        Relation::ProdModQ3,
        Relation::ProdModQ7,
        Relation::ProdModQ251,
        Relation::ProdModQ65537,
        Relation::ProdCrtSmall,
        Relation::ProdCrtMedium,
        Relation::ProdCrtTwo,
        Relation::ProdBatch1,
        Relation::ProdBatch4,
        Relation::ProdBatch16,
        Relation::ProdBatch64,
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
            Self::ProdModQ3 => "prod-modq-3",
            Self::ProdModQ7 => "prod-modq-7",
            Self::ProdModQ251 => "prod-modq-251",
            Self::ProdModQ65537 => "prod-modq-65537",
            Self::ProdCrtSmall => "prod-crt-small",
            Self::ProdCrtMedium => "prod-crt-medium",
            Self::ProdCrtTwo => "prod-crt-two",
            Self::ProdBatch1 => "prod-batch-1",
            Self::ProdBatch4 => "prod-batch-4",
            Self::ProdBatch16 => "prod-batch-16",
            Self::ProdBatch64 => "prod-batch-64",
        }
    }

    /// Parse a stable name.
    pub fn parse(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|r| r.name() == name)
    }

    /// The prime of a `prod-modq-*` relation.
    pub fn mod_q(self) -> Option<u64> {
        match self {
            Self::ProdModQ3 => Some(3),
            Self::ProdModQ7 => Some(7),
            Self::ProdModQ251 => Some(251),
            Self::ProdModQ65537 => Some(65_537),
            _ => None,
        }
    }

    /// The cascade configuration of a `prod-crt-*` relation.
    pub fn crt_kind(self) -> Option<CrtKind> {
        match self {
            Self::ProdCrtSmall => Some(CrtKind::Small),
            Self::ProdCrtMedium => Some(CrtKind::Medium),
            Self::ProdCrtTwo => Some(CrtKind::Two),
            _ => None,
        }
    }

    /// The number of targets of a `prod-batch-*` relation.
    pub fn batch_targets(self) -> Option<usize> {
        match self {
            Self::ProdBatch1 => Some(1),
            Self::ProdBatch4 => Some(4),
            Self::ProdBatch16 => Some(16),
            Self::ProdBatch64 => Some(64),
            _ => None,
        }
    }

    /// Pure combinatorial controls: the curve, the target and the factor
    /// bases play no role (only the modulus `p` for the batched product).
    pub fn is_pure_combinatorial(self) -> bool {
        matches!(
            self,
            Self::NeqWitness
                | Self::ProductBB
                | Self::ProductBH
                | Self::ProductHH
                | Self::ThueSkel
                | Self::ConstMultRand
                | Self::ConstMultOne
                | Self::ConstMultTwo
                | Self::ConstMultNeg
                | Self::CfLinShape
                | Self::ProdModQ3
                | Self::ProdModQ7
                | Self::ProdModQ251
                | Self::ProdModQ65537
                | Self::ProdCrtSmall
                | Self::ProdCrtMedium
                | Self::ProdCrtTwo
                | Self::ProdBatch1
                | Self::ProdBatch4
                | Self::ProdBatch16
                | Self::ProdBatch64
        )
    }

    /// Number of factor-base summands.
    pub fn slots(self) -> usize {
        match self {
            Self::ChainedS3SmallX => 3,
            _ => 2,
        }
    }

    /// Whether the language uses hashed factor bases.
    pub fn uses_hash(self) -> bool {
        matches!(self, Self::GroupLawHash)
    }

    /// Free abscissa bits per slot for the small-x base, `ceil(width / m)`.
    /// The NEQ witness has full-width terminals and no factor base; the
    /// value is cosmetic (the target is unused).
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

// ---------------------------------------------------------------------------
// Monte-Carlo product checks mod q, CRT cascades and target batching
// (delphi a5 / a4 escape classes). Every vertex has arity at most five:
// inverters, full-adder stages, AND gates, two-input equalities. Nothing is
// folded into one predicate vertex; constants fold to constants only.
// ---------------------------------------------------------------------------

/// `ceil(log2 q)`: the chunk width of the digit fold (`q <= 2^k - 1`).
fn chunk_bits(q: &BigUint) -> usize {
    (q - 1u32).bits() as usize
}

/// Bitwise complement of a word: one inverter per signal bit.
fn invert(encoder: &mut Encoder, word: &Word, meter: &Meter) -> Result<Word> {
    let bits = (0..word.width())
        .map(|i| encoder.not(&Encoder::slice(word, i, 1), meter).map(|b| b.0[0]))
        .collect::<Result<Vec<_>>>()?;
    Ok(Word(bits))
}

/// One conditional subtraction: `s - q` when `s >= q`, otherwise `s`, on a
/// `w`-bit word with `q < 2^w`. Bit `w` of `s + (2^w - q)` is `[s >= q]`; the
/// subtraction adds the constant `2^w - q` masked by that bit. A value
/// below `2q` comes out below `q`. Two ripple adders, no other gates.
fn reduce_once(encoder: &mut Encoder, s: &Word, q: &BigUint, meter: &Meter) -> Result<Word> {
    let w = s.width();
    let complement = (BigUint::one() << w) - q;
    let test = encoder.integer_add(
        &Encoder::pad(s, w + 1)?,
        &Encoder::constant(w + 1, &complement)?,
        meter,
    )?;
    let at_least = Encoder::slice(&test, w, 1);
    let masked = Word(
        (0..w)
            .map(|i| {
                if complement.bit(i as u64) {
                    at_least.0[0]
                } else {
                    Bit::Constant(false)
                }
            })
            .collect(),
    );
    let out = encoder.integer_add(s, &masked, meter)?;
    Ok(Encoder::slice(&out, 0, w))
}

/// `v mod q` for a `2k`-bit word `v < q^2`, `k = ceil(log2 q)`. For a
/// Mersenne prime (`2^k = q + 1`) fold `v = v_hi 2^k + v_lo = v_hi + v_lo`
/// and apply two conditional subtractions; otherwise run shift-subtract
/// division over the `2k` bits, one conditional subtraction per step. The
/// result is `k` bits, below `q`.
fn reduce_mod_q(encoder: &mut Encoder, v: &Word, q: &BigUint, meter: &Meter) -> Result<Word> {
    let k = chunk_bits(q);
    let two_k = BigUint::one() << k;
    if two_k - 1u32 == *q {
        let sum = encoder.integer_add(&Encoder::slice(v, k, k), &Encoder::slice(v, 0, k), meter)?;
        let once = reduce_once(encoder, &sum, q, meter)?;
        let twice = reduce_once(encoder, &once, q, meter)?;
        return Ok(Encoder::slice(&twice, 0, k));
    }
    let mut remainder = Encoder::constant(k + 1, &BigUint::zero())?;
    for i in (0..2 * k).rev() {
        let mut shifted = Vec::with_capacity(k + 1);
        shifted.push(Encoder::slice(v, i, 1).0[0]);
        shifted.extend(remainder.0.iter().take(k).copied());
        remainder = reduce_once(encoder, &Word(shifted), q, meter)?;
    }
    Ok(Encoder::slice(&remainder, 0, k))
}

/// Horner digit fold of a `b`-bit word mod `q` over `k`-bit chunks,
/// `k = ceil(log2 q)`: `state <- (state * 2^k + chunk) mod q`, chunk high
/// first. The constant `2^k mod q` is multiplied in by schoolbook shifts and
/// adds (no AND gate: one operand is constant); for a Mersenne prime it is 1
/// and the step is an adder. The result is `k` bits, below `q`.
fn fold_mod_q(encoder: &mut Encoder, x: &Word, q: &BigUint, meter: &Meter) -> Result<Word> {
    let k = chunk_bits(q);
    let two_k = BigUint::one() << k;
    let weight = &two_k % q;
    let mersenne = two_k - 1u32 == *q;
    let mut state = Encoder::constant(k, &BigUint::zero())?;
    for j in (0..x.width().div_ceil(k)).rev() {
        let chunk = Encoder::slice(x, j * k, k);
        let chunk = Encoder::slice(&reduce_once(encoder, &chunk, q, meter)?, 0, k);
        let next = if mersenne {
            let sum = encoder.integer_add(&state, &chunk, meter)?;
            reduce_once(encoder, &sum, q, meter)?
        } else {
            let scaled = encoder.schoolbook_multiply(&state, &Encoder::constant(k, &weight)?, meter)?;
            let scaled = Encoder::slice(&scaled, 0, 2 * k);
            let value = encoder.integer_add(&scaled, &Encoder::pad(&chunk, 2 * k)?, meter)?;
            let value = Encoder::slice(&value, 0, 2 * k);
            reduce_mod_q(encoder, &value, q, meter)?
        };
        state = Encoder::slice(&next, 0, k);
    }
    Ok(state)
}

/// Product of two `k`-bit residues below `q`, reduced mod `q`.
fn mul_mod_q(encoder: &mut Encoder, a: &Word, b: &Word, q: &BigUint, meter: &Meter) -> Result<Word> {
    let k = chunk_bits(q);
    let product = encoder.schoolbook_multiply(a, b, meter)?;
    let product = Encoder::slice(&product, 0, 2 * k);
    reduce_mod_q(encoder, &product, q, meter)
}

/// `(t - c) mod q` for residues `t, c` below `q`: the complement `q - c` is
/// the low `k` bits of `q + ~c + 1`; add it to `t` (below `2q`) and apply
/// one conditional subtraction.
fn sub_mod_q(encoder: &mut Encoder, t: &Word, c: &Word, q: &BigUint, meter: &Meter) -> Result<Word> {
    let k = c.width();
    let inverted = invert(encoder, c, meter)?;
    let sum = encoder.integer_add(&Encoder::constant(k, q)?, &inverted, meter)?;
    let sum = encoder.integer_add(&sum, &Encoder::constant(k + 1, &BigUint::one())?, meter)?;
    let complement = Encoder::slice(&sum, 0, k);
    let total = encoder.integer_add(&Encoder::pad(t, k + 1)?, &Encoder::pad(&complement, k + 1)?, meter)?;
    let total = Encoder::slice(&total, 0, k + 1);
    let reduced = reduce_once(encoder, &total, q, meter)?;
    Ok(Encoder::slice(&reduced, 0, k))
}

/// The one-bit flag `x*y ≡ z (mod q)`: fold `x, y, z`, multiply the first
/// two residues mod `q`, subtract the third, zero-test the difference.
fn modq_flag(encoder: &mut Encoder, x: &Word, y: &Word, z: &Word, q: &BigUint, meter: &Meter) -> Result<Word> {
    let a = fold_mod_q(encoder, x, q, meter)?;
    let b = fold_mod_q(encoder, y, q, meter)?;
    let c = fold_mod_q(encoder, z, q, meter)?;
    let t = mul_mod_q(encoder, &a, &b, q, meter)?;
    let d = sub_mod_q(encoder, &t, &c, q, meter)?;
    encoder.zero_test(&d, meter)
}

/// Conjunction of one-bit words by a balanced AND tree.
fn and_all(encoder: &mut Encoder, flags: &[Word], meter: &Meter) -> Result<Word> {
    let mut level: Vec<Word> = flags.to_vec();
    while level.len() > 1 {
        let mut next = Vec::with_capacity(level.len().div_ceil(2));
        let mut i = 0;
        while i + 1 < level.len() {
            next.push(encoder.and(&level[i], &level[i + 1], meter)?);
            i += 2;
        }
        if i < level.len() {
            next.push(level[i].clone());
        }
        level = next;
    }
    level.pop().ok_or_else(|| invalid("empty conjunction"))
}

fn product_terminals(encoder: &mut Encoder, width: usize, meter: &Meter) -> Result<(Word, Word, Word)> {
    let x = encoder.input_word(width, meter)?;
    let y = encoder.input_word(width, meter)?;
    let z = encoder.input_word(width, meter)?;
    for word in [&x, &y, &z] {
        encoder.mark_interface(word, meter)?;
    }
    Ok((x, y, z))
}

/// Monte-Carlo product check mod `q` (delphi a5 escape class 1): terminals
/// `x, y, z` of `width` bits, accept iff `(x*y - z) mod q == 0` over the
/// integers. Circuit: three digit folds over `k = ceil(log2 q)`-bit chunks,
/// a schoolbook product of the k-bit residues, its reduction mod q, a
/// subtraction and a zero test. Free bits: `x`, `y`, `z`.
pub fn prod_mod_q(width: usize, q: &BigUint, meter: &mut Meter) -> Result<Network> {
    if q < &BigUint::from(3u32) || width == 0 {
        return Err(invalid("prod-modq needs an odd modulus and a positive width"));
    }
    let mut encoder = Encoder::new();
    encoder.set_multiplier(Multiplier::Schoolbook);
    let (x, y, z) = product_terminals(&mut encoder, width, meter)?;
    let flag = modq_flag(&mut encoder, &x, &y, &z, q, meter)?;
    encoder.assert_equal(&flag, &Encoder::constant(1, &BigUint::one())?, meter)?;
    encoder.finish(meter)
}

/// The modulus set of a CRT cascade.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CrtKind {
    /// Every odd prime from 3 upwards until the product exceeds the range.
    Small,
    /// Primes just below `2^(ceil(b/2) + 1)`: four of them suffice.
    Medium,
    /// Primes just below `2^(b+1)`: two of them suffice.
    Two,
}

fn is_prime_small(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n % 2 == 0 {
        return n == 2;
    }
    let n = n as u128;
    let mut d = 3u128;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 2;
    }
    true
}

/// Moduli of a cascade of kind `kind` for `width`-bit terminals: the
/// product exceeds `(2^width - 1)^2`, the whole range of `x*y - z`, so the
/// cascade accepts iff `x*y == z` over the integers. Small takes every odd
/// prime from 3 upwards; Medium takes primes just below
/// `2^(ceil(width/2) + 1)`, Two primes just below `2^(width + 1)`, in
/// descending order until the product exceeds the range (four and two of
/// them for `width >= 8`). An error when the candidates run out.
pub fn crt_moduli(kind: CrtKind, width: usize) -> Result<Vec<BigUint>> {
    if width == 0 || width >= 63 {
        return Err(invalid("cascade width must be in 1..62"));
    }
    let bound: u128 = ((1u128 << width) - 1).pow(2);
    let mut moduli = Vec::new();
    let mut product: u128 = 1;
    let ascending = kind == CrtKind::Small;
    let mut candidate = match kind {
        CrtKind::Small => 3u64,
        CrtKind::Medium => (1u64 << (width.div_ceil(2) + 1)) - 1,
        CrtKind::Two => (1u64 << (width + 1)) - 1,
    };
    while product <= bound {
        while !is_prime_small(candidate) {
            candidate = if ascending {
                candidate + 2
            } else {
                candidate.checked_sub(2).ok_or_else(|| invalid("cascade moduli exhausted"))?
            };
        }
        moduli.push(BigUint::from(candidate));
        product *= candidate as u128;
        if product <= bound {
            candidate = if ascending {
                candidate + 2
            } else {
                candidate.checked_sub(2).ok_or_else(|| invalid("cascade moduli exhausted"))?
            };
        }
    }
    Ok(moduli)
}

/// CRT cascade of Monte-Carlo checks sharing the terminals: accept iff
/// `(x*y - z) ≡ 0 (mod q_i)` for every modulus. Free bits: `x`, `y`, `z`.
pub fn prod_crt(width: usize, moduli: &[BigUint], meter: &mut Meter) -> Result<Network> {
    if moduli.is_empty() {
        return Err(invalid("empty CRT cascade"));
    }
    let mut encoder = Encoder::new();
    encoder.set_multiplier(Multiplier::Schoolbook);
    let (x, y, z) = product_terminals(&mut encoder, width, meter)?;
    let flags = moduli
        .iter()
        .map(|q| modq_flag(&mut encoder, &x, &y, &z, q, meter))
        .collect::<Result<Vec<_>>>()?;
    let all = and_all(&mut encoder, &flags, meter)?;
    encoder.assert_equal(&all, &Encoder::constant(1, &BigUint::one())?, meter)?;
    encoder.finish(meter)
}

/// Batched modular product (A4 Lemma 4(i)): free `x, y` (`width` bits), a
/// `log2 targets`-bit selector `s` and `targets` words `z_j`; constraint
/// `x*y ≡ z_s (mod p)`. The product is the encoder's canonical schoolbook
/// gadget; the selected word comes from a binary mux tree over the `z_j`
/// (inverters and two-input AND/OR gates) and is compared bit by bit with
/// the product. Free bits: `x`, `y`, `s`, then `z_0 .. z_{targets-1}`.
pub fn prod_batch(width: usize, p: &BigUint, targets: usize, meter: &mut Meter) -> Result<Network> {
    if !targets.is_power_of_two() {
        return Err(invalid("batch target count must be a power of two"));
    }
    let index_bits = targets.trailing_zeros() as usize;
    let mut encoder = Encoder::new();
    encoder.set_multiplier(Multiplier::Schoolbook);
    let x = encoder.input_word(width, meter)?;
    let y = encoder.input_word(width, meter)?;
    encoder.mark_interface(&x, meter)?;
    encoder.mark_interface(&y, meter)?;
    let selector = if index_bits == 0 {
        None
    } else {
        let s = encoder.input_word(index_bits, meter)?;
        encoder.mark_interface(&s, meter)?;
        Some(s)
    };
    let mut words = Vec::with_capacity(targets);
    for _ in 0..targets {
        let z = encoder.input_word(width, meter)?;
        encoder.mark_interface(&z, meter)?;
        words.push(z);
    }
    let product = encoder.modular_multiply(&x, &y, p, meter)?;
    let mut level = 0;
    while words.len() > 1 {
        let bit = Encoder::slice(selector.as_ref().expect("selector"), level, 1);
        let inverse = encoder.not(&bit, meter)?;
        let mut next = Vec::with_capacity(words.len() / 2);
        for pair in words.chunks(2) {
            let mut out = Vec::with_capacity(width);
            for i in 0..width {
                let high = encoder.and(&bit, &Encoder::slice(&pair[1], i, 1), meter)?;
                let low = encoder.and(&inverse, &Encoder::slice(&pair[0], i, 1), meter)?;
                out.push(encoder.or(&high, &low, meter)?.0[0]);
            }
            next.push(Word(out));
        }
        words = next;
        level += 1;
    }
    encoder.assert_equal(&product, &words[0], meter)?;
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
        Relation::ProdModQ3 => prod_mod_q(width, &BigUint::from(3u32), meter),
        Relation::ProdModQ7 => prod_mod_q(width, &BigUint::from(7u32), meter),
        Relation::ProdModQ251 => prod_mod_q(width, &BigUint::from(251u32), meter),
        Relation::ProdModQ65537 => prod_mod_q(width, &BigUint::from(65_537u32), meter),
        Relation::ProdCrtSmall => prod_crt(width, &crt_moduli(CrtKind::Small, width)?, meter),
        Relation::ProdCrtMedium => prod_crt(width, &crt_moduli(CrtKind::Medium, width)?, meter),
        Relation::ProdCrtTwo => prod_crt(width, &crt_moduli(CrtKind::Two, width)?, meter),
        Relation::ProdBatch1 => prod_batch(width, curve.modulus(), 1, meter),
        Relation::ProdBatch4 => prod_batch(width, curve.modulus(), 4, meter),
        Relation::ProdBatch16 => prod_batch(width, curve.modulus(), 16, meter),
        Relation::ProdBatch64 => prod_batch(width, curve.modulus(), 64, meter),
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
    fn prod_mod_q_matches_direct_arithmetic() {
        // Exhaustive at width 4 for the two Mersenne moduli and 251 (shift
        // subtract); random at width 8 for 65537 (17-bit chunks).
        for (q, width, exhaustive) in [(3u32, 4, true), (7, 4, true), (251, 4, true), (65_537, 8, false)] {
            let mut meter = meter();
            let network = prod_mod_q(width, &BigUint::from(q), &mut meter).unwrap();
            assert_eq!(network.input_bit_count(), Some(3 * width));
            assert!(network.maximum_degree() <= 5, "{q}");
            let bound = 1u64 << width;
            let mut rng = SplitMixForTests(0xC0FFEE ^ q as u64);
            let samples = if exhaustive { (bound * bound * bound) as usize } else { 500 };
            for index in 0..samples {
                let (x, y, z) = if exhaustive {
                    (index as u64 / bound / bound % bound, index as u64 / bound % bound, index as u64 % bound)
                } else {
                    (rng.below(bound), rng.below(bound), rng.below(bound))
                };
                let mut bits = bits_of(&BigUint::from(x), width);
                bits.extend(bits_of(&BigUint::from(y), width));
                bits.extend(bits_of(&BigUint::from(z), width));
                let expected = (x as i64 * y as i64 - z as i64).rem_euclid(q as i64) == 0;
                assert_eq!(accepts(&network, &bits, &mut meter).unwrap(), expected, "q={q} x={x} y={y} z={z}");
            }
        }
    }

    struct SplitMixForTests(u64);
    impl SplitMixForTests {
        fn below(&mut self, n: u64) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            (z ^ (z >> 31)) % n
        }
    }

    #[test]
    fn prod_crt_is_exact_when_the_product_exceeds_the_range() {
        let mut meter = meter();
        // Q = 5*7*11 = 385 > 15^2: the cascade accepts exactly x*y == z.
        let moduli = [5u32, 7, 11].map(|q| BigUint::from(q));
        let network = prod_crt(4, &moduli, &mut meter).unwrap();
        assert_eq!(network.input_bit_count(), Some(12));
        assert!(network.maximum_degree() <= 5);
        let mut accepted = 0;
        for x in 0..16u64 {
            for y in 0..16u64 {
                for z in 0..16u64 {
                    let mut bits = bits_of(&BigUint::from(x), 4);
                    bits.extend(bits_of(&BigUint::from(y), 4));
                    bits.extend(bits_of(&BigUint::from(z), 4));
                    let got = accepts(&network, &bits, &mut meter).unwrap();
                    // The direct cascade predicate, independent of the circuit.
                    let direct = moduli.iter().all(|q| {
                        (x as i64 * y as i64 - z as i64).rem_euclid(q.to_i64().unwrap()) == 0
                    });
                    assert_eq!(got, direct, "x={x} y={y} z={z}");
                    assert_eq!(direct, x * y == z, "exactness x={x} y={y} z={z}");
                    accepted += usize::from(got);
                }
            }
        }
        assert!(accepted > 10);
    }

    #[test]
    fn crt_moduli_exceed_the_range() {
        // Below 8 bits the descending medium/two lists run out of primes.
        assert!(crt_moduli(CrtKind::Medium, 4).is_err());
        assert!(crt_moduli(CrtKind::Two, 4).is_err());
        assert_eq!(crt_moduli(CrtKind::Small, 4).unwrap().len(), 4);
        for width in [8usize, 12, 16, 20, 24] {
            let range: u128 = ((1u128 << width) - 1).pow(2);
            for kind in [CrtKind::Small, CrtKind::Medium, CrtKind::Two] {
                let moduli = crt_moduli(kind, width).unwrap();
                let product: u128 = moduli.iter().map(|q| q.to_u128().unwrap()).product();
                assert!(product > range, "{kind:?} b={width}");
                for q in &moduli {
                    assert!(is_prime_small(q.to_u64().unwrap()));
                }
            }
            assert_eq!(crt_moduli(CrtKind::Two, width).unwrap().len(), 2);
            assert_eq!(crt_moduli(CrtKind::Medium, width).unwrap().len(), 4);
        }
    }

    #[test]
    fn prod_batch_selects_one_target() {
        let mut meter = meter();
        let curve = curve17(&mut meter);
        let p = 17u64;
        let width = 5;
        let mut rng = SplitMixForTests(20261204);
        for targets in [1usize, 4, 16] {
            let index_bits = targets.trailing_zeros() as usize;
            let network =
                prod_batch(width, curve.modulus(), targets, &mut meter).unwrap();
            assert_eq!(network.input_bit_count(), Some(2 * width + index_bits + targets * width));
            assert!(network.maximum_degree() <= 5);
            let feed = |x: u64, y: u64, s: u64, zs: &[u64]| {
                let mut bits = bits_of(&BigUint::from(x), width);
                bits.extend(bits_of(&BigUint::from(y), width));
                bits.extend(bits_of(&BigUint::from(s), index_bits));
                for &z in zs {
                    bits.extend(bits_of(&BigUint::from(z), width));
                }
                bits
            };
            let mut positives = 0;
            for _ in 0..400 {
                let x = rng.below(p);
                let y = rng.below(p);
                let s = rng.below(targets as u64);
                let zs: Vec<u64> = (0..targets).map(|_| rng.below(1 << width)).collect();
                // The selected word holds the product: accept.
                let mut good = zs.clone();
                good[s as usize] = x * y % p;
                assert!(accepts(&network, &feed(x, y, s, &good), &mut meter).unwrap());
                positives += 1;
                // The product sits in a non-selected word only: reject.
                let mut wrong = zs.clone();
                wrong[s as usize] = (x * y % p + 1) % (1 << width);
                if let Some(other) = (0..targets as u64).find(|&j| j != s) {
                    wrong[other as usize] = x * y % p;
                }
                assert!(!accepts(&network, &feed(x, y, s, &wrong), &mut meter).unwrap());
            }
            // Non-canonical operands are rejected.
            let zs = vec![0u64; targets];
            assert!(!accepts(&network, &feed(p, 1, 0, &zs), &mut meter).unwrap());
            assert!(positives >= 400);
        }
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
