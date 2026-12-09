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
use crate::network::{Bit, Network, Step, Word};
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
    /// Signed Thue reconstruction gadget (X3 exp 3): the exact two's-complement
    /// identity `a1*b1*c2 - a2*b2*c1 = q*p` on six `w = b/2 + 2` bit signed
    /// operands and a `w + 2` bit signed quotient, checked mod `2^N`, N = 3w,
    /// where every possible integer sum has magnitude below `2^(N-1)`; the
    /// final zero test is therefore the exact identity.
    ThueSigned,
    /// One Thue-relayed S3 step (X3 exp 3, delphi a2-m51med steps 1-6):
    /// `S3(z, x, z') = 0` with `z`, `z'` free Thue pairs and `x` a `b/3` bit
    /// small-x word, every intermediate carried as a Thue pair constrained by
    /// integer identities. Built by the driver with a normalised curve.
    ThueS3Step,
    /// Thue-relayed chain with three small-x slots (two steps, fixed target).
    ThueChain3,
    /// Thue-relayed chain with four small-x slots (three steps, fixed target).
    ThueChain4,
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
    pub const ALL: [Relation; 35] = [
        Relation::GroupLawHash,
        Relation::GroupLawSmallX,
        Relation::SemaevS3SmallX,
        Relation::ChainedS3SmallX,
        Relation::NeqWitness,
        Relation::ProductBB,
        Relation::ProductBH,
        Relation::ProductHH,
        Relation::ThueSkel,
        Relation::ThueSigned,
        Relation::ThueS3Step,
        Relation::ThueChain3,
        Relation::ThueChain4,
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
            Self::ThueSigned => "thue-signed",
            Self::ThueS3Step => "thue-s3-step",
            Self::ThueChain3 => "thue-chain-3",
            Self::ThueChain4 => "thue-chain-4",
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
                | Self::ThueSigned
                | Self::ThueS3Step
                | Self::ThueChain3
                | Self::ThueChain4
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
            Self::ChainedS3SmallX | Self::S3Universal | Self::ThueChain3 => 3,
            Self::ThueChain4 | Self::ChainedS4SmallX => 4,
            Self::ChainedS5SmallX => 5,
            Self::ThueS3Step => 1,
            _ => 2,
        }
    }

    /// Whether the language uses hashed factor bases.
    pub fn uses_hash(self) -> bool {
        matches!(self, Self::GroupLawHash | Self::XOnlyHash)
    }

    /// Free abscissa bits per slot for the small-x base, `ceil(width / m)`.
    /// The NEQ witness has full-width terminals and no factor base; the
    /// value is cosmetic (the target is unused).
    pub fn low_bits(self, width: usize) -> usize {
        match self {
            Self::NeqWitness => width,
            Self::ProductBB | Self::ProductBH | Self::ProductHH | Self::ThueSkel | Self::ThueSigned => width,
            Self::ConstMultRand | Self::ConstMultOne | Self::ConstMultTwo | Self::ConstMultNeg => width,
            Self::ThueS3Step => width.div_ceil(3),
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

// ---------------------------------------------------------------------------
// X3 experiment 3: two's-complement bookkeeping.
//
// A signed word of n bits is read modulo 2^n with its top bit of weight
// -2^(n-1). Identities are checked modulo 2^N with N chosen so that the true
// integer sum of every admissible assignment has magnitude < 2^(N-1): the zero
// test on the N-bit residue is then the exact integer identity. Sign extension
// replicates the top bit; negation is the bitwise complement plus one.
// ---------------------------------------------------------------------------

/// A signed addend of a two's-complement identity.
#[derive(Clone, Debug)]
struct Term {
    word: Word,
    negative: bool,
}

/// Sign-extend by replicating the top bit into the high positions.
fn sext(word: &Word, width: usize) -> Word {
    debug_assert!(word.width() > 0 && width >= word.width());
    let mut bits = word.0.clone();
    bits.resize(width, *word.0.last().expect("nonempty word"));
    Word(bits)
}

/// The low `width` bits of `word << shift`.
fn shifted(word: &Word, shift: usize, width: usize) -> Word {
    let mut bits = vec![Bit::Constant(false); shift];
    bits.extend(word.0.iter().copied());
    bits.resize(width, Bit::Constant(false));
    Word(bits)
}

/// Debug aid: the predicate tags of the vertices that reject the witness the
/// built-in program derives from these free bits (empty when the network
/// accepts; a witness the program cannot materialise is reported as such).
pub fn rejecting_tags(network: &Network, bits: &[bool], meter: &mut Meter) -> Result<Vec<String>> {
    let Some(assignment) = network.witness_from_input_bits(bits, meter)? else {
        return Ok(vec!["witness program rejected".to_owned()]);
    };
    let mut tags = Vec::new();
    for vertex in &network.vertices {
        let ports: Vec<bool> = vertex.edges.iter().map(|&e| assignment[e]).collect();
        if !vertex.predicate.evaluate(&ports, meter)? {
            tags.push(
                vertex
                    .predicate
                    .canonical_tag()
                    .map(|tag| format!("{} {:?}", tag.kind, tag.parameters))
                    .unwrap_or_else(|| "untagged".to_owned()),
            );
        }
    }
    Ok(tags)
}

/// Debug aid: the first program step that rejects the witness derived from
/// these free bits (a definition whose output exceeds its word, or a check
/// that fails), with the rejecting predicate's parameters.
pub fn first_program_rejection(
    network: &Network,
    bits: &[bool],
    meter: &mut Meter,
) -> Result<Option<String>> {
    let Some(program) = &network.model else {
        return Ok(None);
    };
    let mut values = vec![false; program.signals];
    for (&signal, &value) in program.free.iter().zip(bits) {
        values[signal] = value;
    }
    for (index, step) in program.steps.iter().enumerate() {
        if program.implied.get(index).copied().unwrap_or(false) {
            continue;
        }
        match step {
            Step::Define {
                inputs,
                outputs,
                function,
            } => {
                let input: Vec<BigUint> = inputs.iter().map(|word| word.value(&values)).collect();
                let output = function(&input, meter)?;
                for (word, value) in outputs.iter().zip(&output) {
                    if value.bits() > word.width() as u64 {
                        return Ok(Some(format!(
                            "step {index}: defined value {value} exceeds width {}",
                            word.width()
                        )));
                    }
                    for (i, &bit) in word.0.iter().enumerate() {
                        let Bit::Signal(signal) = bit else {
                            return Ok(Some(format!("step {index}: constant output")));
                        };
                        values[signal] = value.bit(i as u64);
                    }
                }
            }
            Step::Check { vertex, ports } => {
                let bits: Vec<bool> = ports.iter().map(|bit| bit.read(&values)).collect();
                if !network.vertices[*vertex].predicate.evaluate(&bits, meter)? {
                    return Ok(Some(format!(
                        "step {index}: check {:?} failed on {bits:?}",
                        network.vertices[*vertex]
                            .predicate
                            .canonical_tag()
                            .map(|tag| tag.parameters.clone())
                    )));
                }
            }
        }
    }
    Ok(None)
}

/// Whether every bit is the constant 0.
fn constant_zero(word: &Word) -> bool {
    word.0.iter().all(|bit| *bit == Bit::Constant(false))
}

/// The unsigned value of an all-constant word.
fn constant_value(word: &Word) -> Option<BigUint> {
    let mut value = BigUint::zero();
    for (i, bit) in word.0.iter().enumerate() {
        let Bit::Constant(set) = *bit else {
            return None;
        };
        if set {
            value.set_bit(i as u64, true);
        }
    }
    Some(value)
}

/// Bitwise complement, one `not` per signal bit.
fn complement(encoder: &mut Encoder, word: &Word, meter: &Meter) -> Result<Word> {
    let mut bits = Vec::with_capacity(word.width());
    for i in 0..word.width() {
        bits.push(encoder.not(&Encoder::slice(word, i, 1), meter)?.0[0]);
    }
    Ok(Word(bits))
}

/// `word AND selector`, bit by bit (constant selectors fold).
fn masked(encoder: &mut Encoder, word: &Word, selector: &Word, meter: &Meter) -> Result<Word> {
    debug_assert_eq!(selector.width(), 1);
    let mut bits = Vec::with_capacity(word.width());
    for i in 0..word.width() {
        bits.push(
            encoder
                .and(&Encoder::slice(word, i, 1), selector, meter)?
                .0[0],
        );
    }
    Ok(Word(bits))
}

/// A hardcoded two's-complement constant.
fn signed_constant(width: usize, value: i64) -> Result<Word> {
    let limit = 1i64 << (width - 1);
    if value < -limit || value >= limit || width >= 63 {
        return Err(invalid("signed constant does not fit"));
    }
    let pattern = if value < 0 {
        (1u64 << width).wrapping_add(value as u64)
    } else {
        value as u64
    };
    Encoder::constant(width, &BigUint::from(pattern))
}

/// `(a + b) mod 2^width` for two equal-width words.
fn add_mod(encoder: &mut Encoder, a: &Word, b: &Word, meter: &Meter) -> Result<Word> {
    debug_assert_eq!(a.width(), b.width());
    Ok(Encoder::slice(
        &encoder.integer_add(a, b, meter)?,
        0,
        a.width(),
    ))
}

/// Two's-complement product `a*b` of an n-bit and an m-bit signed word, as
/// addends of `modulus >= n + m` bits whose signed sum is the exact integer
/// product modulo 2^modulus:
///
/// `a*b = a_u*b_u - 2^m (a_u s_b) - 2^n (s_a b_u) + 2^(n+m) (s_a s_b)`,
///
/// where `a = a_u - 2^n s_a` and `b = b_u - 2^m s_b`. The first term is the
/// schoolbook grid of the bit patterns (no gate wider than n x m); the others
/// are copies of one operand gated by the other's sign bit.
fn signed_product(
    encoder: &mut Encoder,
    a: &Word,
    b: &Word,
    modulus: usize,
    meter: &Meter,
) -> Result<Vec<Term>> {
    let (n, m) = (a.width(), b.width());
    if n == 0 || m == 0 || modulus < n + m {
        return Err(invalid("signed product widths"));
    }
    // Every addend is a non-negative quantity (zero-extended to `modulus`);
    // the sign travels in `negative`.
    let mut terms = Vec::with_capacity(4);
    terms.push(Term {
        word: Encoder::pad(&encoder.schoolbook_multiply(a, b, meter)?, modulus)?,
        negative: false,
    });
    let sign_a = Encoder::slice(a, n - 1, 1);
    let sign_b = Encoder::slice(b, m - 1, 1);
    terms.push(Term {
        word: shifted(&masked(encoder, a, &sign_b, meter)?, m, modulus),
        negative: true,
    });
    terms.push(Term {
        word: shifted(&masked(encoder, b, &sign_a, meter)?, n, modulus),
        negative: true,
    });
    let both = encoder.and(&sign_a, &sign_b, meter)?;
    if n + m < modulus && !constant_zero(&both) {
        terms.push(Term {
            word: shifted(&both, n + m, modulus),
            negative: false,
        });
    }
    Ok(terms)
}

/// Flip the sign of every addend.
fn negated(mut terms: Vec<Term>) -> Vec<Term> {
    for term in &mut terms {
        term.negative = !term.negative;
    }
    terms
}

/// The signed sum `sum (± term)` as a `modulus`-bit word, i.e. its value
/// modulo 2^modulus. Every addend is a non-negative quantity of at most
/// `modulus` bits (zero-extended); a negated term enters as its bitwise
/// complement and the corresponding `+1`s are one constant; all-constant
/// addends fold.
fn signed_sum(
    encoder: &mut Encoder,
    terms: &[Term],
    modulus: usize,
    meter: &Meter,
) -> Result<Word> {
    let mask = (BigUint::one() << modulus) - BigUint::one();
    let mut acc: Option<Word> = None;
    let mut offset = BigUint::zero();
    for term in terms {
        if constant_zero(&term.word) {
            continue;
        }
        if let Some(value) = constant_value(&term.word) {
            let value = value & &mask;
            // Two's-complement negation `2^modulus - value`: the bare
            // complement `mask - value` would be `-value - 1` (the `+ 1` that
            // a negated signal term receives through `offset`).
            let value = if term.negative {
                (&mask + BigUint::one() - &value) & &mask
            } else {
                value
            };
            offset = (&offset + &value) & &mask;
            continue;
        }
        let word = Encoder::pad(&term.word, modulus)?;
        let addend = if term.negative {
            offset = (&offset + BigUint::one()) & &mask;
            complement(encoder, &word, meter)?
        } else {
            word
        };
        acc = Some(match acc {
            None => addend,
            Some(previous) => add_mod(encoder, &previous, &addend, meter)?,
        });
    }
    if !offset.is_zero() {
        let constant = Encoder::constant(modulus, &offset)?;
        acc = Some(match acc {
            None => constant,
            Some(previous) => add_mod(encoder, &previous, &constant, meter)?,
        });
    }
    Ok(acc.unwrap_or(Encoder::constant(modulus, &BigUint::zero())?))
}

/// Assert `sum (± term) = 0 (mod 2^modulus)`.
fn assert_signed_zero(
    encoder: &mut Encoder,
    terms: &[Term],
    modulus: usize,
    meter: &Meter,
) -> Result<()> {
    let residue = signed_sum(encoder, terms, modulus, meter)?;
    let zero = encoder.zero_test(&residue, meter)?;
    encoder.assert_equal(&zero, &Encoder::constant(1, &BigUint::one())?, meter)
}

/// The product `a*b` materialised as a `modulus`-bit signed word (exact
/// whenever `|a*b| < 2^(modulus-1)`).
fn product_word(
    encoder: &mut Encoder,
    a: &Word,
    b: &Word,
    modulus: usize,
    meter: &Meter,
) -> Result<Word> {
    let terms = signed_product(encoder, a, b, modulus, meter)?;
    signed_sum(encoder, &terms, modulus, meter)
}

/// Assert that a word is not zero (a Thue denominator).
fn assert_nonzero(encoder: &mut Encoder, word: &Word, meter: &Meter) -> Result<()> {
    let zero = encoder.zero_test(word, meter)?;
    encoder.assert_equal(&zero, &Encoder::constant(1, &BigUint::zero())?, meter)
}

/// The signed width holding every sum `sum (± P_i)` of signed products of the
/// given bit widths.
fn sum_width(product_bits: &[usize]) -> usize {
    let mut bound = BigUint::zero();
    for &bits in product_bits {
        bound += BigUint::one() << (bits - 1);
    }
    bound.bits() as usize + 1
}

/// Quotient width and modulus for an identity `sum (± P_i) = q*p` whose
/// products are signed words of the given bit widths: `|q| <= (sum
/// 2^(L_i-1)) / p` and the true sum, `q*p` included, has magnitude below
/// `2^(N-1)`.
fn identity_params(product_bits: &[usize], p: &BigUint) -> (usize, usize) {
    let mut bound = BigUint::zero();
    for &bits in product_bits {
        bound += BigUint::one() << (bits - 1);
    }
    let q_bits = (bound.clone() / p).bits() as usize + 2;
    let total = bound + (BigUint::one() << (q_bits - 1)) * p;
    // The modulus also holds the quotient's product with p at full width.
    let modulus = (total.bits() as usize + 1).max(q_bits + p.bits() as usize + 1);
    (q_bits, modulus)
}

/// Signed Thue reconstruction gadget (X3 exp 3). Terminals `a1, a2, b1, b2,
/// c2, c1` of `w = ceil(b/2) + 2` bits and `q` of `w + 2` bits, all two's
/// complement and in that order; the network accepts iff
/// `a1*b1*c2 - a2*b2*c1 = q*p` holds over the integers. The products are the
/// skeleton's nested schoolbook grids (w x w, then 2w x w) on the bit
/// patterns, with two's-complement sign corrections (copies of one operand
/// gated by the other's sign bit); the sum is formed modulo `2^N`, where N is
/// the least width with every possible integer sum below `2^(N-1)` in
/// magnitude (N = 3w), so the final zero test is the exact identity.
pub fn thue_signed_gadget(width: usize, p: &BigUint, meter: &mut Meter) -> Result<Network> {
    let w = width.div_ceil(2) + 2;
    let q_bits = w + 2;
    // |a1 b1 c2|, |a2 b2 c1| <= 2^(3(w-1)); |q p| < 2^(q_bits-1) p.
    let bound = (BigUint::one() << (3 * (w - 1))) * 2u32 + (BigUint::one() << (q_bits - 1)) * p;
    let modulus = bound.bits() as usize + 1;
    let mut encoder = Encoder::new();
    let mut operands = Vec::with_capacity(6);
    for _ in 0..6 {
        let word = encoder.input_word(w, meter)?;
        encoder.mark_interface(&word, meter)?;
        operands.push(word);
    }
    let q = encoder.input_word(q_bits, meter)?;
    encoder.mark_interface(&q, meter)?;
    let triple = |encoder: &mut Encoder, a: &Word, b: &Word, c: &Word| -> Result<Vec<Term>> {
        let first = product_word(encoder, a, b, 2 * w, meter)?;
        signed_product(encoder, &first, c, modulus, meter)
    };    let u1 = triple(&mut encoder, &operands[0], &operands[1], &operands[4])?; // a1 b1 c2
    let u2 = triple(&mut encoder, &operands[2], &operands[3], &operands[5])?; // a2 b2 c1
    let p_word = Encoder::constant(width + 1, p)?;
    let qp = signed_product(&mut encoder, &q, &p_word, modulus, meter)?;
    let mut terms = u1;
    terms.extend(negated(u2));
    terms.extend(negated(qp));
    assert_signed_zero(&mut encoder, &terms, modulus, meter)?;
    encoder.finish(meter)
}

/// Normalised-curve parameters of the Thue-relayed S3 step (X3 exp 3).
#[derive(Clone, Debug)]
pub struct ThueSpec {
    /// Field width `b` in bits.
    pub width: usize,
    /// Signed width of a Thue coordinate, `ceil(b/2) + 2`.
    pub w: usize,
    /// The modulus `p`.
    pub p: BigUint,
    /// The normalising scalar `t` (provenance only).
    pub t: BigUint,
    /// `a' = a t^4`, a small positive integer.
    pub a_prime: i64,
    /// Signed width of `a'`.
    pub a_bits: usize,
    /// `b' = b t^6 mod p` (provenance only).
    pub b_prime: BigUint,
    /// Thue pair of `b'`: `beta1 = b' beta2 (mod p)`, `beta2 != 0`.
    pub beta: (i64, i64),
}

/// How a chain's first abscissa `z_1` is carried.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ThueStart {
    /// `z_1 = x_1`, a small-x word: the pair `(x_1, 1)`.
    Small,
    /// A free Thue pair.
    Free,
}

/// Free words of a built Thue network, in allocation order.
#[derive(Clone, Debug)]
pub struct ThueLayout {
    /// Signed width of a Thue coordinate.
    pub w: usize,
    /// Bits of a small-x word.
    pub c_bits: usize,
    /// Free words in allocation order: `(label, bits)`.
    pub free: Vec<(String, usize)>,
    /// Per step, the quotient widths `(q_A, q_B, q_C, q_T1, q_T2, q_close)`.
    pub quotients: Vec<[usize; 6]>,
}

/// How a step endpoint is carried.
enum End<'a> {
    /// Two free words.
    Free,
    /// A small-x word: the pair `(x, 1)`.
    Small(&'a Word),
    /// The previous step's `z'`: `(u', v', v'^2)`.
    Shared(&'a Word, &'a Word, &'a Word),
    /// A constant pair.
    Fixed(i64, i64),
}

fn free_word(
    encoder: &mut Encoder,
    layout: &mut ThueLayout,
    label: &str,
    bits: usize,
    interface: bool,
    meter: &Meter,
) -> Result<Word> {
    let word = encoder.input_word(bits, meter)?;
    if interface {
        encoder.mark_interface(&word, meter)?;
    }
    layout.free.push((label.to_owned(), bits));
    Ok(word)
}

/// One Thue-relayed step `S3(z, x, z') = A z'^2 - 2 B z' + C` (delphi
/// a2-m51med steps 1-6) with `z = u/v`, `z' = u'/v'`:
///
/// * numerators `u - xv`, `u + xv`, `ux + a'v`, `ux - a'v` as integers;
/// * `A: (u - xv)^2 A2 = v^2 A1 + q p`;
/// * `B: N_B B2 = (v^2 beta2) B1 + q p`, `N_B = (u + xv)(ux + a'v) beta2 + 2 beta1 v^2`;
/// * `C: N_C C2 = (v^2 beta2) C1 + q p`, `N_C = (ux - a'v)^2 beta2 - 4 beta1 v (u + xv)`;
/// * `T_1 = A z'^2`: `A1 u'^2 T2 = A2 v'^2 T1 + q p`;
/// * `T_1' = B z'`: `B1 u' T2' = B2 v' T1' + q p`;
/// * closing: `T1 T2' C2 - 2 T1' T2 C2 + C1 T2 T2' = q p`,
///
/// every identity modulo `2^N` with the exactness width N. Returns
/// `(u', v', v'^2)` for the next step. The seven denominators `v, v', A2, B2,
/// C2, T2, T2'` are asserted nonzero, so the identities compose to
/// `S3(z, x, z') = 0` in `F_p` and nothing else.
#[allow(clippy::too_many_arguments)]
fn thue_step(
    encoder: &mut Encoder,
    spec: &ThueSpec,
    p_word: &Word,
    x: &Word,
    z: End<'_>,
    zp: End<'_>,
    layout: &mut ThueLayout,
    meter: &Meter,
) -> Result<(Word, Word, Word)> {
    let w = spec.w;
    let p = &spec.p;
    let c_bits = x.width();
    let quotient = |value: i64| -> Result<Word> {
        if value == 0 {
            return Err(invalid("Thue denominator is zero"));
        }
        signed_constant(w, value)
    };
    let mut carried = |encoder: &mut Encoder,
                       end: End<'_>,
                       label_u: &str,
                       label_v: &str|
     -> Result<(Word, Word, Word)> {
        match end {
            End::Free => {
                let u = free_word(encoder, layout, label_u, w, true, meter)?;
                let v = free_word(encoder, layout, label_v, w, true, meter)?;
                assert_nonzero(encoder, &v, meter)?;
                let vsq = product_word(encoder, &v, &v, 2 * w, meter)?;
                Ok((u, v, vsq))
            }
            End::Small(small) => Ok((Encoder::pad(small, w)?, signed_constant(w, 1)?, {
                let mut bits = vec![Bit::Constant(false); 2 * w];
                bits[0] = Bit::Constant(true);
                Word(bits)
            })),
            End::Shared(u, v, vsq) => Ok((u.clone(), v.clone(), vsq.clone())),
            End::Fixed(i, j) => {
                // The numerator may be zero (the pair `(0, v)` of a target
                // abscissa 0); only `v` is a denominator.
                let u = signed_constant(w, i)?;
                let v = quotient(j)?;
                let vsq = product_word(encoder, &v, &v, 2 * w, meter)?;
                Ok((u, v, vsq))
            }
        }
    };
    encoder.set_semantic_region("thue:denominators")?;
    let (u, v, vsq) = carried(encoder, z, "u", "v")?;
    let (up, vp, vpsq) = match zp {
        End::Small(_) => return Err(invalid("z' cannot be a small-x word")),
        other => carried(encoder, other, "u'", "v'")?,
    };
    let mut quotients = [0usize; 6];
    let addend = |word: &Word, negative: bool| Term {
        word: word.clone(),
        negative,
    };
    let p_product = |encoder: &mut Encoder, q: &Word, modulus: usize| -> Result<Vec<Term>> {
        Ok(negated(signed_product(
            encoder, q, p_word, modulus, meter,
        )?))
    };

    encoder.set_semantic_region("thue:numerators")?;
    // (1) Numerators, as (w + c + 1)-bit integers. The small-x word is
    // unsigned: one zero bit on top makes its sign bit the constant 0.
    let len = w + c_bits + 1;
    let x_unsigned = Encoder::pad(x, c_bits + 1)?;
    let xv = product_word(encoder, &x_unsigned, &v, c_bits + 1 + w, meter)?;
    let ux = product_word(encoder, &u, &x_unsigned, c_bits + 1 + w, meter)?;
    let a_word = signed_constant(spec.a_bits, spec.a_prime)?;
    let av = product_word(encoder, &v, &a_word, spec.a_bits + w, meter)?;
    let n_minus = signed_sum(
        encoder,
        &[addend(&sext(&u, len), false), addend(&sext(&xv, len), true)],
        len,
        meter,
    )?;
    let n_plus = signed_sum(
        encoder,
        &[addend(&sext(&u, len), false), addend(&sext(&xv, len), false)],
        len,
        meter,
    )?;
    let n_a = signed_sum(
        encoder,
        &[addend(&sext(&ux, len), false), addend(&sext(&av, len), false)],
        len,
        meter,
    )?;
    let n_m = signed_sum(
        encoder,
        &[addend(&sext(&ux, len), false), addend(&sext(&av, len), true)],
        len,
        meter,
    )?;
    let square_bits = 2 * len;

    encoder.set_semantic_region("thue:A")?;
    // (2) A = (z - x)^2:  (u - xv)^2 A2 = v^2 A1 + q p.
    let sq_minus = product_word(encoder, &n_minus, &n_minus, square_bits, meter)?;
    let a1 = free_word(encoder, layout, "A1", w, false, meter)?;
    let a2 = free_word(encoder, layout, "A2", w, false, meter)?;
    assert_nonzero(encoder, &a2, meter)?;
    let (q_bits, modulus) = identity_params(&[square_bits + w, 3 * w], p);
    let qa = free_word(encoder, layout, "qA", q_bits, false, meter)?;
    quotients[0] = q_bits;
    let mut terms = signed_product(encoder, &sq_minus, &a2, modulus, meter)?;
    terms.extend(negated(signed_product(
        encoder, &vsq, &a1, modulus, meter,
    )?));
    terms.extend(p_product(encoder, &qa, modulus)?);
    assert_signed_zero(encoder, &terms, modulus, meter)?;

    // Shared constant products: v^2 beta2.
    let beta2 = signed_constant(w, spec.beta.1)?;
    let vb = product_word(encoder, &vsq, &beta2, 3 * w, meter)?;

    encoder.set_semantic_region("thue:B")?;
    // (3) B:  N_B B2 = (v^2 beta2) B1 + q p.
    let pr = product_word(encoder, &n_plus, &n_a, square_bits, meter)?;
    let nb_bits = sum_width(&[square_bits + w, 3 * w + 1]);
    let two_beta1 = signed_constant(w + 1, 2 * spec.beta.0)?;
    let mut nb_terms = signed_product(encoder, &pr, &beta2, nb_bits, meter)?;
    nb_terms.extend(signed_product(encoder, &vsq, &two_beta1, nb_bits, meter)?);
    let nb = signed_sum(encoder, &nb_terms, nb_bits, meter)?;
    let b1 = free_word(encoder, layout, "B1", w, false, meter)?;
    let b2 = free_word(encoder, layout, "B2", w, false, meter)?;
    assert_nonzero(encoder, &b2, meter)?;
    let (q_bits, modulus) = identity_params(&[nb_bits + w, 4 * w], p);
    let qb = free_word(encoder, layout, "qB", q_bits, false, meter)?;
    quotients[1] = q_bits;
    let mut terms = signed_product(encoder, &nb, &b2, modulus, meter)?;
    terms.extend(negated(signed_product(encoder, &vb, &b1, modulus, meter)?));
    terms.extend(p_product(encoder, &qb, modulus)?);
    assert_signed_zero(encoder, &terms, modulus, meter)?;

    encoder.set_semantic_region("thue:C")?;
    // (4) C:  N_C C2 = (v^2 beta2) C1 + q p.
    let sq_m = product_word(encoder, &n_m, &n_m, square_bits, meter)?;
    let vnp_bits = 2 * w + len;
    let vnp = product_word(encoder, &v, &n_plus, vnp_bits, meter)?;
    let four_beta1 = signed_constant(w + 2, 4 * spec.beta.0)?;
    let nc_bits = sum_width(&[square_bits + w, w + 2 + vnp_bits]);
    let mut nc_terms = signed_product(encoder, &sq_m, &beta2, nc_bits, meter)?;
    nc_terms.extend(negated(signed_product(
        encoder, &vnp, &four_beta1, nc_bits, meter,
    )?));
    let nc = signed_sum(encoder, &nc_terms, nc_bits, meter)?;
    let c1 = free_word(encoder, layout, "C1", w, false, meter)?;
    let c2 = free_word(encoder, layout, "C2", w, false, meter)?;
    assert_nonzero(encoder, &c2, meter)?;
    let (q_bits, modulus) = identity_params(&[nc_bits + w, 4 * w], p);
    let qc = free_word(encoder, layout, "qC", q_bits, false, meter)?;
    quotients[2] = q_bits;
    let mut terms = signed_product(encoder, &nc, &c2, modulus, meter)?;
    terms.extend(negated(signed_product(encoder, &vb, &c1, modulus, meter)?));
    terms.extend(p_product(encoder, &qc, modulus)?);
    assert_signed_zero(encoder, &terms, modulus, meter)?;

    encoder.set_semantic_region("thue:T1")?;
    // (5) T1 = A z'^2:  A1 u'^2 T2 = A2 v'^2 T1 + q p.
    let up2 = product_word(encoder, &up, &up, 2 * w, meter)?;
    let up2a1 = product_word(encoder, &up2, &a1, 3 * w, meter)?;
    let vp2a2 = product_word(encoder, &vpsq, &a2, 3 * w, meter)?;
    let t1 = free_word(encoder, layout, "T1", w, false, meter)?;
    let t2 = free_word(encoder, layout, "T2", w, false, meter)?;
    assert_nonzero(encoder, &t2, meter)?;
    let (q_bits, modulus) = identity_params(&[4 * w, 4 * w], p);
    let qt1 = free_word(encoder, layout, "qT1", q_bits, false, meter)?;
    quotients[3] = q_bits;
    let mut terms = signed_product(encoder, &up2a1, &t2, modulus, meter)?;
    terms.extend(negated(signed_product(
        encoder, &vp2a2, &t1, modulus, meter,
    )?));
    terms.extend(p_product(encoder, &qt1, modulus)?);
    assert_signed_zero(encoder, &terms, modulus, meter)?;

    encoder.set_semantic_region("thue:T1p")?;
    // (5) T1' = B z':  B1 u' T2' = B2 v' T1' + q p.
    let b1u = product_word(encoder, &b1, &up, 2 * w, meter)?;
    let b2v = product_word(encoder, &b2, &vp, 2 * w, meter)?;
    let t1p = free_word(encoder, layout, "T1p", w, false, meter)?;
    let t2p = free_word(encoder, layout, "T2p", w, false, meter)?;
    assert_nonzero(encoder, &t2p, meter)?;
    let (q_bits, modulus) = identity_params(&[3 * w, 3 * w], p);
    let qt2 = free_word(encoder, layout, "qT2", q_bits, false, meter)?;
    quotients[4] = q_bits;
    let mut terms = signed_product(encoder, &b1u, &t2p, modulus, meter)?;
    terms.extend(negated(signed_product(
        encoder, &b2v, &t1p, modulus, meter,
    )?));
    terms.extend(p_product(encoder, &qt2, modulus)?);
    assert_signed_zero(encoder, &terms, modulus, meter)?;

    encoder.set_semantic_region("thue:close")?;
    // (6) Closing:  T1 T2' C2 - 2 T1' T2 C2 + C1 T2 T2' = q p.
    let tt1 = product_word(encoder, &t1, &t2p, 2 * w, meter)?;
    let tt2 = product_word(encoder, &t1p, &t2, 2 * w, meter)?;
    let tt3 = product_word(encoder, &c1, &t2, 2 * w, meter)?;
    let (q_bits, modulus) = identity_params(&[3 * w + 1, 3 * w, 3 * w], p);
    let q_close = free_word(encoder, layout, "qClose", q_bits, false, meter)?;
    quotients[5] = q_bits;
    let mut terms = signed_product(encoder, &tt1, &c2, modulus, meter)?;
    for term in signed_product(encoder, &tt2, &c2, modulus, meter)? {
        terms.push(Term {
            word: shifted(&term.word, 1, modulus),
            negative: !term.negative,
        });
    }
    terms.extend(signed_product(encoder, &tt3, &t2p, modulus, meter)?);
    terms.extend(p_product(encoder, &q_close, modulus)?);
    assert_signed_zero(encoder, &terms, modulus, meter)?;
    layout.quotients.push(quotients);
    Ok((up, vp, vpsq))
}

/// Build the Thue-relayed S3 chain (X3 exp 3): `slots - 1` steps
/// `S3(z_j, x_{j+1}, z_{j+1})`, each by [`thue_step`], linked through the
/// intermediate Thue pairs. `z_1` is `x_1` or a free pair (`start`; a free
/// `z_1` leaves `x_1` unallocated); the last `z'` is the constant `target`
/// pair, or free when `free_target` (the single-step relation). Free words, in
/// order: `x_1..x_slots` (`c_bits` each), then per step its `z` (if free),
/// `z'` (if free) and the witness words `A1, A2, qA, B1, B2, qB, C1, C2, qC,
/// T1, T2, qT1, T1p, T2p, qT2, qClose`. Returns the network and the layout.
pub fn thue_chain(
    spec: &ThueSpec,
    slots: usize,
    c_bits: usize,
    start: ThueStart,
    target: (i64, i64),
    free_target: bool,
    meter: &mut Meter,
) -> Result<(Network, ThueLayout)> {
    let w = spec.w;
    if slots < 2 || c_bits == 0 {
        return Err(invalid("Thue chain shape"));
    }
    let limit = 1i64 << (w - 1);
    if spec.a_prime <= 0 || spec.a_prime >= 1i64 << (spec.a_bits - 1) {
        return Err(invalid("a' must be a small positive integer"));
    }
    for value in [spec.beta.0, spec.beta.1, target.0, target.1] {
        if value <= -limit || value >= limit {
            return Err(invalid("Thue coordinate does not fit"));
        }
    }
    if spec.beta.1 == 0 || (!free_target && target.1 == 0) {
        return Err(invalid("Thue denominator is zero"));
    }
    let residue = |value: i64| -> BigUint {
        let r = BigUint::from(value.unsigned_abs()) % &spec.p;
        if value >= 0 || r.is_zero() {
            r
        } else {
            &spec.p - r
        }
    };
    if residue(spec.beta.0) != (spec.b_prime.clone() * residue(spec.beta.1)) % &spec.p {
        return Err(invalid("beta is not a Thue pair of b'"));
    }
    let mut encoder = Encoder::new();
    let mut layout = ThueLayout {
        w,
        c_bits,
        free: Vec::new(),
        quotients: Vec::new(),
    };
    let mut xs = Vec::with_capacity(slots);
    // A free `z_1` leaves `x_1` unused: it is not allocated.
    let first_x = usize::from(start == ThueStart::Free);
    for index in first_x..slots {
        xs.push(free_word(
            &mut encoder,
            &mut layout,
            &format!("x{}", index + 1),
            c_bits,
            true,
            meter,
        )?);
    }
    let p_word = Encoder::constant(spec.width + 1, &spec.p)?;
    let mut carry: Option<(Word, Word, Word)> = None;
    for step in 0..slots - 1 {
        let z: End<'_> = match (&start, &carry) {
            (ThueStart::Small, _) if step == 0 => End::Small(&xs[0]),
            (_, Some((u, v, vsq))) => End::Shared(u, v, vsq),
            _ => End::Free,
        };
        let zp: End<'_> = if step + 2 == slots && !free_target {
            End::Fixed(target.0, target.1)
        } else {
            End::Free
        };
        carry = Some(thue_step(
            &mut encoder,
            spec,
            &p_word,
            &xs[step + 1 - first_x],
            z,
            zp,
            &mut layout,
            meter,
        )?);
    }
    Ok((encoder.finish(meter)?, layout))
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
        Relation::ThueSigned => thue_signed_gadget(width, curve.modulus(), meter),
        Relation::ThueS3Step | Relation::ThueChain3 | Relation::ThueChain4 => Err(invalid(
            "Thue-relayed steps are built by `thue_chain` with a normalised curve",
        )),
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

    /// A fixed `z'` of abscissa 0 is the pair `(0, v)`: its numerator is not
    /// a denominator and may be zero (the builder used to reject it).
    #[test]
    fn thue_chain_accepts_a_zero_target_numerator() {
        let mut check = meter();
        let spec = ThueSpec {
            width: 8,
            w: 6,
            p: BigUint::from(191u32),
            t: BigUint::one(),
            a_prime: 11,
            a_bits: 5,
            b_prime: BigUint::from(139u32),
            beta: (1, 11),
        };
        let built = thue_chain(&spec, 3, 3, ThueStart::Small, (0, 1), false, &mut check);
        assert!(
            built.is_ok(),
            "a zero target numerator must build: {}",
            built
                .as_ref()
                .err()
                .map(ToString::to_string)
                .unwrap_or_default()
        );
        let (network, layout) = built.unwrap();
        assert_eq!(layout.free[0], ("x1".to_owned(), 3));
        assert!(network.edge_count() > 0);
        // A zero denominator is still refused.
        assert!(thue_chain(&spec, 3, 3, ThueStart::Small, (1, 0), false, &mut check).is_err());
    }

    /// A negated all-constant addend is a two's-complement negation. The
    /// bare complement `mask - value` is `-value - 1`: with it every identity
    /// holding a negated constant addend was off by -1 and rejected all its
    /// honest witnesses (the first step of a `Small`-start Thue chain, whose
    /// `v^2 * 2 beta1` folds to constants).
    #[test]
    fn signed_sum_negates_constant_terms_in_two_s_complement() {
        use crate::encoding::Encoder;
        let mut check = meter();
        let meter = meter();
        let modulus = 27usize;
        let mut encoder = Encoder::new();
        let signal = encoder.input_word(modulus, &meter).unwrap();
        let constant = |value: u32| Encoder::constant(modulus, &BigUint::from(value)).unwrap();
        // 594 + 118 - 128 = 584 (the complement bug gave 583).
        let terms = vec![
            Term {
                word: signal,
                negative: false,
            },
            Term {
                word: constant(118),
                negative: false,
            },
            Term {
                word: constant(128),
                negative: true,
            },
        ];
        let sum = signed_sum(&mut encoder, &terms, modulus, &meter).unwrap();
        let expected = encoder.input_word(modulus, &meter).unwrap();
        encoder.assert_equal(&sum, &expected, &meter).unwrap();
        let network = encoder.finish(&meter).unwrap();
        let feed = |value: u32| {
            let mut bits = bits_of(&BigUint::from(594u32), modulus);
            bits.extend(bits_of(&BigUint::from(value), modulus));
            bits
        };
        assert!(accepts(&network, &feed(584), &mut check).unwrap());
        assert!(!accepts(&network, &feed(583), &mut check).unwrap());
    }

    /// The first step of a `Small`-start Thue chain carries `z = (x_1, 1)`:
    /// `v = 1` and `v^2 = 1` are constants, so `N_B = (u + xv)(ux + a'v) beta2
    /// + v^2 * 2 beta1` folds its last product to constant addends. This
    /// rebuilds that prefix of [`thue_step`] with the `B` identity, asserting
    /// every intermediate against its fed value (`p = 223`, `a' = 2`,
    /// `beta = (-5, 9)`, `x_1 = x_2 = 3`: `N_B = 584`, `B = (-13, 4)`,
    /// `q_B = 11`, and `584 * 4 - 9 * (-13) = 11 * 223`).
    #[test]
    fn small_start_first_step_computes_the_b_identity() {
        use crate::encoding::Encoder;
        use crate::network::Bit;
        let mut check = meter();
        let meter = meter();
        let (w, c_bits, a_bits) = (6usize, 3usize, 4usize);
        let (a_prime, beta) = (2i64, (-5i64, 9i64));
        let p = BigUint::from(223u32);
        let len = w + c_bits + 1;
        let nb_bits = sum_width(&[2 * len + w, 3 * w + 1]);
        let (q_bits, modulus) = identity_params(&[nb_bits + w, 4 * w], &p);
        let mut encoder = Encoder::new();
        let x1 = encoder.input_word(c_bits, &meter).unwrap();
        let x = encoder.input_word(c_bits, &meter).unwrap();
        let b1 = encoder.input_word(w, &meter).unwrap();
        let b2 = encoder.input_word(w, &meter).unwrap();
        let qb = encoder.input_word(q_bits, &meter).unwrap();
        let mut probed = Vec::new();
        // `word == value`, through a free word; records the value to feed.
        macro_rules! probe {
            ($word:expr, $value:expr) => {{
                let word: &Word = &$word;
                let free = encoder.input_word(word.width(), &meter).unwrap();
                encoder.assert_equal(word, &free, &meter).unwrap();
                probed.push(($value as i128, word.width()));
            }};
        }
        // The carried `z` of `End::Small`.
        let u = Encoder::pad(&x1, w).unwrap();
        let v = signed_constant(w, 1).unwrap();
        let vsq = {
            let mut bits = vec![Bit::Constant(false); 2 * w];
            bits[0] = Bit::Constant(true);
            Word(bits)
        };
        // (1) Numerators.
        let x_unsigned = Encoder::pad(&x, c_bits + 1).unwrap();
        let xv = product_word(&mut encoder, &x_unsigned, &v, len, &meter).unwrap();
        probe!(xv, 3);
        let ux = product_word(&mut encoder, &u, &x_unsigned, len, &meter).unwrap();
        probe!(ux, 9);
        let a_word = signed_constant(a_bits, a_prime).unwrap();
        let av = product_word(&mut encoder, &v, &a_word, a_bits + w, &meter).unwrap();
        probe!(av, 2);
        let addend = |word: &Word, negative: bool| Term {
            word: word.clone(),
            negative,
        };
        let n_plus = signed_sum(
            &mut encoder,
            &[
                addend(&sext(&u, len), false),
                addend(&sext(&xv, len), false),
            ],
            len,
            &meter,
        )
        .unwrap();
        probe!(n_plus, 6);
        let n_a = signed_sum(
            &mut encoder,
            &[
                addend(&sext(&ux, len), false),
                addend(&sext(&av, len), false),
            ],
            len,
            &meter,
        )
        .unwrap();
        probe!(n_a, 11);
        // (3) `B: N_B B2 = (v^2 beta2) B1 + q p`.
        let square_bits = 2 * len;
        let pr = product_word(&mut encoder, &n_plus, &n_a, square_bits, &meter).unwrap();
        probe!(pr, 66);
        let beta2 = signed_constant(w, beta.1).unwrap();
        let vb = product_word(&mut encoder, &vsq, &beta2, 3 * w, &meter).unwrap();
        probe!(vb, 9);
        let two_beta1 = signed_constant(w + 1, 2 * beta.0).unwrap();
        let mut nb_terms = signed_product(&mut encoder, &pr, &beta2, nb_bits, &meter).unwrap();
        nb_terms.extend(signed_product(&mut encoder, &vsq, &two_beta1, nb_bits, &meter).unwrap());
        let nb = signed_sum(&mut encoder, &nb_terms, nb_bits, &meter).unwrap();
        probe!(nb, 584);
        let p_word = Encoder::constant(w + 3, &p).unwrap();
        let mut terms = signed_product(&mut encoder, &nb, &b2, modulus, &meter).unwrap();
        terms.extend(negated(
            signed_product(&mut encoder, &vb, &b1, modulus, &meter).unwrap(),
        ));
        terms.extend(negated(
            signed_product(&mut encoder, &qb, &p_word, modulus, &meter).unwrap(),
        ));
        let residue = signed_sum(&mut encoder, &terms, modulus, &meter).unwrap();
        probe!(residue, 0);
        let network = encoder.finish(&meter).unwrap();
        let signed = |value: i128, width: usize| {
            bits_of(
                &BigUint::from(value.rem_euclid(1i128 << width) as u128),
                width,
            )
        };
        // Free words in allocation order: x_1, x_2, B_1, B_2, q_B, probes.
        let feed = |quotient: i128, residue: i128| {
            let mut bits = bits_of(&BigUint::from(3u32), c_bits);
            bits.extend(bits_of(&BigUint::from(3u32), c_bits));
            bits.extend(signed(-13, w));
            bits.extend(signed(4, w));
            bits.extend(signed(quotient, q_bits));
            for (index, &(value, width)) in probed.iter().enumerate() {
                let value = if index + 1 == probed.len() {
                    residue
                } else {
                    value
                };
                bits.extend(signed(value, width));
            }
            assert_eq!(bits.len(), network.model.as_ref().unwrap().free.len());
            bits
        };
        // The honest identity holds.
        assert!(accepts(&network, &feed(11, 0), &mut check).unwrap());
        // A wrong quotient or residue rejects; so does an `N_B` of 583, the
        // value the complement bug computed (it is asserted against 584).
        assert!(!accepts(&network, &feed(12, 0), &mut check).unwrap());
        assert!(!accepts(&network, &feed(11, 1), &mut check).unwrap());
    }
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
    fn signed_products_and_identities_are_exact() {
        let mut meter = meter();
        let mut state = 0x1234_5678_9abc_def0u64;
        let mut next = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            state >> 11
        };
        for (n, m) in [(6usize, 6usize), (10, 10), (12, 6), (20, 6), (6, 5), (9, 4)] {
            // Network: free a (n bits), b (m bits), y (n + m bits); accepts iff y = a*b.
            let mut encoder = Encoder::new();
            let a = encoder.input_word(n, &meter).unwrap();
            let b = encoder.input_word(m, &meter).unwrap();
            let y = encoder.input_word(n + m, &meter).unwrap();
            let product = product_word(&mut encoder, &a, &b, n + m, &meter).unwrap();
            encoder.assert_equal(&product, &y, &meter).unwrap();
            let network = encoder.finish(&meter).unwrap();
            let signed = |pattern: u64, width: usize| -> i128 {
                let p = pattern & ((1u64 << width) - 1);
                if p >> (width - 1) & 1 == 1 {
                    p as i128 - (1i128 << width)
                } else {
                    p as i128
                }
            };
            for _ in 0..200 {
                let (pa, pb) = (next(), next());
                let (va, vb) = (signed(pa, n), signed(pb, m));
                let feed = |y: i128| {
                    let mut bits = bits_of(&BigUint::from(pa), n);
                    bits.extend(bits_of(&BigUint::from(pb), m));
                    bits.extend(signed_bits_of(y, n + m));
                    bits
                };
                assert!(accepts(&network, &feed(va * vb), &mut meter).unwrap(), "{n}x{m}: {va}*{vb}");
                assert!(!accepts(&network, &feed(va * vb + 1), &mut meter).unwrap());            }
        }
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
                assert_eq!(accepts(&network, &bits, &mut meter).unwrap(), expected, "q={q} x={x} y={y} z={z}");            }
        }
    }

    #[test]
    fn signed_identity_matches_exact_arithmetic() {
        // The A-gadget shape: a*b - c*d - q*p = 0 with (20, 6), (12, 6) and
        // (20, 9) bit operands mod 2^29, p = 223.
        let mut meter = meter();
        let p = BigUint::from(223u32);
        let (q_bits, modulus) = identity_params(&[26, 18], &p);
        assert_eq!((q_bits, modulus), (20, 29));
        let mut encoder = Encoder::new();
        let a = encoder.input_word(20, &meter).unwrap();
        let b = encoder.input_word(6, &meter).unwrap();
        let c = encoder.input_word(12, &meter).unwrap();
        let d = encoder.input_word(6, &meter).unwrap();
        let q = encoder.input_word(20, &meter).unwrap();
        let p_word = Encoder::constant(9, &p).unwrap();
        let mut terms = signed_product(&mut encoder, &a, &b, modulus, &meter).unwrap();
        terms.extend(negated(signed_product(&mut encoder, &c, &d, modulus, &meter).unwrap()));
        terms.extend(negated(signed_product(&mut encoder, &q, &p_word, modulus, &meter).unwrap()));
        assert_signed_zero(&mut encoder, &terms, modulus, &meter).unwrap();
        let network = encoder.finish(&meter).unwrap();
        let mut state = 0xdead_beefu64;
        let mut next = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            state >> 7
        };
        let signed = |mut pattern: u64, width: usize| -> i128 {
            pattern &= (1u64 << width) - 1;
            if pattern >> (width - 1) & 1 == 1 {
                pattern as i128 - (1i128 << width)
            } else {
                pattern as i128
            }
        };
        for _ in 0..300 {
            let (pa, pb, pc, pd) = (next(), next(), next(), next());
            let (va, vb, vc, vd) = (signed(pa, 20), signed(pb, 6), signed(pc, 12), signed(pd, 6));
            let exact = va * vb - vc * vd;
            let feed = |q: i128| {
                let mut bits = bits_of(&BigUint::from(pa), 20);
                bits.extend(bits_of(&BigUint::from(pb), 6));
                bits.extend(bits_of(&BigUint::from(pc), 12));
                bits.extend(bits_of(&BigUint::from(pd), 6));
                bits.extend(signed_bits_of(q, 20));
                bits
            };
            if exact % 223 == 0 {
                let quotient = exact / 223;
                if quotient.abs() < 1 << 19 {
                    assert!(
                        accepts(&network, &feed(quotient), &mut meter).unwrap(),
                        "{va}*{vb} - {vc}*{vd} = {exact} = {quotient}*223"
                    );
                    assert!(!accepts(&network, &feed(quotient + 1), &mut meter).unwrap());
                }
            } else {
                assert!(!accepts(&network, &feed(0), &mut meter).unwrap(), "{exact}");
            }
        }
        // Honest shape from the b = 8 driver sample: 484*11 - 4*(-7) = 24*223.
        let mut bits = bits_of(&BigUint::from(484u32), 20);
        bits.extend(bits_of(&BigUint::from(11u32), 6));
        bits.extend(bits_of(&BigUint::from(4u32), 12));
        bits.extend(bits_of(&BigUint::from(57u32), 6));
        bits.extend(bits_of(&BigUint::from(24u32), 20));
        assert!(accepts(&network, &bits, &mut meter).unwrap());
    }

    fn signed_bits_of(value: i128, width: usize) -> Vec<bool> {
        let pattern = value.rem_euclid(1i128 << width);
        (0..width).map(|i| pattern >> i & 1 == 1).collect()    }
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
        // Below 8 bits the descending medium list runs out of primes; the
        // two-prime list does NOT (31 * 29 = 899 > 225 at width 4) — the
        // earlier assertion that Two errors at width 4 was wrong.
        assert!(crt_moduli(CrtKind::Medium, 4).is_err());
        {
            let moduli = crt_moduli(CrtKind::Two, 4).unwrap();
            let product: u128 = moduli.iter().map(|q| q.to_u128().unwrap()).product();
            assert!(product > 225u128, "two-prime cascade covers width 4");
        }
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
        }    }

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
