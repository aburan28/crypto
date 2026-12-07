//! Key-independent preflight for the public K-163 degree-45,641 isogeny lane.
//!
//! The retained transcript fixes an element of
//! `GF(2^163)[u]/(u^20+u^17+u^16+u^12+u^9+u^6+u^5+u^4+u^3+u^2+1)`.
//! CryptoLean proves both moduli irreducible and fixes the same twenty
//! low-to-high coefficients.  This module deliberately starts one step later:
//! it interprets those public coefficients, uses Lopez--Dahab x-only
//! arithmetic on `y^2+xy=x^3+x^2+1`, and checks whether the retained
//! abscissa actually selects a degree-45,641 kernel line.
//!
//! No private target, checkpoint credential, or discrete logarithm enters this
//! preflight.  Passing it would establish a public kernel input, not an ECDLP
//! advantage.  A complete admitted run still needs the forward and dual maps,
//! both compositions, subgroup transport, and the full cost ledger.

use num_bigint::BigUint;

use crate::binary_ecc::{F2mElement, IrreduciblePoly};

pub const GAP_DEGREE: u64 = 45_641;
pub const TAU_EIGENVALUES: [u64; 2] = [19_683, 25_959];
/// Both roots of `T^2-T+2 mod 45641`, raised to the base-field degree 163.
/// Thus the big Frobenius `pi=tau^163` acts as this scalar on all of E[45641].
pub const Q_FROBENIUS_SCALAR: u64 = 7_196;

const TOWER_DEGREE: usize = 20;
const P20_LOW_TERMS: [usize; 10] = [0, 2, 3, 4, 5, 6, 9, 12, 16, 17];

/// Exact low-to-high coefficients frozen by the retained GP transcript and
/// `CryptoLean.Curve.K163RetainedWitness.witnessCoefficientNats`.
const RETAINED_X_DECIMAL: [&str; TOWER_DEGREE] = [
    "8416914329311737206877341783647981268260531216998",
    "10387836817098093773703417770172075822643813861483",
    "11141751882429427672694856431327970270832357091156",
    "8580726175355152578781285989030698227137619552212",
    "10166214974330763067438780031962548728573764715051",
    "3445126340816646533179104493833292689181909409927",
    "3010815635619347532580045553766513295665545658348",
    "8249342885619861820175312382546199363447643451311",
    "4563313416945655303543230130341618123253862730075",
    "9647461779805602444999938575222316455808143316622",
    "1216081951483248905271941039956883284365440135780",
    "3007569193289768688471509781097639851036002275758",
    "6606036553356497149109090861104326406394417533069",
    "7807657772775863131863758555036966454234684883664",
    "3875172395631038601668517690519297787085992693597",
    "8296325341989476682811920611923134299020274064843",
    "1294569333446305620282170578782555557388868160564",
    "1776719410388431020004287143865544296632087815454",
    "7463206397965831487018630427914793380857945424932",
    "10132638735371964362345638452223886397397956765823",
];

fn k163_modulus() -> IrreduciblePoly {
    // x^163 + x^7 + x^6 + x^3 + 1 (SEC 2 / NIST sect163k1).
    IrreduciblePoly {
        degree: 163,
        low_terms: vec![0, 3, 6, 7],
    }
}

/// One element of the fixed relative-degree-20 tower over GF(2^163).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct K163TowerElement {
    coeffs: Vec<F2mElement>,
}

impl K163TowerElement {
    pub fn zero() -> Self {
        Self {
            coeffs: vec![F2mElement::zero(163); TOWER_DEGREE],
        }
    }

    pub fn one() -> Self {
        Self::from_base(F2mElement::one(163))
    }

    pub fn from_base(value: F2mElement) -> Self {
        assert_eq!(value.m_value(), 163, "K-163 base-field width");
        let mut out = Self::zero();
        out.coeffs[0] = value;
        out
    }

    pub fn from_coefficients(coeffs: Vec<F2mElement>) -> Result<Self, String> {
        if coeffs.len() != TOWER_DEGREE {
            return Err(format!(
                "expected {TOWER_DEGREE} tower coefficients, got {}",
                coeffs.len()
            ));
        }
        if coeffs
            .iter()
            .any(|coefficient| coefficient.m_value() != 163)
        {
            return Err("every tower coefficient must lie in GF(2^163)".into());
        }
        Ok(Self { coeffs })
    }

    pub fn coefficients(&self) -> &[F2mElement] {
        &self.coeffs
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.iter().all(F2mElement::is_zero)
    }

    pub fn is_base_field(&self) -> bool {
        self.coeffs[1..].iter().all(F2mElement::is_zero)
    }

    pub fn base_coefficient(&self) -> Option<&F2mElement> {
        self.is_base_field().then_some(&self.coeffs[0])
    }

    pub fn add(&self, other: &Self) -> Self {
        let coeffs = self
            .coeffs
            .iter()
            .zip(&other.coeffs)
            .map(|(left, right)| left.add(right))
            .collect();
        Self { coeffs }
    }

    fn reduce(mut coeffs: Vec<F2mElement>) -> Self {
        let zero = F2mElement::zero(163);
        coeffs.resize(2 * TOWER_DEGREE - 1, zero);
        for degree in (TOWER_DEGREE..coeffs.len()).rev() {
            if coeffs[degree].is_zero() {
                continue;
            }
            let carry = std::mem::replace(&mut coeffs[degree], F2mElement::zero(163));
            let shift = degree - TOWER_DEGREE;
            for &term in &P20_LOW_TERMS {
                coeffs[shift + term].add_assign(&carry);
            }
        }
        coeffs.truncate(TOWER_DEGREE);
        Self { coeffs }
    }

    pub fn mul(&self, other: &Self) -> Self {
        let modulus = k163_modulus();
        let mut product = vec![F2mElement::zero(163); 2 * TOWER_DEGREE - 1];
        for (i, left) in self.coeffs.iter().enumerate() {
            if left.is_zero() {
                continue;
            }
            for (j, right) in other.coeffs.iter().enumerate() {
                if !right.is_zero() {
                    product[i + j].add_assign(&left.mul(right, &modulus));
                }
            }
        }
        Self::reduce(product)
    }

    pub fn square(&self) -> Self {
        let modulus = k163_modulus();
        let mut square = vec![F2mElement::zero(163); 2 * TOWER_DEGREE - 1];
        for (i, coefficient) in self.coeffs.iter().enumerate() {
            square[2 * i] = coefficient.square(&modulus);
        }
        Self::reduce(square)
    }

    pub fn square_k_times(&self, repetitions: usize) -> Self {
        let mut out = self.clone();
        for _ in 0..repetitions {
            out = out.square();
        }
        out
    }

    /// Itoh--Tsujii inversion in the 3260-dimensional binary field.
    pub fn inverse(&self) -> Option<Self> {
        if self.is_zero() {
            return None;
        }
        if let Some(base) = self.base_coefficient() {
            return Some(Self::from_base(base.flt_inverse(&k163_modulus())?));
        }
        const ABSOLUTE_DEGREE: u32 = 163 * 20;
        let n = ABSOLUTE_DEGREE - 1;
        let top_bit = 31 - n.leading_zeros();
        let mut beta = self.clone();
        let mut beta_len = 1usize;
        for bit_pos in (0..top_bit).rev() {
            let shifted = beta.square_k_times(beta_len);
            beta = beta.mul(&shifted);
            beta_len *= 2;
            if (n >> bit_pos) & 1 == 1 {
                beta = beta.square().mul(self);
                beta_len += 1;
            }
        }
        Some(beta.square())
    }

    /// The `2^163` Frobenius of the relative extension.
    pub fn q_frobenius(&self) -> Self {
        self.square_k_times(163)
    }
}

#[derive(Clone, Debug)]
struct Xz {
    x: K163TowerElement,
    z: K163TowerElement,
}

fn x_double_on_curve(point: &Xz, a6: &K163TowerElement) -> Xz {
    // Lopez--Dahab xDBL:
    // (X:Z) -> (X^4+a6*Z^4 : X^2 Z^2).
    let x2 = point.x.square();
    let z2 = point.z.square();
    Xz {
        x: x2.square().add(&a6.mul(&z2.square())),
        z: x2.mul(&z2),
    }
}

fn x_add_with_affine_difference(left: &Xz, right: &Xz, difference_x: &K163TowerElement) -> Xz {
    let a = left.x.mul(&right.z);
    let b = right.x.mul(&left.z);
    let z = a.add(&b).square();
    Xz {
        x: difference_x.mul(&z).add(&a.mul(&b)),
        z,
    }
}

fn x_add_with_projective_difference(left: &Xz, right: &Xz, difference: &Xz) -> Xz {
    // Homogenisation of
    // x(P+Q) = x(P-Q) + x(P)x(Q)/(x(P)+x(Q))^2.
    let a = left.x.mul(&right.z);
    let b = right.x.mul(&left.z);
    let denominator = a.add(&b).square();
    Xz {
        x: difference
            .x
            .mul(&denominator)
            .add(&difference.z.mul(&a.mul(&b))),
        z: difference.z.mul(&denominator),
    }
}

/// `x([scalar]P)` from `x(P)`. `None` is the identity.
pub fn ladder_x(x: &K163TowerElement, scalar: u64) -> Option<K163TowerElement> {
    ladder_x_on_curve(x, &K163TowerElement::one(), scalar)
}

fn ladder_x_on_curve(
    x: &K163TowerElement,
    a6: &K163TowerElement,
    scalar: u64,
) -> Option<K163TowerElement> {
    if scalar == 0 || x.is_zero() && scalar.is_multiple_of(2) {
        return None;
    }
    let mut r0 = Xz {
        x: x.clone(),
        z: K163TowerElement::one(),
    };
    let mut r1 = x_double_on_curve(&r0, a6);
    let bits = u64::BITS - scalar.leading_zeros();
    for bit in (0..bits - 1).rev() {
        if (scalar >> bit) & 1 == 1 {
            r0 = x_add_with_affine_difference(&r0, &r1, x);
            r1 = x_double_on_curve(&r1, a6);
        } else {
            r1 = x_add_with_affine_difference(&r0, &r1, x);
            r0 = x_double_on_curve(&r0, a6);
        }
    }
    if r0.z.is_zero() {
        return None;
    }
    Some(r0.x.mul(&r0.z.inverse()?))
}

pub fn retained_x() -> K163TowerElement {
    let coeffs = RETAINED_X_DECIMAL
        .iter()
        .map(|decimal| {
            let value = BigUint::parse_bytes(decimal.as_bytes(), 10)
                .expect("checked retained decimal coefficient");
            assert!(value.bits() <= 163, "retained coefficient fits GF(2^163)");
            F2mElement::from_biguint(&value, 163)
        })
        .collect();
    K163TowerElement::from_coefficients(coeffs).expect("fixed retained coefficient count")
}

/// Public, deterministic facts needed before the retained x-coordinate may be
/// admitted as a kernel generator.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RetainedWitnessPreflight {
    pub nonzero: bool,
    pub exact_order_45641: bool,
    /// `x(pi(P)) = x([7196]P)` for `pi=tau^163`. Equality of x-coordinates
    /// admits either sign, which is exactly the rational-kernel-line statement.
    pub q_frobenius_scalar_matches: bool,
    pub q_frobenius_period_divides_20: bool,
    pub q_frobenius_period_is_exactly_20: bool,
}

impl RetainedWitnessPreflight {
    pub fn passes(&self) -> bool {
        self.nonzero
            && self.exact_order_45641
            && self.q_frobenius_scalar_matches
            && self.q_frobenius_period_divides_20
            && self.q_frobenius_period_is_exactly_20
    }
}

pub fn retained_witness_preflight() -> RetainedWitnessPreflight {
    let x = retained_x();
    let qx = x.q_frobenius();
    let mut q_power = x.clone();
    let mut exact_period = None;
    for period in 1..=20 {
        q_power = q_power.q_frobenius();
        if q_power == x {
            exact_period = Some(period);
            break;
        }
    }
    RetainedWitnessPreflight {
        nonzero: !x.is_zero(),
        exact_order_45641: ladder_x(&x, GAP_DEGREE).is_none(),
        q_frobenius_scalar_matches: ladder_x(&x, Q_FROBENIUS_SCALAR).as_ref() == Some(&qx),
        q_frobenius_period_divides_20: qx.square_k_times(163 * 19) == x,
        q_frobenius_period_is_exactly_20: exact_period == Some(20),
    }
}

/// Constructive forward-endpoint facts obtained from every nonzero kernel
/// abscissa. The endpoint is still not a complete map certificate: signed
/// point images, the dual kernel and both compositions remain separate gates.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ForwardEndpointPreflight {
    pub kernel_abscissae: usize,
    pub kernel_sum_hex: String,
    pub endpoint_a6_hex: String,
    pub kernel_sum_is_base_field: bool,
    pub endpoint_is_base_field: bool,
}

fn kernel_abscissae(
    x: &K163TowerElement,
    a6: &K163TowerElement,
) -> Result<Vec<K163TowerElement>, String> {
    let kernel_size = ((GAP_DEGREE - 1) / 2) as usize;
    let generator = Xz {
        x: x.clone(),
        z: K163TowerElement::one(),
    };
    let mut projective = Vec::with_capacity(kernel_size);
    projective.push(generator.clone());
    projective.push(x_double_on_curve(&generator, a6));
    while projective.len() < kernel_size {
        let n = projective.len();
        let next =
            x_add_with_projective_difference(&projective[n - 1], &generator, &projective[n - 2]);
        if next.z.is_zero() {
            return Err(format!(
                "unexpected identity at kernel multiple {}",
                projective.len() + 1
            ));
        }
        projective.push(next);
    }

    let mut prefixes = Vec::with_capacity(kernel_size);
    let mut product = K163TowerElement::one();
    for point in &projective {
        prefixes.push(product.clone());
        product = product.mul(&point.z);
    }
    let mut inverse_suffix = product
        .inverse()
        .ok_or("kernel denominator product is zero")?;
    let mut roots = vec![K163TowerElement::zero(); kernel_size];
    for index in (0..kernel_size).rev() {
        let z_inverse = inverse_suffix.mul(&prefixes[index]);
        roots[index] = projective[index].x.mul(&z_inverse);
        inverse_suffix = inverse_suffix.mul(&projective[index].z);
    }
    if inverse_suffix != K163TowerElement::one() {
        return Err("batch inversion did not close to one".into());
    }
    Ok(roots)
}

fn endpoint_from_roots(
    domain_a6: &K163TowerElement,
    roots: &[K163TowerElement],
) -> (K163TowerElement, K163TowerElement) {
    let kernel_sum = roots
        .iter()
        .fold(K163TowerElement::zero(), |sum, root| sum.add(root));
    let endpoint = domain_a6.add(&kernel_sum).add(&kernel_sum.square());
    (kernel_sum, endpoint)
}

fn velu_x_from_roots(
    x: &K163TowerElement,
    roots: &[K163TowerElement],
) -> Result<K163TowerElement, String> {
    let mut prefixes = Vec::with_capacity(roots.len());
    let mut product = K163TowerElement::one();
    for root in roots {
        prefixes.push(product.clone());
        product = product.mul(&x.add(root));
    }
    let mut inverse_suffix = product
        .inverse()
        .ok_or("input is a forward-kernel abscissa")?;
    let mut logarithmic_derivative = K163TowerElement::zero();
    for index in (0..roots.len()).rev() {
        logarithmic_derivative = logarithmic_derivative.add(&inverse_suffix.mul(&prefixes[index]));
        inverse_suffix = inverse_suffix.mul(&x.add(&roots[index]));
    }
    if inverse_suffix != K163TowerElement::one() {
        return Err("Vélu batch inversion did not close to one".into());
    }
    let mut a = x.mul(&logarithmic_derivative);
    if roots.len() % 2 == 1 {
        a = a.add(&K163TowerElement::one());
    }
    Ok(x.add(&a).add(&a.square()))
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct TowerPoint {
    x: K163TowerElement,
    y: K163TowerElement,
}

fn is_on_curve(point: &TowerPoint, a6: &K163TowerElement) -> bool {
    let left = point.y.square().add(&point.x.mul(&point.y));
    let x2 = point.x.square();
    let right = x2.mul(&point.x).add(&x2).add(a6);
    left == right
}

fn point_double(point: &TowerPoint) -> Option<TowerPoint> {
    if point.x.is_zero() {
        return None;
    }
    let lambda = point.x.add(&point.y.mul(&point.x.inverse()?));
    let x = lambda.square().add(&lambda).add(&K163TowerElement::one());
    let y = point
        .x
        .square()
        .add(&lambda.add(&K163TowerElement::one()).mul(&x));
    Some(TowerPoint { x, y })
}

fn point_add(left: &TowerPoint, right: &TowerPoint) -> Option<TowerPoint> {
    if left.x == right.x {
        return (left.y == right.y).then(|| point_double(left)).flatten();
    }
    let lambda = left.y.add(&right.y).mul(&left.x.add(&right.x).inverse()?);
    let x = lambda
        .square()
        .add(&lambda)
        .add(&left.x)
        .add(&right.x)
        .add(&K163TowerElement::one());
    let y = lambda.mul(&left.x.add(&x)).add(&x).add(&left.y);
    Some(TowerPoint { x, y })
}

fn point_mul(point: &TowerPoint, scalar: u64) -> Option<TowerPoint> {
    point_mul_big(point, &BigUint::from(scalar))
}

fn point_mul_big(point: &TowerPoint, scalar: &BigUint) -> Option<TowerPoint> {
    let mut accumulator = None;
    for bit in (0..scalar.bits()).rev() {
        accumulator = accumulator.as_ref().and_then(point_double);
        if scalar.bit(bit) {
            accumulator = match accumulator {
                Some(ref current) => point_add(current, point),
                None => Some(point.clone()),
            };
        }
    }
    accumulator
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct TowerVeluEvaluation {
    image: TowerPoint,
    inverse_elementary_1: K163TowerElement,
    inverse_elementary_2: K163TowerElement,
    inverse_elementary_3: K163TowerElement,
}

/// Base-field values sufficient to replay one signed characteristic-two
/// Vélu evaluation from the Hasse-derivative formula. The aggregate values
/// are still producer outputs; a separate proof must bind them to the full
/// kernel line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BaseFieldVeluEvaluation {
    pub kernel_abscissae: usize,
    pub input_x_hex: String,
    pub input_y_hex: String,
    pub inverse_elementary_1_hex: String,
    pub inverse_elementary_2_hex: String,
    pub inverse_elementary_3_hex: String,
    pub output_x_hex: String,
    pub output_y_hex: String,
}

fn velu_point_evaluation_from_roots(
    point: &TowerPoint,
    roots: &[K163TowerElement],
) -> Result<TowerVeluEvaluation, String> {
    let mut prefixes = Vec::with_capacity(roots.len());
    let mut product = K163TowerElement::one();
    for root in roots {
        prefixes.push(product.clone());
        product = product.mul(&point.x.add(root));
    }
    let mut inverse_suffix = product.inverse().ok_or("input is a kernel abscissa")?;
    let mut inverses = vec![K163TowerElement::zero(); roots.len()];
    for index in (0..roots.len()).rev() {
        inverses[index] = inverse_suffix.mul(&prefixes[index]);
        inverse_suffix = inverse_suffix.mul(&point.x.add(&roots[index]));
    }
    if inverse_suffix != K163TowerElement::one() {
        return Err("point-map batch inversion did not close to one".into());
    }

    // Hasse derivatives divided by h, accumulated as elementary symmetric
    // sums of z_i=1/(x+x_i).
    let mut e1 = K163TowerElement::zero();
    let mut e2 = K163TowerElement::zero();
    let mut e3 = K163TowerElement::zero();
    for inverse in inverses {
        e3 = e3.add(&e2.mul(&inverse));
        e2 = e2.add(&e1.mul(&inverse));
        e1 = e1.add(&inverse);
    }
    let parity = if roots.len() % 2 == 1 {
        K163TowerElement::one()
    } else {
        K163TowerElement::zero()
    };
    let l2 = e1.square();
    let p3 = l2.mul(&e1).add(&e1.mul(&e2)).add(&e3);
    let x2 = point.x.square();
    let x3 = x2.mul(&point.x);
    let a = parity.add(&point.x.mul(&e1));
    let a2 = a.square();
    let image_x = point.x.add(&a).add(&a2);
    let y_coefficient = K163TowerElement::one().add(&e1).add(&point.x.mul(&l2));
    let z3_sum = parity
        .add(&point.x.mul(&e1))
        .add(&x2.mul(&l2))
        .add(&x3.mul(&p3));
    let image_y = y_coefficient
        .mul(&point.y)
        .add(&point.x.mul(&a2.add(&a)))
        .add(&a)
        .add(&z3_sum);
    Ok(TowerVeluEvaluation {
        image: TowerPoint {
            x: image_x,
            y: image_y,
        },
        inverse_elementary_1: e1,
        inverse_elementary_2: e2,
        inverse_elementary_3: e3,
    })
}

fn velu_point_from_roots(
    point: &TowerPoint,
    roots: &[K163TowerElement],
) -> Result<TowerPoint, String> {
    Ok(velu_point_evaluation_from_roots(point, roots)?.image)
}

fn base_hex(value: &K163TowerElement, label: &str) -> Result<String, String> {
    value
        .base_coefficient()
        .map(|coefficient| coefficient.to_biguint().to_str_radix(16))
        .ok_or_else(|| format!("{label} did not descend to GF(2^163)"))
}

fn base_field_velu_evaluation(
    input: &TowerPoint,
    roots: &[K163TowerElement],
    evaluation: &TowerVeluEvaluation,
) -> Result<BaseFieldVeluEvaluation, String> {
    Ok(BaseFieldVeluEvaluation {
        kernel_abscissae: roots.len(),
        input_x_hex: base_hex(&input.x, "point-map input x")?,
        input_y_hex: base_hex(&input.y, "point-map input y")?,
        inverse_elementary_1_hex: base_hex(
            &evaluation.inverse_elementary_1,
            "point-map inverse elementary sum e1",
        )?,
        inverse_elementary_2_hex: base_hex(
            &evaluation.inverse_elementary_2,
            "point-map inverse elementary sum e2",
        )?,
        inverse_elementary_3_hex: base_hex(
            &evaluation.inverse_elementary_3,
            "point-map inverse elementary sum e3",
        )?,
        output_x_hex: base_hex(&evaluation.image.x, "point-map output x")?,
        output_y_hex: base_hex(&evaluation.image.y, "point-map output y")?,
    })
}

/// Enumerate `x(P),...,x([22820]P)` projectively, normalize them with one
/// tower inversion, and apply the characteristic-two Velu codomain formula
/// `a6' = 1 + t + t^2`, `t = sum x([i]P)`.
pub fn retained_forward_endpoint() -> Result<ForwardEndpointPreflight, String> {
    let x = retained_x();
    let roots = kernel_abscissae(&x, &K163TowerElement::one())?;
    let (kernel_sum, endpoint) = endpoint_from_roots(&K163TowerElement::one(), &roots);
    let kernel_sum_base = kernel_sum.base_coefficient();
    let endpoint_base = endpoint.base_coefficient();
    Ok(ForwardEndpointPreflight {
        kernel_abscissae: roots.len(),
        kernel_sum_hex: kernel_sum_base
            .map(|value| value.to_biguint().to_str_radix(16))
            .unwrap_or_default(),
        endpoint_a6_hex: endpoint_base
            .map(|value| value.to_biguint().to_str_radix(16))
            .unwrap_or_default(),
        kernel_sum_is_base_field: kernel_sum_base.is_some(),
        endpoint_is_base_field: endpoint_base.is_some(),
    })
}

/// Forward and dual x-only construction from the retained line and its
/// independent small-Frobenius image.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ForwardDualPreflight {
    pub tau_image_independent: bool,
    pub forward_endpoint_a6_hex: String,
    pub forward_image_exact_order_45641: bool,
    pub forward_image_coefficients_hex: Vec<String>,
    pub dual_kernel_abscissae: usize,
    pub dual_kernel_sum_hex: String,
    pub dual_endpoint_a6_hex: String,
    pub dual_kernel_sum_is_base_field: bool,
    pub dual_endpoint_is_base_field: bool,
    pub dual_returns_to_source_model: bool,
    pub source_generator_forward_image_is_base_field: bool,
    /// Base-field x-coordinate of the certified image of the SEC 2 generator.
    /// Kept separate from the dual-kernel generator recorded in
    /// `forward_image_coefficients_hex`.
    pub forward_generator_x_hex: String,
    pub dual_forward_composition_x_matches_degree: bool,
    pub forward_dual_composition_x_matches_degree: bool,
    pub forward_generator_y_hex: String,
    pub forward_generator_is_on_endpoint: bool,
    pub forward_generator_rejects_wrong_source_endpoint: bool,
    pub dual_forward_composition_signed_matches_degree: bool,
    pub forward_dual_composition_signed_matches_degree: bool,
    pub subgroup_generator_order_preserved: bool,
    pub known_scalar: u64,
    pub known_scalar_transport_matches: bool,
    pub dual_target_matches_degree_multiple: bool,
    pub recovery_scalar_hex: String,
    pub recovered_target_matches: bool,
    pub forward_generator_evaluation: BaseFieldVeluEvaluation,
    pub dual_forward_evaluation: BaseFieldVeluEvaluation,
    pub forward_dual_evaluation: BaseFieldVeluEvaluation,
}

pub fn retained_forward_dual() -> Result<ForwardDualPreflight, String> {
    let source_a6 = K163TowerElement::one();
    let generator_x = retained_x();
    let tau_x = generator_x.square();
    let tau_image_independent = TAU_EIGENVALUES
        .into_iter()
        .all(|eigenvalue| ladder_x(&generator_x, eigenvalue).as_ref() != Some(&tau_x));
    if !tau_image_independent {
        return Err("small-Frobenius image stayed on the forward kernel line".into());
    }

    let forward_roots = kernel_abscissae(&generator_x, &source_a6)?;
    let (_, forward_endpoint) = endpoint_from_roots(&source_a6, &forward_roots);
    if !forward_endpoint.is_base_field() {
        return Err("forward endpoint did not descend to GF(2^163)".into());
    }
    let forward_image = velu_x_from_roots(&tau_x, &forward_roots)?;
    let forward_image_exact_order_45641 =
        ladder_x_on_curve(&forward_image, &forward_endpoint, GAP_DEGREE).is_none();
    if !forward_image_exact_order_45641 {
        return Err("forward image does not have exact order 45641".into());
    }

    let dual_roots = kernel_abscissae(&forward_image, &forward_endpoint)?;
    let (dual_sum, dual_endpoint) = endpoint_from_roots(&forward_endpoint, &dual_roots);
    let dual_sum_base = dual_sum.base_coefficient();
    let dual_endpoint_base = dual_endpoint.base_coefficient();
    let source_generator_x = K163TowerElement::from_base(F2mElement::from_hex(
        "02fe13c0537bbc11acaa07d793de4e6d5e5c94eee8",
        163,
    ));
    let source_generator_forward = velu_x_from_roots(&source_generator_x, &forward_roots)?;
    let source_generator_forward_image_is_base_field = source_generator_forward.is_base_field();
    let dual_forward_generator = velu_x_from_roots(&source_generator_forward, &dual_roots)?;
    let expected_source_degree = ladder_x_on_curve(&source_generator_x, &source_a6, GAP_DEGREE)
        .ok_or("degree multiple unexpectedly killed the K-163 generator")?;
    let dual_forward_composition_x_matches_degree =
        dual_forward_generator == expected_source_degree;
    let forward_dual_generator = velu_x_from_roots(&dual_forward_generator, &forward_roots)?;
    let expected_endpoint_degree =
        ladder_x_on_curve(&source_generator_forward, &forward_endpoint, GAP_DEGREE)
            .ok_or("degree multiple unexpectedly killed the endpoint generator")?;
    let forward_dual_composition_x_matches_degree =
        forward_dual_generator == expected_endpoint_degree;
    let source_generator = TowerPoint {
        x: source_generator_x,
        y: K163TowerElement::from_base(F2mElement::from_hex(
            "0289070fb05d38ff58321f2e800536d538ccdaa3d9",
            163,
        )),
    };
    let forward_generator_tower_evaluation =
        velu_point_evaluation_from_roots(&source_generator, &forward_roots)?;
    let forward_generator_point = forward_generator_tower_evaluation.image.clone();
    let forward_generator_is_on_endpoint = is_on_curve(&forward_generator_point, &forward_endpoint);
    let forward_generator_rejects_wrong_source_endpoint =
        !is_on_curve(&forward_generator_point, &source_a6);
    let dual_forward_tower_evaluation =
        velu_point_evaluation_from_roots(&forward_generator_point, &dual_roots)?;
    let dual_forward_point = dual_forward_tower_evaluation.image.clone();
    let expected_source_point = point_mul(&source_generator, GAP_DEGREE)
        .ok_or("signed degree multiple killed the K-163 generator")?;
    let dual_forward_composition_signed_matches_degree =
        dual_forward_point == expected_source_point;
    let forward_dual_tower_evaluation =
        velu_point_evaluation_from_roots(&dual_forward_point, &forward_roots)?;
    let forward_dual_point = forward_dual_tower_evaluation.image.clone();
    let expected_endpoint_point = point_mul(&forward_generator_point, GAP_DEGREE)
        .ok_or("signed degree multiple killed the endpoint generator")?;
    let forward_dual_composition_signed_matches_degree =
        forward_dual_point == expected_endpoint_point;
    let subgroup_order = BigUint::parse_bytes(b"4000000000000000000020108A2E0CC0D99F8A5EF", 16)
        .expect("SEC 2 K-163 subgroup order");
    let subgroup_generator_order_preserved =
        point_mul_big(&forward_generator_point, &subgroup_order).is_none();
    let known_scalar = 12_345_678u64;
    let source_target = point_mul(&source_generator, known_scalar)
        .ok_or("known scalar unexpectedly produced the identity")?;
    let transported_target = velu_point_from_roots(&source_target, &forward_roots)?;
    let expected_transported_target = point_mul(&forward_generator_point, known_scalar)
        .ok_or("endpoint known scalar unexpectedly produced the identity")?;
    let known_scalar_transport_matches = transported_target == expected_transported_target;
    let dual_target = velu_point_from_roots(&transported_target, &dual_roots)?;
    let expected_dual_target = point_mul(&source_target, GAP_DEGREE)
        .ok_or("degree multiple unexpectedly killed the known target")?;
    let dual_target_matches_degree_multiple = dual_target == expected_dual_target;
    let recovery_scalar =
        BigUint::from(GAP_DEGREE).modpow(&(&subgroup_order - BigUint::from(2u8)), &subgroup_order);
    let recovered_target = point_mul_big(&dual_target, &recovery_scalar)
        .ok_or("recovery scalar unexpectedly produced the identity")?;
    let recovered_target_matches = recovered_target == source_target;
    let forward_generator_evaluation = base_field_velu_evaluation(
        &source_generator,
        &forward_roots,
        &forward_generator_tower_evaluation,
    )?;
    let dual_forward_evaluation = base_field_velu_evaluation(
        &forward_generator_point,
        &dual_roots,
        &dual_forward_tower_evaluation,
    )?;
    let forward_dual_evaluation = base_field_velu_evaluation(
        &dual_forward_point,
        &forward_roots,
        &forward_dual_tower_evaluation,
    )?;
    Ok(ForwardDualPreflight {
        tau_image_independent,
        forward_endpoint_a6_hex: forward_endpoint
            .base_coefficient()
            .expect("checked base-field endpoint")
            .to_biguint()
            .to_str_radix(16),
        forward_image_exact_order_45641,
        forward_image_coefficients_hex: forward_image
            .coefficients()
            .iter()
            .map(|coefficient| coefficient.to_biguint().to_str_radix(16))
            .collect(),
        dual_kernel_abscissae: dual_roots.len(),
        dual_kernel_sum_hex: dual_sum_base
            .map(|value| value.to_biguint().to_str_radix(16))
            .unwrap_or_default(),
        dual_endpoint_a6_hex: dual_endpoint_base
            .map(|value| value.to_biguint().to_str_radix(16))
            .unwrap_or_default(),
        dual_kernel_sum_is_base_field: dual_sum_base.is_some(),
        dual_endpoint_is_base_field: dual_endpoint_base.is_some(),
        dual_returns_to_source_model: dual_endpoint == source_a6,
        source_generator_forward_image_is_base_field,
        forward_generator_x_hex: source_generator_forward
            .base_coefficient()
            .map(|value| value.to_biguint().to_str_radix(16))
            .unwrap_or_default(),
        dual_forward_composition_x_matches_degree,
        forward_dual_composition_x_matches_degree,
        forward_generator_y_hex: forward_generator_point
            .y
            .base_coefficient()
            .map(|value| value.to_biguint().to_str_radix(16))
            .unwrap_or_default(),
        forward_generator_is_on_endpoint,
        forward_generator_rejects_wrong_source_endpoint,
        dual_forward_composition_signed_matches_degree,
        forward_dual_composition_signed_matches_degree,
        subgroup_generator_order_preserved,
        known_scalar,
        known_scalar_transport_matches,
        dual_target_matches_degree_multiple,
        recovery_scalar_hex: recovery_scalar.to_str_radix(16),
        recovered_target_matches,
        forward_generator_evaluation,
        dual_forward_evaluation,
        forward_dual_evaluation,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn retained_transcript_selects_a_k163_degree45641_kernel_line() {
        let result = retained_witness_preflight();
        assert!(result.nonzero);
        assert!(result.exact_order_45641);
        assert!(result.q_frobenius_scalar_matches);
        assert!(result.q_frobenius_period_divides_20);
        assert!(result.q_frobenius_period_is_exactly_20);
    }

    #[test]
    fn tower_inverse_and_field_embedding_are_consistent() {
        let x = retained_x();
        let inverse = x.inverse().expect("nonzero retained element");
        assert_eq!(x.mul(&inverse), K163TowerElement::one());
        let base = K163TowerElement::from_base(F2mElement::from_bit_positions(&[0, 3, 7], 163));
        assert!(base.is_base_field());
        assert_eq!(base.q_frobenius(), base);
    }

    #[test]
    fn malformed_tower_coefficients_are_rejected() {
        assert!(K163TowerElement::from_coefficients(vec![F2mElement::zero(163); 19]).is_err());
        assert!(K163TowerElement::from_coefficients(vec![F2mElement::zero(113); 20]).is_err());
    }

    #[test]
    #[ignore = "22,820-point constructive admission preflight"]
    fn retained_kernel_constructs_a_base_field_forward_endpoint() {
        let result = retained_forward_endpoint().expect("constructive forward endpoint");
        assert_eq!(result.kernel_abscissae, 22_820);
        assert!(result.kernel_sum_is_base_field);
        assert!(result.endpoint_is_base_field);
        assert!(!result.endpoint_a6_hex.is_empty());
    }

    #[test]
    #[ignore = "forward and dual degree-45,641 constructive preflight"]
    fn retained_tau_complement_constructs_the_normalized_dual() {
        let result = retained_forward_dual().expect("constructive forward and dual preflight");
        assert!(result.tau_image_independent);
        assert!(result.forward_image_exact_order_45641);
        assert_eq!(result.dual_kernel_abscissae, 22_820);
        assert!(result.dual_kernel_sum_is_base_field);
        assert!(result.dual_endpoint_is_base_field);
        assert!(result.dual_returns_to_source_model);
        assert!(result.source_generator_forward_image_is_base_field);
        assert!(result.dual_forward_composition_x_matches_degree);
        assert!(result.forward_dual_composition_x_matches_degree);
        assert!(result.forward_generator_is_on_endpoint);
        assert!(result.forward_generator_rejects_wrong_source_endpoint);
        assert!(result.dual_forward_composition_signed_matches_degree);
        assert!(result.forward_dual_composition_signed_matches_degree);
        assert!(result.subgroup_generator_order_preserved);
        assert!(result.known_scalar_transport_matches);
        assert!(result.dual_target_matches_degree_multiple);
        assert!(result.recovered_target_matches);
    }
}
