//! Bounded ideal-level saturation in a certified shape quotient.
//!
//! This module deliberately does not run a seven-variable Groebner solve.  It
//! consumes a replayed zero-dimensional shape certificate for an ideal `I`,
//! reduces a supplied Jacobian determinant to `delta(t)` in the certified
//! quotient, and proves
//!
//! ```text
//! I : Delta^infinity  =  (x_i-q_i(t), g_keep(t)),
//! g_keep = g / gcd(g, delta^infinity).
//! ```
//!
//! An extended-Euclid inverse of `delta` modulo `g_keep` supplies the appended
//! Rabinowitsch coordinate.  Explicit bivariate cofactor identities prove that
//! `g_keep` and `z-delta^-1` belong to `(g, z*delta-1)`, while canonical shape
//! reduction proves the reverse containment for the exact committed
//! appended-`z` equations.  All arithmetic remains over `BigUint`; every cap
//! fails closed.  The result is a bounded algebraic control, not a varying
//! family, an asymptotic inversion, or an HECDLP exponent result.

use std::collections::BTreeMap;
use std::error::Error;
use std::fmt;
use std::fmt::Write as _;

use num_bigint::BigUint;
use num_traits::{One, Zero};
use sha2::{Digest, Sha256};

use crate::subq_big_groebner::{
    verify_big_groebner_certificate, BigGroebnerError, BigGroebnerLimits,
    BigGroebnerSolveCertificate, BigMonomial, BigSparsePolynomial,
};
use crate::subq_rr_big_compiler::CertifiedBigPrime;

type UniPolynomial = Vec<BigUint>;

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum BigSaturationShapeError {
    EmptySystem,
    IncompatiblePolynomialRings,
    InvalidCommittedSaturation(&'static str),
    InvalidShapeCertificate(&'static str),
    ArithmeticFailure(&'static str),
    ResourceLimit(&'static str),
    Core(BigGroebnerError),
}

impl fmt::Display for BigSaturationShapeError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptySystem => write!(formatter, "the unsaturated system is empty"),
            Self::IncompatiblePolynomialRings => {
                write!(
                    formatter,
                    "saturation polynomials belong to incompatible rings"
                )
            }
            Self::InvalidCommittedSaturation(reason) => {
                write!(formatter, "the committed saturation is invalid: {reason}")
            }
            Self::InvalidShapeCertificate(reason) => {
                write!(formatter, "the shape certificate is invalid: {reason}")
            }
            Self::ArithmeticFailure(reason) => {
                write!(formatter, "saturation arithmetic failed: {reason}")
            }
            Self::ResourceLimit(name) => write!(formatter, "resource limit exceeded: {name}"),
            Self::Core(error) => write!(formatter, "underlying BigUint solver failed: {error}"),
        }
    }
}

impl Error for BigSaturationShapeError {}

impl From<BigGroebnerError> for BigSaturationShapeError {
    fn from(error: BigGroebnerError) -> Self {
        Self::Core(error)
    }
}

type ShapeResult<T> = Result<T, BigSaturationShapeError>;

/// Independent caps for shape saturation and its explicit membership traces.
/// The underlying Groebner replay is governed by the separately supplied
/// [`BigGroebnerLimits`].
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BigSaturationShapeLimits {
    pub maximum_modulus_bits: u64,
    pub maximum_variables: usize,
    pub maximum_univariate_degree: usize,
    pub maximum_univariate_terms: usize,
    pub maximum_univariate_term_products: u64,
    pub maximum_univariate_division_steps: u64,
    pub maximum_gcd_iterations: usize,
    pub maximum_saturation_exponent: usize,
    pub maximum_bivariate_terms: usize,
    pub maximum_bivariate_term_products: u64,
    pub maximum_shape_reduction_term_products: u64,
    pub maximum_transformed_basis_terms: usize,
    pub maximum_solutions: usize,
}

impl Default for BigSaturationShapeLimits {
    fn default() -> Self {
        Self {
            maximum_modulus_bits: 4_096,
            maximum_variables: 16,
            maximum_univariate_degree: 8_192,
            maximum_univariate_terms: 8_193,
            maximum_univariate_term_products: 100_000_000,
            maximum_univariate_division_steps: 10_000_000,
            maximum_gcd_iterations: 8_192,
            maximum_saturation_exponent: 8_192,
            maximum_bivariate_terms: 1_000_000,
            maximum_bivariate_term_products: 100_000_000,
            maximum_shape_reduction_term_products: 100_000_000,
            maximum_transformed_basis_terms: 2_000_000,
            maximum_solutions: 1_000_000,
        }
    }
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct BigSaturationShapeCounters {
    pub univariate_term_products: u64,
    pub univariate_division_steps: u64,
    pub gcd_iterations: u64,
    pub saturation_iterations: u64,
    pub bivariate_term_products: u64,
    pub shape_reduction_term_products: u64,
    pub peak_univariate_terms: usize,
    pub peak_bivariate_terms: usize,
    pub transformed_basis_terms: usize,
    pub original_solutions_examined: usize,
}

/// Sparse polynomial in the trace variables `(t,z)`, with exponent pairs
/// serialized in that order.  Coefficients are canonical residues modulo the
/// certified prime.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BivariateCofactorPolynomial {
    pub terms: BTreeMap<[u16; 2], BigUint>,
}

/// Explicit cofactors for the two key membership identities.  With
/// `C=z*delta-1`, the verified identities are
///
/// ```text
/// g_keep       = keep_from_g*g + keep_from_constraint*C,
/// z-delta^-1   = inverse_from_g*g + inverse_from_constraint*C.
/// ```
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SaturationCofactorTrace {
    pub keep_from_g: BivariateCofactorPolynomial,
    pub keep_from_constraint: BivariateCofactorPolynomial,
    pub inverse_from_g: BivariateCofactorPolynomial,
    pub inverse_from_constraint: BivariateCofactorPolynomial,
    pub keep_membership_identity_verified: bool,
    pub inverse_membership_identity_verified: bool,
}

/// Complete bounded ideal-level artifact.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BigSaturationShapeCertificate {
    pub modulus_decimal: String,
    pub modulus_bits: u64,
    pub original_variables: usize,
    pub committed_saturated_equation_count: usize,
    pub shape_variable: usize,
    pub original_shape_modulus: UniPolynomial,
    pub determinant_shape_remainder: UniPolynomial,
    pub gcd_infinity_sequence: Vec<UniPolynomial>,
    pub kept_shape_modulus: UniPolynomial,
    pub removed_shape_factor: UniPolynomial,
    pub saturation_exponent: usize,
    pub delta_power_over_removed_factor: UniPolynomial,
    pub inverse_modulo_kept_factor: UniPolynomial,
    pub bezout_delta_coefficient: UniPolynomial,
    pub bezout_kept_coefficient: UniPolynomial,
    pub reduced_shape_graphs: Vec<UniPolynomial>,
    pub graph_reduction_cofactors: Vec<UniPolynomial>,
    pub transformed_appended_z_basis: Vec<BigSparsePolynomial>,
    pub saturated_solutions: Vec<Vec<BigUint>>,
    pub cofactor_trace: SaturationCofactorTrace,
    pub core_certificate_replayed_against_exact_input: bool,
    pub determinant_shape_reduction_verified: bool,
    pub original_saturated_generators_reduce_to_zero: bool,
    pub transformed_generators_have_membership_traces: bool,
    pub ideal_equality_certified: bool,
    pub prime_field_projection_bijective: bool,
    pub every_saturated_solution_replays: bool,
    /// This construction proves the same saturated ideal using shape and
    /// cofactor identities.  It deliberately does not claim a direct
    /// seven-variable Buchberger execution.
    pub direct_seven_variable_groebner_executed: bool,
    pub varying_field_asymptotic_execution_complete: bool,
    pub exponent_improvement_established: bool,
    pub novel_algorithm_established: bool,
    pub deterministic_transcript_sha256: String,
    pub counters: BigSaturationShapeCounters,
    pub scope: &'static str,
}

#[derive(Clone, Debug)]
struct Budget<'a> {
    limits: &'a BigSaturationShapeLimits,
    counters: BigSaturationShapeCounters,
}

impl<'a> Budget<'a> {
    fn new(limits: &'a BigSaturationShapeLimits) -> Self {
        Self {
            limits,
            counters: BigSaturationShapeCounters::default(),
        }
    }

    fn observe_uni(&mut self, polynomial: &[BigUint]) -> ShapeResult<()> {
        let terms = polynomial.len();
        if terms > self.limits.maximum_univariate_terms {
            return Err(BigSaturationShapeError::ResourceLimit("univariate terms"));
        }
        if terms.saturating_sub(1) > self.limits.maximum_univariate_degree {
            return Err(BigSaturationShapeError::ResourceLimit("univariate degree"));
        }
        self.counters.peak_univariate_terms = self.counters.peak_univariate_terms.max(terms);
        Ok(())
    }

    fn charge_uni_products(&mut self, left: usize, right: usize) -> ShapeResult<()> {
        let count = left
            .checked_mul(right)
            .and_then(|value| u64::try_from(value).ok())
            .ok_or(BigSaturationShapeError::ResourceLimit(
                "univariate term products",
            ))?;
        self.counters.univariate_term_products = self
            .counters
            .univariate_term_products
            .checked_add(count)
            .ok_or(BigSaturationShapeError::ResourceLimit(
                "univariate term products",
            ))?;
        if self.counters.univariate_term_products > self.limits.maximum_univariate_term_products {
            return Err(BigSaturationShapeError::ResourceLimit(
                "univariate term products",
            ));
        }
        Ok(())
    }

    fn charge_division_step(&mut self) -> ShapeResult<()> {
        self.counters.univariate_division_steps = self
            .counters
            .univariate_division_steps
            .checked_add(1)
            .ok_or(BigSaturationShapeError::ResourceLimit(
                "univariate division steps",
            ))?;
        if self.counters.univariate_division_steps > self.limits.maximum_univariate_division_steps {
            return Err(BigSaturationShapeError::ResourceLimit(
                "univariate division steps",
            ));
        }
        Ok(())
    }

    fn observe_bi(&mut self, polynomial: &BiPolynomial) -> ShapeResult<()> {
        if polynomial.terms.len() > self.limits.maximum_bivariate_terms {
            return Err(BigSaturationShapeError::ResourceLimit(
                "bivariate trace terms",
            ));
        }
        self.counters.peak_bivariate_terms = self
            .counters
            .peak_bivariate_terms
            .max(polynomial.terms.len());
        Ok(())
    }

    fn charge_bi_products(&mut self, left: usize, right: usize) -> ShapeResult<()> {
        let count = left
            .checked_mul(right)
            .and_then(|value| u64::try_from(value).ok())
            .ok_or(BigSaturationShapeError::ResourceLimit(
                "bivariate trace term products",
            ))?;
        self.counters.bivariate_term_products = self
            .counters
            .bivariate_term_products
            .checked_add(count)
            .ok_or(BigSaturationShapeError::ResourceLimit(
                "bivariate trace term products",
            ))?;
        if self.counters.bivariate_term_products > self.limits.maximum_bivariate_term_products {
            return Err(BigSaturationShapeError::ResourceLimit(
                "bivariate trace term products",
            ));
        }
        Ok(())
    }

    fn charge_shape_products(&mut self, count: usize) -> ShapeResult<()> {
        let count = u64::try_from(count)
            .map_err(|_| BigSaturationShapeError::ResourceLimit("shape reduction term products"))?;
        self.counters.shape_reduction_term_products = self
            .counters
            .shape_reduction_term_products
            .checked_add(count)
            .ok_or(BigSaturationShapeError::ResourceLimit(
                "shape reduction term products",
            ))?;
        if self.counters.shape_reduction_term_products
            > self.limits.maximum_shape_reduction_term_products
        {
            return Err(BigSaturationShapeError::ResourceLimit(
                "shape reduction term products",
            ));
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct ShapeData {
    modulus_polynomial: UniPolynomial,
    graphs: Vec<UniPolynomial>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct BiPolynomial {
    terms: BTreeMap<[u16; 2], BigUint>,
}

impl BiPolynomial {
    fn zero() -> Self {
        Self {
            terms: BTreeMap::new(),
        }
    }

    fn from_uni(polynomial: &[BigUint], z_exponent: u16) -> ShapeResult<Self> {
        let mut terms = BTreeMap::new();
        for (t_exponent, coefficient) in polynomial.iter().enumerate() {
            if coefficient.is_zero() {
                continue;
            }
            let t_exponent = u16::try_from(t_exponent)
                .map_err(|_| BigSaturationShapeError::ResourceLimit("bivariate trace exponent"))?;
            terms.insert([t_exponent, z_exponent], coefficient.clone());
        }
        Ok(Self { terms })
    }

    fn one() -> Self {
        Self {
            terms: BTreeMap::from([([0, 0], BigUint::one())]),
        }
    }

    fn add_term(&mut self, exponent: [u16; 2], coefficient: BigUint, modulus: &BigUint) {
        let coefficient = coefficient % modulus;
        if coefficient.is_zero() {
            return;
        }
        let previous = self.terms.remove(&exponent).unwrap_or_default();
        let updated = add_mod(&previous, &coefficient, modulus);
        if !updated.is_zero() {
            self.terms.insert(exponent, updated);
        }
    }

    fn add(&self, other: &Self, modulus: &BigUint, budget: &mut Budget<'_>) -> ShapeResult<Self> {
        let mut result = self.clone();
        for (exponent, coefficient) in &other.terms {
            result.add_term(*exponent, coefficient.clone(), modulus);
        }
        budget.observe_bi(&result)?;
        Ok(result)
    }

    fn sub(&self, other: &Self, modulus: &BigUint, budget: &mut Budget<'_>) -> ShapeResult<Self> {
        let mut result = self.clone();
        for (exponent, coefficient) in &other.terms {
            result.add_term(*exponent, neg_mod(coefficient, modulus), modulus);
        }
        budget.observe_bi(&result)?;
        Ok(result)
    }

    fn mul(&self, other: &Self, modulus: &BigUint, budget: &mut Budget<'_>) -> ShapeResult<Self> {
        let product_bound = self.terms.len().checked_mul(other.terms.len()).ok_or(
            BigSaturationShapeError::ResourceLimit("bivariate trace terms"),
        )?;
        if product_bound > budget.limits.maximum_bivariate_terms {
            return Err(BigSaturationShapeError::ResourceLimit(
                "bivariate trace terms",
            ));
        }
        budget.charge_bi_products(self.terms.len(), other.terms.len())?;
        let mut result = Self::zero();
        for (left_exponent, left_coefficient) in &self.terms {
            for (right_exponent, right_coefficient) in &other.terms {
                let exponent = [
                    left_exponent[0].checked_add(right_exponent[0]).ok_or(
                        BigSaturationShapeError::ResourceLimit("bivariate trace exponent"),
                    )?,
                    left_exponent[1].checked_add(right_exponent[1]).ok_or(
                        BigSaturationShapeError::ResourceLimit("bivariate trace exponent"),
                    )?,
                ];
                result.add_term(
                    exponent,
                    mul_mod(left_coefficient, right_coefficient, modulus),
                    modulus,
                );
            }
        }
        budget.observe_bi(&result)?;
        Ok(result)
    }

    fn neg(&self, modulus: &BigUint) -> Self {
        Self {
            terms: self
                .terms
                .iter()
                .map(|(exponent, coefficient)| (*exponent, neg_mod(coefficient, modulus)))
                .collect(),
        }
    }

    fn public(&self) -> BivariateCofactorPolynomial {
        BivariateCofactorPolynomial {
            terms: self.terms.clone(),
        }
    }
}

/// Certify the ideal-level Jacobian saturation of a shape-position solve.
///
/// The exact solver certificate is first deterministically replayed against
/// `unsaturated_equations`.  `committed_saturated_equations` must then equal
/// those generators with one zero exponent appended followed by the exact
/// equation `z*determinant-1`.  Thus no variable permutation or merely
/// equivalent uncommitted system can cross this boundary.
pub fn certify_big_saturation_via_shape(
    prime: &CertifiedBigPrime,
    unsaturated_equations: &[BigSparsePolynomial],
    determinant: &BigSparsePolynomial,
    committed_saturated_equations: &[BigSparsePolynomial],
    unsaturated_certificate: &BigGroebnerSolveCertificate,
    groebner_limits: &BigGroebnerLimits,
    limits: &BigSaturationShapeLimits,
) -> ShapeResult<BigSaturationShapeCertificate> {
    let first = unsaturated_equations
        .first()
        .ok_or(BigSaturationShapeError::EmptySystem)?;
    let modulus = prime.modulus();
    let variables = first.variables();
    if modulus.bits() > limits.maximum_modulus_bits {
        return Err(BigSaturationShapeError::ResourceLimit("modulus bits"));
    }
    let saturated_variables =
        variables
            .checked_add(1)
            .ok_or(BigSaturationShapeError::ResourceLimit(
                "saturation variables",
            ))?;
    if variables == 0 || saturated_variables > limits.maximum_variables {
        return Err(BigSaturationShapeError::ResourceLimit(
            "saturation variables",
        ));
    }
    if first.modulus() != modulus
        || determinant.modulus() != modulus
        || determinant.variables() != variables
        || unsaturated_equations.iter().any(|polynomial| {
            polynomial.modulus() != modulus || polynomial.variables() != variables
        })
    {
        return Err(BigSaturationShapeError::IncompatiblePolynomialRings);
    }

    verify_big_groebner_certificate(
        prime,
        unsaturated_equations,
        groebner_limits,
        unsaturated_certificate,
    )?;
    if !unsaturated_certificate.completeness_certified
        || !unsaturated_certificate.leading_ideal_zero_dimensional
        || !unsaturated_certificate.every_input_reduces_to_zero
        || !unsaturated_certificate.every_shape_polynomial_reduces_to_zero
        || !unsaturated_certificate.every_s_polynomial_reduces_to_zero
        || !unsaturated_certificate.every_solution_replays
        || !unsaturated_certificate.grevlex_shape_conversion_used
        || unsaturated_certificate.exhaustive_field_scan_used
        || unsaturated_certificate.variables != variables
        || unsaturated_certificate.input_polynomial_count != unsaturated_equations.len()
        || unsaturated_certificate.modulus_decimal != modulus.to_str_radix(10)
    {
        return Err(BigSaturationShapeError::InvalidShapeCertificate(
            "the underlying solve is not a complete replayed shape certificate",
        ));
    }
    if unsaturated_certificate
        .lex_basis
        .iter()
        .any(BigSparsePolynomial::is_nonzero_constant)
    {
        return Err(BigSaturationShapeError::InvalidShapeCertificate(
            "the unsaturated ideal is inconsistent",
        ));
    }

    let mut budget = Budget::new(limits);
    let expected_saturated =
        build_appended_saturation(prime, unsaturated_equations, determinant, &mut budget)?;
    if committed_saturated_equations != expected_saturated {
        return Err(BigSaturationShapeError::InvalidCommittedSaturation(
            "the equations are not the exact appended-z Rabinowitsch system",
        ));
    }

    let shape = parse_shape_basis(
        &unsaturated_certificate.lex_basis,
        variables,
        modulus,
        &mut budget,
    )?;
    for equation in unsaturated_equations {
        let remainder = reduce_through_shape(
            equation,
            &shape.graphs,
            None,
            &shape.modulus_polynomial,
            variables - 1,
            modulus,
            &mut budget,
        )?;
        if !remainder.is_empty() {
            return Err(BigSaturationShapeError::InvalidShapeCertificate(
                "an original generator has nonzero shape remainder",
            ));
        }
    }
    let delta = reduce_through_shape(
        determinant,
        &shape.graphs,
        None,
        &shape.modulus_polynomial,
        variables - 1,
        modulus,
        &mut budget,
    )?;
    budget.observe_uni(&delta)?;

    let (gcd_sequence, kept) = gcd_infinity(
        shape.modulus_polynomial.clone(),
        &delta,
        modulus,
        &mut budget,
    )?;
    let removed = uni_exact_quotient(
        shape.modulus_polynomial.clone(),
        &kept,
        modulus,
        &mut budget,
    )?;
    let rebuilt_g = uni_mul(&kept, &removed, modulus, &mut budget)?;
    if uni_monic(rebuilt_g, modulus)? != shape.modulus_polynomial {
        return Err(BigSaturationShapeError::ArithmeticFailure(
            "kept and removed factors do not reconstruct the shape modulus",
        ));
    }

    let (saturation_exponent, delta_power_over_removed) =
        find_saturation_power(&delta, &removed, modulus, &mut budget)?;
    let delta_power = uni_pow(&delta, saturation_exponent, modulus, &mut budget)?;
    if uni_mul(&delta_power_over_removed, &removed, modulus, &mut budget)? != delta_power {
        return Err(BigSaturationShapeError::ArithmeticFailure(
            "the recorded saturation power quotient is invalid",
        ));
    }

    let (bezout_delta, bezout_kept, gcd) =
        uni_extended_gcd(delta.clone(), kept.clone(), modulus, &mut budget)?;
    if gcd != vec![BigUint::one()] {
        return Err(BigSaturationShapeError::ArithmeticFailure(
            "delta is not invertible modulo the kept factor",
        ));
    }
    let (inverse_reduction_cofactor, inverse) =
        uni_div_rem(bezout_delta.clone(), &kept, modulus, &mut budget)?;
    let bezout_replay = uni_add(
        &uni_mul(&bezout_delta, &delta, modulus, &mut budget)?,
        &uni_mul(&bezout_kept, &kept, modulus, &mut budget)?,
        modulus,
    );
    if bezout_replay != vec![BigUint::one()] {
        return Err(BigSaturationShapeError::ArithmeticFailure(
            "the extended-Euclid identity did not replay",
        ));
    }

    let (reduced_graphs, graph_reduction_cofactors) = if uni_degree(&kept) == 0 {
        (Vec::new(), Vec::new())
    } else {
        let mut reduced = Vec::with_capacity(shape.graphs.len());
        let mut cofactors = Vec::with_capacity(shape.graphs.len());
        for graph in &shape.graphs {
            let (cofactor, remainder) = uni_div_rem(graph.clone(), &kept, modulus, &mut budget)?;
            let replay = uni_add(
                &uni_mul(&cofactor, &kept, modulus, &mut budget)?,
                &remainder,
                modulus,
            );
            if replay != *graph {
                return Err(BigSaturationShapeError::ArithmeticFailure(
                    "a reduced graph coordinate lacks its cofactor identity",
                ));
            }
            cofactors.push(cofactor);
            reduced.push(remainder);
        }
        (reduced, cofactors)
    };

    let cofactor_trace = build_cofactor_trace(
        &shape.modulus_polynomial,
        &delta,
        &kept,
        &delta_power_over_removed,
        saturation_exponent,
        &bezout_delta,
        &bezout_kept,
        &inverse,
        &inverse_reduction_cofactor,
        modulus,
        &mut budget,
    )?;

    let transformed_basis = build_transformed_basis(
        prime,
        variables,
        &reduced_graphs,
        &kept,
        &inverse,
        limits,
        &mut budget,
    )?;

    for equation in committed_saturated_equations {
        let remainder = if uni_degree(&kept) == 0 {
            Vec::new()
        } else {
            reduce_through_shape(
                equation,
                &reduced_graphs,
                Some(&inverse),
                &kept,
                variables - 1,
                modulus,
                &mut budget,
            )?
        };
        if !remainder.is_empty() {
            return Err(BigSaturationShapeError::InvalidCommittedSaturation(
                "an original saturated generator has nonzero transformed remainder",
            ));
        }
    }

    if unsaturated_certificate.solutions.len() > limits.maximum_solutions {
        return Err(BigSaturationShapeError::ResourceLimit(
            "saturated solutions",
        ));
    }
    let mut saturated_solutions = Vec::new();
    for solution in &unsaturated_certificate.solutions {
        budget.counters.original_solutions_examined += 1;
        let determinant_value = determinant.evaluate(solution)?;
        if determinant_value.is_zero() {
            continue;
        }
        let inverse_value = determinant_value.modpow(&(modulus - BigUint::from(2_u8)), modulus);
        let mut augmented = solution.clone();
        augmented.push(inverse_value.clone());
        if !committed_saturated_equations.iter().all(|equation| {
            equation
                .evaluate(&augmented)
                .is_ok_and(|value| value.is_zero())
        }) {
            return Err(BigSaturationShapeError::InvalidCommittedSaturation(
                "a projected solution does not replay the committed saturation",
            ));
        }
        if uni_degree(&kept) != 0 {
            let t = &solution[variables - 1];
            if uni_evaluate(&kept, t, modulus) != BigUint::zero()
                || uni_evaluate(&inverse, t, modulus) != inverse_value
            {
                return Err(BigSaturationShapeError::ArithmeticFailure(
                    "a projected solution disagrees with the shape inverse",
                ));
            }
        }
        saturated_solutions.push(augmented);
    }
    saturated_solutions.sort();
    saturated_solutions.dedup();
    if saturated_solutions.len() > limits.maximum_solutions {
        return Err(BigSaturationShapeError::ResourceLimit(
            "saturated solutions",
        ));
    }

    let transcript = saturation_transcript(
        prime,
        unsaturated_equations,
        determinant,
        committed_saturated_equations,
        unsaturated_certificate,
        limits,
        &shape,
        &delta,
        &kept,
        &removed,
        saturation_exponent,
        &inverse,
        &transformed_basis,
        &saturated_solutions,
    );

    Ok(BigSaturationShapeCertificate {
        modulus_decimal: modulus.to_str_radix(10),
        modulus_bits: modulus.bits(),
        original_variables: variables,
        committed_saturated_equation_count: committed_saturated_equations.len(),
        shape_variable: variables - 1,
        original_shape_modulus: shape.modulus_polynomial,
        determinant_shape_remainder: delta,
        gcd_infinity_sequence: gcd_sequence,
        kept_shape_modulus: kept,
        removed_shape_factor: removed,
        saturation_exponent,
        delta_power_over_removed_factor: delta_power_over_removed,
        inverse_modulo_kept_factor: inverse,
        bezout_delta_coefficient: bezout_delta,
        bezout_kept_coefficient: bezout_kept,
        reduced_shape_graphs: reduced_graphs,
        graph_reduction_cofactors,
        transformed_appended_z_basis: transformed_basis,
        saturated_solutions,
        cofactor_trace,
        core_certificate_replayed_against_exact_input: true,
        determinant_shape_reduction_verified: true,
        original_saturated_generators_reduce_to_zero: true,
        transformed_generators_have_membership_traces: true,
        ideal_equality_certified: true,
        prime_field_projection_bijective: true,
        every_saturated_solution_replays: true,
        direct_seven_variable_groebner_executed: false,
        varying_field_asymptotic_execution_complete: false,
        exponent_improvement_established: false,
        novel_algorithm_established: false,
        deterministic_transcript_sha256: transcript,
        counters: budget.counters,
        scope: "bounded ideal-level Jacobian saturation derived from a replayed BigUint shape certificate; no direct seven-variable Groebner execution, varying-field result, or exponent claim",
    })
}

/// Deterministically replay an ideal-level saturation certificate.  Equality
/// covers every factor, cofactor, transformed generator, rational point,
/// counter, and transcript digest in the artifact.
#[allow(clippy::too_many_arguments)]
pub fn verify_big_saturation_shape_certificate(
    prime: &CertifiedBigPrime,
    unsaturated_equations: &[BigSparsePolynomial],
    determinant: &BigSparsePolynomial,
    committed_saturated_equations: &[BigSparsePolynomial],
    unsaturated_certificate: &BigGroebnerSolveCertificate,
    groebner_limits: &BigGroebnerLimits,
    limits: &BigSaturationShapeLimits,
    certificate: &BigSaturationShapeCertificate,
) -> ShapeResult<()> {
    let replay = certify_big_saturation_via_shape(
        prime,
        unsaturated_equations,
        determinant,
        committed_saturated_equations,
        unsaturated_certificate,
        groebner_limits,
        limits,
    )?;
    if &replay != certificate {
        return Err(BigSaturationShapeError::ArithmeticFailure(
            "deterministic saturation certificate replay differs",
        ));
    }
    Ok(())
}

fn build_appended_saturation(
    prime: &CertifiedBigPrime,
    equations: &[BigSparsePolynomial],
    determinant: &BigSparsePolynomial,
    budget: &mut Budget<'_>,
) -> ShapeResult<Vec<BigSparsePolynomial>> {
    let variables = determinant.variables();
    let mut result = equations
        .iter()
        .map(|polynomial| lift_append_z(prime, polynomial))
        .collect::<ShapeResult<Vec<_>>>()?;
    let lifted_determinant = lift_append_z(prime, determinant)?;
    let z = BigSparsePolynomial::variable(prime, variables + 1, variables)?;
    let product = sparse_mul(prime, &z, &lifted_determinant, budget)?;
    let one = BigSparsePolynomial::constant(prime, variables + 1, BigUint::one());
    result.push(product.sub(&one)?);
    Ok(result)
}

fn lift_append_z(
    prime: &CertifiedBigPrime,
    polynomial: &BigSparsePolynomial,
) -> ShapeResult<BigSparsePolynomial> {
    let variables =
        polynomial
            .variables()
            .checked_add(1)
            .ok_or(BigSaturationShapeError::ResourceLimit(
                "saturation variables",
            ))?;
    Ok(BigSparsePolynomial::from_terms(
        prime,
        variables,
        polynomial.terms().iter().map(|(monomial, coefficient)| {
            let mut lifted = monomial.clone();
            lifted.push(0);
            (lifted, coefficient.clone())
        }),
    )?)
}

fn sparse_mul(
    prime: &CertifiedBigPrime,
    left: &BigSparsePolynomial,
    right: &BigSparsePolynomial,
    budget: &mut Budget<'_>,
) -> ShapeResult<BigSparsePolynomial> {
    if left.modulus() != right.modulus() || left.variables() != right.variables() {
        return Err(BigSaturationShapeError::IncompatiblePolynomialRings);
    }
    let products = left.terms().len().checked_mul(right.terms().len()).ok_or(
        BigSaturationShapeError::ResourceLimit("shape reduction term products"),
    )?;
    if products > budget.limits.maximum_transformed_basis_terms {
        return Err(BigSaturationShapeError::ResourceLimit(
            "sparse multiplication products",
        ));
    }
    budget.charge_shape_products(products)?;
    let mut terms = Vec::with_capacity(products.min(budget.limits.maximum_transformed_basis_terms));
    for (left_monomial, left_coefficient) in left.terms() {
        for (right_monomial, right_coefficient) in right.terms() {
            let monomial = left_monomial
                .iter()
                .zip(right_monomial)
                .map(|(&left_exponent, &right_exponent)| {
                    left_exponent
                        .checked_add(right_exponent)
                        .ok_or(BigSaturationShapeError::ResourceLimit("sparse exponent"))
                })
                .collect::<ShapeResult<BigMonomial>>()?;
            terms.push((
                monomial,
                mul_mod(left_coefficient, right_coefficient, prime.modulus()),
            ));
        }
    }
    Ok(BigSparsePolynomial::from_terms(
        prime,
        left.variables(),
        terms,
    )?)
}

fn parse_shape_basis(
    basis: &[BigSparsePolynomial],
    variables: usize,
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<ShapeData> {
    if basis.len() != variables {
        return Err(BigSaturationShapeError::InvalidShapeCertificate(
            "the lex basis does not have shape-basis cardinality",
        ));
    }
    let last = variables - 1;
    let mut modulus_polynomial = None;
    let mut graphs = vec![None; last];
    for polynomial in basis {
        if polynomial.modulus() != modulus || polynomial.variables() != variables {
            return Err(BigSaturationShapeError::IncompatiblePolynomialRings);
        }
        if let Some(univariate) = polynomial_in_variable(polynomial, last) {
            if uni_degree(&univariate) == 0 || modulus_polynomial.replace(univariate).is_some() {
                return Err(BigSaturationShapeError::InvalidShapeCertificate(
                    "the shape basis has a missing or duplicate univariate modulus",
                ));
            }
            continue;
        }
        let mut matched = None;
        for variable in 0..last {
            let mut coordinate = vec![0_u16; variables];
            coordinate[variable] = 1;
            if polynomial.terms().get(&coordinate) == Some(&BigUint::one())
                && polynomial.terms().iter().all(|(monomial, _)| {
                    monomial == &coordinate
                        || monomial
                            .iter()
                            .enumerate()
                            .all(|(index, &exponent)| index == last || exponent == 0)
                })
            {
                matched = Some(variable);
                break;
            }
        }
        let variable = matched.ok_or(BigSaturationShapeError::InvalidShapeCertificate(
            "a lex-basis polynomial is not a shape graph",
        ))?;
        if graphs[variable].is_some() {
            return Err(BigSaturationShapeError::InvalidShapeCertificate(
                "a shape graph coordinate is duplicated",
            ));
        }
        let mut graph = Vec::new();
        for (monomial, coefficient) in polynomial.terms() {
            if monomial[variable] == 1
                && monomial
                    .iter()
                    .enumerate()
                    .all(|(index, &exponent)| index == variable || exponent == 0)
            {
                continue;
            }
            let degree = usize::from(monomial[last]);
            if graph.len() <= degree {
                graph.resize(degree + 1, BigUint::zero());
            }
            graph[degree] = neg_mod(coefficient, modulus);
        }
        let graph = uni_trim(graph);
        budget.observe_uni(&graph)?;
        graphs[variable] = Some(graph);
    }
    let modulus_polynomial = uni_monic(
        modulus_polynomial.ok_or(BigSaturationShapeError::InvalidShapeCertificate(
            "the shape modulus is missing",
        ))?,
        modulus,
    )?;
    budget.observe_uni(&modulus_polynomial)?;
    if modulus_polynomial.last() != Some(&BigUint::one()) {
        return Err(BigSaturationShapeError::InvalidShapeCertificate(
            "the shape modulus is not monic",
        ));
    }
    Ok(ShapeData {
        modulus_polynomial,
        graphs: graphs.into_iter().collect::<Option<Vec<_>>>().ok_or(
            BigSaturationShapeError::InvalidShapeCertificate("a shape graph coordinate is missing"),
        )?,
    })
}

fn polynomial_in_variable(
    polynomial: &BigSparsePolynomial,
    variable: usize,
) -> Option<UniPolynomial> {
    let mut coefficients = Vec::new();
    for (monomial, coefficient) in polynomial.terms() {
        if monomial
            .iter()
            .enumerate()
            .any(|(index, &exponent)| index != variable && exponent != 0)
        {
            return None;
        }
        let degree = usize::from(monomial[variable]);
        if coefficients.len() <= degree {
            coefficients.resize(degree + 1, BigUint::zero());
        }
        coefficients[degree] = coefficient.clone();
    }
    Some(uni_trim(coefficients))
}

fn reduce_through_shape(
    polynomial: &BigSparsePolynomial,
    graphs: &[UniPolynomial],
    z_value: Option<&UniPolynomial>,
    modulus_polynomial: &[BigUint],
    shape_variable: usize,
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<UniPolynomial> {
    if uni_degree(modulus_polynomial) == 0 {
        return Ok(Vec::new());
    }
    let expected_variables = graphs.len() + 1 + usize::from(z_value.is_some());
    if polynomial.variables() != expected_variables || shape_variable != graphs.len() {
        return Err(BigSaturationShapeError::IncompatiblePolynomialRings);
    }
    let mut result = Vec::new();
    for (monomial, coefficient) in polynomial.terms() {
        let mut term = vec![coefficient.clone()];
        for (variable, graph) in graphs.iter().enumerate() {
            let power = uni_pow_mod_small(
                graph,
                usize::from(monomial[variable]),
                modulus_polynomial,
                modulus,
                budget,
            )?;
            budget.charge_shape_products(term.len().saturating_mul(power.len()))?;
            term = uni_mul_mod(&term, &power, modulus_polynomial, modulus, budget)?;
        }
        let t_power_terms = usize::from(monomial[shape_variable])
            .checked_add(1)
            .ok_or(BigSaturationShapeError::ResourceLimit("univariate terms"))?;
        if t_power_terms > budget.limits.maximum_univariate_terms {
            return Err(BigSaturationShapeError::ResourceLimit("univariate terms"));
        }
        let mut t_power = vec![BigUint::zero(); t_power_terms];
        t_power[usize::from(monomial[shape_variable])] = BigUint::one();
        budget.charge_shape_products(term.len().saturating_mul(t_power.len()))?;
        term = uni_mul_mod(&term, &t_power, modulus_polynomial, modulus, budget)?;
        if let Some(z_value) = z_value {
            let z_index = polynomial.variables() - 1;
            let power = uni_pow_mod_small(
                z_value,
                usize::from(monomial[z_index]),
                modulus_polynomial,
                modulus,
                budget,
            )?;
            budget.charge_shape_products(term.len().saturating_mul(power.len()))?;
            term = uni_mul_mod(&term, &power, modulus_polynomial, modulus, budget)?;
        }
        result = uni_add(&result, &term, modulus);
        budget.observe_uni(&result)?;
    }
    uni_remainder(result, modulus_polynomial, modulus, budget)
}

fn gcd_infinity(
    modulus_polynomial: UniPolynomial,
    delta: &[BigUint],
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<(Vec<UniPolynomial>, UniPolynomial)> {
    let mut current = uni_monic(modulus_polynomial, modulus)?;
    let mut sequence = vec![current.clone()];
    loop {
        if budget.counters.gcd_iterations as usize >= budget.limits.maximum_gcd_iterations {
            return Err(BigSaturationShapeError::ResourceLimit(
                "gcd-infinity iterations",
            ));
        }
        budget.counters.gcd_iterations += 1;
        let divisor = uni_gcd(current.clone(), delta.to_vec(), modulus, budget)?;
        if uni_degree(&divisor) == 0 {
            break;
        }
        let next = uni_exact_quotient(current, &divisor, modulus, budget)?;
        if next == *sequence.last().expect("the sequence is initialized") {
            return Err(BigSaturationShapeError::ArithmeticFailure(
                "gcd-infinity did not decrease the modulus",
            ));
        }
        current = uni_monic(next, modulus)?;
        sequence.push(current.clone());
        budget.counters.saturation_iterations += 1;
    }
    Ok((sequence, current))
}

fn find_saturation_power(
    delta: &[BigUint],
    removed: &[BigUint],
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<(usize, UniPolynomial)> {
    if uni_degree(removed) == 0 {
        return Ok((0, vec![BigUint::one()]));
    }
    let mut power = vec![BigUint::one()];
    for exponent in 1..=budget.limits.maximum_saturation_exponent {
        power = uni_mul(&power, delta, modulus, budget)?;
        let (quotient, remainder) = uni_div_rem(power.clone(), removed, modulus, budget)?;
        if remainder.is_empty() {
            return Ok((exponent, quotient));
        }
    }
    Err(BigSaturationShapeError::ResourceLimit(
        "saturation exponent",
    ))
}

#[allow(clippy::too_many_arguments)]
fn build_cofactor_trace(
    g: &[BigUint],
    delta: &[BigUint],
    kept: &[BigUint],
    delta_power_over_removed: &[BigUint],
    saturation_exponent: usize,
    bezout_delta: &[BigUint],
    bezout_kept: &[BigUint],
    inverse: &[BigUint],
    inverse_reduction_cofactor: &[BigUint],
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<SaturationCofactorTrace> {
    let z_exponent = u16::try_from(saturation_exponent)
        .map_err(|_| BigSaturationShapeError::ResourceLimit("bivariate saturation exponent"))?;
    let keep_from_g = BiPolynomial::from_uni(delta_power_over_removed, z_exponent)?;
    let z_delta = BiPolynomial::from_uni(delta, 1)?;
    let constraint = z_delta.sub(&BiPolynomial::one(), modulus, budget)?;
    let mut geometric_sum = BiPolynomial::zero();
    let mut power = BiPolynomial::one();
    for _ in 0..saturation_exponent {
        geometric_sum = geometric_sum.add(&power, modulus, budget)?;
        power = power.mul(&z_delta, modulus, budget)?;
    }
    let keep_from_constraint = BiPolynomial::from_uni(kept, 0)?
        .mul(&geometric_sum, modulus, budget)?
        .neg(modulus);
    let keep_replay = keep_from_g
        .mul(&BiPolynomial::from_uni(g, 0)?, modulus, budget)?
        .add(
            &keep_from_constraint.mul(&constraint, modulus, budget)?,
            modulus,
            budget,
        )?;
    let expected_keep = BiPolynomial::from_uni(kept, 0)?;
    if keep_replay != expected_keep {
        return Err(BigSaturationShapeError::ArithmeticFailure(
            "the g_keep cofactor identity did not replay",
        ));
    }

    let z_bezout_kept = BiPolynomial::from_uni(bezout_kept, 1)?;
    let inverse_reduction = BiPolynomial::from_uni(inverse_reduction_cofactor, 0)?;
    let inverse_from_g = z_bezout_kept
        .add(&inverse_reduction, modulus, budget)?
        .mul(&keep_from_g, modulus, budget)?;
    let inverse_from_constraint = BiPolynomial::from_uni(bezout_delta, 0)?.add(
        &z_bezout_kept
            .add(&inverse_reduction, modulus, budget)?
            .mul(&keep_from_constraint, modulus, budget)?,
        modulus,
        budget,
    )?;
    let inverse_replay = inverse_from_g
        .mul(&BiPolynomial::from_uni(g, 0)?, modulus, budget)?
        .add(
            &inverse_from_constraint.mul(&constraint, modulus, budget)?,
            modulus,
            budget,
        )?;
    let mut expected_inverse = BiPolynomial::from_uni(inverse, 0)?.neg(modulus);
    expected_inverse.add_term([0, 1], BigUint::one(), modulus);
    budget.observe_bi(&expected_inverse)?;
    if inverse_replay != expected_inverse {
        return Err(BigSaturationShapeError::ArithmeticFailure(
            "the inverse-coordinate cofactor identity did not replay",
        ));
    }

    Ok(SaturationCofactorTrace {
        keep_from_g: keep_from_g.public(),
        keep_from_constraint: keep_from_constraint.public(),
        inverse_from_g: inverse_from_g.public(),
        inverse_from_constraint: inverse_from_constraint.public(),
        keep_membership_identity_verified: true,
        inverse_membership_identity_verified: true,
    })
}

fn build_transformed_basis(
    prime: &CertifiedBigPrime,
    variables: usize,
    reduced_graphs: &[UniPolynomial],
    kept: &[BigUint],
    inverse: &[BigUint],
    limits: &BigSaturationShapeLimits,
    budget: &mut Budget<'_>,
) -> ShapeResult<Vec<BigSparsePolynomial>> {
    let lifted_variables = variables + 1;
    if uni_degree(kept) == 0 {
        if limits.maximum_transformed_basis_terms == 0 {
            return Err(BigSaturationShapeError::ResourceLimit(
                "transformed basis terms",
            ));
        }
        budget.counters.transformed_basis_terms = 1;
        return Ok(vec![BigSparsePolynomial::constant(
            prime,
            lifted_variables,
            BigUint::one(),
        )]);
    }
    if reduced_graphs.len() + 1 != variables {
        return Err(BigSaturationShapeError::InvalidShapeCertificate(
            "the reduced graph arity is wrong",
        ));
    }
    let shape_variable = variables - 1;
    let mut basis = Vec::with_capacity(variables + 1);
    for (variable, graph) in reduced_graphs.iter().enumerate() {
        let mut terms = Vec::with_capacity(graph.len() + 1);
        let mut coordinate = vec![0_u16; lifted_variables];
        coordinate[variable] = 1;
        terms.push((coordinate, BigUint::one()));
        append_univariate_terms(
            &mut terms,
            graph,
            lifted_variables,
            shape_variable,
            true,
            prime.modulus(),
        )?;
        basis.push(BigSparsePolynomial::from_terms(
            prime,
            lifted_variables,
            terms,
        )?);
    }
    basis.push(univariate_to_sparse(
        prime,
        kept,
        lifted_variables,
        shape_variable,
    )?);
    let mut inverse_terms = Vec::with_capacity(inverse.len() + 1);
    let mut z = vec![0_u16; lifted_variables];
    z[variables] = 1;
    inverse_terms.push((z, BigUint::one()));
    append_univariate_terms(
        &mut inverse_terms,
        inverse,
        lifted_variables,
        shape_variable,
        true,
        prime.modulus(),
    )?;
    basis.push(BigSparsePolynomial::from_terms(
        prime,
        lifted_variables,
        inverse_terms,
    )?);
    let total_terms = basis.iter().try_fold(0_usize, |sum, polynomial| {
        sum.checked_add(polynomial.terms().len())
            .ok_or(BigSaturationShapeError::ResourceLimit(
                "transformed basis terms",
            ))
    })?;
    if total_terms > limits.maximum_transformed_basis_terms {
        return Err(BigSaturationShapeError::ResourceLimit(
            "transformed basis terms",
        ));
    }
    budget.counters.transformed_basis_terms = total_terms;
    Ok(basis)
}

fn append_univariate_terms(
    output: &mut Vec<(BigMonomial, BigUint)>,
    polynomial: &[BigUint],
    variables: usize,
    variable: usize,
    negate: bool,
    modulus: &BigUint,
) -> ShapeResult<()> {
    for (degree, coefficient) in polynomial.iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let mut monomial = vec![0_u16; variables];
        monomial[variable] = u16::try_from(degree)
            .map_err(|_| BigSaturationShapeError::ResourceLimit("transformed basis exponent"))?;
        output.push((
            monomial,
            if negate {
                neg_mod(coefficient, modulus)
            } else {
                coefficient.clone()
            },
        ));
    }
    Ok(())
}

fn univariate_to_sparse(
    prime: &CertifiedBigPrime,
    polynomial: &[BigUint],
    variables: usize,
    variable: usize,
) -> ShapeResult<BigSparsePolynomial> {
    let mut terms = Vec::with_capacity(polynomial.len());
    append_univariate_terms(
        &mut terms,
        polynomial,
        variables,
        variable,
        false,
        prime.modulus(),
    )?;
    Ok(BigSparsePolynomial::from_terms(prime, variables, terms)?)
}

fn uni_trim(mut polynomial: UniPolynomial) -> UniPolynomial {
    while polynomial.last().is_some_and(BigUint::is_zero) {
        polynomial.pop();
    }
    polynomial
}

fn uni_degree(polynomial: &[BigUint]) -> usize {
    polynomial.len().saturating_sub(1)
}

fn uni_add(left: &[BigUint], right: &[BigUint], modulus: &BigUint) -> UniPolynomial {
    let mut result = vec![BigUint::zero(); left.len().max(right.len())];
    for (index, coefficient) in result.iter_mut().enumerate() {
        *coefficient = add_mod(
            left.get(index).unwrap_or(&BigUint::zero()),
            right.get(index).unwrap_or(&BigUint::zero()),
            modulus,
        );
    }
    uni_trim(result)
}

fn uni_sub(left: &[BigUint], right: &[BigUint], modulus: &BigUint) -> UniPolynomial {
    let mut result = vec![BigUint::zero(); left.len().max(right.len())];
    for (index, coefficient) in result.iter_mut().enumerate() {
        *coefficient = sub_mod(
            left.get(index).unwrap_or(&BigUint::zero()),
            right.get(index).unwrap_or(&BigUint::zero()),
            modulus,
        );
    }
    uni_trim(result)
}

fn uni_mul(
    left: &[BigUint],
    right: &[BigUint],
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<UniPolynomial> {
    if left.is_empty() || right.is_empty() {
        return Ok(Vec::new());
    }
    budget.charge_uni_products(left.len(), right.len())?;
    let length = left
        .len()
        .checked_add(right.len())
        .and_then(|value| value.checked_sub(1))
        .ok_or(BigSaturationShapeError::ResourceLimit("univariate terms"))?;
    if length > budget.limits.maximum_univariate_terms {
        return Err(BigSaturationShapeError::ResourceLimit("univariate terms"));
    }
    let mut result = vec![BigUint::zero(); length];
    for (left_index, left_coefficient) in left.iter().enumerate() {
        for (right_index, right_coefficient) in right.iter().enumerate() {
            result[left_index + right_index] = add_mod(
                &result[left_index + right_index],
                &mul_mod(left_coefficient, right_coefficient, modulus),
                modulus,
            );
        }
    }
    let result = uni_trim(result);
    budget.observe_uni(&result)?;
    Ok(result)
}

fn uni_div_rem(
    mut dividend: UniPolynomial,
    divisor: &[BigUint],
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<(UniPolynomial, UniPolynomial)> {
    let divisor = uni_trim(divisor.to_vec());
    if divisor.is_empty() {
        return Err(BigSaturationShapeError::ArithmeticFailure(
            "division by the zero polynomial",
        ));
    }
    dividend = uni_trim(dividend);
    if dividend.len() < divisor.len() {
        return Ok((Vec::new(), dividend));
    }
    let mut quotient = vec![BigUint::zero(); dividend.len() - divisor.len() + 1];
    let inverse_leading = inverse_mod(
        divisor
            .last()
            .expect("the divisor was checked to be nonzero"),
        modulus,
    )?;
    while !dividend.is_empty() && dividend.len() >= divisor.len() {
        budget.charge_division_step()?;
        let shift = dividend.len() - divisor.len();
        let scalar = mul_mod(
            dividend
                .last()
                .expect("the dividend is nonzero in the loop"),
            &inverse_leading,
            modulus,
        );
        quotient[shift] = scalar.clone();
        for (index, coefficient) in divisor.iter().enumerate() {
            dividend[index + shift] = sub_mod(
                &dividend[index + shift],
                &mul_mod(&scalar, coefficient, modulus),
                modulus,
            );
        }
        dividend = uni_trim(dividend);
    }
    Ok((uni_trim(quotient), dividend))
}

fn uni_remainder(
    dividend: UniPolynomial,
    divisor: &[BigUint],
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<UniPolynomial> {
    Ok(uni_div_rem(dividend, divisor, modulus, budget)?.1)
}

fn uni_exact_quotient(
    dividend: UniPolynomial,
    divisor: &[BigUint],
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<UniPolynomial> {
    let (quotient, remainder) = uni_div_rem(dividend, divisor, modulus, budget)?;
    if !remainder.is_empty() {
        return Err(BigSaturationShapeError::ArithmeticFailure(
            "an exact quotient left a nonzero remainder",
        ));
    }
    Ok(quotient)
}

fn uni_monic(polynomial: UniPolynomial, modulus: &BigUint) -> ShapeResult<UniPolynomial> {
    let polynomial = uni_trim(polynomial);
    let Some(leading) = polynomial.last() else {
        return Ok(Vec::new());
    };
    let inverse = inverse_mod(leading, modulus)?;
    Ok(polynomial
        .into_iter()
        .map(|coefficient| mul_mod(&coefficient, &inverse, modulus))
        .collect())
}

fn uni_gcd(
    mut left: UniPolynomial,
    mut right: UniPolynomial,
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<UniPolynomial> {
    left = uni_trim(left);
    right = uni_trim(right);
    while !right.is_empty() {
        let remainder = uni_remainder(left, &right, modulus, budget)?;
        left = right;
        right = remainder;
    }
    uni_monic(left, modulus)
}

fn uni_extended_gcd(
    mut old_r: UniPolynomial,
    mut r: UniPolynomial,
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<(UniPolynomial, UniPolynomial, UniPolynomial)> {
    let mut old_s = vec![BigUint::one()];
    let mut s = Vec::new();
    let mut old_t = Vec::new();
    let mut t = vec![BigUint::one()];
    while !r.is_empty() {
        let (quotient, remainder) = uni_div_rem(old_r, &r, modulus, budget)?;
        old_r = r;
        r = remainder;
        let next_s = uni_sub(&old_s, &uni_mul(&quotient, &s, modulus, budget)?, modulus);
        old_s = s;
        s = next_s;
        let next_t = uni_sub(&old_t, &uni_mul(&quotient, &t, modulus, budget)?, modulus);
        old_t = t;
        t = next_t;
    }
    let leading = old_r
        .last()
        .ok_or(BigSaturationShapeError::ArithmeticFailure(
            "extended gcd of two zero polynomials",
        ))?;
    let scale = inverse_mod(leading, modulus)?;
    Ok((
        old_s
            .into_iter()
            .map(|coefficient| mul_mod(&coefficient, &scale, modulus))
            .collect(),
        old_t
            .into_iter()
            .map(|coefficient| mul_mod(&coefficient, &scale, modulus))
            .collect(),
        old_r
            .into_iter()
            .map(|coefficient| mul_mod(&coefficient, &scale, modulus))
            .collect(),
    ))
}

fn uni_pow(
    base: &[BigUint],
    mut exponent: usize,
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<UniPolynomial> {
    let mut result = vec![BigUint::one()];
    let mut power = base.to_vec();
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = uni_mul(&result, &power, modulus, budget)?;
        }
        exponent >>= 1;
        if exponent != 0 {
            power = uni_mul(&power, &power, modulus, budget)?;
        }
    }
    Ok(result)
}

fn uni_mul_mod(
    left: &[BigUint],
    right: &[BigUint],
    modulus_polynomial: &[BigUint],
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<UniPolynomial> {
    let product = uni_mul(left, right, modulus, budget)?;
    uni_remainder(product, modulus_polynomial, modulus, budget)
}

fn uni_pow_mod_small(
    base: &[BigUint],
    mut exponent: usize,
    modulus_polynomial: &[BigUint],
    modulus: &BigUint,
    budget: &mut Budget<'_>,
) -> ShapeResult<UniPolynomial> {
    let mut result = vec![BigUint::one()];
    let mut power = uni_remainder(base.to_vec(), modulus_polynomial, modulus, budget)?;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = uni_mul_mod(&result, &power, modulus_polynomial, modulus, budget)?;
        }
        exponent >>= 1;
        if exponent != 0 {
            power = uni_mul_mod(&power, &power, modulus_polynomial, modulus, budget)?;
        }
    }
    Ok(result)
}

fn uni_evaluate(polynomial: &[BigUint], value: &BigUint, modulus: &BigUint) -> BigUint {
    polynomial
        .iter()
        .rev()
        .fold(BigUint::zero(), |accumulator, coefficient| {
            add_mod(&mul_mod(&accumulator, value, modulus), coefficient, modulus)
        })
}

fn inverse_mod(value: &BigUint, modulus: &BigUint) -> ShapeResult<BigUint> {
    if value.is_zero() {
        return Err(BigSaturationShapeError::ArithmeticFailure(
            "attempted to invert zero",
        ));
    }
    Ok(value.modpow(&(modulus - BigUint::from(2_u8)), modulus))
}

fn add_mod(left: &BigUint, right: &BigUint, modulus: &BigUint) -> BigUint {
    (left + right) % modulus
}

fn sub_mod(left: &BigUint, right: &BigUint, modulus: &BigUint) -> BigUint {
    let left = left % modulus;
    let right = right % modulus;
    if left >= right {
        left - right
    } else {
        modulus - (right - left)
    }
}

fn neg_mod(value: &BigUint, modulus: &BigUint) -> BigUint {
    let value = value % modulus;
    if value.is_zero() {
        BigUint::zero()
    } else {
        modulus - value
    }
}

fn mul_mod(left: &BigUint, right: &BigUint, modulus: &BigUint) -> BigUint {
    (left * right) % modulus
}

#[allow(clippy::too_many_arguments)]
fn saturation_transcript(
    prime: &CertifiedBigPrime,
    unsaturated: &[BigSparsePolynomial],
    determinant: &BigSparsePolynomial,
    committed: &[BigSparsePolynomial],
    solver: &BigGroebnerSolveCertificate,
    limits: &BigSaturationShapeLimits,
    shape: &ShapeData,
    delta: &[BigUint],
    kept: &[BigUint],
    removed: &[BigUint],
    saturation_exponent: usize,
    inverse: &[BigUint],
    transformed: &[BigSparsePolynomial],
    solutions: &[Vec<BigUint>],
) -> String {
    let mut hasher = Sha256::new();
    hasher.update(b"subq-big-saturation-shape-v1\0");
    hash_big(&mut hasher, prime.modulus());
    hash_u64(&mut hasher, unsaturated.len() as u64);
    for polynomial in unsaturated {
        hash_polynomial(&mut hasher, polynomial);
    }
    hash_polynomial(&mut hasher, determinant);
    hash_u64(&mut hasher, committed.len() as u64);
    for polynomial in committed {
        hash_polynomial(&mut hasher, polynomial);
    }
    hash_bytes(
        &mut hasher,
        solver.deterministic_transcript_sha256.as_bytes(),
    );
    for value in [
        limits.maximum_modulus_bits,
        limits.maximum_variables as u64,
        limits.maximum_univariate_degree as u64,
        limits.maximum_univariate_terms as u64,
        limits.maximum_univariate_term_products,
        limits.maximum_univariate_division_steps,
        limits.maximum_gcd_iterations as u64,
        limits.maximum_saturation_exponent as u64,
        limits.maximum_bivariate_terms as u64,
        limits.maximum_bivariate_term_products,
        limits.maximum_shape_reduction_term_products,
        limits.maximum_transformed_basis_terms as u64,
        limits.maximum_solutions as u64,
    ] {
        hash_u64(&mut hasher, value);
    }
    for polynomial in [&shape.modulus_polynomial, delta, kept, removed, inverse] {
        hash_uni(&mut hasher, polynomial);
    }
    hash_u64(&mut hasher, saturation_exponent as u64);
    for graph in &shape.graphs {
        hash_uni(&mut hasher, graph);
    }
    for polynomial in transformed {
        hash_polynomial(&mut hasher, polynomial);
    }
    hash_u64(&mut hasher, solutions.len() as u64);
    for solution in solutions {
        hash_u64(&mut hasher, solution.len() as u64);
        for coordinate in solution {
            hash_big(&mut hasher, coordinate);
        }
    }
    let digest = hasher.finalize();
    let mut encoded = String::with_capacity(digest.len() * 2);
    for byte in digest {
        write!(&mut encoded, "{byte:02x}").expect("writing to a String cannot fail");
    }
    encoded
}

fn hash_u64(hasher: &mut Sha256, value: u64) {
    hasher.update(value.to_be_bytes());
}

fn hash_bytes(hasher: &mut Sha256, bytes: &[u8]) {
    hash_u64(hasher, bytes.len() as u64);
    hasher.update(bytes);
}

fn hash_big(hasher: &mut Sha256, value: &BigUint) {
    hash_bytes(hasher, &value.to_bytes_be());
}

fn hash_uni(hasher: &mut Sha256, polynomial: &[BigUint]) {
    hash_u64(hasher, polynomial.len() as u64);
    for coefficient in polynomial {
        hash_big(hasher, coefficient);
    }
}

fn hash_polynomial(hasher: &mut Sha256, polynomial: &BigSparsePolynomial) {
    hash_big(hasher, polynomial.modulus());
    hash_u64(hasher, polynomial.variables() as u64);
    hash_u64(hasher, polynomial.terms().len() as u64);
    for (monomial, coefficient) in polynomial.terms() {
        hash_u64(hasher, monomial.len() as u64);
        for &exponent in monomial {
            hash_u64(hasher, u64::from(exponent));
        }
        hash_big(hasher, coefficient);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::subq_big_groebner::solve_big_prime_field_system;
    use crate::subq_rr_big_compiler::{PrattCertificate, PrattFactor};

    fn factor(exponent: u32, certificate: PrattCertificate) -> PrattFactor {
        PrattFactor {
            exponent,
            certificate: Box::new(certificate),
        }
    }

    fn certificate_for_three() -> PrattCertificate {
        PrattCertificate {
            candidate: BigUint::from(3_u8),
            witness: BigUint::from(2_u8),
            factors: vec![factor(1, PrattCertificate::two())],
        }
    }

    fn certificate_for_seven() -> PrattCertificate {
        PrattCertificate {
            candidate: BigUint::from(7_u8),
            witness: BigUint::from(3_u8),
            factors: vec![
                factor(1, PrattCertificate::two()),
                factor(1, certificate_for_three()),
            ],
        }
    }

    fn wide_prime() -> CertifiedBigPrime {
        PrattCertificate {
            candidate: BigUint::parse_bytes(b"7145929705339707732730866756067132440577", 10)
                .expect("the fixed wide prime is valid decimal"),
            witness: BigUint::from(5_u8),
            factors: vec![
                factor(128, PrattCertificate::two()),
                factor(1, certificate_for_three()),
                factor(1, certificate_for_seven()),
            ],
        }
        .verify()
        .expect("the fixed wide Pratt certificate verifies")
    }

    fn fixture(
        prime: &CertifiedBigPrime,
    ) -> (
        Vec<BigSparsePolynomial>,
        BigSparsePolynomial,
        Vec<BigSparsePolynomial>,
    ) {
        let modulus = prime.modulus();
        // f=x^2(x-1)=x^3-x^2; Delta=f'=3x^2-2x.
        let f = BigSparsePolynomial::from_terms(
            prime,
            1,
            [
                (vec![3], BigUint::one()),
                (vec![2], modulus - BigUint::one()),
            ],
        )
        .unwrap();
        let determinant = BigSparsePolynomial::from_terms(
            prime,
            1,
            [
                (vec![2], BigUint::from(3_u8)),
                (vec![1], modulus - BigUint::from(2_u8)),
            ],
        )
        .unwrap();
        let saturation_limits = BigSaturationShapeLimits::default();
        let mut budget = Budget::new(&saturation_limits);
        let saturated =
            build_appended_saturation(prime, std::slice::from_ref(&f), &determinant, &mut budget)
                .unwrap();
        (vec![f], determinant, saturated)
    }

    #[test]
    fn wide_shape_saturation_removes_the_double_singular_root() {
        let prime = wide_prime();
        let (equations, determinant, saturated) = fixture(&prime);
        let groebner_limits = BigGroebnerLimits::default();
        let solve = solve_big_prime_field_system(&prime, &equations, &groebner_limits).unwrap();
        let certificate = certify_big_saturation_via_shape(
            &prime,
            &equations,
            &determinant,
            &saturated,
            &solve,
            &groebner_limits,
            &BigSaturationShapeLimits::default(),
        )
        .unwrap();

        assert_eq!(certificate.modulus_bits, 133);
        assert_eq!(certificate.saturation_exponent, 2);
        assert_eq!(
            certificate.kept_shape_modulus,
            vec![prime.modulus() - BigUint::one(), BigUint::one()]
        );
        assert_eq!(
            certificate.removed_shape_factor,
            vec![BigUint::zero(), BigUint::zero(), BigUint::one()]
        );
        assert_eq!(certificate.inverse_modulo_kept_factor, vec![BigUint::one()]);
        assert_eq!(
            certificate.saturated_solutions,
            vec![vec![BigUint::one(), BigUint::one()]]
        );
        assert!(certificate.ideal_equality_certified);
        assert!(certificate.cofactor_trace.keep_membership_identity_verified);
        assert!(
            certificate
                .cofactor_trace
                .inverse_membership_identity_verified
        );
        assert!(!certificate.direct_seven_variable_groebner_executed);
        assert!(!certificate.varying_field_asymptotic_execution_complete);
        assert!(!certificate.exponent_improvement_established);
        assert!(!certificate.novel_algorithm_established);
        verify_big_saturation_shape_certificate(
            &prime,
            &equations,
            &determinant,
            &saturated,
            &solve,
            &groebner_limits,
            &BigSaturationShapeLimits::default(),
            &certificate,
        )
        .unwrap();
    }

    #[test]
    fn saturation_exponent_cap_fails_closed() {
        let prime = wide_prime();
        let (equations, determinant, saturated) = fixture(&prime);
        let groebner_limits = BigGroebnerLimits::default();
        let solve = solve_big_prime_field_system(&prime, &equations, &groebner_limits).unwrap();
        let limits = BigSaturationShapeLimits {
            maximum_saturation_exponent: 1,
            ..BigSaturationShapeLimits::default()
        };
        assert_eq!(
            certify_big_saturation_via_shape(
                &prime,
                &equations,
                &determinant,
                &saturated,
                &solve,
                &groebner_limits,
                &limits,
            ),
            Err(BigSaturationShapeError::ResourceLimit(
                "saturation exponent"
            ))
        );
    }

    #[test]
    fn committed_constraint_mutation_is_rejected() {
        let prime = wide_prime();
        let (equations, determinant, mut saturated) = fixture(&prime);
        let groebner_limits = BigGroebnerLimits::default();
        let solve = solve_big_prime_field_system(&prime, &equations, &groebner_limits).unwrap();
        saturated.pop();
        saturated.push(BigSparsePolynomial::constant(&prime, 2, BigUint::one()));
        assert!(matches!(
            certify_big_saturation_via_shape(
                &prime,
                &equations,
                &determinant,
                &saturated,
                &solve,
                &groebner_limits,
                &BigSaturationShapeLimits::default(),
            ),
            Err(BigSaturationShapeError::InvalidCommittedSaturation(_))
        ));
    }
}
