//! Bounded arbitrary-precision Groebner solving over certified prime fields.
//!
//! This module is a proof-carrying control component, not an asymptotic
//! algorithm.  It accepts only a modulus that has crossed the recursive Pratt
//! certificate boundary in [`crate::subq_rr_big_compiler`], keeps every field
//! coefficient as a [`BigUint`], constructs a grevlex Groebner basis with
//! exact S-polynomial reduction, and converts the finite quotient algebra to
//! lexicographic shape position for finite-field elimination.  A successful
//! certificate contains both bases,
//! the standard-monomial basis, every rational point, deterministic work
//! counters, and a transcript digest.  [`verify_big_groebner_certificate`]
//! reruns the deterministic construction and compares the complete artifact.
//!
//! Completeness is deliberately narrow: it covers all `F_p` points of a
//! bounded, certified zero-dimensional input ideal over an odd certified
//! prime.  Positive-dimensional systems, resource exhaustion, a failed
//! Frobenius factor split, or a failed replay are errors.  There is no claim
//! here about algebraic-closure points, positive-dimensional decomposition,
//! scalability, or an HECDLP exponent improvement.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::error::Error;
use std::fmt;

use num_bigint::BigUint;
use num_traits::{One, Zero};
use sha2::{Digest, Sha256};

use crate::subq_rr_big_compiler::CertifiedBigPrime;

/// Exponent vector for a sparse monomial.  Variable zero is the highest lex
/// variable.
pub type BigMonomial = Vec<u16>;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum MonomialOrder {
    Lex,
    GradedReverseLex,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum BigGroebnerError {
    EmptySystem,
    CharacteristicTwoUnsupported,
    IncompatiblePolynomialRings,
    InvalidMonomial,
    ExponentOverflow,
    PositiveDimensionalOrUncertified,
    ResourceLimit(&'static str),
    RootFactorizationFailed,
    CertificationFailed(&'static str),
}

impl fmt::Display for BigGroebnerError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptySystem => write!(formatter, "the polynomial system is empty"),
            Self::CharacteristicTwoUnsupported => {
                write!(formatter, "the bounded root splitter requires an odd prime")
            }
            Self::IncompatiblePolynomialRings => {
                write!(formatter, "polynomials belong to incompatible rings")
            }
            Self::InvalidMonomial => write!(formatter, "monomial has the wrong arity"),
            Self::ExponentOverflow => write!(formatter, "monomial exponent overflow"),
            Self::PositiveDimensionalOrUncertified => write!(
                formatter,
                "the leading ideal does not certify a zero-dimensional system"
            ),
            Self::ResourceLimit(name) => write!(formatter, "resource limit exceeded: {name}"),
            Self::RootFactorizationFailed => {
                write!(
                    formatter,
                    "finite-field root factorization did not complete"
                )
            }
            Self::CertificationFailed(name) => {
                write!(formatter, "Groebner certificate replay failed: {name}")
            }
        }
    }
}

impl Error for BigGroebnerError {}

type SolverResult<T> = Result<T, BigGroebnerError>;

/// Solve-wide hard caps.  Counters are shared by grevlex construction, shape
/// conversion, recursive elimination, certification, and root factoring.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BigGroebnerLimits {
    pub maximum_modulus_bits: u64,
    pub maximum_variables: usize,
    pub maximum_input_polynomials: usize,
    pub maximum_basis_polynomials: usize,
    pub maximum_processed_pairs: u64,
    pub maximum_queued_pairs: usize,
    pub maximum_reduction_steps: u64,
    pub maximum_terms_per_polynomial: usize,
    pub maximum_total_basis_terms: usize,
    pub maximum_term_products: u64,
    pub maximum_total_degree: u16,
    pub maximum_standard_monomials: usize,
    pub maximum_matrix_cells: usize,
    pub maximum_linear_algebra_operations: u64,
    pub maximum_solution_branches: usize,
    pub maximum_factor_attempts: u64,
    pub maximum_univariate_power_multiplications: u64,
}

impl Default for BigGroebnerLimits {
    fn default() -> Self {
        Self {
            maximum_modulus_bits: 4_096,
            maximum_variables: 16,
            maximum_input_polynomials: 64,
            maximum_basis_polynomials: 4_096,
            maximum_processed_pairs: 2_000_000,
            maximum_queued_pairs: 2_000_000,
            maximum_reduction_steps: 50_000_000,
            maximum_terms_per_polynomial: 1_000_000,
            maximum_total_basis_terms: 4_000_000,
            maximum_term_products: 100_000_000,
            maximum_total_degree: 4_096,
            maximum_standard_monomials: 4_096,
            maximum_matrix_cells: 1_000_000,
            maximum_linear_algebra_operations: 100_000_000,
            maximum_solution_branches: 1_000_000,
            maximum_factor_attempts: 1_024,
            maximum_univariate_power_multiplications: 1_000_000,
        }
    }
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct BigGroebnerCounters {
    pub buchberger_pairs_processed: u64,
    pub buchberger_product_pairs_skipped: u64,
    pub certification_pairs_processed: u64,
    pub certification_product_pairs_skipped: u64,
    pub polynomial_reduction_steps: u64,
    pub polynomial_term_products: u64,
    pub standard_monomials_enumerated: u64,
    pub elimination_branches: u64,
    pub univariate_power_multiplications: u64,
    pub univariate_factor_attempts: u64,
    pub univariate_factor_splits: u64,
    pub peak_basis_polynomials: usize,
    pub peak_queued_pairs: usize,
    pub peak_polynomial_terms: usize,
    pub peak_total_basis_terms: usize,
    pub peak_matrix_cells: usize,
    pub linear_algebra_operations: u64,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BigSparsePolynomial {
    modulus: BigUint,
    variables: usize,
    terms: BTreeMap<BigMonomial, BigUint>,
}

impl BigSparsePolynomial {
    /// Construct a canonical sparse polynomial.  Duplicate monomials are
    /// combined modulo the certified prime and zero coefficients are removed.
    pub fn from_terms(
        prime: &CertifiedBigPrime,
        variables: usize,
        terms: impl IntoIterator<Item = (BigMonomial, BigUint)>,
    ) -> SolverResult<Self> {
        Self::from_modulus_terms(prime.modulus().clone(), variables, terms)
    }

    pub fn zero(prime: &CertifiedBigPrime, variables: usize) -> Self {
        Self::zero_modulus(prime.modulus().clone(), variables)
    }

    pub fn constant(prime: &CertifiedBigPrime, variables: usize, value: BigUint) -> Self {
        let mut polynomial = Self::zero(prime, variables);
        polynomial.add_term(vec![0; variables], value);
        polynomial
    }

    pub fn variable(
        prime: &CertifiedBigPrime,
        variables: usize,
        index: usize,
    ) -> SolverResult<Self> {
        if index >= variables {
            return Err(BigGroebnerError::InvalidMonomial);
        }
        let mut monomial = vec![0; variables];
        monomial[index] = 1;
        Self::from_terms(prime, variables, [(monomial, BigUint::one())])
    }

    pub fn modulus(&self) -> &BigUint {
        &self.modulus
    }

    pub fn variables(&self) -> usize {
        self.variables
    }

    pub fn terms(&self) -> &BTreeMap<BigMonomial, BigUint> {
        &self.terms
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn is_nonzero_constant(&self) -> bool {
        self.terms.len() == 1
            && self
                .terms
                .first_key_value()
                .is_some_and(|(monomial, coefficient)| {
                    !coefficient.is_zero() && monomial.iter().all(|&exponent| exponent == 0)
                })
    }

    pub fn total_degree(&self) -> u64 {
        self.terms
            .keys()
            .map(|monomial| monomial.iter().map(|&value| u64::from(value)).sum())
            .max()
            .unwrap_or(0)
    }

    pub fn derivative(&self, variable: usize) -> SolverResult<Self> {
        if variable >= self.variables {
            return Err(BigGroebnerError::InvalidMonomial);
        }
        let mut derivative = Self::zero_modulus(self.modulus.clone(), self.variables);
        for (monomial, coefficient) in &self.terms {
            let exponent = monomial[variable];
            if exponent == 0 {
                continue;
            }
            let mut differentiated = monomial.clone();
            differentiated[variable] -= 1;
            derivative.add_term(
                differentiated,
                mul_mod(coefficient, &BigUint::from(exponent), &self.modulus),
            );
        }
        Ok(derivative)
    }

    pub fn add(&self, other: &Self) -> SolverResult<Self> {
        self.ensure_same_ring(other)?;
        let mut result = self.clone();
        for (monomial, coefficient) in &other.terms {
            result.add_term(monomial.clone(), coefficient.clone());
        }
        Ok(result)
    }

    pub fn sub(&self, other: &Self) -> SolverResult<Self> {
        self.ensure_same_ring(other)?;
        let mut result = self.clone();
        for (monomial, coefficient) in &other.terms {
            result.add_term(monomial.clone(), neg_mod(coefficient, &self.modulus));
        }
        Ok(result)
    }

    pub fn evaluate(&self, values: &[BigUint]) -> SolverResult<BigUint> {
        if values.len() != self.variables {
            return Err(BigGroebnerError::InvalidMonomial);
        }
        let mut result = BigUint::zero();
        for (monomial, coefficient) in &self.terms {
            let mut term = coefficient.clone();
            for (value, &exponent) in values.iter().zip(monomial) {
                let power = value.modpow(&BigUint::from(exponent), &self.modulus);
                term = mul_mod(&term, &power, &self.modulus);
            }
            result = add_mod(&result, &term, &self.modulus);
        }
        Ok(result)
    }

    fn from_modulus_terms(
        modulus: BigUint,
        variables: usize,
        terms: impl IntoIterator<Item = (BigMonomial, BigUint)>,
    ) -> SolverResult<Self> {
        let mut polynomial = Self::zero_modulus(modulus, variables);
        for (monomial, coefficient) in terms {
            if monomial.len() != variables {
                return Err(BigGroebnerError::InvalidMonomial);
            }
            polynomial.add_term(monomial, coefficient);
        }
        Ok(polynomial)
    }

    fn zero_modulus(modulus: BigUint, variables: usize) -> Self {
        Self {
            modulus,
            variables,
            terms: BTreeMap::new(),
        }
    }

    fn add_term(&mut self, monomial: BigMonomial, coefficient: BigUint) {
        let coefficient = coefficient % &self.modulus;
        if coefficient.is_zero() {
            return;
        }
        let previous = self.terms.remove(&monomial).unwrap_or_default();
        let updated = add_mod(&previous, &coefficient, &self.modulus);
        if !updated.is_zero() {
            self.terms.insert(monomial, updated);
        }
    }

    fn ensure_same_ring(&self, other: &Self) -> SolverResult<()> {
        if self.modulus != other.modulus || self.variables != other.variables {
            return Err(BigGroebnerError::IncompatiblePolynomialRings);
        }
        Ok(())
    }

    fn leading_term(&self, order: MonomialOrder) -> Option<(&BigMonomial, &BigUint)> {
        self.terms
            .iter()
            .max_by(|(left, _), (right, _)| compare_monomials(left, right, order))
    }

    fn monomial_scale(&self, multiplier: &BigMonomial, scalar: &BigUint) -> SolverResult<Self> {
        if multiplier.len() != self.variables {
            return Err(BigGroebnerError::InvalidMonomial);
        }
        let mut result = Self::zero_modulus(self.modulus.clone(), self.variables);
        for (monomial, coefficient) in &self.terms {
            result.add_term(
                monomial_product(monomial, multiplier)?,
                mul_mod(coefficient, scalar, &self.modulus),
            );
        }
        Ok(result)
    }

    fn monic(self, order: MonomialOrder) -> SolverResult<Self> {
        let Some((_, leading)) = self.leading_term(order) else {
            return Ok(self);
        };
        let inverse = inverse_mod(leading, &self.modulus)?;
        let terms = self
            .terms
            .into_iter()
            .map(|(monomial, coefficient)| {
                let scaled = mul_mod(&coefficient, &inverse, &self.modulus);
                (monomial, scaled)
            })
            .collect();
        Ok(Self {
            modulus: self.modulus,
            variables: self.variables,
            terms,
        })
    }

    fn substitute_last(&self, value: &BigUint) -> SolverResult<Self> {
        if self.variables == 0 {
            return Err(BigGroebnerError::InvalidMonomial);
        }
        let mut result = Self::zero_modulus(self.modulus.clone(), self.variables - 1);
        for (monomial, coefficient) in &self.terms {
            let power = value.modpow(&BigUint::from(monomial[self.variables - 1]), &self.modulus);
            result.add_term(
                monomial[..self.variables - 1].to_vec(),
                mul_mod(coefficient, &power, &self.modulus),
            );
        }
        Ok(result)
    }
}

/// Complete bounded artifact.  The bases and points carry the mathematical
/// evidence; the digest makes the deterministic execution transcript stable
/// for evidence-ledger comparisons.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BigGroebnerSolveCertificate {
    pub modulus_decimal: String,
    pub modulus_bits: u64,
    pub variables: usize,
    pub input_polynomial_count: usize,
    pub grevlex_basis: Vec<BigSparsePolynomial>,
    pub lex_basis: Vec<BigSparsePolynomial>,
    pub standard_monomials: Vec<BigMonomial>,
    pub solutions: Vec<Vec<BigUint>>,
    pub leading_ideal_zero_dimensional: bool,
    pub every_input_reduces_to_zero: bool,
    pub every_shape_polynomial_reduces_to_zero: bool,
    pub every_s_polynomial_reduces_to_zero: bool,
    pub every_solution_replays: bool,
    pub completeness_certified: bool,
    /// Basis provenance is replayed by rerunning this deterministic module;
    /// a standalone serialized linear-combination trace is not embedded.
    pub standalone_basis_derivation_traces: bool,
    /// The verifier requires a `CertifiedBigPrime` boundary again.  The
    /// recursive Pratt tree itself is intentionally not duplicated here.
    pub prime_certificate_embedded: bool,
    pub exhaustive_field_scan_used: bool,
    /// True for any successful run of this arbitrary-precision component.
    pub generic_biguint_component_certified: bool,
    /// Always false here: recognizing a compiled, saturated RR instance is an
    /// integration-layer obligation and must not be inferred from a generic
    /// polynomial solve.
    pub compiled_wide_rr_saturated_system_certified: bool,
    pub grevlex_shape_conversion_used: bool,
    pub deterministic_transcript_sha256: String,
    pub counters: BigGroebnerCounters,
    pub scope: &'static str,
}

#[derive(Clone)]
struct Transcript {
    hasher: Sha256,
}

impl Transcript {
    fn new() -> Self {
        let mut hasher = Sha256::new();
        hasher.update(b"subq-big-groebner-v1\0");
        Self { hasher }
    }

    fn tag(&mut self, tag: &[u8]) {
        self.hasher.update((tag.len() as u64).to_le_bytes());
        self.hasher.update(tag);
    }

    fn number(&mut self, number: u64) {
        // Fixed-width little-endian integers are unambiguous under the v1
        // domain separator.  Length-prefixed blobs use this same primitive.
        self.hasher.update(number.to_le_bytes());
    }

    fn big(&mut self, value: &BigUint) {
        let bytes = value.to_bytes_be();
        self.number(bytes.len() as u64);
        self.hasher.update(bytes);
    }

    fn polynomial(&mut self, polynomial: &BigSparsePolynomial) {
        self.number(polynomial.variables as u64);
        self.big(&polynomial.modulus);
        self.number(polynomial.terms.len() as u64);
        for (monomial, coefficient) in &polynomial.terms {
            self.number(monomial.len() as u64);
            for &exponent in monomial {
                self.number(u64::from(exponent));
            }
            self.big(coefficient);
        }
    }

    fn finish(&self) -> String {
        let digest = self.hasher.clone().finalize();
        const HEX: &[u8; 16] = b"0123456789abcdef";
        let mut encoded = String::with_capacity(digest.len() * 2);
        for byte in digest {
            encoded.push(char::from(HEX[usize::from(byte >> 4)]));
            encoded.push(char::from(HEX[usize::from(byte & 0x0f)]));
        }
        encoded
    }
}

struct SolveState<'a> {
    limits: &'a BigGroebnerLimits,
    counters: BigGroebnerCounters,
    transcript: Transcript,
}

impl<'a> SolveState<'a> {
    fn new(limits: &'a BigGroebnerLimits) -> Self {
        Self {
            limits,
            counters: BigGroebnerCounters::default(),
            transcript: Transcript::new(),
        }
    }

    fn observe_polynomial(&mut self, polynomial: &BigSparsePolynomial) -> SolverResult<()> {
        check_polynomial_limits(polynomial, self.limits)?;
        self.counters.peak_polynomial_terms = self
            .counters
            .peak_polynomial_terms
            .max(polynomial.terms.len());
        Ok(())
    }

    fn charge_term_products(&mut self, count: usize) -> SolverResult<()> {
        self.counters.polynomial_term_products = self
            .counters
            .polynomial_term_products
            .checked_add(count as u64)
            .ok_or(BigGroebnerError::ResourceLimit("polynomial term products"))?;
        if self.counters.polynomial_term_products > self.limits.maximum_term_products {
            return Err(BigGroebnerError::ResourceLimit("polynomial term products"));
        }
        Ok(())
    }
}

/// Solve a bounded system over an externally certified arbitrary-precision
/// odd prime.  Grevlex construction and shape conversion share one budget.
pub fn solve_big_prime_field_system(
    prime: &CertifiedBigPrime,
    input: &[BigSparsePolynomial],
    limits: &BigGroebnerLimits,
) -> SolverResult<BigGroebnerSolveCertificate> {
    let first = input.first().ok_or(BigGroebnerError::EmptySystem)?;
    let modulus = prime.modulus();
    if modulus == &BigUint::from(2_u8) {
        return Err(BigGroebnerError::CharacteristicTwoUnsupported);
    }
    if modulus.bits() > limits.maximum_modulus_bits {
        return Err(BigGroebnerError::ResourceLimit("modulus bits"));
    }
    if input.len() > limits.maximum_input_polynomials {
        return Err(BigGroebnerError::ResourceLimit("input polynomials"));
    }
    if first.variables == 0 || first.variables > limits.maximum_variables {
        return Err(BigGroebnerError::ResourceLimit("polynomial variables"));
    }
    if input.iter().any(|polynomial| {
        polynomial.modulus != *modulus
            || polynomial.variables != first.variables
            || polynomial.modulus != first.modulus
    }) {
        return Err(BigGroebnerError::IncompatiblePolynomialRings);
    }

    let mut state = SolveState::new(limits);
    // The versioned transcript binds the exact cap vector as well as the
    // algebraic inputs, so two runs under different budgets cannot collide by
    // construction merely because they reach the same basis.
    state.transcript.tag(b"limits-v1");
    for number in [
        limits.maximum_modulus_bits,
        limits.maximum_variables as u64,
        limits.maximum_input_polynomials as u64,
        limits.maximum_basis_polynomials as u64,
        limits.maximum_processed_pairs,
        limits.maximum_queued_pairs as u64,
        limits.maximum_reduction_steps,
        limits.maximum_terms_per_polynomial as u64,
        limits.maximum_total_basis_terms as u64,
        limits.maximum_term_products,
        u64::from(limits.maximum_total_degree),
        limits.maximum_standard_monomials as u64,
        limits.maximum_matrix_cells as u64,
        limits.maximum_linear_algebra_operations,
        limits.maximum_solution_branches as u64,
        limits.maximum_factor_attempts,
        limits.maximum_univariate_power_multiplications,
    ] {
        state.transcript.number(number);
    }
    state.transcript.tag(b"input");
    state.transcript.number(input.len() as u64);
    for polynomial in input {
        state.observe_polynomial(polynomial)?;
        state.transcript.polynomial(polynomial);
    }

    let grevlex_basis = buchberger(
        input,
        MonomialOrder::GradedReverseLex,
        &mut state,
        b"grevlex",
    )?;
    let inconsistent = grevlex_basis
        .iter()
        .any(BigSparsePolynomial::is_nonzero_constant);
    let leading_ideal_zero_dimensional = inconsistent
        || leading_ideal_is_zero_dimensional(
            &grevlex_basis,
            first.variables,
            MonomialOrder::GradedReverseLex,
        );
    if !leading_ideal_zero_dimensional {
        return Err(BigGroebnerError::PositiveDimensionalOrUncertified);
    }
    if !certify_buchberger_basis(
        &grevlex_basis,
        MonomialOrder::GradedReverseLex,
        &mut state,
        b"grevlex-certification",
    )? {
        return Err(BigGroebnerError::CertificationFailed(
            "the grevlex basis failed Buchberger replay",
        ));
    }
    let standard_monomials = if inconsistent {
        Vec::new()
    } else {
        enumerate_standard_monomials(
            &grevlex_basis,
            first.variables,
            MonomialOrder::GradedReverseLex,
            &mut state,
        )?
    };

    let lex_basis = if inconsistent {
        vec![BigSparsePolynomial::from_modulus_terms(
            modulus.clone(),
            first.variables,
            [(vec![0; first.variables], BigUint::one())],
        )?]
    } else {
        convert_to_shape_basis(&grevlex_basis, &standard_monomials, &mut state)?
    };
    let lex_inconsistent = lex_basis
        .iter()
        .any(BigSparsePolynomial::is_nonzero_constant);
    if lex_inconsistent != inconsistent {
        return Err(BigGroebnerError::CertificationFailed(
            "grevlex and lex consistency decisions disagree",
        ));
    }
    if !lex_inconsistent
        && !leading_ideal_is_zero_dimensional(&lex_basis, first.variables, MonomialOrder::Lex)
    {
        return Err(BigGroebnerError::PositiveDimensionalOrUncertified);
    }

    let every_shape_polynomial_reduces_to_zero =
        lex_basis.iter().try_fold(true, |valid, polynomial| {
            let remainder = normal_form(
                polynomial.clone(),
                &grevlex_basis,
                MonomialOrder::GradedReverseLex,
                &mut state,
            )?;
            Ok::<_, BigGroebnerError>(valid && remainder.is_zero())
        })?;
    if !every_shape_polynomial_reduces_to_zero {
        return Err(BigGroebnerError::CertificationFailed(
            "a shape polynomial is not in the grevlex ideal",
        ));
    }
    let every_input_reduces_to_zero = input.iter().try_fold(true, |valid, polynomial| {
        let lex_remainder = normal_form(
            polynomial.clone(),
            &lex_basis,
            MonomialOrder::Lex,
            &mut state,
        )?;
        Ok::<_, BigGroebnerError>(valid && lex_remainder.is_zero())
    })?;
    if !every_input_reduces_to_zero {
        return Err(BigGroebnerError::CertificationFailed(
            "an input generator has nonzero normal form",
        ));
    }
    if !certify_buchberger_basis(
        &lex_basis,
        MonomialOrder::Lex,
        &mut state,
        b"lex-certification",
    )? {
        return Err(BigGroebnerError::CertificationFailed(
            "the lex basis failed Buchberger replay",
        ));
    }

    let mut solutions = if inconsistent {
        Vec::new()
    } else {
        enumerate_solutions_from_lex_basis(&lex_basis, &mut state)?
    };
    solutions.sort();
    solutions.dedup();
    let every_solution_replays = solutions.iter().try_fold(true, |valid, solution| {
        let point_valid = input.iter().try_fold(true, |all_zero, polynomial| {
            Ok::<_, BigGroebnerError>(all_zero && polynomial.evaluate(solution)?.is_zero())
        })?;
        Ok::<_, BigGroebnerError>(valid && point_valid)
    })?;
    if !every_solution_replays {
        return Err(BigGroebnerError::CertificationFailed(
            "a returned solution does not replay",
        ));
    }
    state.transcript.tag(b"solutions");
    state.transcript.number(solutions.len() as u64);
    for solution in &solutions {
        state.transcript.number(solution.len() as u64);
        for coordinate in solution {
            state.transcript.big(coordinate);
        }
    }

    Ok(BigGroebnerSolveCertificate {
        modulus_decimal: modulus.to_str_radix(10),
        modulus_bits: modulus.bits(),
        variables: first.variables,
        input_polynomial_count: input.len(),
        grevlex_basis,
        lex_basis,
        standard_monomials,
        solutions,
        leading_ideal_zero_dimensional,
        every_input_reduces_to_zero,
        every_shape_polynomial_reduces_to_zero,
        every_s_polynomial_reduces_to_zero: true,
        every_solution_replays,
        completeness_certified: true,
        standalone_basis_derivation_traces: false,
        prime_certificate_embedded: false,
        exhaustive_field_scan_used: false,
        generic_biguint_component_certified: true,
        compiled_wide_rr_saturated_system_certified: false,
        grevlex_shape_conversion_used: true,
        deterministic_transcript_sha256: state.transcript.finish(),
        counters: state.counters,
        scope: "bounded zero-dimensional F_p points over an odd Pratt-certified arbitrary-precision prime; no positive-dimensional decomposition or HECDLP exponent claim",
    })
}

/// Independently replay a certificate by rerunning the deterministic bounded
/// algorithm.  Equality includes both bases, every point, counters, and the
/// transcript digest.
pub fn verify_big_groebner_certificate(
    prime: &CertifiedBigPrime,
    input: &[BigSparsePolynomial],
    limits: &BigGroebnerLimits,
    certificate: &BigGroebnerSolveCertificate,
) -> SolverResult<()> {
    let replay = solve_big_prime_field_system(prime, input, limits)?;
    if &replay != certificate {
        return Err(BigGroebnerError::CertificationFailed(
            "deterministic certificate replay differs",
        ));
    }
    Ok(())
}

/// Prepend a Rabinowitsch variable `z` and the equation `z*h-1=0`, thereby
/// restricting a system to the principal open set `h != 0`.  Existing
/// variables retain their relative order, which leaves the old last variable
/// available as the lex elimination coordinate.
pub fn prepend_rabinowitsch_nonzero_constraint(
    equations: &[BigSparsePolynomial],
    nonzero: &BigSparsePolynomial,
) -> SolverResult<Vec<BigSparsePolynomial>> {
    if nonzero.variables == 0
        || equations.iter().any(|polynomial| {
            polynomial.modulus != nonzero.modulus || polynomial.variables != nonzero.variables
        })
    {
        return Err(BigGroebnerError::IncompatiblePolynomialRings);
    }
    let lifted_variables = nonzero
        .variables
        .checked_add(1)
        .ok_or(BigGroebnerError::ExponentOverflow)?;
    let lift = |polynomial: &BigSparsePolynomial| -> SolverResult<BigSparsePolynomial> {
        BigSparsePolynomial::from_modulus_terms(
            polynomial.modulus.clone(),
            lifted_variables,
            polynomial.terms.iter().map(|(monomial, coefficient)| {
                let mut lifted = Vec::with_capacity(lifted_variables);
                lifted.push(0);
                lifted.extend_from_slice(monomial);
                (lifted, coefficient.clone())
            }),
        )
    };
    let mut result = equations
        .iter()
        .map(lift)
        .collect::<SolverResult<Vec<_>>>()?;
    let mut rabinowitsch_terms = nonzero
        .terms
        .iter()
        .map(|(monomial, coefficient)| {
            let mut lifted = Vec::with_capacity(lifted_variables);
            lifted.push(1);
            lifted.extend_from_slice(monomial);
            (lifted, coefficient.clone())
        })
        .collect::<Vec<_>>();
    rabinowitsch_terms.push((
        vec![0; lifted_variables],
        neg_mod(&BigUint::one(), &nonzero.modulus),
    ));
    result.push(BigSparsePolynomial::from_modulus_terms(
        nonzero.modulus.clone(),
        lifted_variables,
        rabinowitsch_terms,
    )?);
    Ok(result)
}

fn buchberger(
    input: &[BigSparsePolynomial],
    order: MonomialOrder,
    state: &mut SolveState<'_>,
    transcript_tag: &[u8],
) -> SolverResult<Vec<BigSparsePolynomial>> {
    let first = input.first().ok_or(BigGroebnerError::EmptySystem)?;
    state.transcript.tag(transcript_tag);
    let mut basis = Vec::new();
    for polynomial in input.iter().filter(|polynomial| !polynomial.is_zero()) {
        let remainder = normal_form(polynomial.clone(), &basis, order, state)?;
        if remainder.is_zero() {
            continue;
        }
        let monic = remainder.monic(order)?;
        state.observe_polynomial(&monic)?;
        state.transcript.tag(b"basis-insert");
        state.transcript.polynomial(&monic);
        if monic.is_nonzero_constant() {
            return Ok(vec![BigSparsePolynomial::from_modulus_terms(
                first.modulus.clone(),
                first.variables,
                [(vec![0; first.variables], BigUint::one())],
            )?]);
        }
        basis.push(monic);
        observe_basis_size(&basis, state)?;
    }
    if basis.is_empty() {
        return Ok(Vec::new());
    }

    let mut pairs = VecDeque::new();
    for right in 0..basis.len() {
        for left in 0..right {
            push_pair(&mut pairs, (left, right), state)?;
        }
    }
    while let Some((left, right)) = pairs.pop_front() {
        state.counters.buchberger_pairs_processed = state
            .counters
            .buchberger_pairs_processed
            .checked_add(1)
            .ok_or(BigGroebnerError::ResourceLimit("Buchberger pairs"))?;
        if state
            .counters
            .buchberger_pairs_processed
            .saturating_add(state.counters.certification_pairs_processed)
            > state.limits.maximum_processed_pairs
        {
            return Err(BigGroebnerError::ResourceLimit("Buchberger pairs"));
        }
        state.transcript.tag(b"pair");
        state.transcript.number(left as u64);
        state.transcript.number(right as u64);
        if leading_monomials_are_coprime(&basis[left], &basis[right], order)? {
            state.counters.buchberger_product_pairs_skipped += 1;
            continue;
        }
        let s = s_polynomial(&basis[left], &basis[right], order, state)?;
        let remainder = normal_form(s, &basis, order, state)?;
        if remainder.is_zero() {
            continue;
        }
        let monic = remainder.monic(order)?;
        state.observe_polynomial(&monic)?;
        state.transcript.tag(b"basis-insert");
        state.transcript.polynomial(&monic);
        if monic.is_nonzero_constant() {
            return Ok(vec![BigSparsePolynomial::from_modulus_terms(
                first.modulus.clone(),
                first.variables,
                [(vec![0; first.variables], BigUint::one())],
            )?]);
        }
        let new_index = basis.len();
        for previous in 0..new_index {
            push_pair(&mut pairs, (previous, new_index), state)?;
        }
        basis.push(monic);
        observe_basis_size(&basis, state)?;
    }
    Ok(basis)
}

fn observe_basis_size(
    basis: &[BigSparsePolynomial],
    state: &mut SolveState<'_>,
) -> SolverResult<()> {
    if basis.len() > state.limits.maximum_basis_polynomials {
        return Err(BigGroebnerError::ResourceLimit("basis polynomials"));
    }
    let total_terms = basis.iter().try_fold(0_usize, |total, polynomial| {
        total
            .checked_add(polynomial.terms.len())
            .ok_or(BigGroebnerError::ResourceLimit("total basis terms"))
    })?;
    if total_terms > state.limits.maximum_total_basis_terms {
        return Err(BigGroebnerError::ResourceLimit("total basis terms"));
    }
    state.counters.peak_basis_polynomials = state.counters.peak_basis_polynomials.max(basis.len());
    state.counters.peak_total_basis_terms = state.counters.peak_total_basis_terms.max(total_terms);
    Ok(())
}

fn push_pair(
    pairs: &mut VecDeque<(usize, usize)>,
    pair: (usize, usize),
    state: &mut SolveState<'_>,
) -> SolverResult<()> {
    if pairs.len() >= state.limits.maximum_queued_pairs {
        return Err(BigGroebnerError::ResourceLimit("queued Buchberger pairs"));
    }
    pairs.push_back(pair);
    state.counters.peak_queued_pairs = state.counters.peak_queued_pairs.max(pairs.len());
    Ok(())
}

fn normal_form(
    mut work: BigSparsePolynomial,
    basis: &[BigSparsePolynomial],
    order: MonomialOrder,
    state: &mut SolveState<'_>,
) -> SolverResult<BigSparsePolynomial> {
    let mut remainder = BigSparsePolynomial::zero_modulus(work.modulus.clone(), work.variables);
    while let Some((leading_monomial, leading_coefficient)) = work
        .leading_term(order)
        .map(|(monomial, coefficient)| (monomial.clone(), coefficient.clone()))
    {
        let reducer = basis.iter().find_map(|polynomial| {
            let (basis_monomial, basis_coefficient) = polynomial.leading_term(order)?;
            monomial_quotient(&leading_monomial, basis_monomial)
                .map(|quotient| (polynomial, quotient, basis_coefficient.clone()))
        });
        if let Some((polynomial, quotient, basis_coefficient)) = reducer {
            let inverse = inverse_mod(&basis_coefficient, &work.modulus)?;
            let scalar = mul_mod(&leading_coefficient, &inverse, &work.modulus);
            state.charge_term_products(polynomial.terms.len())?;
            let multiple = polynomial.monomial_scale(&quotient, &scalar)?;
            work = work.sub(&multiple)?;
            state.counters.polynomial_reduction_steps = state
                .counters
                .polynomial_reduction_steps
                .checked_add(1)
                .ok_or(BigGroebnerError::ResourceLimit("polynomial reductions"))?;
            if state.counters.polynomial_reduction_steps > state.limits.maximum_reduction_steps {
                return Err(BigGroebnerError::ResourceLimit("polynomial reductions"));
            }
            state.observe_polynomial(&work)?;
        } else {
            work.terms.remove(&leading_monomial);
            remainder.add_term(leading_monomial, leading_coefficient);
            state.observe_polynomial(&remainder)?;
        }
    }
    Ok(remainder)
}

fn s_polynomial(
    left: &BigSparsePolynomial,
    right: &BigSparsePolynomial,
    order: MonomialOrder,
    state: &mut SolveState<'_>,
) -> SolverResult<BigSparsePolynomial> {
    left.ensure_same_ring(right)?;
    let (left_monomial, left_coefficient) =
        left.leading_term(order)
            .ok_or(BigGroebnerError::CertificationFailed(
                "zero basis polynomial",
            ))?;
    let (right_monomial, right_coefficient) =
        right
            .leading_term(order)
            .ok_or(BigGroebnerError::CertificationFailed(
                "zero basis polynomial",
            ))?;
    let lcm = monomial_lcm(left_monomial, right_monomial);
    let left_multiplier =
        monomial_quotient(&lcm, left_monomial).ok_or(BigGroebnerError::InvalidMonomial)?;
    let right_multiplier =
        monomial_quotient(&lcm, right_monomial).ok_or(BigGroebnerError::InvalidMonomial)?;
    state.charge_term_products(
        left.terms
            .len()
            .checked_add(right.terms.len())
            .ok_or(BigGroebnerError::ResourceLimit("polynomial term products"))?,
    )?;
    let left_scaled = left.monomial_scale(
        &left_multiplier,
        &inverse_mod(left_coefficient, &left.modulus)?,
    )?;
    let right_scaled = right.monomial_scale(
        &right_multiplier,
        &inverse_mod(right_coefficient, &right.modulus)?,
    )?;
    left_scaled.sub(&right_scaled)
}

fn certify_buchberger_basis(
    basis: &[BigSparsePolynomial],
    order: MonomialOrder,
    state: &mut SolveState<'_>,
    transcript_tag: &[u8],
) -> SolverResult<bool> {
    state.transcript.tag(transcript_tag);
    for right in 0..basis.len() {
        for left in 0..right {
            state.counters.certification_pairs_processed = state
                .counters
                .certification_pairs_processed
                .checked_add(1)
                .ok_or(BigGroebnerError::ResourceLimit(
                    "Groebner certification pairs",
                ))?;
            if state
                .counters
                .buchberger_pairs_processed
                .saturating_add(state.counters.certification_pairs_processed)
                > state.limits.maximum_processed_pairs
            {
                return Err(BigGroebnerError::ResourceLimit(
                    "Groebner certification pairs",
                ));
            }
            if leading_monomials_are_coprime(&basis[left], &basis[right], order)? {
                state.counters.certification_product_pairs_skipped += 1;
                continue;
            }
            let remainder = normal_form(
                s_polynomial(&basis[left], &basis[right], order, state)?,
                basis,
                order,
                state,
            )?;
            if !remainder.is_zero() {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

fn leading_monomials_are_coprime(
    left: &BigSparsePolynomial,
    right: &BigSparsePolynomial,
    order: MonomialOrder,
) -> SolverResult<bool> {
    left.ensure_same_ring(right)?;
    let (left_monomial, _) =
        left.leading_term(order)
            .ok_or(BigGroebnerError::CertificationFailed(
                "zero basis polynomial",
            ))?;
    let (right_monomial, _) =
        right
            .leading_term(order)
            .ok_or(BigGroebnerError::CertificationFailed(
                "zero basis polynomial",
            ))?;
    Ok(left_monomial
        .iter()
        .zip(right_monomial)
        .all(|(&left_exponent, &right_exponent)| left_exponent == 0 || right_exponent == 0))
}

fn leading_ideal_is_zero_dimensional(
    basis: &[BigSparsePolynomial],
    variables: usize,
    order: MonomialOrder,
) -> bool {
    (0..variables).all(|variable| {
        basis.iter().any(|polynomial| {
            polynomial.leading_term(order).is_some_and(|(monomial, _)| {
                monomial[variable] > 0
                    && monomial
                        .iter()
                        .enumerate()
                        .all(|(index, &exponent)| index == variable || exponent == 0)
            })
        })
    })
}

fn enumerate_standard_monomials(
    basis: &[BigSparsePolynomial],
    variables: usize,
    order: MonomialOrder,
    state: &mut SolveState<'_>,
) -> SolverResult<Vec<BigMonomial>> {
    let leading_monomials = basis
        .iter()
        .filter_map(|polynomial| {
            polynomial
                .leading_term(order)
                .map(|(monomial, _)| monomial.clone())
        })
        .collect::<Vec<_>>();
    let zero = vec![0_u16; variables];
    let mut seen = BTreeSet::from([zero.clone()]);
    let mut queue = VecDeque::from([zero]);
    while let Some(monomial) = queue.pop_front() {
        for variable in 0..variables {
            let mut next = monomial.clone();
            next[variable] = next[variable]
                .checked_add(1)
                .ok_or(BigGroebnerError::ExponentOverflow)?;
            if leading_monomials
                .iter()
                .any(|leading| monomial_quotient(&next, leading).is_some())
            {
                continue;
            }
            if seen.insert(next.clone()) {
                if seen.len() > state.limits.maximum_standard_monomials {
                    return Err(BigGroebnerError::ResourceLimit("standard monomial basis"));
                }
                state.counters.standard_monomials_enumerated = seen.len() as u64;
                queue.push_back(next);
            }
        }
    }
    let result = seen.into_iter().collect::<Vec<_>>();
    state.transcript.tag(b"standard-monomials");
    state.transcript.number(result.len() as u64);
    for monomial in &result {
        for &exponent in monomial {
            state.transcript.number(u64::from(exponent));
        }
    }
    Ok(result)
}

fn multiply_polynomials(
    left: &BigSparsePolynomial,
    right: &BigSparsePolynomial,
    state: &mut SolveState<'_>,
) -> SolverResult<BigSparsePolynomial> {
    left.ensure_same_ring(right)?;
    let products = left
        .terms
        .len()
        .checked_mul(right.terms.len())
        .ok_or(BigGroebnerError::ResourceLimit("polynomial term products"))?;
    state.charge_term_products(products)?;
    let mut result = BigSparsePolynomial::zero_modulus(left.modulus.clone(), left.variables);
    for (left_monomial, left_coefficient) in &left.terms {
        for (right_monomial, right_coefficient) in &right.terms {
            result.add_term(
                monomial_product(left_monomial, right_monomial)?,
                mul_mod(left_coefficient, right_coefficient, &left.modulus),
            );
        }
    }
    state.observe_polynomial(&result)?;
    Ok(result)
}

fn quotient_coordinates(
    polynomial: BigSparsePolynomial,
    grevlex_basis: &[BigSparsePolynomial],
    standard_monomials: &[BigMonomial],
    state: &mut SolveState<'_>,
) -> SolverResult<Vec<BigUint>> {
    let remainder = normal_form(
        polynomial,
        grevlex_basis,
        MonomialOrder::GradedReverseLex,
        state,
    )?;
    let indices = standard_monomials
        .iter()
        .enumerate()
        .map(|(index, monomial)| (monomial.clone(), index))
        .collect::<BTreeMap<_, _>>();
    let mut coordinates = vec![BigUint::zero(); standard_monomials.len()];
    for (monomial, coefficient) in remainder.terms {
        let index =
            indices
                .get(&monomial)
                .copied()
                .ok_or(BigGroebnerError::CertificationFailed(
                    "a normal form contains a leading-ideal monomial",
                ))?;
        coordinates[index] = coefficient;
    }
    Ok(coordinates)
}

fn charge_linear_algebra_operations(state: &mut SolveState<'_>, count: usize) -> SolverResult<()> {
    state.counters.linear_algebra_operations = state
        .counters
        .linear_algebra_operations
        .checked_add(count as u64)
        .ok_or(BigGroebnerError::ResourceLimit("linear algebra operations"))?;
    if state.counters.linear_algebra_operations > state.limits.maximum_linear_algebra_operations {
        return Err(BigGroebnerError::ResourceLimit("linear algebra operations"));
    }
    Ok(())
}

fn solve_square_linear_system(
    columns: &[Vec<BigUint>],
    right_hand_side: &[BigUint],
    modulus: &BigUint,
    state: &mut SolveState<'_>,
) -> SolverResult<Vec<BigUint>> {
    let dimension = right_hand_side.len();
    if columns.len() != dimension || columns.iter().any(|column| column.len() != dimension) {
        return Err(BigGroebnerError::CertificationFailed(
            "shape-coordinate matrix is not square",
        ));
    }
    let cells = dimension
        .checked_mul(
            dimension
                .checked_add(1)
                .ok_or(BigGroebnerError::ResourceLimit("shape matrix cells"))?,
        )
        .ok_or(BigGroebnerError::ResourceLimit("shape matrix cells"))?;
    if cells > state.limits.maximum_matrix_cells {
        return Err(BigGroebnerError::ResourceLimit("shape matrix cells"));
    }
    state.counters.peak_matrix_cells = state.counters.peak_matrix_cells.max(cells);
    let mut augmented = (0..dimension)
        .map(|row| {
            let mut values = columns
                .iter()
                .map(|column| column[row].clone())
                .collect::<Vec<_>>();
            values.push(right_hand_side[row].clone());
            values
        })
        .collect::<Vec<_>>();
    for column in 0..dimension {
        let pivot = (column..dimension)
            .find(|&row| !augmented[row][column].is_zero())
            .ok_or(BigGroebnerError::CertificationFailed(
                "the last variable is not in shape position",
            ))?;
        augmented.swap(column, pivot);
        let inverse = inverse_mod(&augmented[column][column], modulus)?;
        charge_linear_algebra_operations(state, dimension + 1 - column)?;
        for value in &mut augmented[column][column..=dimension] {
            *value = mul_mod(value, &inverse, modulus);
        }
        let pivot_row = augmented[column].clone();
        for (row, values) in augmented.iter_mut().enumerate() {
            if row == column {
                continue;
            }
            let scalar = values[column].clone();
            if scalar.is_zero() {
                continue;
            }
            charge_linear_algebra_operations(state, (dimension + 1 - column).saturating_mul(2))?;
            for entry in column..=dimension {
                values[entry] = sub_mod(
                    &values[entry],
                    &mul_mod(&scalar, &pivot_row[entry], modulus),
                    modulus,
                );
            }
        }
    }
    Ok(augmented
        .into_iter()
        .map(|row| row[dimension].clone())
        .collect())
}

fn convert_to_shape_basis(
    grevlex_basis: &[BigSparsePolynomial],
    standard_monomials: &[BigMonomial],
    state: &mut SolveState<'_>,
) -> SolverResult<Vec<BigSparsePolynomial>> {
    let first = grevlex_basis.first().ok_or(BigGroebnerError::EmptySystem)?;
    let modulus = first.modulus.clone();
    let variables = first.variables;
    let dimension = standard_monomials.len();
    if dimension == 0 {
        return Err(BigGroebnerError::CertificationFailed(
            "a consistent quotient algebra has dimension zero",
        ));
    }
    let stored_cells = dimension
        .checked_mul(
            dimension
                .checked_add(1)
                .ok_or(BigGroebnerError::ResourceLimit("shape matrix cells"))?,
        )
        .and_then(|cells| cells.checked_mul(2))
        .ok_or(BigGroebnerError::ResourceLimit("shape matrix cells"))?;
    if stored_cells > state.limits.maximum_matrix_cells {
        return Err(BigGroebnerError::ResourceLimit("shape matrix cells"));
    }
    state.counters.peak_matrix_cells = state.counters.peak_matrix_cells.max(stored_cells);

    let last = variables - 1;
    let mut power = BigSparsePolynomial::from_modulus_terms(
        modulus.clone(),
        variables,
        [(vec![0; variables], BigUint::one())],
    )?;
    let mut last_monomial = vec![0; variables];
    last_monomial[last] = 1;
    let last_variable = BigSparsePolynomial::from_modulus_terms(
        modulus.clone(),
        variables,
        [(last_monomial, BigUint::one())],
    )?;
    let mut power_coordinates = Vec::with_capacity(dimension + 1);
    for exponent in 0..=dimension {
        power_coordinates.push(quotient_coordinates(
            power.clone(),
            grevlex_basis,
            standard_monomials,
            state,
        )?);
        if exponent != dimension {
            power = multiply_polynomials(&power, &last_variable, state)?;
        }
    }
    let columns = &power_coordinates[..dimension];
    let minimal_coefficients =
        solve_square_linear_system(columns, &power_coordinates[dimension], &modulus, state)?;

    let mut shape_basis = Vec::with_capacity(variables);
    for variable in 0..last {
        let mut variable_monomial = vec![0; variables];
        variable_monomial[variable] = 1;
        let coordinate = quotient_coordinates(
            BigSparsePolynomial::from_modulus_terms(
                modulus.clone(),
                variables,
                [(variable_monomial.clone(), BigUint::one())],
            )?,
            grevlex_basis,
            standard_monomials,
            state,
        )?;
        let coefficients = solve_square_linear_system(columns, &coordinate, &modulus, state)?;
        let mut terms = Vec::with_capacity(dimension + 1);
        terms.push((variable_monomial, BigUint::one()));
        for (exponent, coefficient) in coefficients.into_iter().enumerate() {
            if coefficient.is_zero() {
                continue;
            }
            let exponent =
                u16::try_from(exponent).map_err(|_| BigGroebnerError::ExponentOverflow)?;
            let mut monomial = vec![0; variables];
            monomial[last] = exponent;
            terms.push((monomial, neg_mod(&coefficient, &modulus)));
        }
        let polynomial =
            BigSparsePolynomial::from_modulus_terms(modulus.clone(), variables, terms)?;
        state.observe_polynomial(&polynomial)?;
        shape_basis.push(polynomial);
    }
    let mut minimal_terms = Vec::with_capacity(dimension + 1);
    let mut leading = vec![0; variables];
    leading[last] = u16::try_from(dimension).map_err(|_| BigGroebnerError::ExponentOverflow)?;
    minimal_terms.push((leading, BigUint::one()));
    for (exponent, coefficient) in minimal_coefficients.into_iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let exponent = u16::try_from(exponent).map_err(|_| BigGroebnerError::ExponentOverflow)?;
        let mut monomial = vec![0; variables];
        monomial[last] = exponent;
        minimal_terms.push((monomial, neg_mod(&coefficient, &modulus)));
    }
    let minimal_polynomial =
        BigSparsePolynomial::from_modulus_terms(modulus, variables, minimal_terms)?;
    state.observe_polynomial(&minimal_polynomial)?;
    shape_basis.push(minimal_polynomial);
    observe_basis_size(&shape_basis, state)?;
    state.transcript.tag(b"shape-basis");
    state.transcript.number(shape_basis.len() as u64);
    for polynomial in &shape_basis {
        state.transcript.polynomial(polynomial);
    }
    Ok(shape_basis)
}

fn enumerate_solutions_from_lex_basis(
    basis: &[BigSparsePolynomial],
    state: &mut SolveState<'_>,
) -> SolverResult<Vec<Vec<BigUint>>> {
    let first = basis.first().ok_or(BigGroebnerError::CertificationFailed(
        "a consistent Groebner basis is empty",
    ))?;
    if basis.iter().any(BigSparsePolynomial::is_nonzero_constant) {
        return Ok(Vec::new());
    }
    if first.variables == 0 {
        return Ok(vec![Vec::new()]);
    }
    if !leading_ideal_is_zero_dimensional(basis, first.variables, MonomialOrder::Lex) {
        return Err(BigGroebnerError::PositiveDimensionalOrUncertified);
    }
    let last = first.variables - 1;
    let univariate = basis
        .iter()
        .filter_map(|polynomial| polynomial_in_variable(polynomial, last))
        .filter(|polynomial| uni_degree(polynomial) >= 1)
        .min_by_key(|polynomial| uni_degree(polynomial))
        .ok_or(BigGroebnerError::CertificationFailed(
            "zero-dimensional lex basis has no elimination polynomial",
        ))?;
    let roots = rational_roots(&univariate, &first.modulus, state)?;
    let mut solutions = Vec::new();
    for root in roots {
        state.counters.elimination_branches = state
            .counters
            .elimination_branches
            .checked_add(1)
            .ok_or(BigGroebnerError::ResourceLimit("solution branches"))?;
        if state.counters.elimination_branches as usize > state.limits.maximum_solution_branches {
            return Err(BigGroebnerError::ResourceLimit("solution branches"));
        }
        let specialized = basis
            .iter()
            .map(|polynomial| polynomial.substitute_last(&root))
            .collect::<SolverResult<Vec<_>>>()?;
        if first.variables == 1 {
            if specialized.iter().all(BigSparsePolynomial::is_zero) {
                solutions.push(vec![root]);
            }
            continue;
        }
        let specialized_basis =
            buchberger(&specialized, MonomialOrder::Lex, state, b"elimination-lex")?;
        if specialized_basis.is_empty() {
            return Err(BigGroebnerError::PositiveDimensionalOrUncertified);
        }
        if !specialized_basis
            .iter()
            .any(BigSparsePolynomial::is_nonzero_constant)
            && !leading_ideal_is_zero_dimensional(
                &specialized_basis,
                first.variables - 1,
                MonomialOrder::Lex,
            )
        {
            return Err(BigGroebnerError::PositiveDimensionalOrUncertified);
        }
        if !certify_buchberger_basis(
            &specialized_basis,
            MonomialOrder::Lex,
            state,
            b"elimination-certification",
        )? {
            return Err(BigGroebnerError::CertificationFailed(
                "a specialized lex basis failed Buchberger replay",
            ));
        }
        for mut prefix in enumerate_solutions_from_lex_basis(&specialized_basis, state)? {
            prefix.push(root.clone());
            solutions.push(prefix);
        }
    }
    Ok(solutions)
}

fn polynomial_in_variable(
    polynomial: &BigSparsePolynomial,
    variable: usize,
) -> Option<UniPolynomial> {
    let mut coefficients = Vec::new();
    for (monomial, coefficient) in &polynomial.terms {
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

type UniPolynomial = Vec<BigUint>;

fn rational_roots(
    polynomial: &UniPolynomial,
    modulus: &BigUint,
    state: &mut SolveState<'_>,
) -> SolverResult<Vec<BigUint>> {
    let polynomial = uni_monic(polynomial.clone(), modulus)?;
    if uni_degree(&polynomial) < 1 {
        return Ok(Vec::new());
    }
    let x = vec![BigUint::zero(), BigUint::one()];
    let x_to_p = uni_pow_mod(x.clone(), modulus.clone(), &polynomial, modulus, state)?;
    let frobenius_fixed = uni_sub(&x_to_p, &x, modulus);
    let rational_part = uni_monic(
        uni_gcd(polynomial.clone(), frobenius_fixed, modulus, state)?,
        modulus,
    )?;
    if uni_degree(&rational_part) < 1 {
        return Ok(Vec::new());
    }
    let rational_degree = uni_degree(&rational_part);
    let rational_part_for_replay = rational_part.clone();
    let mut linear_factors = Vec::with_capacity(rational_degree);
    split_linear_factors(rational_part, modulus, state, &mut linear_factors)?;
    if linear_factors.len() != rational_degree {
        return Err(BigGroebnerError::CertificationFailed(
            "finite-field factorization dropped a rational root",
        ));
    }
    let mut factor_product = vec![BigUint::one()];
    for factor in &linear_factors {
        factor_product = uni_mul(&factor_product, factor, modulus, state)?;
    }
    if uni_monic(factor_product, modulus)? != rational_part_for_replay {
        return Err(BigGroebnerError::CertificationFailed(
            "linear factors do not multiply to the Frobenius gcd",
        ));
    }
    let mut roots = linear_factors
        .into_iter()
        .map(|factor| {
            if factor.len() != 2 {
                return Err(BigGroebnerError::RootFactorizationFailed);
            }
            let inverse = inverse_mod(&factor[1], modulus)?;
            Ok(mul_mod(&neg_mod(&factor[0], modulus), &inverse, modulus))
        })
        .collect::<SolverResult<Vec<_>>>()?;
    roots.sort();
    roots.dedup();
    if roots.len() != rational_degree
        || roots
            .iter()
            .any(|root| !uni_evaluate(&polynomial, root, modulus).is_zero())
    {
        return Err(BigGroebnerError::CertificationFailed(
            "a univariate root does not replay",
        ));
    }
    state.transcript.tag(b"roots");
    state.transcript.number(roots.len() as u64);
    for root in &roots {
        state.transcript.big(root);
    }
    Ok(roots)
}

fn split_linear_factors(
    polynomial: UniPolynomial,
    modulus: &BigUint,
    state: &mut SolveState<'_>,
    output: &mut Vec<UniPolynomial>,
) -> SolverResult<()> {
    let degree = uni_degree(&polynomial);
    if polynomial.is_empty() || degree == 0 {
        return Ok(());
    }
    if degree == 1 {
        output.push(polynomial);
        return Ok(());
    }
    loop {
        state.counters.univariate_factor_attempts = state
            .counters
            .univariate_factor_attempts
            .checked_add(1)
            .ok_or(BigGroebnerError::ResourceLimit(
                "univariate factor attempts",
            ))?;
        if state.counters.univariate_factor_attempts > state.limits.maximum_factor_attempts {
            return Err(BigGroebnerError::ResourceLimit(
                "univariate factor attempts",
            ));
        }
        let attempt = state.counters.univariate_factor_attempts;
        state.transcript.tag(b"factor-attempt");
        state.transcript.number(attempt);
        state
            .transcript
            .polynomial(&univariate_as_sparse(&polynomial, modulus)?);
        let candidate = deterministic_full_width_polynomial(&polynomial, modulus, attempt);
        let direct = uni_monic(
            uni_gcd(polynomial.clone(), candidate.clone(), modulus, state)?,
            modulus,
        )?;
        let direct_degree = uni_degree(&direct);
        if !direct.is_empty() && direct_degree > 0 && direct_degree < degree {
            let quotient = uni_exact_quotient(polynomial.clone(), &direct, modulus, state)?;
            state.counters.univariate_factor_splits += 1;
            split_linear_factors(direct, modulus, state, output)?;
            split_linear_factors(quotient, modulus, state, output)?;
            return Ok(());
        }
        let exponent = (modulus - BigUint::one()) >> 1_usize;
        let powered = uni_pow_mod(candidate, exponent, &polynomial, modulus, state)?;
        let character_minus_one = uni_sub(&powered, &[BigUint::one()], modulus);
        let factor = uni_monic(
            uni_gcd(polynomial.clone(), character_minus_one, modulus, state)?,
            modulus,
        )?;
        let factor_degree = uni_degree(&factor);
        if !factor.is_empty() && factor_degree > 0 && factor_degree < degree {
            let quotient = uni_exact_quotient(polynomial.clone(), &factor, modulus, state)?;
            state.counters.univariate_factor_splits += 1;
            split_linear_factors(factor, modulus, state, output)?;
            split_linear_factors(quotient, modulus, state, output)?;
            return Ok(());
        }
    }
}

fn deterministic_full_width_polynomial(
    polynomial: &[BigUint],
    modulus: &BigUint,
    attempt: u64,
) -> UniPolynomial {
    let degree = uni_degree(polynomial);
    let byte_length = modulus.bits().div_ceil(8) as usize;
    (0..degree)
        .map(|coefficient_index| {
            let mut bytes = Vec::with_capacity(byte_length);
            let mut block = 0_u64;
            while bytes.len() < byte_length {
                let mut hasher = Sha256::new();
                hasher.update(b"subq-big-groebner-factor-v1\0");
                hasher.update(attempt.to_le_bytes());
                hasher.update((coefficient_index as u64).to_le_bytes());
                hasher.update(block.to_le_bytes());
                let modulus_bytes = modulus.to_bytes_be();
                hasher.update((modulus_bytes.len() as u64).to_le_bytes());
                hasher.update(modulus_bytes);
                for coefficient in polynomial {
                    let encoded = coefficient.to_bytes_be();
                    hasher.update((encoded.len() as u64).to_le_bytes());
                    hasher.update(encoded);
                }
                bytes.extend_from_slice(&hasher.finalize());
                block += 1;
            }
            bytes.truncate(byte_length);
            BigUint::from_bytes_be(&bytes) % modulus
        })
        .collect()
}

fn univariate_as_sparse(
    polynomial: &[BigUint],
    modulus: &BigUint,
) -> SolverResult<BigSparsePolynomial> {
    BigSparsePolynomial::from_modulus_terms(
        modulus.clone(),
        1,
        polynomial
            .iter()
            .enumerate()
            .filter(|(_, coefficient)| !coefficient.is_zero())
            .map(|(exponent, coefficient)| {
                let exponent =
                    u16::try_from(exponent).map_err(|_| BigGroebnerError::ExponentOverflow)?;
                Ok((vec![exponent], coefficient.clone()))
            })
            .collect::<SolverResult<Vec<_>>>()?,
    )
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

fn uni_sub(left: &[BigUint], right: &[BigUint], modulus: &BigUint) -> UniPolynomial {
    let mut result = vec![BigUint::zero(); left.len().max(right.len())];
    for (index, value) in result.iter_mut().enumerate() {
        let left_value = left.get(index).cloned().unwrap_or_default();
        let right_value = right.get(index).cloned().unwrap_or_default();
        *value = sub_mod(&left_value, &right_value, modulus);
    }
    uni_trim(result)
}

fn uni_mul(
    left: &[BigUint],
    right: &[BigUint],
    modulus: &BigUint,
    state: &mut SolveState<'_>,
) -> SolverResult<UniPolynomial> {
    if left.is_empty() || right.is_empty() {
        return Ok(Vec::new());
    }
    let products = left
        .len()
        .checked_mul(right.len())
        .ok_or(BigGroebnerError::ResourceLimit("univariate term products"))?;
    state.charge_term_products(products)?;
    let length = left
        .len()
        .checked_add(right.len())
        .and_then(|sum| sum.checked_sub(1))
        .ok_or(BigGroebnerError::ResourceLimit("univariate allocation"))?;
    if length > state.limits.maximum_terms_per_polynomial.saturating_mul(2) {
        return Err(BigGroebnerError::ResourceLimit("univariate allocation"));
    }
    let mut result = vec![BigUint::zero(); length];
    for (left_index, left_coefficient) in left.iter().enumerate() {
        for (right_index, right_coefficient) in right.iter().enumerate() {
            let product = mul_mod(left_coefficient, right_coefficient, modulus);
            result[left_index + right_index] =
                add_mod(&result[left_index + right_index], &product, modulus);
        }
    }
    Ok(uni_trim(result))
}

fn uni_div_rem(
    mut dividend: UniPolynomial,
    divisor: &[BigUint],
    modulus: &BigUint,
    state: &mut SolveState<'_>,
) -> SolverResult<(UniPolynomial, UniPolynomial)> {
    let divisor = uni_trim(divisor.to_vec());
    if divisor.is_empty() {
        return Err(BigGroebnerError::CertificationFailed(
            "division by zero polynomial",
        ));
    }
    dividend = uni_trim(dividend);
    if dividend.len() < divisor.len() {
        return Ok((Vec::new(), dividend));
    }
    let mut quotient = vec![BigUint::zero(); dividend.len() - divisor.len() + 1];
    let inverse_leading = inverse_mod(divisor.last().expect("nonzero divisor"), modulus)?;
    while !dividend.is_empty() && dividend.len() >= divisor.len() {
        state.charge_term_products(divisor.len())?;
        let shift = dividend.len() - divisor.len();
        let scalar = mul_mod(
            dividend.last().expect("nonzero dividend"),
            &inverse_leading,
            modulus,
        );
        quotient[shift] = scalar.clone();
        for (index, coefficient) in divisor.iter().enumerate() {
            let product = mul_mod(&scalar, coefficient, modulus);
            dividend[index + shift] = sub_mod(&dividend[index + shift], &product, modulus);
        }
        dividend = uni_trim(dividend);
    }
    Ok((uni_trim(quotient), dividend))
}

fn uni_remainder(
    dividend: UniPolynomial,
    divisor: &[BigUint],
    modulus: &BigUint,
    state: &mut SolveState<'_>,
) -> SolverResult<UniPolynomial> {
    Ok(uni_div_rem(dividend, divisor, modulus, state)?.1)
}

fn uni_exact_quotient(
    dividend: UniPolynomial,
    divisor: &[BigUint],
    modulus: &BigUint,
    state: &mut SolveState<'_>,
) -> SolverResult<UniPolynomial> {
    let (quotient, remainder) = uni_div_rem(dividend, divisor, modulus, state)?;
    if !remainder.is_empty() {
        return Err(BigGroebnerError::CertificationFailed(
            "claimed univariate factor leaves a remainder",
        ));
    }
    Ok(quotient)
}

fn uni_monic(polynomial: UniPolynomial, modulus: &BigUint) -> SolverResult<UniPolynomial> {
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
    state: &mut SolveState<'_>,
) -> SolverResult<UniPolynomial> {
    left = uni_trim(left);
    right = uni_trim(right);
    while !right.is_empty() {
        let remainder = uni_remainder(left, &right, modulus, state)?;
        left = right;
        right = remainder;
    }
    uni_monic(left, modulus)
}

fn uni_pow_mod(
    mut base: UniPolynomial,
    mut exponent: BigUint,
    modulus_polynomial: &[BigUint],
    modulus: &BigUint,
    state: &mut SolveState<'_>,
) -> SolverResult<UniPolynomial> {
    let mut result = vec![BigUint::one()];
    base = uni_remainder(base, modulus_polynomial, modulus, state)?;
    while !exponent.is_zero() {
        if exponent.bit(0) {
            charge_univariate_power(state)?;
            result = uni_remainder(
                uni_mul(&result, &base, modulus, state)?,
                modulus_polynomial,
                modulus,
                state,
            )?;
        }
        exponent >>= 1_usize;
        if !exponent.is_zero() {
            charge_univariate_power(state)?;
            base = uni_remainder(
                uni_mul(&base, &base, modulus, state)?,
                modulus_polynomial,
                modulus,
                state,
            )?;
        }
    }
    Ok(result)
}

fn charge_univariate_power(state: &mut SolveState<'_>) -> SolverResult<()> {
    state.counters.univariate_power_multiplications = state
        .counters
        .univariate_power_multiplications
        .checked_add(1)
        .ok_or(BigGroebnerError::ResourceLimit(
            "univariate power multiplications",
        ))?;
    if state.counters.univariate_power_multiplications
        > state.limits.maximum_univariate_power_multiplications
    {
        return Err(BigGroebnerError::ResourceLimit(
            "univariate power multiplications",
        ));
    }
    Ok(())
}

fn uni_evaluate(polynomial: &[BigUint], value: &BigUint, modulus: &BigUint) -> BigUint {
    polynomial
        .iter()
        .rev()
        .fold(BigUint::zero(), |accumulator, coefficient| {
            add_mod(&mul_mod(&accumulator, value, modulus), coefficient, modulus)
        })
}

fn check_polynomial_limits(
    polynomial: &BigSparsePolynomial,
    limits: &BigGroebnerLimits,
) -> SolverResult<()> {
    if polynomial.variables > limits.maximum_variables {
        return Err(BigGroebnerError::ResourceLimit("polynomial variables"));
    }
    if polynomial.terms.len() > limits.maximum_terms_per_polynomial {
        return Err(BigGroebnerError::ResourceLimit("polynomial terms"));
    }
    if polynomial.total_degree() > u64::from(limits.maximum_total_degree) {
        return Err(BigGroebnerError::ResourceLimit("polynomial total degree"));
    }
    Ok(())
}

fn compare_monomials(left: &BigMonomial, right: &BigMonomial, order: MonomialOrder) -> Ordering {
    match order {
        MonomialOrder::Lex => left.cmp(right),
        MonomialOrder::GradedReverseLex => {
            let left_degree = left.iter().map(|&value| u64::from(value)).sum::<u64>();
            let right_degree = right.iter().map(|&value| u64::from(value)).sum::<u64>();
            left_degree.cmp(&right_degree).then_with(|| {
                left.iter()
                    .rev()
                    .zip(right.iter().rev())
                    .find_map(|(&left_exponent, &right_exponent)| {
                        (left_exponent != right_exponent)
                            .then(|| right_exponent.cmp(&left_exponent))
                    })
                    .unwrap_or(Ordering::Equal)
            })
        }
    }
}

fn monomial_product(left: &BigMonomial, right: &BigMonomial) -> SolverResult<BigMonomial> {
    if left.len() != right.len() {
        return Err(BigGroebnerError::InvalidMonomial);
    }
    left.iter()
        .zip(right)
        .map(|(&left_exponent, &right_exponent)| {
            left_exponent
                .checked_add(right_exponent)
                .ok_or(BigGroebnerError::ExponentOverflow)
        })
        .collect()
}

fn monomial_quotient(dividend: &BigMonomial, divisor: &BigMonomial) -> Option<BigMonomial> {
    if dividend.len() != divisor.len() {
        return None;
    }
    dividend
        .iter()
        .zip(divisor)
        .map(|(&left, &right)| left.checked_sub(right))
        .collect()
}

fn monomial_lcm(left: &BigMonomial, right: &BigMonomial) -> BigMonomial {
    left.iter()
        .zip(right)
        .map(|(&left_exponent, &right_exponent)| left_exponent.max(right_exponent))
        .collect()
}

fn add_mod(left: &BigUint, right: &BigUint, modulus: &BigUint) -> BigUint {
    (left + right) % modulus
}

fn sub_mod(left: &BigUint, right: &BigUint, modulus: &BigUint) -> BigUint {
    if left >= right {
        (left - right) % modulus
    } else {
        let difference = (right - left) % modulus;
        if difference.is_zero() {
            BigUint::zero()
        } else {
            modulus - difference
        }
    }
}

fn neg_mod(value: &BigUint, modulus: &BigUint) -> BigUint {
    let reduced = value % modulus;
    if reduced.is_zero() {
        BigUint::zero()
    } else {
        modulus - reduced
    }
}

fn mul_mod(left: &BigUint, right: &BigUint, modulus: &BigUint) -> BigUint {
    (left * right) % modulus
}

fn inverse_mod(value: &BigUint, modulus: &BigUint) -> SolverResult<BigUint> {
    let reduced = value % modulus;
    if reduced.is_zero() || modulus <= &BigUint::from(2_u8) {
        return Err(BigGroebnerError::CertificationFailed(
            "attempted to invert a nonunit",
        ));
    }
    Ok(reduced.modpow(&(modulus - BigUint::from(2_u8)), modulus))
}

#[cfg(test)]
mod tests {
    use super::*;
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
        // p = 21*2^128+1, p-1 = 2^128*3*7.
        PrattCertificate {
            candidate: BigUint::parse_bytes(b"7145929705339707732730866756067132440577", 10)
                .expect("fixed decimal prime"),
            witness: BigUint::from(5_u8),
            factors: vec![
                factor(128, PrattCertificate::two()),
                factor(1, certificate_for_three()),
                factor(1, certificate_for_seven()),
            ],
        }
        .verify()
        .expect("wide Pratt certificate")
    }

    fn polynomial(
        prime: &CertifiedBigPrime,
        variables: usize,
        terms: impl IntoIterator<Item = (BigMonomial, BigUint)>,
    ) -> BigSparsePolynomial {
        BigSparsePolynomial::from_terms(prime, variables, terms).expect("valid polynomial")
    }

    #[test]
    fn solves_and_replays_a_modulus_wider_than_u64() {
        let prime = wide_prime();
        assert!(prime.bits() > 64);
        let minus_one = prime.modulus() - BigUint::one();
        // x^2=1 and y=x.
        let equations = vec![
            polynomial(
                &prime,
                2,
                [
                    (vec![2, 0], BigUint::one()),
                    (vec![0, 0], minus_one.clone()),
                ],
            ),
            polynomial(
                &prime,
                2,
                [(vec![0, 1], BigUint::one()), (vec![1, 0], minus_one)],
            ),
        ];
        let limits = BigGroebnerLimits::default();
        let certificate =
            solve_big_prime_field_system(&prime, &equations, &limits).expect("wide solve");
        let p_minus_one = prime.modulus() - BigUint::one();
        assert_eq!(
            certificate.solutions,
            vec![
                vec![BigUint::one(), BigUint::one()],
                vec![p_minus_one.clone(), p_minus_one],
            ]
        );
        assert!(certificate.completeness_certified);
        assert!(certificate.generic_biguint_component_certified);
        assert!(!certificate.compiled_wide_rr_saturated_system_certified);
        assert!(!certificate.exhaustive_field_scan_used);
        verify_big_groebner_certificate(&prime, &equations, &limits, &certificate)
            .expect("deterministic replay");
    }

    #[test]
    fn rabinowitsch_constraint_removes_a_singular_root() {
        let prime = wide_prime();
        let minus_one = prime.modulus() - BigUint::one();
        // f=x^2(x-1) has roots 0 (singular) and 1 (simple).
        let f = polynomial(&prime, 1, [(vec![3], BigUint::one()), (vec![2], minus_one)]);
        let derivative = f.derivative(0).expect("formal derivative");
        let saturated =
            prepend_rabinowitsch_nonzero_constraint(&[f], &derivative).expect("Rabinowitsch graph");
        let certificate =
            solve_big_prime_field_system(&prime, &saturated, &BigGroebnerLimits::default())
                .expect("singular-root exclusion");
        assert_eq!(
            certificate.solutions,
            vec![vec![BigUint::one(), BigUint::one()]]
        );
        assert!(saturated.iter().all(|equation| equation
            .evaluate(&certificate.solutions[0])
            .expect("evaluation")
            .is_zero()));
    }

    #[test]
    fn rejects_a_composite_pratt_claim_before_polynomial_construction() {
        let composite = PrattCertificate {
            candidate: BigUint::from(15_u8),
            witness: BigUint::from(2_u8),
            factors: vec![
                factor(1, PrattCertificate::two()),
                factor(1, certificate_for_seven()),
            ],
        };
        assert!(composite.verify().is_err());
    }

    #[test]
    fn budget_exhaustion_is_an_error_not_a_partial_certificate() {
        let prime = wide_prime();
        let minus_one = prime.modulus() - BigUint::one();
        let equations = vec![
            polynomial(
                &prime,
                2,
                [
                    (vec![2, 0], BigUint::one()),
                    (vec![0, 0], minus_one.clone()),
                ],
            ),
            polynomial(
                &prime,
                2,
                [(vec![0, 1], BigUint::one()), (vec![1, 0], minus_one)],
            ),
        ];
        let limits = BigGroebnerLimits {
            maximum_processed_pairs: 0,
            ..BigGroebnerLimits::default()
        };
        assert_eq!(
            solve_big_prime_field_system(&prime, &equations, &limits),
            Err(BigGroebnerError::ResourceLimit("Buchberger pairs"))
        );
    }

    #[test]
    fn repeated_roots_are_enumerated_once_and_no_root_is_complete_empty() {
        let prime = wide_prime();
        let p = prime.modulus();
        // (x-1)^2 has one rational point even though the scheme is nonreduced.
        let repeated = [polynomial(
            &prime,
            1,
            [
                (vec![2], BigUint::one()),
                (vec![1], p - BigUint::from(2_u8)),
                (vec![0], BigUint::one()),
            ],
        )];
        let repeated_certificate =
            solve_big_prime_field_system(&prime, &repeated, &BigGroebnerLimits::default())
                .expect("repeated-root solve");
        assert_eq!(repeated_certificate.solutions, vec![vec![BigUint::one()]]);

        // p == 1 mod 4, so x^2+1 has two roots; use the certified nonsquare 5
        // instead: x^2-5 has no roots because 5^((p-1)/2) == -1.
        let nonsquare = BigUint::from(5_u8);
        assert_eq!(
            nonsquare.modpow(&((p - BigUint::one()) >> 1_usize), p),
            p - BigUint::one()
        );
        let no_roots = [polynomial(
            &prime,
            1,
            [(vec![2], BigUint::one()), (vec![0], p - &nonsquare)],
        )];
        let empty_certificate =
            solve_big_prime_field_system(&prime, &no_roots, &BigGroebnerLimits::default())
                .expect("no-rational-root solve");
        assert!(empty_certificate.solutions.is_empty());
        assert!(empty_certificate.completeness_certified);
    }
}
