//! Bounded arbitrary-precision Jacobian/saturation bridge for the normalized
//! Riemann--Roch systems.
//!
//! This module deliberately separates three statements.  It constructs the
//! Jacobian determinant and Rabinowitsch equation over a certified 133-bit
//! prime, completely solves the six-variable projection with bounded
//! arbitrary-precision arithmetic, and enumerates the rational saturated
//! fiber by exact determinant filtering and unique inverse lifts.  It also
//! certifies the saturated ideal through an exact shape-algebra transform and
//! explicit cofactor identities, and proves agreement with the fixed `F_169`
//! word backend.  It does not run a direct seven-variable Groebner solve or
//! execute a varying-field asymptotic inversion.

use std::{collections::BTreeMap, fmt::Write as _, sync::OnceLock};

use anyhow::{anyhow, ensure, Context, Result};
use num_bigint::BigUint;
use num_traits::{One, ToPrimitive, Zero};
use serde::Serialize;
use sha2::{Digest, Sha256};

use crate::fixed_groebner::{solve_prime_field_system_via_shape, SolverLimits, SparsePolynomial};
use crate::subq_big_groebner::{
    solve_big_prime_field_system, BigGroebnerLimits,
    BigSparsePolynomial as SolverBigSparsePolynomial,
};
use crate::subq_big_saturation_shape::{
    certify_big_saturation_via_shape, BigSaturationShapeLimits,
};
use crate::subq_rr_big_compiler::{
    compile_big_normalized_rr_equations, BigCompiledRrEquations, BigQuadraticFieldElement,
    BigSparsePolynomial, PrattCertificate, PrattFactor,
};
use crate::subq_rr_compiler::{
    compile_normalized_rr_system, CompiledRrSystem, QuadraticFieldElement,
};

type Monomial = Vec<u16>;

const INITIAL_TERM_PRODUCT_BUDGET: u64 = 25_000_000;
const MAXIMUM_TERMS_PER_POLYNOMIAL: usize = 100_000;

static REPORT_CACHE: OnceLock<std::result::Result<BigRrSaturationControl, String>> =
    OnceLock::new();

#[derive(Clone, Debug, Eq, PartialEq)]
struct BridgePolynomial {
    modulus: BigUint,
    variables: usize,
    terms: BTreeMap<Monomial, BigUint>,
}

#[derive(Clone, Debug)]
struct BridgeBudget {
    remaining_term_products: u64,
    maximum_terms_per_polynomial: usize,
}

impl BridgeBudget {
    fn control() -> Self {
        Self {
            remaining_term_products: INITIAL_TERM_PRODUCT_BUDGET,
            maximum_terms_per_polynomial: MAXIMUM_TERMS_PER_POLYNOMIAL,
        }
    }

    fn charge_products(&mut self, left: usize, right: usize) -> Result<()> {
        let products = left
            .checked_mul(right)
            .and_then(|value| u64::try_from(value).ok())
            .context("big RR bridge term-product count overflow")?;
        ensure!(
            products <= self.remaining_term_products,
            "big RR bridge term-product budget exhausted"
        );
        self.remaining_term_products -= products;
        Ok(())
    }

    fn check_terms(&self, polynomial: &BridgePolynomial) -> Result<()> {
        ensure!(
            polynomial.terms.len() <= self.maximum_terms_per_polynomial,
            "big RR bridge polynomial term cap exceeded"
        );
        Ok(())
    }
}

impl BridgePolynomial {
    fn from_compiled(polynomial: &BigSparsePolynomial) -> Self {
        Self {
            modulus: polynomial.modulus().clone(),
            variables: polynomial.variables(),
            terms: polynomial.terms().clone(),
        }
    }

    fn zero(modulus: &BigUint, variables: usize) -> Self {
        Self {
            modulus: modulus.clone(),
            variables,
            terms: BTreeMap::new(),
        }
    }

    fn constant(modulus: &BigUint, variables: usize, value: BigUint) -> Self {
        let mut polynomial = Self::zero(modulus, variables);
        polynomial.add_term(vec![0; variables], value);
        polynomial
    }

    fn variable(modulus: &BigUint, variables: usize, index: usize) -> Result<Self> {
        ensure!(index < variables, "big RR bridge variable index is invalid");
        let mut monomial = vec![0; variables];
        monomial[index] = 1;
        let mut polynomial = Self::zero(modulus, variables);
        polynomial.add_term(monomial, BigUint::one());
        Ok(polynomial)
    }

    fn ensure_same_ring(&self, other: &Self) -> Result<()> {
        ensure!(
            self.modulus == other.modulus && self.variables == other.variables,
            "big RR bridge polynomials belong to incompatible rings"
        );
        Ok(())
    }

    fn add_term(&mut self, monomial: Monomial, coefficient: BigUint) {
        debug_assert_eq!(monomial.len(), self.variables);
        let coefficient = coefficient % &self.modulus;
        if coefficient.is_zero() {
            return;
        }
        let updated = (self
            .terms
            .get(&monomial)
            .cloned()
            .unwrap_or_else(BigUint::zero)
            + coefficient)
            % &self.modulus;
        if updated.is_zero() {
            self.terms.remove(&monomial);
        } else {
            self.terms.insert(monomial, updated);
        }
    }

    fn add(&self, other: &Self, budget: &BridgeBudget) -> Result<Self> {
        self.ensure_same_ring(other)?;
        let mut output = self.clone();
        for (monomial, coefficient) in &other.terms {
            output.add_term(monomial.clone(), coefficient.clone());
        }
        budget.check_terms(&output)?;
        Ok(output)
    }

    fn sub(&self, other: &Self, budget: &BridgeBudget) -> Result<Self> {
        self.ensure_same_ring(other)?;
        let mut output = self.clone();
        for (monomial, coefficient) in &other.terms {
            let negated = if coefficient.is_zero() {
                BigUint::zero()
            } else {
                &self.modulus - coefficient
            };
            output.add_term(monomial.clone(), negated);
        }
        budget.check_terms(&output)?;
        Ok(output)
    }

    fn mul(&self, other: &Self, budget: &mut BridgeBudget) -> Result<Self> {
        self.ensure_same_ring(other)?;
        budget.charge_products(self.terms.len(), other.terms.len())?;
        let mut output = Self::zero(&self.modulus, self.variables);
        for (left_monomial, left_coefficient) in &self.terms {
            for (right_monomial, right_coefficient) in &other.terms {
                let monomial = left_monomial
                    .iter()
                    .zip(right_monomial)
                    .map(|(&left, &right)| {
                        left.checked_add(right)
                            .context("big RR bridge monomial exponent overflow")
                    })
                    .collect::<Result<Vec<_>>>()?;
                output.add_term(monomial, left_coefficient * right_coefficient);
            }
        }
        budget.check_terms(&output)?;
        Ok(output)
    }

    fn derivative(&self, variable: usize) -> Result<Self> {
        ensure!(
            variable < self.variables,
            "big RR bridge derivative variable is invalid"
        );
        let mut output = Self::zero(&self.modulus, self.variables);
        for (monomial, coefficient) in &self.terms {
            let exponent = monomial[variable];
            if exponent == 0 {
                continue;
            }
            let mut differentiated = monomial.clone();
            differentiated[variable] -= 1;
            output.add_term(differentiated, coefficient * BigUint::from(exponent));
        }
        Ok(output)
    }

    fn append_zero_variable(&self) -> Self {
        let variables = self.variables + 1;
        Self {
            modulus: self.modulus.clone(),
            variables,
            terms: self
                .terms
                .iter()
                .map(|(monomial, coefficient)| {
                    let mut lifted = monomial.clone();
                    lifted.push(0);
                    (lifted, coefficient.clone())
                })
                .collect(),
        }
    }

    fn total_degree(&self) -> u64 {
        self.terms
            .keys()
            .map(|monomial| monomial.iter().map(|&entry| u64::from(entry)).sum())
            .max()
            .unwrap_or(0)
    }

    fn evaluate(&self, point: &[BigUint]) -> Result<BigUint> {
        ensure!(
            point.len() == self.variables,
            "big RR bridge evaluation point has the wrong dimension"
        );
        let mut value = BigUint::zero();
        for (monomial, coefficient) in &self.terms {
            let mut term = coefficient.clone();
            for (coordinate, &exponent) in point.iter().zip(monomial) {
                term = (term * coordinate.modpow(&BigUint::from(exponent), &self.modulus))
                    % &self.modulus;
            }
            value = (value + term) % &self.modulus;
        }
        Ok(value)
    }

    fn to_word(&self) -> Result<SparsePolynomial> {
        let modulus = self
            .modulus
            .to_u64()
            .context("big RR bridge modulus does not fit the word backend")?;
        SparsePolynomial::from_terms(
            modulus,
            self.variables,
            self.terms
                .iter()
                .map(|(monomial, coefficient)| {
                    Ok::<_, anyhow::Error>((
                        monomial.clone(),
                        coefficient
                            .to_u64()
                            .context("big RR bridge coefficient does not fit u64")?,
                    ))
                })
                .collect::<Result<Vec<_>>>()?,
        )
        .map_err(anyhow::Error::from)
    }

    fn to_big_solver(
        &self,
        prime: &crate::subq_rr_big_compiler::CertifiedBigPrime,
    ) -> Result<SolverBigSparsePolynomial> {
        ensure!(
            &self.modulus == prime.modulus(),
            "big RR bridge polynomial disagrees with the certified prime"
        );
        SolverBigSparsePolynomial::from_terms(
            prime,
            self.variables,
            self.terms
                .iter()
                .map(|(monomial, coefficient)| (monomial.clone(), coefficient.clone())),
        )
        .map_err(anyhow::Error::from)
    }
}

#[derive(Clone, Debug)]
struct BigSaturationSystem {
    equations: Vec<BridgePolynomial>,
    determinant: BridgePolynomial,
    saturated_equations: Vec<BridgePolynomial>,
    remaining_term_products: u64,
}

fn subtract_mod(left: &BigUint, right: &BigUint, modulus: &BigUint) -> BigUint {
    if left >= right {
        left - right
    } else {
        modulus - (right - left)
    }
}

/// Evaluate the Jacobian and take its determinant by Gaussian elimination.
/// This deliberately does not reuse the symbolic subset recurrence.
fn direct_numeric_jacobian_determinant(
    equations: &[BridgePolynomial],
    point: &[BigUint],
) -> Result<BigUint> {
    let first = equations
        .first()
        .context("numeric Jacobian received an empty equation system")?;
    ensure!(
        equations.len() == first.variables && point.len() == first.variables,
        "numeric Jacobian requires a square system and matching point"
    );
    let modulus = &first.modulus;
    let mut matrix = equations
        .iter()
        .map(|equation| {
            (0..first.variables)
                .map(|variable| equation.derivative(variable)?.evaluate(point))
                .collect::<Result<Vec<_>>>()
        })
        .collect::<Result<Vec<_>>>()?;
    let mut determinant = BigUint::one();
    for column in 0..first.variables {
        let pivot_row = (column..first.variables)
            .find(|&row| !matrix[row][column].is_zero())
            .context("numeric Jacobian is singular")?;
        if pivot_row != column {
            matrix.swap(column, pivot_row);
            if !determinant.is_zero() {
                determinant = modulus - determinant;
            }
        }
        let pivot = matrix[column][column].clone();
        determinant = (determinant * &pivot) % modulus;
        let inverse = pivot.modpow(&(modulus - BigUint::from(2_u8)), modulus);
        for row in column + 1..first.variables {
            if matrix[row][column].is_zero() {
                continue;
            }
            let factor = (&matrix[row][column] * &inverse) % modulus;
            for entry in column..first.variables {
                let product = (&factor * &matrix[column][entry]) % modulus;
                matrix[row][entry] = subtract_mod(&matrix[row][entry], &product, modulus);
            }
        }
    }
    Ok(determinant)
}

fn hash_u64(hasher: &mut Sha256, value: u64) {
    hasher.update(value.to_be_bytes());
}

fn hash_biguint(hasher: &mut Sha256, value: &BigUint) {
    let bytes = value.to_bytes_be();
    hash_u64(hasher, bytes.len() as u64);
    hasher.update(bytes);
}

fn hash_polynomial(hasher: &mut Sha256, polynomial: &BridgePolynomial) {
    hash_biguint(hasher, &polynomial.modulus);
    hash_u64(hasher, polynomial.variables as u64);
    hash_u64(hasher, polynomial.terms.len() as u64);
    for (monomial, coefficient) in &polynomial.terms {
        hash_u64(hasher, monomial.len() as u64);
        for exponent in monomial {
            hasher.update(exponent.to_be_bytes());
        }
        hash_biguint(hasher, coefficient);
    }
}

fn saturation_system_sha256(system: &BigSaturationSystem) -> String {
    let mut hasher = Sha256::new();
    hasher.update(b"subq-rr-big-saturation-v1");
    hash_u64(&mut hasher, system.equations.len() as u64);
    for equation in &system.equations {
        hash_polynomial(&mut hasher, equation);
    }
    hash_polynomial(&mut hasher, &system.determinant);
    hash_u64(&mut hasher, system.saturated_equations.len() as u64);
    for equation in &system.saturated_equations {
        hash_polynomial(&mut hasher, equation);
    }
    let digest = hasher.finalize();
    let mut encoded = String::with_capacity(digest.len() * 2);
    for byte in digest {
        write!(&mut encoded, "{byte:02x}").expect("writing to a String cannot fail");
    }
    encoded
}

fn compile_big_saturation(compiled: &BigCompiledRrEquations) -> Result<BigSaturationSystem> {
    let equations = compiled
        .equations
        .iter()
        .map(BridgePolynomial::from_compiled)
        .collect::<Vec<_>>();
    let variables = equations
        .first()
        .context("big RR bridge received an empty system")?
        .variables;
    ensure!(
        equations.len() == variables && variables <= 8,
        "big RR bridge requires a square system with at most eight variables"
    );
    let modulus = equations[0].modulus.clone();
    ensure!(
        equations
            .iter()
            .all(|equation| equation.modulus == modulus && equation.variables == variables),
        "big RR bridge equation rings differ"
    );
    let jacobian = equations
        .iter()
        .map(|equation| {
            (0..variables)
                .map(|variable| equation.derivative(variable))
                .collect::<Result<Vec<_>>>()
        })
        .collect::<Result<Vec<_>>>()?;

    let mut budget = BridgeBudget::control();
    let state_count = 1_usize << variables;
    let mut dynamic = vec![BridgePolynomial::zero(&modulus, variables); state_count];
    dynamic[0] = BridgePolynomial::constant(&modulus, variables, BigUint::one());
    for mask in 0..state_count {
        let row = mask.count_ones() as usize;
        if row == variables || dynamic[mask].terms.is_empty() {
            continue;
        }
        for column in 0..variables {
            let bit = 1_usize << column;
            if mask & bit != 0 {
                continue;
            }
            let product = dynamic[mask].mul(&jacobian[row][column], &mut budget)?;
            let lower_columns = (mask & (bit - 1)).count_ones() as usize;
            let inversions = row - lower_columns;
            let next = mask | bit;
            dynamic[next] = if inversions % 2 == 0 {
                dynamic[next].add(&product, &budget)?
            } else {
                dynamic[next].sub(&product, &budget)?
            };
        }
    }
    let determinant = dynamic[state_count - 1].clone();
    ensure!(
        !determinant.terms.is_empty(),
        "big RR bridge Jacobian determinant vanished"
    );

    let mut saturated_equations = equations
        .iter()
        .map(BridgePolynomial::append_zero_variable)
        .collect::<Vec<_>>();
    let lifted_determinant = determinant.append_zero_variable();
    let inverse = BridgePolynomial::variable(&modulus, variables + 1, variables)?;
    let constraint = inverse.mul(&lifted_determinant, &mut budget)?.sub(
        &BridgePolynomial::constant(&modulus, variables + 1, BigUint::one()),
        &budget,
    )?;
    saturated_equations.push(constraint);

    Ok(BigSaturationSystem {
        equations,
        determinant,
        saturated_equations,
        remaining_term_products: budget.remaining_term_products,
    })
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct BigRrSaturationControl {
    pub schema_version: u64,
    pub scope: &'static str,
    pub wide_modulus_bits: u64,
    pub wide_modulus_decimal: String,
    pub wide_nonresidue_decimal: String,
    pub wide_genus: usize,
    pub wide_equation_count: usize,
    pub wide_jacobian_determinant_total_degree: u64,
    pub wide_jacobian_determinant_term_count: usize,
    pub wide_saturated_equation_count: usize,
    pub wide_remaining_term_product_budget: u64,
    pub bridge_initial_term_product_budget: u64,
    pub bridge_maximum_terms_per_polynomial: usize,
    pub wide_system_sha256: String,
    pub arbitrary_precision_jacobian_determinant_constructed: bool,
    pub arbitrary_precision_saturation_equations_compiled: bool,
    pub wide_fixture_has_explicit_nonsingular_witness: bool,
    pub wide_witness_coordinates_decimal: Vec<String>,
    pub wide_witness_symbolic_determinant_decimal: String,
    pub wide_witness_direct_numeric_determinant_matches: bool,
    pub wide_witness_inverse_decimal: String,
    pub wide_witness_replays_saturation: bool,
    pub wide_unsaturated_big_groebner_solve_executed: bool,
    pub wide_unsaturated_leading_ideal_zero_dimensional: bool,
    pub wide_unsaturated_completeness_certified: bool,
    pub wide_unsaturated_shape_quotient_dimension: usize,
    pub wide_unsaturated_rational_solution_count: usize,
    pub wide_unsaturated_known_witness_returned: bool,
    pub wide_unsaturated_solver_transcript_sha256: String,
    pub wide_unsaturated_buchberger_pairs_processed: u64,
    pub wide_unsaturated_polynomial_reduction_steps: u64,
    pub wide_unsaturated_polynomial_term_products: u64,
    pub wide_unsaturated_peak_basis_polynomials: usize,
    pub wide_unsaturated_peak_total_basis_terms: usize,
    pub wide_unsaturated_linear_algebra_operations: u64,
    pub wide_saturated_rational_enumeration_complete: bool,
    pub wide_saturated_rational_solution_count: usize,
    pub wide_saturated_all_solutions_replay_original_system: bool,
    pub wide_direct_saturated_groebner_solve_executed: bool,
    pub wide_saturated_ideal_certificate_complete: bool,
    pub wide_saturated_ideal_transcript_sha256: String,
    pub wide_saturated_kept_quotient_dimension: usize,
    pub wide_saturated_removed_factor_degree: usize,
    pub wide_saturated_shape_exponent: usize,
    pub wide_saturated_transformed_basis_polynomial_count: usize,
    pub wide_saturated_cofactor_membership_identities_verified: bool,
    pub wide_saturated_shape_reduction_term_products: u64,
    pub wide_saturated_bivariate_term_products: u64,
    pub fixed_f169_big_equations_match_word: bool,
    pub fixed_f169_big_determinant_matches_word: bool,
    pub fixed_f169_big_saturation_matches_word: bool,
    pub fixed_word_projection_groebner_solve_executed: bool,
    pub fixed_word_projection_leading_ideal_zero_dimensional: bool,
    pub fixed_word_projection_completeness_certified: bool,
    pub fixed_word_projection_direct_numeric_determinant_cross_check: bool,
    pub fixed_word_projection_rational_solution_count: usize,
    pub fixed_word_projection_nonsingular_solution_count: usize,
    pub all_nonsingular_word_solutions_replay_saturation: bool,
    pub fixed_word_projection_saturated_groebner_solve_executed: bool,
    pub arbitrary_precision_groebner_solve_executed: bool,
    pub varying_field_asymptotic_execution_complete: bool,
    pub exponent_improvement_established: bool,
}

pub fn verify_big_rr_saturation_control() -> Result<BigRrSaturationControl> {
    match REPORT_CACHE.get_or_init(|| {
        verify_big_rr_saturation_control_uncached().map_err(|error| format!("{error:#}"))
    }) {
        Ok(report) => Ok(report.clone()),
        Err(error) => Err(anyhow!(error.clone())),
    }
}

fn verify_big_rr_saturation_control_uncached() -> Result<BigRrSaturationControl> {
    let small_prime = certificate_for_thirteen().verify()?;
    let (small_u, small_v, small_e) = f169_big_inputs();
    let small_compiled = compile_big_normalized_rr_equations(
        3,
        &small_prime,
        &BigUint::from(2_u8),
        &small_u,
        &small_v,
        &small_e,
    )?;
    let small_bridge = compile_big_saturation(&small_compiled)?;
    let word = f169_word_system()?;
    let small_word_equations = small_bridge
        .equations
        .iter()
        .map(BridgePolynomial::to_word)
        .collect::<Result<Vec<_>>>()?;
    let small_word_determinant = small_bridge.determinant.to_word()?;
    let small_word_saturated = small_bridge
        .saturated_equations
        .iter()
        .map(BridgePolynomial::to_word)
        .collect::<Result<Vec<_>>>()?;
    let fixed_f169_big_equations_match_word = small_word_equations == word.equations;
    let fixed_f169_big_determinant_matches_word =
        small_word_determinant == word.jacobian_determinant;
    let fixed_f169_big_saturation_matches_word = small_word_saturated == word.saturated_equations;
    ensure!(
        fixed_f169_big_equations_match_word
            && fixed_f169_big_determinant_matches_word
            && fixed_f169_big_saturation_matches_word,
        "big RR bridge disagrees with the independent word compiler"
    );

    let solve = solve_prime_field_system_via_shape(&small_word_equations, &SolverLimits::default())
        .map_err(anyhow::Error::from)?;
    let fixed_word_projection_leading_ideal_zero_dimensional = solve.leading_ideal_zero_dimensional;
    let fixed_word_projection_completeness_certified = solve.completeness_certified;
    ensure!(
        fixed_word_projection_leading_ideal_zero_dimensional
            && fixed_word_projection_completeness_certified,
        "big-derived word projection lacks a complete zero-dimensional solve"
    );
    let mut nonsingular = Vec::new();
    let mut all_nonsingular_word_solutions_replay_saturation = true;
    let mut fixed_word_projection_direct_numeric_determinant_cross_check = true;
    for solution in &solve.solutions {
        let determinant = small_word_determinant
            .evaluate(solution)
            .map_err(anyhow::Error::from)?;
        let big_point = solution
            .iter()
            .copied()
            .map(BigUint::from)
            .collect::<Vec<_>>();
        let symbolic_big_determinant = small_bridge.determinant.evaluate(&big_point)?;
        let direct_big_determinant =
            direct_numeric_jacobian_determinant(&small_bridge.equations, &big_point)?;
        fixed_word_projection_direct_numeric_determinant_cross_check &= symbolic_big_determinant
            == BigUint::from(determinant)
            && symbolic_big_determinant == direct_big_determinant;
        if determinant != 0 {
            let mut augmented = solution.clone();
            augmented.push(mod_pow(determinant_nonzero(determinant)?, 11, 13));
            let replays = small_word_saturated
                .iter()
                .all(|equation| equation.evaluate(&augmented).is_ok_and(|value| value == 0));
            all_nonsingular_word_solutions_replay_saturation &= replays;
            nonsingular.push(augmented);
        }
    }
    ensure!(
        solve.solutions.len() == 3
            && nonsingular.len() == 3
            && all_nonsingular_word_solutions_replay_saturation
            && fixed_word_projection_direct_numeric_determinant_cross_check,
        "fixed big-derived word projection changed its rational solution set"
    );

    let wide_prime = wide_control_certificate().verify()?;
    let (wide_u, wide_v, wide_e) = wide_witness_inputs(wide_prime.modulus());
    let wide_compiled = compile_big_normalized_rr_equations(
        3,
        &wide_prime,
        &BigUint::from(5_u8),
        &wide_u,
        &wide_v,
        &wide_e,
    )?;
    let wide_bridge = compile_big_saturation(&wide_compiled)?;
    let arbitrary_precision_jacobian_determinant_constructed =
        !wide_bridge.determinant.terms.is_empty()
            && wide_bridge
                .determinant
                .terms
                .values()
                .any(|coefficient| coefficient.bits() > 64);
    let arbitrary_precision_saturation_equations_compiled = wide_bridge.saturated_equations.len()
        == wide_bridge.equations.len() + 1
        && wide_bridge
            .saturated_equations
            .last()
            .is_some_and(|constraint| constraint.variables == 7);
    ensure!(
        wide_prime.bits() == 133
            && wide_bridge.equations.len() == 6
            && arbitrary_precision_saturation_equations_compiled
            && wide_bridge.determinant.total_degree() == 6
            && arbitrary_precision_jacobian_determinant_constructed,
        "wide big RR saturation control did not cross the word boundary"
    );

    let wide_system_sha256 = saturation_system_sha256(&wide_bridge);
    ensure!(
        wide_system_sha256 == "71843828f0984886e1a19c35cfb46ce74348e0c0254ca7bfb41567782f8e7da4",
        "wide big RR saturation transcript hash changed: {wide_system_sha256}"
    );

    let wide_witness = [77_u64, 7, 12, 81, 46, 72]
        .into_iter()
        .map(BigUint::from)
        .collect::<Vec<_>>();
    let wide_witness_symbolic_determinant = wide_bridge.determinant.evaluate(&wide_witness)?;
    let wide_witness_direct_numeric_determinant =
        direct_numeric_jacobian_determinant(&wide_bridge.equations, &wide_witness)?;
    let wide_witness_inverse = wide_witness_symbolic_determinant.modpow(
        &(wide_prime.modulus() - BigUint::from(2_u8)),
        wide_prime.modulus(),
    );
    let mut wide_saturated_witness = wide_witness.clone();
    wide_saturated_witness.push(wide_witness_inverse.clone());
    let wide_fixture_has_explicit_nonsingular_witness =
        wide_bridge.equations.iter().all(|equation| {
            equation
                .evaluate(&wide_witness)
                .is_ok_and(|value| value.is_zero())
        }) && !wide_witness_symbolic_determinant.is_zero();
    let wide_witness_direct_numeric_determinant_matches =
        wide_witness_symbolic_determinant == wide_witness_direct_numeric_determinant;
    let wide_witness_replays_saturation = wide_bridge.saturated_equations.iter().all(|equation| {
        equation
            .evaluate(&wide_saturated_witness)
            .is_ok_and(|value| value.is_zero())
    });
    ensure!(
        wide_fixture_has_explicit_nonsingular_witness
            && wide_witness_direct_numeric_determinant_matches
            && wide_witness_replays_saturation
            && wide_witness_symbolic_determinant
                == BigUint::parse_bytes(b"3665681400971074281864484309214798442510", 10)
                    .expect("fixed wide-witness determinant decimal")
            && wide_witness_inverse
                == BigUint::parse_bytes(b"474832907280753416632448973820010066172", 10)
                    .expect("fixed wide-witness inverse decimal"),
        "wide big RR witness did not replay"
    );

    let wide_solver_equations = wide_bridge
        .equations
        .iter()
        .map(|equation| equation.to_big_solver(&wide_prime))
        .collect::<Result<Vec<_>>>()?;
    let wide_groebner_limits = BigGroebnerLimits::default();
    let wide_solver =
        solve_big_prime_field_system(&wide_prime, &wide_solver_equations, &wide_groebner_limits)
            .map_err(anyhow::Error::from)?;
    let wide_unsaturated_known_witness_returned = wide_solver
        .solutions
        .iter()
        .any(|solution| solution == &wide_witness);
    let mut wide_saturated_solutions = Vec::new();
    let mut wide_saturated_all_solutions_replay_original_system = true;
    for solution in &wide_solver.solutions {
        let determinant = wide_bridge.determinant.evaluate(solution)?;
        if determinant.is_zero() {
            continue;
        }
        let direct = direct_numeric_jacobian_determinant(&wide_bridge.equations, solution)?;
        ensure!(
            determinant == direct,
            "wide RR symbolic and numeric Jacobians disagree at a solved point"
        );
        let inverse = determinant.modpow(
            &(wide_prime.modulus() - BigUint::from(2_u8)),
            wide_prime.modulus(),
        );
        let mut lifted = solution.clone();
        lifted.push(inverse);
        wide_saturated_all_solutions_replay_original_system &=
            wide_bridge.saturated_equations.iter().all(|equation| {
                equation
                    .evaluate(&lifted)
                    .is_ok_and(|value| value.is_zero())
            });
        wide_saturated_solutions.push(lifted);
    }
    let wide_saturated_rational_enumeration_complete = wide_solver.completeness_certified
        && wide_solver.leading_ideal_zero_dimensional
        && wide_saturated_all_solutions_replay_original_system;
    ensure!(
        wide_solver.generic_biguint_component_certified
            && wide_solver.modulus_bits > u64::BITS.into()
            && wide_solver.leading_ideal_zero_dimensional
            && wide_solver.completeness_certified
            && wide_solver.standard_monomials.len() == 64
            && wide_solver.solutions.len() == 3
            && wide_solver.deterministic_transcript_sha256
                == "a217a84d3e015ff025aa4316fbaedbe346ead9d30f8e39707b83df82f73902bc"
            && wide_unsaturated_known_witness_returned
            && wide_saturated_rational_enumeration_complete
            && wide_saturated_solutions
                .iter()
                .any(|solution| solution == &wide_saturated_witness),
        "wide RR arbitrary-precision solve certificate is incomplete"
    );

    let wide_solver_determinant = wide_bridge.determinant.to_big_solver(&wide_prime)?;
    let wide_solver_saturated_equations = wide_bridge
        .saturated_equations
        .iter()
        .map(|equation| equation.to_big_solver(&wide_prime))
        .collect::<Result<Vec<_>>>()?;
    let wide_saturated_ideal = certify_big_saturation_via_shape(
        &wide_prime,
        &wide_solver_equations,
        &wide_solver_determinant,
        &wide_solver_saturated_equations,
        &wide_solver,
        &wide_groebner_limits,
        &BigSaturationShapeLimits::default(),
    )
    .map_err(anyhow::Error::from)?;
    ensure!(
        wide_saturated_ideal.ideal_equality_certified
            && wide_saturated_ideal.core_certificate_replayed_against_exact_input
            && wide_saturated_ideal.determinant_shape_reduction_verified
            && wide_saturated_ideal.original_saturated_generators_reduce_to_zero
            && wide_saturated_ideal.transformed_generators_have_membership_traces
            && wide_saturated_ideal.prime_field_projection_bijective
            && wide_saturated_ideal.every_saturated_solution_replays
            && !wide_saturated_ideal.direct_seven_variable_groebner_executed
            && !wide_saturated_ideal.varying_field_asymptotic_execution_complete
            && !wide_saturated_ideal.exponent_improvement_established
            && !wide_saturated_ideal.novel_algorithm_established
            && wide_saturated_ideal.saturated_solutions == wide_saturated_solutions,
        "wide RR ideal-level saturation certificate is incomplete"
    );

    Ok(BigRrSaturationControl {
        schema_version: 4,
        scope: "bounded complete BigUint shape solve of the six-variable 133-bit genus-three RR projection, with an ideal-level Jacobian-saturation certificate, explicit cofactor traces, and complete rational Rabinowitsch lifts; not a direct seven-variable Groebner solve, varying family, or exponent improvement",
        wide_modulus_bits: wide_prime.bits(),
        wide_modulus_decimal: wide_prime.modulus().to_str_radix(10),
        wide_nonresidue_decimal: "5".to_owned(),
        wide_genus: 3,
        wide_equation_count: wide_bridge.equations.len(),
        wide_jacobian_determinant_total_degree: wide_bridge.determinant.total_degree(),
        wide_jacobian_determinant_term_count: wide_bridge.determinant.terms.len(),
        wide_saturated_equation_count: wide_bridge.saturated_equations.len(),
        wide_remaining_term_product_budget: wide_bridge.remaining_term_products,
        bridge_initial_term_product_budget: INITIAL_TERM_PRODUCT_BUDGET,
        bridge_maximum_terms_per_polynomial: MAXIMUM_TERMS_PER_POLYNOMIAL,
        wide_system_sha256,
        arbitrary_precision_jacobian_determinant_constructed,
        arbitrary_precision_saturation_equations_compiled,
        wide_fixture_has_explicit_nonsingular_witness,
        wide_witness_coordinates_decimal: wide_saturated_witness
            .iter()
            .map(|coordinate| coordinate.to_str_radix(10))
            .collect(),
        wide_witness_symbolic_determinant_decimal: wide_witness_symbolic_determinant
            .to_str_radix(10),
        wide_witness_direct_numeric_determinant_matches,
        wide_witness_inverse_decimal: wide_witness_inverse.to_str_radix(10),
        wide_witness_replays_saturation,
        wide_unsaturated_big_groebner_solve_executed: true,
        wide_unsaturated_leading_ideal_zero_dimensional: wide_solver
            .leading_ideal_zero_dimensional,
        wide_unsaturated_completeness_certified: wide_solver.completeness_certified,
        wide_unsaturated_shape_quotient_dimension: wide_solver.standard_monomials.len(),
        wide_unsaturated_rational_solution_count: wide_solver.solutions.len(),
        wide_unsaturated_known_witness_returned,
        wide_unsaturated_solver_transcript_sha256: wide_solver
            .deterministic_transcript_sha256
            .clone(),
        wide_unsaturated_buchberger_pairs_processed: wide_solver
            .counters
            .buchberger_pairs_processed,
        wide_unsaturated_polynomial_reduction_steps: wide_solver
            .counters
            .polynomial_reduction_steps,
        wide_unsaturated_polynomial_term_products: wide_solver
            .counters
            .polynomial_term_products,
        wide_unsaturated_peak_basis_polynomials: wide_solver.counters.peak_basis_polynomials,
        wide_unsaturated_peak_total_basis_terms: wide_solver
            .counters
            .peak_total_basis_terms,
        wide_unsaturated_linear_algebra_operations: wide_solver
            .counters
            .linear_algebra_operations,
        wide_saturated_rational_enumeration_complete,
        wide_saturated_rational_solution_count: wide_saturated_solutions.len(),
        wide_saturated_all_solutions_replay_original_system,
        wide_direct_saturated_groebner_solve_executed: false,
        wide_saturated_ideal_certificate_complete: true,
        wide_saturated_ideal_transcript_sha256: wide_saturated_ideal
            .deterministic_transcript_sha256
            .clone(),
        wide_saturated_kept_quotient_dimension: wide_saturated_ideal
            .kept_shape_modulus
            .len()
            .saturating_sub(1),
        wide_saturated_removed_factor_degree: wide_saturated_ideal
            .removed_shape_factor
            .len()
            .saturating_sub(1),
        wide_saturated_shape_exponent: wide_saturated_ideal.saturation_exponent,
        wide_saturated_transformed_basis_polynomial_count: wide_saturated_ideal
            .transformed_appended_z_basis
            .len(),
        wide_saturated_cofactor_membership_identities_verified: wide_saturated_ideal
            .cofactor_trace
            .keep_membership_identity_verified
            && wide_saturated_ideal
                .cofactor_trace
                .inverse_membership_identity_verified,
        wide_saturated_shape_reduction_term_products: wide_saturated_ideal
            .counters
            .shape_reduction_term_products,
        wide_saturated_bivariate_term_products: wide_saturated_ideal
            .counters
            .bivariate_term_products,
        fixed_f169_big_equations_match_word,
        fixed_f169_big_determinant_matches_word,
        fixed_f169_big_saturation_matches_word,
        fixed_word_projection_groebner_solve_executed: true,
        fixed_word_projection_leading_ideal_zero_dimensional,
        fixed_word_projection_completeness_certified,
        fixed_word_projection_direct_numeric_determinant_cross_check,
        fixed_word_projection_rational_solution_count: solve.solutions.len(),
        fixed_word_projection_nonsingular_solution_count: nonsingular.len(),
        all_nonsingular_word_solutions_replay_saturation,
        fixed_word_projection_saturated_groebner_solve_executed: false,
        arbitrary_precision_groebner_solve_executed: true,
        varying_field_asymptotic_execution_complete: false,
        exponent_improvement_established: false,
    })
}

fn determinant_nonzero(value: u64) -> Result<u64> {
    ensure!(value != 0, "zero determinant has no inverse");
    Ok(value)
}

fn mod_pow(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut result = 1_u64;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = ((u128::from(result) * u128::from(base)) % u128::from(modulus)) as u64;
        }
        base = ((u128::from(base) * u128::from(base)) % u128::from(modulus)) as u64;
        exponent >>= 1;
    }
    result
}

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

fn certificate_for_thirteen() -> PrattCertificate {
    PrattCertificate {
        candidate: BigUint::from(13_u8),
        witness: BigUint::from(2_u8),
        factors: vec![
            factor(2, PrattCertificate::two()),
            factor(1, certificate_for_three()),
        ],
    }
}

fn wide_control_certificate() -> PrattCertificate {
    PrattCertificate {
        candidate: BigUint::parse_bytes(b"7145929705339707732730866756067132440577", 10)
            .expect("fixed 133-bit prime decimal"),
        witness: BigUint::from(5_u8),
        factors: vec![
            factor(128, PrattCertificate::two()),
            factor(1, certificate_for_three()),
            factor(1, certificate_for_seven()),
        ],
    }
}

fn f169_big_inputs() -> (
    Vec<BigQuadraticFieldElement>,
    Vec<BigQuadraticFieldElement>,
    Vec<BigQuadraticFieldElement>,
) {
    let convert = |(real, imaginary)| BigQuadraticFieldElement::from_u64(real, imaginary);
    (
        [(11, 1), (1, 6), (4, 11), (1, 0)]
            .into_iter()
            .map(convert)
            .collect(),
        [(11, 2), (1, 9), (4, 0)].into_iter().map(convert).collect(),
        [(6, 6), (6, 1), (3, 9), (4, 11), (12, 0)]
            .into_iter()
            .map(convert)
            .collect(),
    )
}

fn f169_word_system() -> Result<CompiledRrSystem> {
    compile_normalized_rr_system(
        3,
        13,
        2,
        &[
            QuadraticFieldElement::new(11, 1),
            QuadraticFieldElement::new(1, 6),
            QuadraticFieldElement::new(4, 11),
            QuadraticFieldElement::new(1, 0),
        ],
        &[
            QuadraticFieldElement::new(11, 2),
            QuadraticFieldElement::new(1, 9),
            QuadraticFieldElement::new(4, 0),
        ],
        &[
            QuadraticFieldElement::new(6, 6),
            QuadraticFieldElement::new(6, 1),
            QuadraticFieldElement::new(3, 9),
            QuadraticFieldElement::new(4, 11),
            QuadraticFieldElement::new(12, 0),
        ],
        &SolverLimits::default(),
    )
}

fn wide_witness_inputs(
    modulus: &BigUint,
) -> (
    Vec<BigQuadraticFieldElement>,
    Vec<BigQuadraticFieldElement>,
    Vec<BigQuadraticFieldElement>,
) {
    let decimal = |value: &[u8]| {
        BigUint::parse_bytes(value, 10).expect("fixed wide RR witness coefficient decimal")
    };
    debug_assert_eq!(
        modulus,
        &decimal(b"7145929705339707732730866756067132440577")
    );
    (
        vec![
            BigQuadraticFieldElement::from_u64(24, 45),
            BigQuadraticFieldElement::from_u64(44, 83),
            BigQuadraticFieldElement::from_u64(66, 38),
            BigQuadraticFieldElement::from_u64(1, 0),
        ],
        vec![
            BigQuadraticFieldElement::from_u64(90, 88),
            BigQuadraticFieldElement::from_u64(19, 55),
            BigQuadraticFieldElement::from_u64(47, 28),
        ],
        vec![
            BigQuadraticFieldElement::new(
                decimal(b"5760494354304458274344270140809855602888"),
                decimal(b"6562588504903813223936510286059273515661"),
            ),
            BigQuadraticFieldElement::new(
                decimal(b"4125055631653825455045806465609342928261"),
                BigUint::from(111_735_734_u64),
            ),
            BigQuadraticFieldElement::new(
                BigUint::zero(),
                decimal(b"7145929705339707732730866756067131938519"),
            ),
            BigQuadraticFieldElement::new(
                BigUint::zero(),
                decimal(b"7145929705339707732730866756067132433967"),
            ),
            BigQuadraticFieldElement::new(modulus - BigUint::one(), BigUint::zero()),
        ],
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn big_rr_bridge_solves_wide_projection_and_certifies_shape_saturation() {
        let report = verify_big_rr_saturation_control().unwrap();
        assert_eq!(report.wide_modulus_bits, 133);
        assert_eq!(report.wide_genus, 3);
        assert!(report.arbitrary_precision_jacobian_determinant_constructed);
        assert!(report.arbitrary_precision_saturation_equations_compiled);
        assert!(report.wide_fixture_has_explicit_nonsingular_witness);
        assert!(report.wide_witness_direct_numeric_determinant_matches);
        assert!(report.wide_witness_replays_saturation);
        assert!(report.wide_unsaturated_big_groebner_solve_executed);
        assert!(report.wide_unsaturated_leading_ideal_zero_dimensional);
        assert!(report.wide_unsaturated_completeness_certified);
        assert!(report.wide_unsaturated_known_witness_returned);
        assert!(report.wide_saturated_rational_enumeration_complete);
        assert!(report.wide_saturated_all_solutions_replay_original_system);
        assert!(!report.wide_direct_saturated_groebner_solve_executed);
        assert!(report.wide_saturated_ideal_certificate_complete);
        assert!(report.wide_saturated_cofactor_membership_identities_verified);
        assert!(report.fixed_f169_big_determinant_matches_word);
        assert!(report.fixed_f169_big_saturation_matches_word);
        assert!(report.fixed_word_projection_groebner_solve_executed);
        assert!(report.fixed_word_projection_completeness_certified);
        assert!(report.fixed_word_projection_direct_numeric_determinant_cross_check);
        assert_eq!(report.fixed_word_projection_rational_solution_count, 3);
        assert_eq!(report.fixed_word_projection_nonsingular_solution_count, 3);
        assert!(report.all_nonsingular_word_solutions_replay_saturation);
        assert!(!report.fixed_word_projection_saturated_groebner_solve_executed);
        assert!(report.arbitrary_precision_groebner_solve_executed);
        assert!(!report.varying_field_asymptotic_execution_complete);
        assert!(!report.exponent_improvement_established);
        assert_eq!(verify_big_rr_saturation_control().unwrap(), report);
    }

    #[test]
    fn bridge_budget_rejects_an_unbounded_term_product() {
        let mut budget = BridgeBudget {
            remaining_term_products: 3,
            maximum_terms_per_polynomial: 10,
        };
        assert!(budget.charge_products(2, 2).is_err());
    }

    #[test]
    fn bridge_budget_rejects_a_polynomial_above_the_term_cap() {
        let modulus = BigUint::from(13_u8);
        let mut polynomial = BridgePolynomial::zero(&modulus, 1);
        polynomial.add_term(vec![0], BigUint::one());
        polynomial.add_term(vec![1], BigUint::one());
        let budget = BridgeBudget {
            remaining_term_products: 10,
            maximum_terms_per_polynomial: 1,
        };
        assert!(budget.check_terms(&polynomial).is_err());
    }
}
