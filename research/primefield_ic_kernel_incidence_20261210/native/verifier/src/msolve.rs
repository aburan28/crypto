//! Strict parser for the pinned msolve finite-field parametrization grammar.
//!
//! The grammar and sign convention are adapted to Protocol 019 from the
//! repository's independently tested parser at commit 9bdde1127a1f8cfd6695:
//! `research/prime_shared_coefficient_sat_20261031/native/src/msolve.rs`.
//! They are cross-checked against msolve v0.11.0 commit cc044551f8e202d0069,
//! `src/msolve/msolve.c:104-228` and `doc/msolve-tutorial.tex:685-902`.

use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug, Eq, PartialEq)]
enum Value {
    Integer(i64),
    Name(String),
    List(Vec<Self>),
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Polynomial {
    coefficients: Vec<u32>,
}

impl Polynomial {
    fn evaluate(&self, value: u32, modulus: u32) -> u32 {
        self.coefficients
            .iter()
            .rev()
            .fold(0_u32, |sum, coefficient| {
                ((u64::from(sum) * u64::from(value) + u64::from(*coefficient)) % u64::from(modulus))
                    as u32
            })
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Parametrization {
    modulus: u32,
    quotient_dimension: usize,
    names: Vec<String>,
    linear_form: Vec<u32>,
    elimination: Polynomial,
    denominator: Polynomial,
    coordinates: Vec<Polynomial>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum Outcome {
    EmptyAlgebraicClosure,
    PositiveDimensional,
    Finite(Parametrization),
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ExtractedModels {
    pub algebraic_closure_empty: bool,
    pub quotient_dimension: Option<usize>,
    pub elimination_degree: Option<usize>,
    pub base_field_parameter_roots: usize,
    pub variable_order: Vec<String>,
    pub linear_form: Vec<u32>,
    pub extra_solver_variables: Vec<String>,
    pub assignments: Vec<BTreeMap<String, u32>>,
}

struct Parser<'a> {
    input: &'a [u8],
    position: usize,
}

impl<'a> Parser<'a> {
    const fn new(input: &'a str) -> Self {
        Self {
            input: input.as_bytes(),
            position: 0,
        }
    }

    fn parse(mut self) -> Result<Value, String> {
        self.skip_whitespace();
        let value = self.parse_value()?;
        self.skip_whitespace();
        self.expect_byte(b':', "top-level result terminator ':'")?;
        self.skip_whitespace();
        if self.position != self.input.len() {
            return Err(format!("trailing msolve output at byte {}", self.position));
        }
        Ok(value)
    }

    fn parse_value(&mut self) -> Result<Value, String> {
        self.skip_whitespace();
        match self.peek() {
            Some(b'[') => self.parse_list(),
            Some(b'\'') => self.parse_name(),
            Some(b'-' | b'0'..=b'9') => self.parse_integer(),
            Some(byte) => Err(format!(
                "unexpected byte '{}' at byte {}",
                char::from(byte),
                self.position
            )),
            None => Err("unexpected end of msolve output".to_owned()),
        }
    }

    fn parse_list(&mut self) -> Result<Value, String> {
        self.expect_byte(b'[', "list opener '['")?;
        self.skip_whitespace();
        let mut values = Vec::new();
        if self.peek() == Some(b']') {
            self.position += 1;
            return Ok(Value::List(values));
        }
        loop {
            values.push(self.parse_value()?);
            self.skip_whitespace();
            match self.peek() {
                Some(b',') => {
                    self.position += 1;
                    self.skip_whitespace();
                    if self.peek() == Some(b']') {
                        return Err(format!("trailing list comma at byte {}", self.position));
                    }
                }
                Some(b']') => {
                    self.position += 1;
                    break;
                }
                Some(byte) => {
                    return Err(format!(
                        "expected ',' or ']', found '{}' at byte {}",
                        char::from(byte),
                        self.position
                    ));
                }
                None => return Err("unterminated msolve list".to_owned()),
            }
        }
        Ok(Value::List(values))
    }

    fn parse_name(&mut self) -> Result<Value, String> {
        self.expect_byte(b'\'', "name opener quote")?;
        let start = self.position;
        while self.peek().is_some_and(is_name_byte) {
            self.position += 1;
        }
        if self.position == start || self.peek() != Some(b'\'') {
            return Err(format!("invalid msolve name at byte {start}"));
        }
        let name = std::str::from_utf8(&self.input[start..self.position])
            .map_err(|_| "msolve name is not UTF-8".to_owned())?
            .to_owned();
        self.position += 1;
        Ok(Value::Name(name))
    }

    fn parse_integer(&mut self) -> Result<Value, String> {
        let start = self.position;
        if self.peek() == Some(b'-') {
            self.position += 1;
        }
        let digits = self.position;
        while self.peek().is_some_and(|byte| byte.is_ascii_digit()) {
            self.position += 1;
        }
        if self.position == digits {
            return Err(format!("missing integer digits at byte {start}"));
        }
        let token = std::str::from_utf8(&self.input[start..self.position])
            .map_err(|_| "msolve integer is not UTF-8".to_owned())?;
        Ok(Value::Integer(token.parse::<i64>().map_err(|_| {
            format!("msolve integer is out of range: {token}")
        })?))
    }

    fn expect_byte(&mut self, expected: u8, description: &str) -> Result<(), String> {
        if self.peek() != Some(expected) {
            return Err(format!("expected {description} at byte {}", self.position));
        }
        self.position += 1;
        Ok(())
    }

    const fn peek(&self) -> Option<u8> {
        if self.position < self.input.len() {
            Some(self.input[self.position])
        } else {
            None
        }
    }

    fn skip_whitespace(&mut self) {
        while self.peek().is_some_and(|byte| byte.is_ascii_whitespace()) {
            self.position += 1;
        }
    }
}

const fn is_name_byte(byte: u8) -> bool {
    byte.is_ascii_alphanumeric() || byte == b'_'
}

fn as_list<'a>(value: &'a Value, context: &str) -> Result<&'a [Value], String> {
    if let Value::List(values) = value {
        Ok(values)
    } else {
        Err(format!("{context} must be a list"))
    }
}

fn as_integer(value: &Value, context: &str) -> Result<i64, String> {
    if let Value::Integer(integer) = value {
        Ok(*integer)
    } else {
        Err(format!("{context} must be an integer"))
    }
}

fn to_usize(value: &Value, context: &str) -> Result<usize, String> {
    usize::try_from(as_integer(value, context)?)
        .map_err(|_| format!("{context} must be a nonnegative usize"))
}

fn to_u32(value: &Value, context: &str) -> Result<u32, String> {
    u32::try_from(as_integer(value, context)?)
        .map_err(|_| format!("{context} must be a nonnegative u32"))
}

fn parse_polynomial(value: &Value, modulus: u32, context: &str) -> Result<Polynomial, String> {
    let polynomial = as_list(value, context)?;
    if polynomial.len() != 2 {
        return Err(format!("{context} must have degree and coefficient list"));
    }
    let degree = as_integer(&polynomial[0], &format!("{context} degree"))?;
    let raw = as_list(&polynomial[1], &format!("{context} coefficients"))?;
    let coefficients = raw
        .iter()
        .enumerate()
        .map(|(index, coefficient)| {
            let coefficient = to_u32(coefficient, &format!("{context} coefficient {index}"))?;
            if coefficient >= modulus {
                return Err(format!(
                    "{context} coefficient {index} is not canonical modulo {modulus}"
                ));
            }
            Ok(coefficient)
        })
        .collect::<Result<Vec<_>, String>>()?;
    if degree == -1 {
        if coefficients != [0] {
            return Err(format!("{context} noncanonical zero polynomial"));
        }
        return Ok(Polynomial {
            coefficients: vec![0],
        });
    }
    let degree = usize::try_from(degree)
        .map_err(|_| format!("{context} degree must be -1 or nonnegative"))?;
    if coefficients.len() != degree + 1 {
        return Err(format!(
            "{context} degree {degree} disagrees with {} coefficients",
            coefficients.len()
        ));
    }
    if coefficients.last() == Some(&0) {
        return Err(format!("{context} has a zero leading coefficient"));
    }
    Ok(Polynomial { coefficients })
}

fn parse_outcome(output: &str) -> Result<Outcome, String> {
    let root = Parser::new(output).parse()?;
    let top = as_list(&root, "top-level msolve result")?;
    if top == [Value::Integer(-1)] {
        return Ok(Outcome::EmptyAlgebraicClosure);
    }
    if top.len() == 4
        && top[0] == Value::Integer(1)
        && top[2] == Value::Integer(-1)
        && top[3] == Value::List(Vec::new())
    {
        let _ = to_usize(&top[1], "positive-dimensional variable count")?;
        return Ok(Outcome::PositiveDimensional);
    }
    if top.len() != 2 || top[0] != Value::Integer(0) {
        return Err("unrecognized top-level msolve outcome".to_owned());
    }
    Ok(Outcome::Finite(parse_parametrization(as_list(
        &top[1],
        "finite msolve payload",
    )?)?))
}

fn parse_parametrization(payload: &[Value]) -> Result<Parametrization, String> {
    if payload.len() != 6 {
        return Err(format!(
            "finite msolve payload has {} fields; expected 6",
            payload.len()
        ));
    }
    let modulus = to_u32(&payload[0], "msolve characteristic")?;
    if modulus < 2 {
        return Err("msolve characteristic must be at least 2".to_owned());
    }
    let variable_count = to_usize(&payload[1], "msolve variable count")?;
    let quotient_dimension = to_usize(&payload[2], "msolve quotient dimension")?;
    if variable_count == 0 || quotient_dimension == 0 {
        return Err("finite msolve result requires variables and positive dimension".to_owned());
    }
    let raw_names = as_list(&payload[3], "msolve variable names")?;
    if raw_names.len() != variable_count {
        return Err("msolve variable count disagrees with names".to_owned());
    }
    let names = raw_names
        .iter()
        .map(|value| match value {
            Value::Name(name) => Ok(name.clone()),
            _ => Err("msolve variable name must be quoted".to_owned()),
        })
        .collect::<Result<Vec<_>, String>>()?;
    if names.iter().collect::<BTreeSet<_>>().len() != names.len() {
        return Err("msolve variable names are not unique".to_owned());
    }
    let raw_linear_form = as_list(&payload[4], "msolve linear form")?;
    if raw_linear_form.len() != variable_count {
        return Err("msolve variable count disagrees with linear form".to_owned());
    }
    let modulus_i64 = i64::from(modulus);
    let linear_form = raw_linear_form
        .iter()
        .enumerate()
        .map(|(index, value)| {
            let coefficient = as_integer(value, &format!("linear-form coefficient {index}"))?;
            let _ = i32::try_from(coefficient)
                .map_err(|_| format!("linear-form coefficient {index} does not fit i32"))?;
            u32::try_from(coefficient.rem_euclid(modulus_i64))
                .map_err(|_| "normalized linear-form coefficient overflow".to_owned())
        })
        .collect::<Result<Vec<_>, String>>()?;
    let parametrizations = as_list(&payload[5], "msolve parametrization block")?;
    if parametrizations.len() != 2 || parametrizations[0] != Value::Integer(1) {
        return Err("msolve output must contain exactly one parametrization".to_owned());
    }
    let body = as_list(&parametrizations[1], "msolve parametrization body")?;
    if body.len() != 3 {
        return Err("msolve parametrization body must have three fields".to_owned());
    }
    let elimination = parse_polynomial(&body[0], modulus, "elimination polynomial")?;
    let denominator = parse_polynomial(&body[1], modulus, "denominator polynomial")?;
    if denominator.coefficients == [0] {
        return Err("msolve denominator polynomial must be nonzero".to_owned());
    }
    let raw_coordinates = as_list(&body[2], "coordinate list")?;
    if raw_coordinates.len() + 1 != variable_count {
        return Err("msolve coordinate count must be variable count minus one".to_owned());
    }
    let coordinates = raw_coordinates
        .iter()
        .enumerate()
        .map(|(index, wrapped)| {
            let wrapped = as_list(wrapped, &format!("coordinate wrapper {index}"))?;
            if wrapped.len() != 1 {
                return Err(format!(
                    "coordinate wrapper {index} must contain one polynomial"
                ));
            }
            parse_polynomial(&wrapped[0], modulus, &format!("coordinate {index}"))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let elimination_degree = elimination.coefficients.len().saturating_sub(1);
    if elimination_degree == 0 || elimination_degree > quotient_dimension {
        return Err(format!(
            "elimination degree {elimination_degree} is incompatible with quotient dimension {quotient_dimension}"
        ));
    }
    Ok(Parametrization {
        modulus,
        quotient_dimension,
        names,
        linear_form,
        elimination,
        denominator,
        coordinates,
    })
}

fn power(mut base: u32, mut exponent: u32, modulus: u32) -> u32 {
    let mut result = 1_u64;
    let mut base64 = u64::from(base % modulus);
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = result * base64 % u64::from(modulus);
        }
        base64 = base64 * base64 % u64::from(modulus);
        exponent >>= 1;
    }
    base = result as u32;
    base
}

fn base_field_points(
    parametrization: &Parametrization,
) -> Result<Vec<BTreeMap<String, u32>>, String> {
    let modulus = parametrization.modulus;
    let mut points = Vec::new();
    let mut unique = BTreeSet::new();
    for parameter in 0..modulus {
        if parametrization.elimination.evaluate(parameter, modulus) != 0 {
            continue;
        }
        let denominator = parametrization.denominator.evaluate(parameter, modulus);
        if denominator == 0 {
            return Err(format!(
                "msolve denominator vanishes at base-field parameter {parameter}"
            ));
        }
        let inverse = power(denominator, modulus - 2, modulus);
        let mut point = BTreeMap::new();
        let mut ordered = Vec::with_capacity(parametrization.names.len());
        for (name, coordinate) in parametrization
            .names
            .iter()
            .take(parametrization.names.len() - 1)
            .zip(&parametrization.coordinates)
        {
            let coordinate = coordinate.evaluate(parameter, modulus);
            let negated = if coordinate == 0 {
                0
            } else {
                modulus - coordinate
            };
            let value = ((u64::from(negated) * u64::from(inverse)) % u64::from(modulus)) as u32;
            point.insert(name.clone(), value);
            ordered.push(value);
        }
        let parameter_name = parametrization
            .names
            .last()
            .expect("finite parametrization has at least one name");
        point.insert(parameter_name.clone(), parameter);
        ordered.push(parameter);
        if !unique.insert(ordered) {
            return Err(format!(
                "msolve parametrization repeats a base-field point at parameter {parameter}"
            ));
        }
        points.push(point);
    }
    Ok(points)
}

pub fn extract_models(
    output: &str,
    expected_modulus: u32,
    expected_names: &BTreeSet<String>,
) -> Result<ExtractedModels, String> {
    let outcome = parse_outcome(output)?;
    let Outcome::Finite(parametrization) = outcome else {
        return match outcome {
            Outcome::EmptyAlgebraicClosure => Ok(ExtractedModels {
                algebraic_closure_empty: true,
                quotient_dimension: None,
                elimination_degree: None,
                base_field_parameter_roots: 0,
                variable_order: Vec::new(),
                linear_form: Vec::new(),
                extra_solver_variables: Vec::new(),
                assignments: Vec::new(),
            }),
            Outcome::PositiveDimensional => {
                Err("msolve reported a positive-dimensional solution set".to_owned())
            }
            Outcome::Finite(_) => unreachable!(),
        };
    };
    if parametrization.modulus != expected_modulus {
        return Err(format!(
            "msolve characteristic {} does not match expected modulus {expected_modulus}",
            parametrization.modulus
        ));
    }
    let actual_names = parametrization
        .names
        .iter()
        .cloned()
        .collect::<BTreeSet<_>>();
    if let Some(missing) = expected_names.difference(&actual_names).next() {
        return Err(format!("msolve output omits canonical variable {missing}"));
    }
    let extra_solver_variables = actual_names
        .difference(expected_names)
        .cloned()
        .collect::<Vec<_>>();
    if !extra_solver_variables.is_empty() && extra_solver_variables != ["A"] {
        return Err(format!(
            "msolve output has unexpected separating variables: {}",
            extra_solver_variables.join(",")
        ));
    }
    let points = base_field_points(&parametrization)?;
    let assignments = points
        .iter()
        .map(|point| {
            expected_names
                .iter()
                .map(|name| {
                    point
                        .get(name)
                        .copied()
                        .map(|value| (name.clone(), value))
                        .ok_or_else(|| format!("msolve point omits {name}"))
                })
                .collect::<Result<BTreeMap<_, _>, String>>()
        })
        .collect::<Result<Vec<_>, String>>()?;
    Ok(ExtractedModels {
        algebraic_closure_empty: false,
        quotient_dimension: Some(parametrization.quotient_dimension),
        elimination_degree: Some(parametrization.elimination.coefficients.len() - 1),
        base_field_parameter_roots: points.len(),
        variable_order: parametrization.names,
        linear_form: parametrization.linear_form,
        extra_solver_variables,
        assignments,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const MULTY_F3: &str =
        "[0,[3,2,3,['x','y'],[0,1],[1,[[3,[0,2,0,1]],[0,[1]],[[[2,[0,0,2]]]]]]]]:\n";
    const EXTENSION_ONLY_F3: &str = "[0,[3,1,2,['x'],[1],[1,[[2,[1,0,1]],[0,[1]],[]]]]]:\n";

    #[test]
    fn finite_field_parametrization_recovers_coordinate_sign() {
        let expected = BTreeSet::from(["x".to_owned(), "y".to_owned()]);
        let extracted = extract_models(MULTY_F3, 3, &expected).unwrap();
        let observed = extracted
            .assignments
            .iter()
            .map(|point| (point["x"], point["y"]))
            .collect::<BTreeSet<_>>();
        assert_eq!(observed, BTreeSet::from([(0, 0), (1, 1), (1, 2)]));
    }

    #[test]
    fn extension_only_roots_are_filtered() {
        let expected = BTreeSet::from(["x".to_owned()]);
        let extracted = extract_models(EXTENSION_ONLY_F3, 3, &expected).unwrap();
        assert!(extracted.assignments.is_empty());
        assert_eq!(extracted.quotient_dimension, Some(2));
    }

    #[test]
    fn empty_positive_and_malformed_outcomes_fail_closed() {
        let expected = BTreeSet::from(["x".to_owned()]);
        assert!(
            extract_models("[-1]:\n", 3, &expected)
                .unwrap()
                .algebraic_closure_empty
        );
        assert!(extract_models("[1,1,-1,[]]:\n", 3, &expected).is_err());
        assert!(extract_models("[-1]", 3, &expected).is_err());
        assert!(extract_models("[-1]: trailing", 3, &expected).is_err());
    }

    #[test]
    fn duplicate_names_and_noncanonical_coefficients_are_rejected() {
        let expected = BTreeSet::from(["x".to_owned(), "y".to_owned()]);
        let duplicate = MULTY_F3.replacen("'y'", "'x'", 1);
        let noncanonical = MULTY_F3.replacen("[0,2,0,1]", "[0,3,0,1]", 1);
        assert!(extract_models(&duplicate, 3, &expected).is_err());
        assert!(extract_models(&noncanonical, 3, &expected).is_err());
    }
}
