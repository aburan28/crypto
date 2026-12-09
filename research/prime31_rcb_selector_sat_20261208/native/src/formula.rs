//! Strict parsing of the two protocol-pinned EFD straight-line programs.

use serde::Deserialize;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;

const CATALOGUE_JSON: &str = include_str!("../../../../src/prime_ecc/efd/catalogue.json");
const PROTOCOL_JSON: &str = include_str!("../../protocol.json");

#[derive(Debug, Deserialize)]
struct Protocol {
    formulae: ProtocolFormulae,
}

#[derive(Debug, Deserialize)]
struct ProtocolFormulae {
    mixed: FormulaPin,
    full: FormulaPin,
}

#[derive(Debug, Deserialize)]
struct FormulaPin {
    id: String,
    program_sha256: String,
    record_sha256: String,
    assumptions: Vec<String>,
}

#[derive(Debug, Deserialize)]
struct Catalogue {
    formulas: Vec<CatalogueFormula>,
}

#[derive(Debug, Deserialize)]
struct CatalogueFormula {
    id: String,
    representation: String,
    assumptions: Vec<String>,
    program: Source,
    record: Source,
}

#[derive(Debug, Deserialize)]
struct Source {
    sha256: String,
    text: String,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Operand {
    Variable(String),
    Constant(u64),
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Operator {
    Add,
    Subtract,
    Multiply,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Instruction {
    pub output: String,
    pub left: Operand,
    pub operator: Operator,
    pub right: Operand,
}

#[derive(Clone, Debug)]
pub struct Program {
    pub id: String,
    pub assumptions: Vec<String>,
    pub program_sha256: String,
    pub record_sha256: String,
    source_text: String,
    pub instructions: Vec<Instruction>,
}

#[derive(Clone, Debug)]
pub struct PinnedFormulae {
    pub mixed: Program,
    pub full: Program,
}

/// Backend shared by native-field evaluation and functional Boolean lowering.
pub trait ProgramBackend {
    type Value: Clone;

    fn constant(&mut self, value: u64) -> Result<Self::Value, String>;
    fn add(&mut self, left: &Self::Value, right: &Self::Value) -> Result<Self::Value, String>;
    fn subtract(&mut self, left: &Self::Value, right: &Self::Value) -> Result<Self::Value, String>;
    fn multiply(&mut self, left: &Self::Value, right: &Self::Value) -> Result<Self::Value, String>;
}

impl PinnedFormulae {
    pub fn load() -> Result<Self, String> {
        let protocol: Protocol = serde_json::from_str(PROTOCOL_JSON)
            .map_err(|error| format!("parse protocol.json: {error}"))?;
        let catalogue: Catalogue = serde_json::from_str(CATALOGUE_JSON)
            .map_err(|error| format!("parse EFD catalogue: {error}"))?;
        Ok(Self {
            mixed: load_one(&catalogue, protocol.formulae.mixed)?,
            full: load_one(&catalogue, protocol.formulae.full)?,
        })
    }
}

impl Program {
    /// Return the exact catalogue bytes, including the final newline.
    pub fn reemit(&self) -> &str {
        &self.source_text
    }

    pub fn evaluate<B: ProgramBackend>(
        &self,
        backend: &mut B,
        mut values: BTreeMap<String, B::Value>,
    ) -> Result<BTreeMap<String, B::Value>, String> {
        for instruction in &self.instructions {
            let left = resolve(backend, &values, &instruction.left)?;
            let right = resolve(backend, &values, &instruction.right)?;
            let value = match instruction.operator {
                Operator::Add => backend.add(&left, &right)?,
                Operator::Subtract => backend.subtract(&left, &right)?,
                Operator::Multiply => backend.multiply(&left, &right)?,
            };
            values.insert(instruction.output.clone(), value);
        }
        Ok(values)
    }
}

fn resolve<B: ProgramBackend>(
    backend: &mut B,
    values: &BTreeMap<String, B::Value>,
    operand: &Operand,
) -> Result<B::Value, String> {
    match operand {
        Operand::Constant(value) => backend.constant(*value),
        Operand::Variable(name) => values
            .get(name)
            .cloned()
            .ok_or_else(|| format!("EFD program reads {name:?} before assignment")),
    }
}

fn load_one(catalogue: &Catalogue, pin: FormulaPin) -> Result<Program, String> {
    let formula = catalogue
        .formulas
        .iter()
        .find(|formula| formula.id == pin.id)
        .ok_or_else(|| format!("pinned EFD formula {:?} is absent", pin.id))?;
    if formula.representation != "shortw/projective" {
        return Err(format!(
            "{} has representation {}; expected shortw/projective",
            formula.id, formula.representation
        ));
    }
    if formula.assumptions != pin.assumptions {
        return Err(format!(
            "{} assumption list differs from protocol",
            formula.id
        ));
    }
    check_source(
        "program",
        &formula.id,
        &formula.program,
        &pin.program_sha256,
    )?;
    check_source("record", &formula.id, &formula.record, &pin.record_sha256)?;
    let instructions = formula
        .program
        .text
        .lines()
        .map(parse_instruction)
        .collect::<Result<Vec<_>, _>>()?;
    if instructions.is_empty() {
        return Err(format!("{} has an empty EFD program", formula.id));
    }
    Ok(Program {
        id: formula.id.clone(),
        assumptions: formula.assumptions.clone(),
        program_sha256: pin.program_sha256,
        record_sha256: pin.record_sha256,
        source_text: formula.program.text.clone(),
        instructions,
    })
}

fn check_source(kind: &str, id: &str, source: &Source, pinned: &str) -> Result<(), String> {
    if source.sha256 != pinned {
        return Err(format!(
            "{id} {kind} metadata digest {} differs from protocol {pinned}",
            source.sha256
        ));
    }
    let actual = sha256_hex(source.text.as_bytes());
    if actual != pinned {
        return Err(format!(
            "{id} {kind} bytes hash to {actual}; expected {pinned}"
        ));
    }
    Ok(())
}

fn parse_instruction(line: &str) -> Result<Instruction, String> {
    let (output, expression) = line
        .split_once('=')
        .ok_or_else(|| format!("EFD instruction lacks '=': {line:?}"))?;
    let output = output.trim();
    if !valid_identifier(output) {
        return Err(format!("invalid EFD output identifier {output:?}"));
    }
    let compact = expression
        .bytes()
        .filter(|byte| !byte.is_ascii_whitespace())
        .collect::<Vec<_>>();
    let expression = std::str::from_utf8(&compact).map_err(|error| error.to_string())?;
    let operators = expression
        .char_indices()
        .filter(|(index, character)| *index != 0 && matches!(character, '+' | '-' | '*'))
        .collect::<Vec<_>>();
    if operators.len() != 1 {
        return Err(format!(
            "EFD instruction is not one binary operation: {line:?}"
        ));
    }
    let (offset, character) = operators[0];
    let left = parse_operand(&expression[..offset])?;
    let right = parse_operand(&expression[offset + character.len_utf8()..])?;
    let operator = match character {
        '+' => Operator::Add,
        '-' => Operator::Subtract,
        '*' => Operator::Multiply,
        _ => unreachable!("operator filter"),
    };
    Ok(Instruction {
        output: output.to_owned(),
        left,
        operator,
        right,
    })
}

fn parse_operand(token: &str) -> Result<Operand, String> {
    if token.is_empty() {
        return Err("empty EFD operand".into());
    }
    if token.bytes().all(|byte| byte.is_ascii_digit()) {
        return token
            .parse::<u64>()
            .map(Operand::Constant)
            .map_err(|error| format!("invalid EFD constant {token:?}: {error}"));
    }
    if valid_identifier(token) {
        Ok(Operand::Variable(token.to_owned()))
    } else {
        Err(format!("invalid EFD operand {token:?}"))
    }
}

fn valid_identifier(value: &str) -> bool {
    !value.is_empty()
        && value
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || byte == b'_')
}

pub fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_pinned_programs_parse_and_reemit() {
        let formulae = PinnedFormulae::load().unwrap();
        assert_eq!(formulae.mixed.instructions.len(), 33);
        assert_eq!(formulae.full.instructions.len(), 40);
        assert_eq!(
            sha256_hex(formulae.mixed.reemit().as_bytes()),
            "4ba5ac202b416fac73e705d194092f8176d9d71c6d9184ec3020b9897694588d"
        );
        assert_eq!(
            sha256_hex(formulae.full.reemit().as_bytes()),
            "35346d824e10e7e8be32fdf0f6746c8eb03841c7eddc01fbf3ce149af97e0971"
        );
    }

    #[test]
    fn parser_rejects_non_straight_line_expression() {
        assert!(parse_instruction("t0 = X1*X2+Y1").is_err());
        assert!(parse_instruction("t0 = (X1*X2)").is_err());
        assert!(parse_instruction("not an instruction").is_err());
    }
}
