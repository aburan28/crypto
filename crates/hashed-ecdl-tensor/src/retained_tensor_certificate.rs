//! Independent checking of retained parent-tensor entry tables.
//!
//! The verifier consumes only serialized parent topology, an accepted
//! factorization certificate, and concrete source/lifted coordinates.  It
//! checks exact parent-port order, source-table coverage, creation-precision
//! canonicality, canonical predicate-program evaluation, and coordinate
//! lifting into the current ring.  Predicate programs and native equality
//! sources are evaluated independently from the live native evaluator; no
//! callback is trusted.

use crate::child_provenance_certificate::{OldTensorSource, ParentSide};
use crate::factorization_certificate::{
    verify as verify_factorization, Certificate as FactorizationCertificate,
};
use crate::packing_provenance_certificate::{
    verify as verify_packing, Certificate as PackingCertificate,
};
use crate::ring::{Element, Ring};
use crate::{BigUint, Meter};
use num_traits::Zero;
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

/// Current retained-entry wire schema.
pub const SCHEMA: u32 = 4;

/// A canonical predicate program supplies this table.
pub const SOURCE_PREDICATE_PROGRAM: u8 = 0;
/// The two ports must be equal, with no value pin.
pub const SOURCE_EQUALITY: u8 = 1;
/// The two ports must both be false.
pub const SOURCE_EQUALITY_FALSE: u8 = 2;
/// The two ports must both be true.
pub const SOURCE_EQUALITY_TRUE: u8 = 3;

/// One complete truth table at its immutable creation precision and after
/// canonical coordinate lifting to the current precision.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct EntryTable {
    /// Parent side and vertex supplying this tensor.
    pub source: OldTensorSource,
    /// Number of parent ports, in their checked source order.
    pub arity: usize,
    /// Precision at which the source tensor is evaluated.
    pub creation_precision: usize,
    /// Independently replayed source semantics tag.
    pub source_kind: u8,
    /// Deterministic bytes from the live canonical predicate program.
    /// Equality sources require this field to be empty.
    pub predicate_program: Vec<u8>,
    /// Source-precision coordinates, in little-endian assignment-mask order.
    pub source_values: Vec<Vec<BigUint>>,
    /// The independently replayed coordinate lifts at current precision.
    pub lifted_values: Vec<Vec<BigUint>>,
}

/// Finite retained-entry data attached to one checked parent graph.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Certificate {
    /// Wire schema version.
    pub schema: u32,
    /// Extension degree shared by source and current rings.
    pub degree: usize,
    /// Current recursive contraction precision.
    pub current_precision: usize,
    /// Every row table followed by every column table in parent vertex order.
    pub tables: Vec<EntryTable>,
}

/// Dimensions accepted by the independent retained-entry replay.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct VerificationSummary {
    /// Parent edges whose endpoint topology was replayed.
    pub edges: usize,
    /// Retained source tensors, including isolates.
    pub tables: usize,
    /// Truth-table values checked at both precisions.
    pub values: usize,
    /// Extension coordinates checked at both precisions.
    pub coordinates: usize,
    /// Canonical predicate-program bytes independently parsed and evaluated.
    pub program_bytes: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum IndependentBit {
    Constant(bool),
    Port(usize),
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum IndependentOperation {
    Constant(Vec<BigUint>),
    Not,
    And,
    Or,
    LessThanBit,
    IntegerAddBit,
}

impl IndependentOperation {
    fn shape(&self) -> (usize, usize) {
        match self {
            Self::Constant(outputs) => (0, outputs.len()),
            Self::Not => (1, 1),
            Self::And | Self::Or => (2, 1),
            Self::LessThanBit => (3, 1),
            Self::IntegerAddBit => (3, 2),
        }
    }

    fn evaluate(&self, input: &[BigUint]) -> Result<Vec<BigUint>, String> {
        let (inputs, _) = self.shape();
        if input.len() != inputs {
            return Err("retained entry predicate program input count".into());
        }
        Ok(match self {
            Self::Constant(outputs) => outputs.clone(),
            Self::Not => vec![BigUint::from(u8::from(input[0].is_zero()))],
            Self::And => vec![&input[0] * &input[1]],
            Self::Or => vec![BigUint::from(u8::from(
                !input[0].is_zero() || !input[1].is_zero(),
            ))],
            Self::LessThanBit => vec![if input[0] == input[1] {
                input[2].clone()
            } else {
                BigUint::from(u8::from(input[0] < input[1]))
            }],
            Self::IntegerAddBit => {
                let sum = u8::from(!input[0].is_zero())
                    + u8::from(!input[1].is_zero())
                    + u8::from(!input[2].is_zero());
                vec![BigUint::from(sum & 1), BigUint::from(sum >> 1)]
            }
        })
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct IndependentPredicateProgram {
    words: Vec<Vec<IndependentBit>>,
    input_words: usize,
    operation: IndependentOperation,
}

impl IndependentPredicateProgram {
    fn parse(bytes: &[u8], arity: usize, meter: &mut Meter) -> Result<Self, String> {
        let mut reader = IndependentReader::new(bytes);
        let input_words = reader.index()?;
        let word_count = reader.length(meter, "retained predicate program words")?;
        let mut words = Vec::with_capacity(word_count);
        for _ in 0..word_count {
            let bit_count = reader.length(meter, "retained predicate program bits")?;
            let mut word = Vec::with_capacity(bit_count);
            for _ in 0..bit_count {
                word.push(match reader.byte()? {
                    0 => IndependentBit::Constant(false),
                    1 => IndependentBit::Constant(true),
                    2 => IndependentBit::Port(reader.index()?),
                    _ => return Err("retained entry predicate program bit".into()),
                });
            }
            words.push(word);
        }
        let operation = match reader.byte()? {
            0 => {
                let count = reader.length(meter, "retained predicate constant outputs")?;
                let mut outputs = Vec::with_capacity(count);
                for _ in 0..count {
                    outputs.push(reader.biguint(meter)?);
                }
                IndependentOperation::Constant(outputs)
            }
            1 => IndependentOperation::Not,
            2 => IndependentOperation::And,
            3 => IndependentOperation::Or,
            4 => IndependentOperation::LessThanBit,
            5 => IndependentOperation::IntegerAddBit,
            _ => return Err("retained entry predicate program operation".into()),
        };
        if !reader.is_empty() {
            return Err("retained entry predicate program trailing bytes".into());
        }
        let program = Self {
            words,
            input_words,
            operation,
        };
        program.validate(arity)?;
        Ok(program)
    }

    fn validate(&self, arity: usize) -> Result<(), String> {
        let (inputs, outputs) = self.operation.shape();
        if self.input_words != inputs || self.words.len() != inputs + outputs {
            return Err("retained entry predicate program shape".into());
        }
        if matches!(
            self.operation,
            IndependentOperation::LessThanBit | IndependentOperation::IntegerAddBit
        ) && self.words.iter().any(|word| word.len() != 1)
        {
            return Err("retained entry predicate arithmetic word width".into());
        }
        let mut ports = vec![false; arity];
        for bit in self.words.iter().flatten() {
            if let IndependentBit::Port(port) = bit {
                if *port >= arity || ports[*port] {
                    return Err("retained entry predicate program port map".into());
                }
                ports[*port] = true;
            }
        }
        if ports.iter().any(|used| !used) {
            return Err("retained entry predicate program port coverage".into());
        }
        Ok(())
    }

    fn evaluate(&self, ports: &[bool]) -> Result<bool, String> {
        self.validate(ports.len())?;
        let mut values = Vec::with_capacity(self.words.len());
        for word in &self.words {
            let mut value = BigUint::default();
            for (position, bit) in word.iter().enumerate() {
                let set = match bit {
                    IndependentBit::Constant(value) => *value,
                    IndependentBit::Port(port) => ports[*port],
                };
                if set {
                    value.set_bit(
                        u64::try_from(position)
                            .map_err(|_| "retained entry predicate bit position")?,
                        true,
                    );
                }
            }
            values.push(value);
        }
        let expected = self.operation.evaluate(&values[..self.input_words])?;
        Ok(expected == values[self.input_words..])
    }
}

struct IndependentReader<'a> {
    bytes: &'a [u8],
    position: usize,
}

impl<'a> IndependentReader<'a> {
    fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, position: 0 }
    }

    fn take(&mut self, length: usize) -> Result<&'a [u8], String> {
        let end = self
            .position
            .checked_add(length)
            .ok_or_else(|| "retained entry predicate program position".to_string())?;
        let value = self
            .bytes
            .get(self.position..end)
            .ok_or_else(|| "retained entry predicate program truncated".to_string())?;
        self.position = end;
        Ok(value)
    }

    fn byte(&mut self) -> Result<u8, String> {
        Ok(self.take(1)?[0])
    }

    fn index(&mut self) -> Result<usize, String> {
        let bytes: [u8; 8] = self
            .take(8)?
            .try_into()
            .map_err(|_| "retained entry predicate program integer width".to_string())?;
        usize::try_from(u64::from_le_bytes(bytes))
            .map_err(|_| "retained entry predicate program integer range".into())
    }

    fn length(&mut self, meter: &mut Meter, label: &str) -> Result<usize, String> {
        let length = self.index()?;
        meter
            .vector(length, label)
            .map_err(|error| error.to_string())?;
        Ok(length)
    }

    fn biguint(&mut self, meter: &mut Meter) -> Result<BigUint, String> {
        let length = self.length(meter, "retained predicate program integer bytes")?;
        let bytes = self.take(length)?;
        if bytes.last() == Some(&0) {
            return Err("retained entry predicate program noncanonical integer".into());
        }
        Ok(BigUint::from_bytes_le(bytes))
    }

    fn is_empty(&self) -> bool {
        self.position == self.bytes.len()
    }
}

fn checked_sum(values: &[usize], label: &str) -> Result<usize, String> {
    values.iter().try_fold(0usize, |sum, &value| {
        sum.checked_add(value)
            .ok_or_else(|| format!("{label} overflow"))
    })
}

fn checked_product(values: &[usize], label: &str) -> Result<usize, String> {
    values.iter().try_fold(1usize, |product, &value| {
        product
            .checked_mul(value)
            .ok_or_else(|| format!("{label} overflow"))
    })
}

fn parent_arities(packing: &PackingCertificate) -> Result<(Vec<usize>, Vec<usize>), String> {
    let mut rows = vec![BTreeSet::new(); packing.row_labels.len()];
    let mut columns = vec![BTreeSet::new(); packing.column_labels.len()];
    for edge in &packing.edges {
        if edge.left >= rows.len()
            || edge.right >= columns.len()
            || !rows[edge.left].insert(edge.left_port)
            || !columns[edge.right].insert(edge.right_port)
        {
            return Err("retained entry parent ports".into());
        }
    }
    if rows
        .iter()
        .chain(&columns)
        .any(|ports| !ports.iter().copied().eq(0..ports.len()))
    {
        return Err("retained entry parent port order".into());
    }
    Ok((
        rows.into_iter().map(|ports| ports.len()).collect(),
        columns.into_iter().map(|ports| ports.len()).collect(),
    ))
}

fn validate_coordinates(
    coordinates: &[BigUint],
    degree: usize,
    modulus: &BigUint,
    label: &str,
) -> Result<(), String> {
    if coordinates.len() != degree || coordinates.iter().any(|value| value >= modulus) {
        return Err(label.into());
    }
    Ok(())
}

/// Verify complete source-table coverage, canonical program evaluation, and
/// exact coordinate lifting.
///
/// The factorization and packing certificates are rechecked first. Each
/// source table is then tied to an independently parsed predicate program or
/// exact two-port equality relation; no unserialized callback participates in
/// acceptance.
pub fn verify(
    packing: &PackingCertificate,
    factorization: &FactorizationCertificate,
    certificate: &Certificate,
    meter: &mut Meter,
) -> Result<VerificationSummary, String> {
    verify_factorization(factorization, meter).map_err(|error| error.to_string())?;
    verify_packing(factorization, packing, meter)?;
    if certificate.schema != SCHEMA
        || certificate.degree != factorization.degree
        || certificate.current_precision != factorization.precision
        || certificate.degree == 0
        || certificate.current_precision == 0
        || packing.row_creation_precisions.len() != packing.row_labels.len()
        || packing.column_creation_precisions.len() != packing.column_labels.len()
    {
        return Err("retained entry context".into());
    }
    let (row_arities, column_arities) = parent_arities(packing)?;
    let expected_tables = checked_sum(
        &[row_arities.len(), column_arities.len()],
        "retained entry table count",
    )?;
    if certificate.tables.len() != expected_tables {
        return Err("retained entry table coverage".into());
    }
    meter
        .vector(certificate.tables.len(), "retained entry tables")
        .map_err(|error| error.to_string())?;
    let current_ring = Ring::new(certificate.degree, certificate.current_precision, meter)
        .map_err(|error| error.to_string())?;
    let mut values = 0usize;
    let mut program_bytes = 0usize;
    for (index, table) in certificate.tables.iter().enumerate() {
        let (source, arity, creation_precision) = if index < row_arities.len() {
            (
                OldTensorSource {
                    side: ParentSide::Row,
                    vertex: index,
                },
                row_arities[index],
                packing.row_creation_precisions[index],
            )
        } else {
            let vertex = index - row_arities.len();
            (
                OldTensorSource {
                    side: ParentSide::Column,
                    vertex,
                },
                column_arities[vertex],
                packing.column_creation_precisions[vertex],
            )
        };
        let value_count = 1usize
            .checked_shl(u32::try_from(arity).map_err(|_| "retained entry arity".to_string())?)
            .ok_or_else(|| "retained entry arity".to_string())?;
        if table.source != source
            || table.arity != arity
            || table.creation_precision != creation_precision
            || creation_precision == 0
            || creation_precision > certificate.current_precision
            || table.source_values.len() != value_count
            || table.lifted_values.len() != value_count
        {
            return Err("retained entry table replay".into());
        }
        let source_ring = current_ring
            .at_precision(creation_precision, meter)
            .map_err(|error| error.to_string())?;
        meter
            .vector(
                table.predicate_program.len(),
                "retained predicate program bytes",
            )
            .map_err(|error| error.to_string())?;
        let program = match table.source_kind {
            SOURCE_PREDICATE_PROGRAM => Some(IndependentPredicateProgram::parse(
                &table.predicate_program,
                arity,
                meter,
            )?),
            SOURCE_EQUALITY | SOURCE_EQUALITY_FALSE | SOURCE_EQUALITY_TRUE => {
                if arity != 2 || !table.predicate_program.is_empty() {
                    return Err("retained entry equality source shape".into());
                }
                None
            }
            _ => return Err("retained entry source kind".into()),
        };
        program_bytes = program_bytes
            .checked_add(table.predicate_program.len())
            .ok_or_else(|| "retained entry predicate program byte count overflow".to_string())?;
        for (mask, (source_value, lifted_value)) in table
            .source_values
            .iter()
            .zip(&table.lifted_values)
            .enumerate()
        {
            validate_coordinates(
                source_value,
                certificate.degree,
                source_ring.modulus(),
                "retained entry source element",
            )?;
            validate_coordinates(
                lifted_value,
                certificate.degree,
                current_ring.modulus(),
                "retained entry lifted element",
            )?;
            let ports = (0..arity)
                .map(|port| mask & (1usize << port) != 0)
                .collect::<Vec<_>>();
            let accepted = match table.source_kind {
                SOURCE_PREDICATE_PROGRAM => program.as_ref().unwrap().evaluate(&ports)?,
                SOURCE_EQUALITY => ports[0] == ports[1],
                SOURCE_EQUALITY_FALSE => ports[0] == ports[1] && !ports[0],
                SOURCE_EQUALITY_TRUE => ports[0] == ports[1] && ports[0],
                _ => unreachable!(),
            };
            let expected_source = source_ring.integer(&BigUint::from(u8::from(accepted)));
            if expected_source.coordinates() != source_value {
                return Err("retained entry source semantics value".into());
            }
            let lifted = current_ring
                .lift(&Element(source_value.clone()))
                .map_err(|error| error.to_string())?;
            if lifted.coordinates() != lifted_value {
                return Err("retained entry coordinate lift".into());
            }
        }
        values = values
            .checked_add(value_count)
            .ok_or_else(|| "retained entry value count overflow".to_string())?;
    }
    let coordinates = checked_product(
        &[values, certificate.degree],
        "retained entry coordinate count",
    )?;
    Ok(VerificationSummary {
        edges: packing.edges.len(),
        tables: certificate.tables.len(),
        values,
        coordinates,
        program_bytes,
    })
}

fn extend_element_limbs(
    values: &mut Vec<usize>,
    coordinates: &[BigUint],
    limb_count: usize,
) -> Result<(), String> {
    for coordinate in coordinates {
        let limbs = coordinate.to_u32_digits();
        if limbs.len() > limb_count {
            return Err("retained entry projection coordinate width".into());
        }
        values.extend(limbs.iter().map(|&limb| limb as usize));
        values.resize(values.len() + limb_count - limbs.len(), 0);
    }
    Ok(())
}

/// Flatten a verified certificate for the checked formal importer.
///
/// The seventeen-field header is followed by endpoint quadruples, nine fields
/// per table (`side, vertex, arity, creation precision, value count, value
/// offset, source kind, program length, program offset`), canonical program
/// bytes, then fixed-width source coordinates and fixed-width lifted
/// coordinates.
pub fn projection(
    packing: &PackingCertificate,
    factorization: &FactorizationCertificate,
    certificate: &Certificate,
    meter: &mut Meter,
) -> Result<Vec<usize>, String> {
    let summary = verify(packing, factorization, certificate, meter)?;
    let limb_count = certificate
        .current_precision
        .checked_add(31)
        .ok_or_else(|| "retained entry limb count overflow".to_string())?
        / 32;
    let edge_fields = checked_product(&[4, summary.edges], "retained entry edge fields")?;
    let table_record_width = 9usize;
    let table_fields = checked_product(
        &[table_record_width, summary.tables],
        "retained entry table fields",
    )?;
    let limb_fields = checked_product(
        &[summary.coordinates, limb_count],
        "retained entry limb fields",
    )?;
    let length = checked_sum(
        &[
            17,
            edge_fields,
            table_fields,
            summary.program_bytes,
            limb_fields,
            limb_fields,
        ],
        "retained entry projection length",
    )?;
    let mut values = Vec::new();
    values
        .try_reserve_exact(length)
        .map_err(|_| "retained entry projection allocation".to_string())?;
    values.extend([
        certificate.schema as usize,
        certificate.degree,
        certificate.current_precision,
        limb_count,
        summary.edges,
        packing.row_labels.len(),
        packing.column_labels.len(),
        summary.tables,
        summary.values,
        summary.coordinates,
        limb_fields,
        edge_fields,
        table_record_width,
        table_fields,
        summary.program_bytes,
        limb_fields,
        length,
    ]);
    for edge in &packing.edges {
        values.extend([edge.left, edge.left_port, edge.right, edge.right_port]);
    }
    let mut offset = 0usize;
    let mut program_offset = 0usize;
    for table in &certificate.tables {
        values.extend([
            usize::from(matches!(table.source.side, ParentSide::Column)),
            table.source.vertex,
            table.arity,
            table.creation_precision,
            table.source_values.len(),
            offset,
            usize::from(table.source_kind),
            table.predicate_program.len(),
            program_offset,
        ]);
        offset = offset
            .checked_add(table.source_values.len())
            .ok_or_else(|| "retained entry table offset overflow".to_string())?;
        program_offset = program_offset
            .checked_add(table.predicate_program.len())
            .ok_or_else(|| "retained entry predicate program offset overflow".to_string())?;
    }
    for table in &certificate.tables {
        values.extend(
            table
                .predicate_program
                .iter()
                .map(|&byte| usize::from(byte)),
        );
    }
    for table in &certificate.tables {
        for element in &table.source_values {
            extend_element_limbs(&mut values, element, limb_count)?;
        }
    }
    for table in &certificate.tables {
        for element in &table.lifted_values {
            extend_element_limbs(&mut values, element, limb_count)?;
        }
    }
    if values.len() != length || offset != summary.values || program_offset != summary.program_bytes
    {
        return Err("retained entry projection accounting".into());
    }
    Ok(values)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::canonical::{PredicateProgram, ValueOperation};
    use crate::encoding::Encoder;
    use crate::network::{Bit, Word};
    use crate::Limits;

    fn signal_word(signal: usize) -> Word {
        Word(vec![Bit::Signal(signal)])
    }

    #[test]
    fn independent_predicate_program_parser_matches_live_evaluator() {
        let programs = [
            (PredicateProgram::unary_constant_relation(true), 1),
            (PredicateProgram::unary_less_than_relation(true), 1),
            (PredicateProgram::unary_integer_add_relation(true), 1),
            (
                PredicateProgram::define(&[signal_word(0), signal_word(1)], 1, ValueOperation::Not)
                    .unwrap(),
                2,
            ),
            (
                PredicateProgram::define(
                    &[signal_word(0), signal_word(1), signal_word(2)],
                    2,
                    ValueOperation::And,
                )
                .unwrap(),
                3,
            ),
            (
                PredicateProgram::define(
                    &[signal_word(0), signal_word(1), signal_word(2)],
                    2,
                    ValueOperation::Or,
                )
                .unwrap(),
                3,
            ),
        ];
        for (program, arity) in programs {
            let bytes = program.to_bytes().unwrap();
            let mut meter = Meter::new(Limits::default());
            let independent =
                IndependentPredicateProgram::parse(&bytes, arity, &mut meter).unwrap();
            for mask in 0..(1usize << arity) {
                let ports = (0..arity)
                    .map(|port| mask & (1usize << port) != 0)
                    .collect::<Vec<_>>();
                assert_eq!(
                    independent.evaluate(&ports).unwrap(),
                    program.evaluate(&ports, &mut meter).unwrap()
                );
            }
            let mut trailing = bytes;
            trailing.push(0);
            assert_eq!(
                IndependentPredicateProgram::parse(&trailing, arity, &mut meter).unwrap_err(),
                "retained entry predicate program trailing bytes"
            );
        }
    }

    #[test]
    fn independent_arithmetic_parser_matches_live_encoder_programs() {
        let mut meter = Meter::new(Limits::default());
        let mut encoder = Encoder::new();
        let left = encoder.input_word(1, &meter).unwrap();
        let right = encoder.input_word(1, &meter).unwrap();
        let sum = encoder.integer_add(&left, &right, &meter).unwrap();
        let less = encoder.less_than(&left, &right, &meter).unwrap();
        encoder.mark_interface(&left, &meter).unwrap();
        encoder.mark_interface(&right, &meter).unwrap();
        encoder.mark_interface(&sum, &meter).unwrap();
        encoder.mark_interface(&less, &meter).unwrap();
        let graph = encoder.finish(&meter).unwrap();
        let programs = graph
            .vertices
            .iter()
            .filter_map(|vertex| {
                vertex
                    .predicate
                    .canonical_program()
                    .map(|program| (program, vertex.predicate.arity()))
            })
            .collect::<Vec<_>>();
        assert_eq!(programs.len(), 2);
        assert_eq!(
            programs
                .iter()
                .map(|(program, _)| *program.to_bytes().unwrap().last().unwrap())
                .collect::<BTreeSet<_>>(),
            BTreeSet::from([4, 5])
        );
        for (program, arity) in programs {
            let bytes = program.to_bytes().unwrap();
            let independent =
                IndependentPredicateProgram::parse(&bytes, arity, &mut meter).unwrap();
            for mask in 0..(1usize << arity) {
                let ports = (0..arity)
                    .map(|port| mask & (1usize << port) != 0)
                    .collect::<Vec<_>>();
                assert_eq!(
                    independent.evaluate(&ports).unwrap(),
                    program.evaluate(&ports, &mut meter).unwrap()
                );
            }
        }

        let wide = PredicateProgram::define(
            &[
                Word(vec![Bit::Signal(0), Bit::Constant(false)]),
                signal_word(1),
                signal_word(2),
                signal_word(3),
            ],
            3,
            ValueOperation::LessThanBit,
        )
        .unwrap();
        assert_eq!(
            IndependentPredicateProgram::parse(&wide.to_bytes().unwrap(), 4, &mut meter)
                .unwrap_err(),
            "retained entry predicate arithmetic word width"
        );
    }
}
