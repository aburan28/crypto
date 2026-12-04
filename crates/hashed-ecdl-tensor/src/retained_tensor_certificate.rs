//! Independent checking of retained parent-tensor entry tables.
//!
//! The verifier consumes only serialized parent topology, an accepted
//! factorization certificate, and concrete source/lifted coordinates.  It
//! checks exact parent-port order, source-table coverage, creation-precision
//! canonicality, and coordinate lifting into the current ring.  It does not
//! reconstruct or trust an arbitrary predicate callback; producer-side
//! evaluation of that callback remains outside this finite replay boundary.

use crate::child_provenance_certificate::{OldTensorSource, ParentSide};
use crate::factorization_certificate::{
    verify as verify_factorization, Certificate as FactorizationCertificate,
};
use crate::packing_provenance_certificate::{
    verify as verify_packing, Certificate as PackingCertificate,
};
use crate::ring::{Element, Ring};
use crate::{BigUint, Meter};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

/// Current retained-entry wire schema.
pub const SCHEMA: u32 = 1;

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

/// Verify complete source-table coverage and exact coordinate lifting.
///
/// The factorization and packing certificates are rechecked first.  Acceptance
/// establishes finite data integrity, not equality between `source_values`
/// and an unserialized native predicate callback.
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
        for (source_value, lifted_value) in table.source_values.iter().zip(&table.lifted_values) {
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
/// The sixteen-field header is followed by endpoint quadruples, six fields
/// per table (`side, vertex, arity, creation precision, value count, offset`),
/// then fixed-width source coordinates and fixed-width lifted coordinates.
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
    let table_record_width = 6usize;
    let table_fields = checked_product(
        &[table_record_width, summary.tables],
        "retained entry table fields",
    )?;
    let limb_fields = checked_product(
        &[summary.coordinates, limb_count],
        "retained entry limb fields",
    )?;
    let length = checked_sum(
        &[16, edge_fields, table_fields, limb_fields, limb_fields],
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
        limb_fields,
        length,
    ]);
    for edge in &packing.edges {
        values.extend([edge.left, edge.left_port, edge.right, edge.right_port]);
    }
    let mut offset = 0usize;
    for table in &certificate.tables {
        values.extend([
            usize::from(matches!(table.source.side, ParentSide::Column)),
            table.source.vertex,
            table.arity,
            table.creation_precision,
            table.source_values.len(),
            offset,
        ]);
        offset = offset
            .checked_add(table.source_values.len())
            .ok_or_else(|| "retained entry table offset overflow".to_string())?;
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
    if values.len() != length || offset != summary.values {
        return Err("retained entry projection accounting".into());
    }
    Ok(values)
}
