//! Artifact-safe producer/recorder for the frozen pair-domain QF_FF arms.

use prime31_selector_sat::panel::{prime31_weighted_relation, PanelTarget};
use prime31_selector_sat::{
    PairQfffEncodingKind, PairQfffQuery, PairQfffQueryReceipt, RelationSpec,
};
use std::env;
use std::fs::{self, OpenOptions};
use std::io::Write;
use std::path::Path;

const DEVELOPMENT_SIZES: [usize; 5] = [2, 3, 4, 6, 8];

#[derive(Clone)]
struct QueryTarget {
    kind: &'static str,
    index: usize,
    relation: RelationSpec,
}

fn target_panel(base_size: usize) -> Result<Vec<QueryTarget>, String> {
    let mut targets = Vec::new();
    for index in 0..32 {
        let Ok(relation) = prime31_weighted_relation(base_size, PanelTarget::Planted(index)) else {
            continue;
        };
        targets.push(QueryTarget {
            kind: "planted",
            index,
            relation,
        });
        if targets.len() == 4 {
            break;
        }
    }
    if targets.len() != 4 {
        return Err(format!(
            "found {} finite planted targets for B{base_size}; expected four",
            targets.len()
        ));
    }
    targets.push(QueryTarget {
        kind: "natural",
        index: 0,
        relation: prime31_weighted_relation(base_size, PanelTarget::Natural(0))?,
    });
    Ok(targets)
}

fn selected_target(base_size: usize, kind: &str, index: usize) -> Result<QueryTarget, String> {
    target_panel(base_size)?
        .into_iter()
        .find(|target| target.kind == kind && target.index == index)
        .ok_or_else(|| format!("target {kind}-{index:02} is outside the frozen B{base_size} panel"))
}

fn encoding_for_arm(arm: &str) -> Result<PairQfffEncodingKind, String> {
    match arm {
        "product-gb" | "product-split" => Ok(PairQfffEncodingKind::Product),
        "disjunction-split" => Ok(PairQfffEncodingKind::Disjunction),
        _ => Err(format!("unregistered pair-QF_FF arm {arm:?}")),
    }
}

fn validate_base_size(value: &str) -> Result<usize, String> {
    let base_size = value
        .parse::<usize>()
        .map_err(|_| format!("invalid base size {value:?}"))?;
    if !DEVELOPMENT_SIZES.contains(&base_size) {
        return Err("runner admits only frozen development sizes B2/B3/B4/B6/B8".into());
    }
    Ok(base_size)
}

fn validate_source_commit(source_commit: &str) -> Result<(), String> {
    if source_commit.len() != 40 || !source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err("source commit must be a full 40-digit hexadecimal revision".into());
    }
    Ok(())
}

fn build_query(
    base_size: usize,
    arm: &str,
    kind: &str,
    index: usize,
    source_commit: &str,
) -> Result<(RelationSpec, PairQfffQuery), String> {
    let target = selected_target(base_size, kind, index)?;
    let query = PairQfffQuery::from_relation(
        &target.relation,
        target.kind,
        target.index,
        arm,
        encoding_for_arm(arm)?,
        source_commit,
    )?;
    Ok((target.relation, query))
}

fn json_bytes<T: serde::Serialize>(value: &T) -> Result<Vec<u8>, String> {
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    Ok(bytes)
}

fn write_new(path: &Path, bytes: &[u8]) -> Result<(), String> {
    let mut output = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|error| format!("create {} exclusively: {error}", path.display()))?;
    output
        .write_all(bytes)
        .map_err(|error| format!("write {}: {error}", path.display()))?;
    output
        .sync_all()
        .map_err(|error| format!("sync {}: {error}", path.display()))
}

fn emit(arguments: &[String]) -> Result<(), String> {
    if arguments.len() != 7 {
        return Err(
            "usage: prime31_pair_qfff emit <B> <arm> <planted|natural> <index> <query.smt2> <query-receipt.json> <source-commit>"
                .into(),
        );
    }
    let base_size = validate_base_size(&arguments[0])?;
    let index = arguments[3]
        .parse::<usize>()
        .map_err(|_| format!("invalid target index {:?}", arguments[3]))?;
    validate_source_commit(&arguments[6])?;
    let (_, query) = build_query(
        base_size,
        &arguments[1],
        &arguments[2],
        index,
        &arguments[6],
    )?;
    let receipt_bytes = json_bytes(&query.receipt)?;
    write_new(Path::new(&arguments[4]), query.text.as_bytes())?;
    if let Err(error) = write_new(Path::new(&arguments[5]), &receipt_bytes) {
        return Err(format!(
            "query was created but receipt creation failed; preserve both paths and stop: {error}"
        ));
    }
    println!(
        "emitted {} B{} {}-{:02} {} bytes {}",
        arguments[1],
        base_size,
        arguments[2],
        index,
        query.text.len(),
        query.formula_sha256()
    );
    Ok(())
}

fn record(arguments: &[String]) -> Result<(), String> {
    if arguments.len() != 9 {
        return Err(
            "usage: prime31_pair_qfff record <B> <arm> <planted|natural> <index> <query.smt2> <query-receipt.json> <solver.stdout> <run.json> <source-commit>"
                .into(),
        );
    }
    let base_size = validate_base_size(&arguments[0])?;
    let index = arguments[3]
        .parse::<usize>()
        .map_err(|_| format!("invalid target index {:?}", arguments[3]))?;
    validate_source_commit(&arguments[8])?;
    let (relation, query) = build_query(
        base_size,
        &arguments[1],
        &arguments[2],
        index,
        &arguments[8],
    )?;

    let formula = fs::read(&arguments[4])
        .map_err(|error| format!("read formula {}: {error}", arguments[4]))?;
    if formula != query.text.as_bytes() {
        return Err("formula bytes differ from deterministic regeneration".into());
    }
    let receipt_bytes = fs::read(&arguments[5])
        .map_err(|error| format!("read query receipt {}: {error}", arguments[5]))?;
    let receipt: PairQfffQueryReceipt =
        serde_json::from_slice(&receipt_bytes).map_err(|error| error.to_string())?;
    if receipt != query.receipt || receipt_bytes != json_bytes(&query.receipt)? {
        return Err("query receipt differs from deterministic regeneration".into());
    }
    let solver_stdout = fs::read_to_string(&arguments[6])
        .map_err(|error| format!("read solver stdout {}: {error}", arguments[6]))?;
    let run = query.evaluate_solver_output(&relation, &solver_stdout)?;
    let accepted = run.status != "sat"
        || (run.candidate_domain_membership == Some(true)
            && run.candidate_kummer_relations == Some(true)
            && run.candidate_affine_replay == Some(true)
            && run.recovery.is_some());
    write_new(Path::new(&arguments[7]), &json_bytes(&run)?)?;
    if !accepted {
        return Err("SAT result was recorded but failed candidate replay gates".into());
    }
    println!(
        "recorded {} B{} {}-{:02} {}",
        arguments[1], base_size, arguments[2], index, run.status
    );
    Ok(())
}

fn main() -> Result<(), String> {
    let arguments = env::args().skip(1).collect::<Vec<_>>();
    let Some((command, arguments)) = arguments.split_first() else {
        return Err("usage: prime31_pair_qfff <emit|record> ...".into());
    };
    match command.as_str() {
        "emit" => emit(arguments),
        "record" => record(arguments),
        _ => Err(format!(
            "unknown command {command:?}; expected emit or record"
        )),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frozen_target_panel_is_four_finite_planted_then_natural() {
        let first = target_panel(2).unwrap();
        let second = target_panel(2).unwrap();
        assert_eq!(first.len(), 5);
        assert_eq!(
            first
                .iter()
                .map(|target| (target.kind, target.index, target.relation.target))
                .collect::<Vec<_>>(),
            second
                .iter()
                .map(|target| (target.kind, target.index, target.relation.target))
                .collect::<Vec<_>>()
        );
        assert!(first[..4].iter().all(|target| target.kind == "planted"));
        assert_eq!((first[4].kind, first[4].index), ("natural", 0));
    }

    #[test]
    fn heldout_sizes_and_nonpanel_targets_are_closed() {
        assert!(validate_base_size("12").is_err());
        assert!(selected_target(2, "planted", 31).is_err());
        assert!(encoding_for_arm("lazy-support").is_err());
    }

    #[test]
    fn unknown_output_records_without_a_witness() {
        let target = target_panel(2).unwrap().remove(0);
        let query = PairQfffQuery::from_relation(
            &target.relation,
            target.kind,
            target.index,
            "product-gb",
            PairQfffEncodingKind::Product,
            &"b".repeat(40),
        )
        .unwrap();
        let run = query
            .evaluate_solver_output(&target.relation, "unknown\n")
            .unwrap();
        assert_eq!(run.status, "unknown");
        assert!(run.model.is_none());
        assert!(run.recovery.is_none());
    }
}
