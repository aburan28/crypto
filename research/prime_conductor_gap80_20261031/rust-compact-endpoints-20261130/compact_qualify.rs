use crate::miller_core::{CompactContext, CompactPoint};
use num_bigint::BigUint;
use serde::Deserialize;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{fs, io::Write, path::Path};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Case {
    parameters: Value,
    points: Vec<CompactPoint>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Fixture {
    schema: String,
    cases: Vec<Case>,
}
pub fn run(input: &str, output: &str) -> Result<(), Box<dyn std::error::Error>> {
    let bytes = fs::read(input)?;
    let fixture: Fixture = serde_json::from_slice(&bytes)?;
    if fixture.schema != "conductor.compact-point-fixture/v1" || fixture.cases.len() != 65 {
        return Err("fixture schema/context count".into());
    }
    fs::create_dir(output)?;
    let mut rows = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(output).join("records.jsonl"))?;
    let mut negatives = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(output).join("negative-records.jsonl"))?;
    let mut contexts = Vec::new();
    let mut count = 0u64;
    let mut finite = 0u64;
    let mut origins = 0u64;
    let mut rejected = 0u64;
    for (ci, case) in fixture.cases.iter().enumerate() {
        let ctx = CompactContext::new(&case.parameters)?;
        let p = BigUint::parse_bytes(
            case.parameters["p"].as_str().ok_or("p field")?.as_bytes(),
            10,
        )
        .ok_or("p parse")?;
        contexts.push(json!({"case":ci,"source_object_uid":ctx.source_object_uid,"cover_object_uid":ctx.cover_object_uid,"setup_counters":ctx.cumulative_counts()}));
        for (pi, point) in case.points.iter().enumerate() {
            let before = ctx.mark();
            let projection = ctx.validate_and_project(point)?;
            let validation = ctx.counts_since(before);
            let before = ctx.mark();
            let lifted = ctx.lift_projection(projection.as_ref())?;
            let lift_counts = ctx.counts_since(before);
            if &lifted != point {
                return Err("native compact lift/point roundtrip mismatch".into());
            }
            let before = ctx.mark();
            let reference = ctx.lift_via_forward_reference(projection.as_ref())?;
            let reference_counts = ctx.counts_since(before);
            if reference != lifted {
                return Err("direct/reference canonical lift mismatch".into());
            }
            let row = json!({"case":ci,"point":pi,"input":point,"projection":projection,"lifted":lifted,"validation_counts":validation,"lift_counts":lift_counts,"reference_lifted":reference,"reference_counts":reference_counts});
            serde_json::to_writer(&mut rows, &row)?;
            writeln!(rows)?;
            rows.flush()?;
            match point {
                CompactPoint::Origin => {
                    origins += 1;
                }
                CompactPoint::Finite { coordinates } => {
                    finite += 1;
                    for component in [2usize, 3usize] {
                        let mut changed = coordinates.clone();
                        let value = BigUint::parse_bytes(changed[component].as_bytes(), 10)
                            .ok_or("mutation parse")?;
                        changed[component] = ((value + 1u8) % &p).to_string();
                        let changed_point = CompactPoint::Finite {
                            coordinates: changed,
                        };
                        let before = ctx.mark();
                        let outcome = ctx.validate_and_project(&changed_point);
                        let error = outcome
                            .err()
                            .ok_or("altered compact point accepted")?
                            .to_string();
                        serde_json::to_writer(
                            &mut negatives,
                            &json!({"case":ci,"point":pi,"component":component,"input":changed_point,"error":error,"counts":ctx.counts_since(before)}),
                        )?;
                        writeln!(negatives)?;
                        negatives.flush()?;
                        rejected += 1;
                    }
                }
            }
            count += 1;
        }
        contexts.last_mut().unwrap()["total_counters_including_negative_controls"] =
            ctx.cumulative_counts();
    }
    if count != 1025 || finite != 960 || origins != 65 || rejected != 1920 {
        return Err("frozen native compact point coverage".into());
    }
    let result = json!({"schema":"conductor.compact-point-native-result/v1","input_sha256":format!("{:x}",Sha256::digest(&bytes)),"contexts":contexts,"queries":count,"finite_queries":finite,"origin_queries":origins,"rejected_altered_points":rejected,"independent_replay_complete":false,"global_geometry_certified":false,"target_End_conductor_certified":false,"endpoint80_ECDLP_measured":false,"original80bit_goal_complete":false,"timing_claim":false});
    fs::write(
        Path::new(output).join("completed.json"),
        serde_json::to_vec_pretty(&result)?,
    )?;
    println!("NATIVE compact point membership/projection/lift complete; independent replay and global geometry pending");
    Ok(())
}
