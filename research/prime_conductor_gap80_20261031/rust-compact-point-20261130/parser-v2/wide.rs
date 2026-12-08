//! Full scalar bits, no subgroup-order reduction: inputs may be ambient points.
use crate::contracts::{CountedGroup, GroupOps};
use crate::prime_mont4::{Point, PrimeMont4};
use num_bigint::BigUint;
use num_traits::ToPrimitive;
use serde::Deserialize;
use serde_json::json;
use sha2::{Digest, Sha256};
use std::{fs, io::Write, path::Path};

pub fn mul(g: &PrimeMont4, ops: &mut GroupOps, p: Point, k: &BigUint) -> Point {
    if let Some(word) = k.to_u64() {
        return g.mul(ops, p, word);
    }
    ops.scalar_mults += 1;
    if g.is_identity(&p) {
        return g.identity();
    }
    let mut acc = p;
    for bit in (0..k.bits() - 1).rev() {
        acc = g.double(ops, acc);
        if k.bit(bit) {
            acc = g.add(ops, acc, p);
        }
    }
    acc
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Model {
    tag: String,
    parameters: [String; 6],
    r: u64,
    points: Vec<Option<[String; 2]>>,
    scalars: Vec<String>,
    cofactor_scalar_index: usize,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Fixture {
    schema: String,
    models: Vec<Model>,
}
fn decimal(s: &str) -> Result<BigUint, String> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
        return Err("nondecimal scalar".into());
    }
    BigUint::parse_bytes(s.as_bytes(), 10).ok_or_else(|| "scalar parse".into())
}
fn decimal_point(g: &PrimeMont4, point: Point) -> Option<[String; 2]> {
    g.encode(point).map(|coords| {
        coords.map(|text| {
            let digits = text.strip_prefix("0x").expect("production hex encoding");
            BigUint::parse_bytes(digits.as_bytes(), 16)
                .unwrap()
                .to_string()
        })
    })
}
pub fn qualify(input: &str, output: &str) -> Result<(), String> {
    let bytes = fs::read(input).map_err(|e| e.to_string())?;
    let fixture: Fixture = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
    if fixture.schema != "conductor.wide-projector-fixture/v1" || fixture.models.len() != 4 {
        return Err("fixture schema/model count".into());
    }
    fs::create_dir(output).map_err(|e| e.to_string())?;
    let mut rows = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(output).join("records.jsonl"))
        .map_err(|e| e.to_string())?;
    let mut count = 0u64;
    let mut legacy = 0u64;
    for (mi, model) in fixture.models.iter().enumerate() {
        let p = &model.parameters;
        let g = PrimeMont4::build([&p[0], &p[1], &p[2], &p[3], &p[4], &p[5]], model.r)?;
        let scalars: Vec<_> = model
            .scalars
            .iter()
            .map(|s| decimal(s))
            .collect::<Result<_, _>>()?;
        if model.points.is_empty() || scalars.is_empty() || scalars.iter().any(|k| k.bits() > 256) {
            return Err("bounded scalar/point panel".into());
        }
        let cofactor = &g.group_order / g.r;
        if scalars.get(model.cofactor_scalar_index) != Some(&cofactor) {
            return Err("actual cofactor panel index".into());
        }
        for (pi, coords) in model.points.iter().enumerate() {
            let point = match coords {
                Some(coords) => g.decode(coords)?,
                None => g.identity(),
            };
            for (si, k) in scalars.iter().enumerate() {
                let mut ops = GroupOps::default();
                let result = mul(&g, &mut ops, point, k);
                if let Some(word) = k.to_u64() {
                    let mut old = GroupOps::default();
                    if result != g.mul(&mut old, point, word)
                        || serde_json::to_value(ops).unwrap() != serde_json::to_value(old).unwrap()
                    {
                        return Err("legacy coordinate/counter mismatch".into());
                    }
                    legacy += 1;
                }
                if si == model.cofactor_scalar_index
                    && !g.is_identity(&g.mul(&mut GroupOps::default(), result, g.r))
                {
                    return Err("cofactor projection not q-torsion".into());
                }
                let low64 = mul(
                    &g,
                    &mut GroupOps::default(),
                    point,
                    &(k & ((BigUint::from(1u8) << 64usize) - 1u8)),
                );
                let low128 = mul(
                    &g,
                    &mut GroupOps::default(),
                    point,
                    &(k & ((BigUint::from(1u8) << 128usize) - 1u8)),
                );
                let row = json!({"model":mi,"tag":model.tag,"point":pi,"scalar":si,"scalar_decimal":k.to_string(),"scalar_bits":k.bits(),"output":decimal_point(&g,result),"low64_output":decimal_point(&g,low64),"low128_output":decimal_point(&g,low128),"group_ops":ops,"scope":"full scalar projection; public ambient point; no timing"});
                serde_json::to_writer(&mut rows, &row).map_err(|e| e.to_string())?;
                writeln!(rows).map_err(|e| e.to_string())?;
                rows.flush().map_err(|e| e.to_string())?;
                count += 1;
            }
        }
    }
    let summary = json!({"schema":"conductor.wide-projector-native-result/v1","input_sha256":format!("{:x}",Sha256::digest(&bytes)),"models":fixture.models.len(),"rows":count,"legacy_exact_coordinate_and_counter_checks":legacy,"independent_replay_complete":false,"endpoint80_ECDLP_measured":false,"original80bit_goal_complete":false,"timing_claim":false});
    fs::write(
        Path::new(output).join("completed.json"),
        serde_json::to_vec_pretty(&summary).unwrap(),
    )
    .map_err(|e| e.to_string())?;
    println!("NATIVE wide scalar panel complete; independent GP replay pending");
    Ok(())
}
