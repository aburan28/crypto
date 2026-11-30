use crate::contracts::{CountedGroup, GroupOps};
use crate::prime_mont4::{Point, PrimeMont4};
use num_bigint::BigUint;
use rand::{rngs::StdRng, Rng, SeedableRng};
use serde_json::{json, Value};
use std::{collections::BTreeSet, fs, io::Write, path::Path, time::Instant};

const METHODS: [&str; 3] = [
    "rho.negation",
    "bsgs.prime_mont4_v1",
    "ic.generic_signed_2sum_bigcofactor_v2",
];
fn read(path: &str) -> Value {
    serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
}
fn write(path: impl AsRef<Path>, value: &Value) {
    let mut f = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .unwrap();
    serde_json::to_writer_pretty(&mut f, value).unwrap();
    f.write_all(b"\n").unwrap();
}
fn dec(v: &Value) -> String {
    v.as_str()
        .map(str::to_owned)
        .unwrap_or_else(|| v.to_string())
}
fn big(v: &Value) -> BigUint {
    BigUint::parse_bytes(dec(v).as_bytes(), 10).unwrap()
}
fn number(v: &BigUint) -> Value {
    serde_json::from_str(&v.to_string()).unwrap()
}
fn point_number(v: &Value) -> Value {
    if v.is_null() {
        return json!([0]);
    }
    json!(v
        .as_array()
        .unwrap()
        .iter()
        .map(|x| {
            let text = x.as_str().unwrap();
            let n = if let Some(hex) = text.strip_prefix("0x") {
                BigUint::parse_bytes(hex.as_bytes(), 16).unwrap()
            } else {
                big(x)
            };
            number(&n)
        })
        .collect::<Vec<_>>())
}
fn build(data: &Value, model: &Value) -> PrimeMont4 {
    let p = dec(&data["p"]);
    let a = dec(&model["a"]);
    let b = dec(&model["b"]);
    let n = dec(&data["N"]);
    let gx = dec(&model["generator"][0]);
    let gy = dec(&model["generator"][1]);
    PrimeMont4::build([&p, &a, &b, &n, &gx, &gy], data["r"].as_u64().unwrap()).unwrap()
}
fn point(g: &PrimeMont4, v: &Value) -> Point {
    g.decode(&serde_json::from_value::<[String; 2]>(v.clone()).unwrap())
        .unwrap()
}
fn solve(g: &PrimeMont4, target: Point, method: &str, seed: u64, b: usize, trials: u64) -> Value {
    if method == METHODS[0] {
        let out = crate::contracts::rho_reference_negation(
            g,
            g.generator,
            target,
            g.r,
            seed,
            crate::contracts::rho_cap(g.r, 64.0).max(10000),
        );
        json!({"wall_ns":out.wall_ns,"recovered":out.recovered,"verified":out.verified,"group_ops":out.group_ops,"field_ops":out.group_ops.field_ops,"work_native_unpriced":out.work_native,"jump_index_selections":out.jump_index_selections,"detail":out})
    } else if method == METHODS[1] {
        let clock = Instant::now();
        let mut out = crate::prime_mont4::bsgs(g, target);
        crate::generic::verify_candidate(g, g.generator, target, &mut out);
        let ns = clock.elapsed().as_nanos() as u64;
        let mut ops = GroupOps::default();
        for op in [out.setup, out.search, out.restarts, out.verification] {
            ops.merge(op);
        }
        let verified = out.recovered.is_some()
            && out.counters.get("failed_candidates").copied().unwrap_or(0) == 0;
        json!({"wall_ns":ns,"recovered":out.recovered,"verified":verified,"group_ops":ops,"field_ops":ops.field_ops,"detail":{"setup":out.setup,"search":out.search,"restarts":out.restarts,"verification":out.verification,"counters":out.counters,"exhausted":out.exhausted}})
    } else {
        let out = crate::ic::solve(g, target, seed, b, trials).unwrap();
        let mut ops = GroupOps::default();
        for op in [out.setup, out.search, out.verification] {
            ops.merge(op);
        }
        json!({"wall_ns":out.wall_ns,"recovered":out.recovered,"verified":out.verified,"group_ops":ops,"field_ops":ops.field_ops,"detail":out})
    }
}
fn without_clocks(v: &mut Value) {
    match v {
        Value::Object(m) => {
            m.remove("wall_ns");
            for x in m.values_mut() {
                without_clocks(x);
            }
        }
        Value::Array(a) => {
            for x in a {
                without_clocks(x);
            }
        }
        _ => {}
    }
}
fn prepare(candidate: &str, result: &str, out: &str) {
    fs::create_dir(out).expect("fresh fixture directory");
    let c = read(candidate);
    let map = read(result);
    assert_eq!(map["status"], "complete_evaluation");
    assert_eq!(map["p"], c["p"]);
    assert_eq!(map["images"][0]["input"], c["generator"]);
    let p = big(&c["p"]);
    let a = big(&map["source"][0]);
    let b = big(&map["source"][1]);
    let gx = big(&c["generator"][0]);
    let gy = big(&c["generator"][1]);
    let models = json!([
        {"tag":"maximal","a":map["source"][0],"b":map["source"][1],"generator":c["generator"],"End_conductor":"1"},
        {"tag":"nonmaximal","a":map["codomain"][0],"b":map["codomain"][1],"generator":map["images"][0]["image"],"End_conductor":c["ell"]},
        {"tag":"maximal_iso2","a":((&a*16u8)%&p).to_string(),"b":((&b*64u8)%&p).to_string(),"generator":[((&gx*4u8)%&p).to_string(),((&gy*8u8)%&p).to_string()],"End_conductor":"1"}
    ]);
    let mut data = json!({"schema":"conductor.endpoint-inputs/v1","p":c["p"],"N":c["group_order_model"],"r":c["r"],"ell":c["ell"],"models":models});
    let r = data["r"].as_u64().unwrap();
    assert!(r > 1_073_741_824);
    let curves: Vec<_> = data["models"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| build(&data, m))
        .collect();
    let mut rng = StdRng::seed_from_u64(0x2026_1130_40aa_0001);
    let mut seen = BTreeSet::new();
    let mut scalars = Vec::new();
    while scalars.len() < 32 {
        let k = rng.gen_range(1..r);
        if seen.insert(k) {
            scalars.push(k);
        }
    }
    let targets: Vec<_> = curves
        .iter()
        .map(|g| {
            scalars
                .iter()
                .map(|&k| {
                    let q = g.mul(&mut GroupOps::default(), g.generator, k);
                    g.encode(q).unwrap()
                })
                .collect::<Vec<_>>()
        })
        .collect();
    data["points"] = json!(targets);
    data["scalar_values"] = json!([1, 2, 3, 17, 65537, 1073741823, r - 1]);
    data["scalar_batch_repetitions"] = json!(64);
    data["warmup_rounds"] = json!(1);
    data["measured_rounds"] = json!(6);
    data["solver_seed"] = json!(0x40cd_2026_1130_aabbu64);
    data["IC_factor_base_size"] = json!(32);
    data["IC_trial_cap"] = json!(10000);
    write(Path::new(out).join("cases.json"), &data);
    write(
        Path::new(out).join("answers.json"),
        &json!({"scope":"public synthetic known answers; not an input to bench/solve","scalars":scalars}),
    );
    write(Path::new(out).join("answers.gpvec"), &json!(scalars));
}
fn qualify(out: &str) {
    fs::create_dir(out).expect("fresh qualification directory");
    let g = PrimeMont4::build(["223", "74", "122", "205", "119", "198"], 41).unwrap();
    let mut file = fs::File::create(Path::new(out).join("records.jsonl")).unwrap();
    let mut count = 0;
    let mut solved = Vec::new();
    let mut ic_replay = Vec::new();
    let mut scalar_replay = Vec::new();
    let mut points = Vec::new();
    for d in 1..41 {
        let q = g.mul(&mut GroupOps::default(), g.generator, d);
        points.push(point_number(&json!(g.encode(q))));
        for (m, method) in METHODS.iter().enumerate() {
            let result = solve(&g, q, method, 0x5041 + d, 8, 10000);
            writeln!(
                file,
                "{}",
                json!({"scalar":d,"method":method,"target":g.encode(q),"result":result})
            )
            .unwrap();
            file.flush().unwrap();
            assert_eq!(
                result["recovered"],
                json!(d),
                "control method {m}, scalar {d}"
            );
            assert_eq!(result["verified"], true);
            count += 1;
            collect_replay(
                &result,
                0,
                (d - 1) as usize,
                m,
                0,
                2,
                &mut solved,
                &mut ic_replay,
            );
        }
        for k in [1, 2, 5, 40] {
            let value = scalar(&g, q, k, 1);
            scalar_replay.push(json!([
                0,
                d - 1,
                k,
                point_number(&value["output"]),
                0,
                2,
                1
            ]));
        }
    }
    write(
        Path::new(out).join("replay.gpvec"),
        &json!([
            223,
            205,
            41,
            [[74, 122, [119, 198]]],
            [points],
            solved,
            scalar_replay,
            ic_replay
        ]),
    );
    write(
        Path::new(out).join("answers.gpvec"),
        &json!((1..41).collect::<Vec<u64>>()),
    );
    write(
        Path::new(out).join("summary.json"),
        &json!({"scope":"all nonzero coordinates on the r=41 finite control","prime_order":41,"nonzero_targets":40,"verified_method_target_pairs":count,"methods":METHODS,"PCC_claim_minted":false}),
    );
}
fn scalar(g: &PrimeMont4, target: Point, k: u64, reps: u64) -> Value {
    let mut ops = GroupOps::default();
    let clock = Instant::now();
    let mut last = g.identity();
    for _ in 0..reps {
        last = std::hint::black_box(g.mul(
            &mut ops,
            std::hint::black_box(target),
            std::hint::black_box(k),
        ));
    }
    let ns = clock.elapsed().as_nanos() as u64;
    json!({"wall_ns":ns,"repetitions":reps,"scalar":k,"output":g.encode(last),"group_ops":ops,"field_ops":ops.field_ops})
}
fn benchmark(input: &str, out: &str) {
    fs::create_dir(out).expect("fresh benchmark directory");
    let data = read(input);
    crate::signals::install();
    assert_eq!(data["models"].as_array().unwrap().len(), 3);
    assert_eq!(data["points"][0].as_array().unwrap().len(), 32);
    let _lock =
        crate::isolation::BenchLock::acquire(crate::isolation::DEFAULT_LOCK, false).unwrap();
    let topo = crate::isolation::topology();
    let allowed = crate::isolation::allowed_cpus();
    let plan = crate::isolation::plan_cpus(
        &crate::isolation::CpuRequest::Auto,
        &topo,
        allowed.as_deref(),
    );
    let preflight = plan
        .as_ref()
        .ok()
        .and_then(|p| p.as_ref())
        .map(|p| crate::isolation::preflight(p, &crate::isolation::Thresholds::default()));
    let mut reservation = None;
    let mut placement = Value::Null;
    if preflight.as_ref().is_some_and(|p| p.quiet) {
        if let Ok(Some(p)) = &plan {
            let eviction = crate::isolation::evict(&p.reserved);
            // SAFETY: Linux placement is requested for this single solving thread;
            // the existing native function owns all syscall arguments.
            let pin = unsafe { crate::isolation::pin_in_child(p.run_cpu, p.node) };
            placement = json!({"eviction":eviction.summary,"pin":format!("{pin:?}"),"affinity_readback":crate::isolation::own_affinity()});
            reservation = Some(eviction);
        }
    }
    let conditions = json!({"earned_level":"L0","wall_clock_admitted":false,"scope":"count/correctness diagnostic; full PMU/frequency/IPC admission not established; a refused preflight does not admit wall results","cpu_plan":format!("{plan:?}"),"preflight":preflight,"placement":placement,"before":crate::isolation::conditions(&[])});
    write(Path::new(out).join("conditions-before.json"), &conditions);
    let curves: Vec<_> = data["models"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| build(&data, m))
        .collect();
    let targets: Vec<Vec<_>> = curves
        .iter()
        .enumerate()
        .map(|(m, g)| {
            data["points"][m]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| point(g, v))
                .collect()
        })
        .collect();
    let master = data["solver_seed"].as_u64().unwrap();
    let mut raw = fs::File::create(Path::new(out).join("records.jsonl")).unwrap();
    let mut solved = Vec::new();
    let mut scalar_replay = Vec::new();
    let mut ic_replay = Vec::new();
    let mut rows = 0u64;
    let mut emit = |row: &Value| {
        writeln!(raw, "{row}").unwrap();
        raw.flush().unwrap();
        rows += 1;
    };
    for round in 0..7usize {
        assert!(
            crate::signals::interrupted().is_none(),
            "interrupted; restore reservation"
        );
        let warmup = round == 0;
        // A/A: same curve, target and solver seed, with every non-clock output checked.
        for (mi, method) in METHODS.iter().enumerate() {
            let seed = crate::canonical::splitmix64(master ^ (round as u64) << 32 ^ mi as u64);
            let mut previous = None;
            for repeat in 0..2 {
                let result = solve(&curves[0], targets[0][0], method, seed, 32, 10000);
                emit(
                    &json!({"kind":"solve","role":"AA","round":round,"warmup":warmup,"target":0,"model":0,"repeat":repeat,"method":method,"seed":seed,"result":result}),
                );
                let mut pure = result.clone();
                without_clocks(&mut pure);
                if let Some(p) = previous {
                    assert_eq!(p, pure, "A/A output/counter drift");
                }
                previous = Some(pure);
                collect_replay(&result, 0, 0, mi, round, 1, &mut solved, &mut ic_replay);
            }
        }
        for t in 0..32usize {
            for (mi, method) in METHODS.iter().enumerate() {
                let seed = crate::canonical::splitmix64(
                    master ^ (round as u64) << 32 ^ (t as u64) << 8 ^ mi as u64,
                );
                for turn in 0..3usize {
                    assert!(
                        crate::signals::interrupted().is_none(),
                        "interrupted; restore reservation"
                    );
                    let m = (turn + round + t + mi) % 3;
                    let result = solve(&curves[m], targets[m][t], method, seed, 32, 10000);
                    emit(
                        &json!({"kind":"solve","role":"main","round":round,"warmup":warmup,"target":t,"model":m,"method":method,"seed":seed,"result":result}),
                    );
                    collect_replay(&result, m, t, mi, round, 0, &mut solved, &mut ic_replay);
                    assert!(
                        result["recovered"].is_null() || result["verified"] == true,
                        "invalid recovered scalar"
                    );
                }
            }
            for value in data["scalar_values"].as_array().unwrap() {
                let k = value.as_u64().unwrap();
                let mut expected_counts = None;
                for turn in 0..3usize {
                    let m = (turn + round + t) % 3;
                    let result = scalar(&curves[m], targets[m][t], k, 64);
                    emit(
                        &json!({"kind":"scalar","role":"main","round":round,"warmup":warmup,"target":t,"model":m,"result":result}),
                    );
                    let counts = json!([result["group_ops"], result["field_ops"]]);
                    if let Some(c) = expected_counts {
                        assert_eq!(c, counts, "transported scalar operation-count mismatch");
                    }
                    expected_counts = Some(counts);
                    scalar_replay.push(json!([
                        m,
                        t,
                        k,
                        point_number(&result["output"]),
                        round,
                        0,
                        64
                    ]));
                }
            }
        }
    }
    let models: Vec<_> = data["models"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| {
            json!([
                number(&big(&m["a"])),
                number(&big(&m["b"])),
                point_number(&m["generator"])
            ])
        })
        .collect();
    let points: Vec<_> = data["points"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| {
            a.as_array()
                .unwrap()
                .iter()
                .map(point_number)
                .collect::<Vec<_>>()
        })
        .collect();
    write(
        Path::new(out).join("replay.gpvec"),
        &json!([
            number(&big(&data["p"])),
            number(&big(&data["N"])),
            data["r"],
            models,
            points,
            solved,
            scalar_replay,
            ic_replay
        ]),
    );
    write(
        Path::new(out).join("conditions-after.json"),
        &json!(crate::isolation::conditions(&[])),
    );
    write(
        Path::new(out).join("completed.json"),
        &json!({"execution_complete":true,"raw_rows":rows,"targets":32,"models":3,"warmup_rounds":1,"measured_rounds":6,"scalar_values":7,"scalar_batch_repetitions":64,"isolation_level":"L0","wall_clock_admitted":false,"scope":"cold single-target rho/BSGS/IC and scalar diagnostics; instance validation/input creation and external replay excluded","high_fidelity_wall_comparison_complete":false,"original80bit_goal_complete":false}),
    );
    drop(reservation);
}
#[allow(clippy::too_many_arguments)]
fn collect_replay(
    result: &Value,
    m: usize,
    t: usize,
    method: usize,
    round: usize,
    role: usize,
    solved: &mut Vec<Value>,
    ic: &mut Vec<Value>,
) {
    if let Some(d) = result["recovered"].as_u64() {
        solved.push(json!([m, t, d, method, round, role]));
    }
    if method == 2 {
        let detail = &result["detail"];
        let witnesses = detail["witnesses"]
            .as_array()
            .unwrap()
            .iter()
            .map(|w| {
                json!([
                    w["a"],
                    w["b"],
                    w["i"],
                    w["j"],
                    w["sign_j"],
                    point_number(&w["Pi"]),
                    point_number(&w["Pj"]),
                    point_number(&w["R"])
                ])
            })
            .collect::<Vec<_>>();
        ic.push(json!([
            m,
            t,
            round,
            role,
            detail["factor_base_size"],
            detail["rank"],
            detail["relations"],
            witnesses
        ]));
    }
}
pub fn main() {
    let a: Vec<_> = std::env::args().collect();
    match a.get(1).map(String::as_str) {
        Some("prepare")=>{assert_eq!(a.len(),5);prepare(&a[2],&a[3],&a[4]);},
        Some("qualify")=>{assert_eq!(a.len(),3);qualify(&a[2]);},
        Some("bench")=>{assert_eq!(a.len(),4);benchmark(&a[2],&a[3]);},
        _=>panic!("prepare candidate.json map.json fresh-dir | qualify fresh-dir | bench cases.json fresh-dir"),
    }
}

include!("endpoint_api-v5.rs");
