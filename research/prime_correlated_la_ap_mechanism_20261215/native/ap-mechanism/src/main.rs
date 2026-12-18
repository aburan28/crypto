//! Command-line driver.
use ap_mechanism::json::J;
use ap_mechanism::run::{self, PanelOut};
use ap_mechanism::sha256::sha256_hex;
use std::io::Write;

fn arg(args: &[String], name: &str) -> Option<String> {
    args.iter().position(|a| a == name).and_then(|i| args.get(i + 1).cloned())
}

fn write(path: &std::path::Path, s: &str) {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).unwrap();
    }
    let mut f = std::fs::File::create(path).unwrap();
    f.write_all(s.as_bytes()).unwrap();
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cmd = args.get(1).cloned().unwrap_or_default();
    match cmd.as_str() {
        "instances" => {
            let out = arg(&args, "--out").unwrap_or_else(|| "instances.json".into());
            let inst = run::instances();
            let j = J::obj(vec![
                ("schema", J::s("apm.instances/v1")),
                ("study", J::s(run::STUDY)),
                ("instances", J::A(inst.iter().map(|i| {
                    J::obj(vec![
                        ("p", J::U(i.cell.p)),
                        ("bits", J::U(i.cell.bits as u64)),
                        ("n_cols", J::U(i.cell.n_cols as u64)),
                        ("d_x_size", J::U(i.d_x_size as u64)),
                        ("p_tin", J::N(i.p_tin)),
                        ("brief_formula_n_n_minus_1_over_2r", J::N(i.brief_formula)),
                        ("pairhash_adds", J::U(i.pairhash_adds)),
                        ("pairhash_muls", J::U(i.pairhash_muls)),
                        ("pairhash_invs", J::U(i.pairhash_invs)),
                    ])
                }).collect())),
            ]);
            write(std::path::Path::new(&out), &format!("{}\n", j.to_string_compact()));
            println!("{}", j.to_string_compact());
        }
        "aa-check" => {
            let mut recs = Vec::new();
            for cell in run::CELLS.iter() {
                let (cv, g) = run::verified_curve(cell);
                let fb = ap_mechanism::harvest::build_fb(&cv, cell.n_cols);
                let ds = ap_mechanism::diffset::DiffSet::build(&cv, &fb);
                for rep in 0..10 {
                    let (mut a, ha) = run::measure_harvested(cell, &cv, g, &fb, &ds, ap_mechanism::harvest::Arm::ApChain, rep);
                    run::measure_carrier(cell, &cv, &ha, &mut a, rep);
                    let (mut i, hi) = run::measure_harvested(cell, &cv, g, &fb, &ds, ap_mechanism::harvest::Arm::Iid, rep);
                    run::measure_carrier(cell, &cv, &hi, &mut i, rep);
                    recs.push(a);
                    recs.push(i);
                }
            }
            let panel = PanelOut {
                panel: "aa".into(),
                reps: (0..10).collect(),
                recs,
                wall_s: 0.0,
                instances: run::instances(),
                aa: (0, 0),
                replay_byte_identical: false,
            };
            let (ok, total) = panel.aa_check();
            println!("aa_fixture matched {} of {}", ok, total);
        }
        "run" => {
            let panel = arg(&args, "--panel").unwrap_or_else(|| "primary".into());
            let out = std::path::PathBuf::from(arg(&args, "--out").unwrap_or_else(|| format!("results/{}", panel)));
            let replay = !args.iter().any(|a| a == "--no-replay");
            let po = run::run_panel(&panel, replay);
            let cmps = po.comparisons();
            let (dec, word) = po.decisions(&cmps);
            let protocol_sha = arg(&args, "--protocol").map(|p| sha256_hex(&std::fs::read(p).unwrap()));
            let seeds_sha = arg(&args, "--seeds").map(|p| sha256_hex(&std::fs::read(p).unwrap()));
            let src_sha = run::sources_sha256();
            let summary = po.summary_json(&protocol_sha.clone().unwrap_or_default(), &seeds_sha.clone().unwrap_or_default(), &src_sha);
            write(&out.join("results-summary.cells.jsonl"), &po.cells_jsonl());
            write(&out.join("results-summary.json"), &format!("{}\n", summary.to_string_compact()));
            write(&out.join("figure-d.svg"), &ap_mechanism::figure::figure_d(&po, &cmps));
            write(&out.join("figure-overlap.svg"), &ap_mechanism::figure::figure_overlap(&po));
            let cells_sha = sha256_hex(po.cells_jsonl().as_bytes());
            let replay_rec = J::obj(vec![
                ("schema", J::s("apm.replay/v1")),
                ("panel", J::s(&panel)),
                ("replay_byte_identical", J::B(po.replay_byte_identical)),
                ("cells_jsonl_sha256", J::s(&cells_sha)),
                ("sources_sha256", J::s(&src_sha)),
                ("protocol_sha256", protocol_sha.map(J::S).unwrap_or(J::Null)),
                ("seeds_sha256", seeds_sha.map(J::S).unwrap_or(J::Null)),
                ("wall_s", J::N(po.wall_s)),
            ]);
            write(&out.join("results-summary.replay.json"), &format!("{}\n", replay_rec.to_string_compact()));
            println!("panel {} wall {:.1}s replay_byte_identical={} decision: {}", panel, po.wall_s, po.replay_byte_identical, word);
            println!("{}", dec.to_string_compact());
        }
        _ => {
            eprintln!("usage: apm run --panel primary|confirm|smoke [--no-replay] --out DIR [--protocol F] [--seeds F]");
            eprintln!("       apm instances --out FILE");
            eprintln!("       apm aa-check");
            std::process::exit(2);
        }
    }
}
