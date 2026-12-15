mod curve;
mod field;
mod fixtures;
mod join;
mod json;
mod rho;
mod rng;
mod runs;
mod sha256;

use std::io::Write;

use crate::runs::RUN_DIR;

fn emit(name: &str, value: json::J) {
    let dir = format!("{}/results", RUN_DIR);
    std::fs::create_dir_all(&dir).unwrap();
    let text = value.render();
    let path = format!("{}/{}", dir, name);
    let mut f = std::fs::File::create(&path).unwrap();
    f.write_all(text.as_bytes()).unwrap();
    f.write_all(b"\n").unwrap();
    println!("{}", text);
    eprintln!("wrote {}", path);
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("");
    match mode {
        "validate" => emit("validate.json", runs::validate()),
        "manifest" => emit("manifest.json", runs::manifest()),
        "stage1" => emit("stage1_toy.json", runs::stage1()),
        "stage2" => emit("stage2_ladder.json", runs::stage2()),
        _ => {
            eprintln!("usage: amadori_l4 <validate|manifest|stage1|stage2>");
            std::process::exit(2);
        }
    }
}
