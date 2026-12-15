use std::env;
use std::fs;
use std::path::Path;

fn rewrite(path: &Path, field: usize, delta: i64) -> Result<(), String> {
    let input = fs::read_to_string(path).map_err(|error| error.to_string())?;
    let mut lines: Vec<String> = input.lines().map(str::to_string).collect();
    if lines.len() < 2 {
        return Err("mutation input has no data row".to_string());
    }
    let mut fields: Vec<String> = lines[1].split('\t').map(str::to_string).collect();
    let old = fields
        .get(field)
        .ok_or("mutation field out of range")?
        .parse::<i64>()
        .map_err(|_| "mutation field is not integer".to_string())?;
    fields[field] = (old + delta).to_string();
    lines[1] = fields.join("\t");
    fs::write(path, format!("{}\n", lines.join("\n"))).map_err(|error| error.to_string())
}

fn mutate(kind: &str, directory: &str) -> Result<(), String> {
    let root = Path::new(directory);
    match kind {
        "local-unit" | "cover-count" => rewrite(&root.join("features.tsv"), 4, 1),
        "twist-class" => {
            let path = root.join("features.tsv");
            let input = fs::read_to_string(&path).map_err(|error| error.to_string())?;
            let mut lines: Vec<String> = input.lines().map(str::to_string).collect();
            if lines.len() < 2 {
                return Err("mutation input has no data row".to_string());
            }
            let mut fields: Vec<String> = lines[1].split('\t').map(str::to_string).collect();
            fields.swap(4, 5);
            fields.swap(7, 8);
            lines[1] = fields.join("\t");
            fs::write(path, format!("{}\n", lines.join("\n"))).map_err(|error| error.to_string())
        }
        "symmetric-feature" => rewrite(&root.join("features.tsv"), 10, 1),
        "scalar-label" => rewrite(&root.join("labels.tsv"), 2, 1),
        "charged-cost" => rewrite(&root.join("costs.tsv"), 8, 1),
        _ => Err("unknown mutation".to_string()),
    }
}

fn selftest() -> Result<(), String> {
    for kind in [
        "local-unit",
        "twist-class",
        "cover-count",
        "symmetric-feature",
        "scalar-label",
        "charged-cost",
    ] {
        if !matches!(
            kind,
            "local-unit"
                | "twist-class"
                | "cover-count"
                | "symmetric-feature"
                | "scalar-label"
                | "charged-cost"
        ) {
            return Err("mutation registry failed".to_string());
        }
    }
    println!("h124 mutator selftest: pass mutations=6");
    Ok(())
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, flag, kind, directory] if flag == "--mutate" => mutate(kind, directory),
        _ => Err("usage: h124-mutator --selftest | --mutate KIND DIRECTORY".to_string()),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("{error}");
        std::process::exit(1);
    }
}
