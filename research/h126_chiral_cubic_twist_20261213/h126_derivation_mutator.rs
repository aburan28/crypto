use std::env;
use std::fs;
use std::path::Path;

fn copy_directory(source: &Path, destination: &Path) -> Result<(), String> {
    if destination.exists() {
        return Err(format!(
            "destination already exists: {}",
            destination.display()
        ));
    }
    fs::create_dir_all(destination).map_err(|error| error.to_string())?;
    for entry in fs::read_dir(source).map_err(|error| error.to_string())? {
        let entry = entry.map_err(|error| error.to_string())?;
        let file_type = entry.file_type().map_err(|error| error.to_string())?;
        if !file_type.is_file() {
            return Err(format!(
                "unexpected non-file in mutation source: {}",
                entry.path().display()
            ));
        }
        fs::copy(entry.path(), destination.join(entry.file_name()))
            .map_err(|error| error.to_string())?;
    }
    Ok(())
}

fn mutate_field(line: &str, index: usize, replacement: &str) -> Result<String, String> {
    let mut fields: Vec<String> = line.split('\t').map(str::to_string).collect();
    if index >= fields.len() {
        return Err("mutation field is absent".to_string());
    }
    fields[index] = replacement.to_string();
    Ok(fields.join("\t"))
}

fn mutate_phase_file(path: &Path, mode: &str) -> Result<(), String> {
    let input = fs::read_to_string(path).map_err(|error| error.to_string())?;
    let mut lines: Vec<String> = input.lines().map(str::to_string).collect();
    if lines.len() < 2 {
        return Err("phase stream has no data row".to_string());
    }
    match mode {
        "phase" => {
            let fields: Vec<&str> = lines[1].split('\t').collect();
            let index = fields
                .iter()
                .enumerate()
                .skip(2)
                .take(8)
                .find(|(_, value)| matches!(**value, "0" | "1" | "2"))
                .map(|(index, _)| index)
                .ok_or_else(|| "no regular phase available to mutate".to_string())?;
            let replacement = if fields[index] == "0" { "1" } else { "0" };
            lines[1] = mutate_field(&lines[1], index, replacement)?;
        }
        "special" => {
            let row = lines
                .iter()
                .enumerate()
                .skip(1)
                .find_map(|(line_index, line)| {
                    line.split('\t')
                        .enumerate()
                        .skip(2)
                        .take(8)
                        .find(|(_, value)| *value == "B" || *value == "P")
                        .map(|(field_index, value)| (line_index, field_index, value.to_string()))
                })
                .ok_or_else(|| "no special phase available to mutate".to_string())?;
            lines[row.0] =
                mutate_field(&lines[row.0], row.1, if row.2 == "B" { "P" } else { "B" })?;
        }
        "coordinate" => {
            let fields: Vec<&str> = lines[1].split('\t').collect();
            let x: u64 = fields[0]
                .parse()
                .map_err(|_| "invalid phase x coordinate".to_string())?;
            lines[1] = mutate_field(&lines[1], 0, &((x + 1) % 157).to_string())?;
        }
        _ => return Err(format!("unknown phase mutation: {mode}")),
    }
    fs::write(path, lines.join("\n") + "\n").map_err(|error| error.to_string())
}

fn mutate_cost(path: &Path) -> Result<(), String> {
    let input = fs::read_to_string(path).map_err(|error| error.to_string())?;
    let mut lines: Vec<String> = input.lines().map(str::to_string).collect();
    if lines.len() < 2 {
        return Err("cost stream has no data row".to_string());
    }
    let fields: Vec<&str> = lines[1].split('\t').collect();
    let value: u64 = fields
        .get(1)
        .ok_or_else(|| "cost field is absent".to_string())?
        .parse()
        .map_err(|_| "invalid cost field".to_string())?;
    lines[1] = mutate_field(&lines[1], 1, &(value + 1).to_string())?;
    fs::write(path, lines.join("\n") + "\n").map_err(|error| error.to_string())
}

fn mutate_trace(source: &Path, destination: &Path) -> Result<(), String> {
    if destination.exists() {
        return Err(format!(
            "destination already exists: {}",
            destination.display()
        ));
    }
    let input = fs::read_to_string(source).map_err(|error| error.to_string())?;
    let mut lines: Vec<String> = input.lines().map(str::to_string).collect();
    if lines.len() < 2 {
        return Err("trace stream has no data row".to_string());
    }
    let fields: Vec<&str> = lines[1].split('\t').collect();
    let value: i64 = fields
        .get(6)
        .ok_or_else(|| "trace field is absent".to_string())?
        .parse()
        .map_err(|_| "invalid trace field".to_string())?;
    lines[1] = mutate_field(&lines[1], 6, &(value + 1).to_string())?;
    fs::write(destination, lines.join("\n") + "\n").map_err(|error| error.to_string())
}

fn mutate_output(source: &Path, destination: &Path, mode: &str) -> Result<(), String> {
    copy_directory(source, destination)?;
    match mode {
        "phase" | "special" | "coordinate" => {
            mutate_phase_file(&destination.join("phases.tsv"), mode)
        }
        "cost" => mutate_cost(&destination.join("costs.tsv")),
        _ => Err(format!("unknown output mutation: {mode}")),
    }
}

fn self_test() -> Result<(), String> {
    let row = "0\t2\tB\t0";
    if mutate_field(row, 3, "1")? != "0\t2\tB\t1" {
        return Err("mutator field replacement failed".to_string());
    }
    println!("h126 derivation mutator self-test: pass");
    Ok(())
}

fn main() {
    let arguments: Vec<String> = env::args().collect();
    let result = match arguments.as_slice() {
        [_, flag] if flag == "--self-test" => self_test(),
        [_, command, source, destination, mode] if command == "output" => {
            mutate_output(Path::new(source), Path::new(destination), mode)
        }
        [_, command, source, destination] if command == "trace" => {
            mutate_trace(Path::new(source), Path::new(destination))
        }
        _ => Err(format!(
            "usage: {} --self-test | output <source-dir> <destination-dir> <phase|special|coordinate|cost> | trace <source.tsv> <destination.tsv>",
            arguments
                .first()
                .map(String::as_str)
                .unwrap_or("h126-mutator")
        )),
    };
    if let Err(error) = result {
        eprintln!("h126 derivation mutator: {error}");
        std::process::exit(1);
    }
}
