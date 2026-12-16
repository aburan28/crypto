use std::env;
use std::fs;
use std::path::Path;

fn copy_files(source: &Path, destination: &Path) -> Result<(), String> {
    if destination.exists() {
        return Err("mutation destination exists".into());
    }
    fs::create_dir(destination).map_err(|e| e.to_string())?;
    for entry in fs::read_dir(source).map_err(|e| e.to_string())? {
        let entry = entry.map_err(|e| e.to_string())?;
        if !entry.file_type().map_err(|e| e.to_string())?.is_file() {
            return Err("non-file mutation input".into());
        }
        fs::copy(entry.path(), destination.join(entry.file_name())).map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn replace_field(line: &str, index: usize, replacement: &str) -> Result<String, String> {
    let mut fields: Vec<_> = line.split('\t').map(str::to_string).collect();
    let field = fields.get_mut(index).ok_or("mutation field missing")?;
    *field = replacement.to_string();
    Ok(fields.join("\t"))
}

fn mutate_phases(path: &Path, mode: &str) -> Result<(), String> {
    let input = fs::read_to_string(path).map_err(|e| e.to_string())?;
    let mut lines: Vec<_> = input.lines().map(str::to_string).collect();
    if lines.len() < 2 {
        return Err("no phase data".into());
    }
    match mode {
        "phase" => {
            let fields: Vec<_> = lines[1].split('\t').collect();
            let index = fields
                .iter()
                .enumerate()
                .skip(7)
                .take(8)
                .find(|(_, x)| matches!(**x, "0" | "1" | "2"))
                .map(|x| x.0)
                .ok_or("no regular phase")?;
            let replacement = if fields[index] == "0" { "1" } else { "0" };
            lines[1] = replace_field(&lines[1], index, replacement)?;
        }
        "special" => {
            let (row, index, value) = lines
                .iter()
                .enumerate()
                .skip(1)
                .find_map(|(r, line)| {
                    line.split('\t')
                        .enumerate()
                        .skip(7)
                        .take(8)
                        .find(|(_, x)| *x == "B" || *x == "P")
                        .map(|(i, x)| (r, i, x.to_string()))
                })
                .ok_or("no special phase")?;
            lines[row] = replace_field(&lines[row], index, if value == "B" { "P" } else { "B" })?;
        }
        "coordinate" => {
            let fields: Vec<_> = lines[1].split('\t').collect();
            let x: u64 = fields[5].parse().map_err(|_| "bad x")?;
            lines[1] = replace_field(&lines[1], 5, &(x + 1).to_string())?;
        }
        "curve" => lines[1] = replace_field(&lines[1], 0, "h127-mutated-curve")?,
        _ => return Err("unknown phase mutation".into()),
    }
    fs::write(path, lines.join("\n") + "\n").map_err(|e| e.to_string())
}

fn mutate_cost(path: &Path) -> Result<(), String> {
    let input = fs::read_to_string(path).map_err(|e| e.to_string())?;
    let mut lines: Vec<_> = input.lines().map(str::to_string).collect();
    if lines.len() < 2 {
        return Err("no cost data".into());
    }
    let fields: Vec<_> = lines[1].split('\t').collect();
    let value: u64 = fields[2].parse().map_err(|_| "bad cost")?;
    lines[1] = replace_field(&lines[1], 2, &(value + 1).to_string())?;
    fs::write(path, lines.join("\n") + "\n").map_err(|e| e.to_string())
}
fn mutate_panel(source: &Path, destination: &Path) -> Result<(), String> {
    if destination.exists() {
        return Err("panel destination exists".into());
    }
    let input = fs::read_to_string(source).map_err(|e| e.to_string())?;
    let changed = input.replacen("\"p\":211", "\"p\":212", 1);
    if changed == input {
        return Err("panel mutation token missing".into());
    }
    fs::write(destination, changed).map_err(|e| e.to_string())
}
fn mutate_output(source: &Path, destination: &Path, mode: &str) -> Result<(), String> {
    copy_files(source, destination)?;
    match mode {
        "phase" | "special" | "coordinate" | "curve" => {
            mutate_phases(&destination.join("phases.tsv"), mode)
        }
        "cost" => mutate_cost(&destination.join("costs.tsv")),
        _ => Err("unknown output mutation".into()),
    }
}
fn self_test() -> Result<(), String> {
    if replace_field("a\tb\tc", 1, "x")? != "a\tx\tc" {
        return Err("replace fixture".into());
    }
    println!("h127 mutator self-test: pass");
    Ok(())
}
fn main() {
    let args: Vec<String> = env::args().collect();
    let result=match args.as_slice(){[_,flag]if flag=="--self-test"=>self_test(),[_,command,source,destination,mode]if command=="output"=>mutate_output(Path::new(source),Path::new(destination),mode),[_,command,source,destination]if command=="panel"=>mutate_panel(Path::new(source),Path::new(destination)),_=>Err("usage: h127-mutator --self-test | output SOURCE DEST phase|special|coordinate|curve|cost | panel SOURCE DEST".into())};
    if let Err(error) = result {
        eprintln!("h127 mutator: {error}");
        std::process::exit(1);
    }
}
