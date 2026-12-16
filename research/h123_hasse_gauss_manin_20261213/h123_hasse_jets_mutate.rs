#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

use std::env;
use std::fs;
use std::path::Path;

use sha256_impl::sha256;

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

fn replace_json_string(text: &str, key: &str, value: &str) -> Result<String, String> {
    let marker = format!("\"{key}\":\"");
    let start = text.find(&marker).ok_or_else(|| format!("missing {key}"))? + marker.len();
    let end = start
        + text[start..]
            .find('"')
            .ok_or_else(|| format!("bad {key}"))?;
    Ok(format!("{}{}{}", &text[..start], value, &text[end..]))
}

fn rows(text: &str) -> Vec<Vec<String>> {
    text.lines()
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect()
}

fn join(rows: &[Vec<String>]) -> String {
    rows.iter()
        .map(|row| row.join("\t"))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n"
}

fn increment(cell: &mut String, modulus: u64) -> Result<(), String> {
    let value = cell.parse::<u64>().map_err(|error| error.to_string())?;
    *cell = value.wrapping_add(1).wrapping_rem(modulus).to_string();
    Ok(())
}

fn mutate(input: &Path, kind: &str, output: &Path) -> Result<(), String> {
    fs::create_dir_all(output).map_err(|error| error.to_string())?;
    let mut ledger = fs::read_to_string(input.join("ledger.tsv")).map_err(|e| e.to_string())?;
    let mut calibration =
        fs::read_to_string(input.join("calibration.tsv")).map_err(|e| e.to_string())?;
    let mut streams =
        fs::read_to_string(input.join("seed-streams.tsv")).map_err(|e| e.to_string())?;
    let mut costs = fs::read_to_string(input.join("costs.tsv")).map_err(|e| e.to_string())?;
    let mut result = fs::read_to_string(input.join("result.json")).map_err(|e| e.to_string())?;

    match kind {
        "coordinate" | "jet" | "bit" | "pair" => {
            let mut table = rows(&ledger);
            let first = 1;
            if table.get(first).map(Vec::len) != Some(21) {
                return Err("ledger shape".into());
            }
            match kind {
                "coordinate" => increment(&mut table[first][2], 71)?,
                "jet" => increment(&mut table[first][5], 71)?,
                "bit" => {
                    table[first][8] = if table[first][8] == "0" { "1" } else { "0" }.into();
                }
                "pair" => {
                    let partner = table
                        .iter()
                        .position(|row| row.len() == 21 && row[0] == "0" && row[1] == "58")
                        .ok_or("pair row")?;
                    table[partner][2] = table[first][2].clone();
                    table[partner][3] = table[first][3].clone();
                }
                _ => unreachable!(),
            }
            ledger = join(&table);
        }
        "control" => {
            let mut table = rows(&calibration);
            let row = table
                .iter()
                .position(|cells| cells.first().map(String::as_str) == Some("even_h2"))
                .ok_or("control row")?;
            increment(&mut table[row][2], 567)?;
            calibration = join(&table);
        }
        "seed" => {
            let mut table = rows(&streams);
            let row = table
                .iter()
                .position(|cells| {
                    cells.len() == 5 && cells[0] == "null" && cells[1] == "0" && cells[2] == "0"
                })
                .ok_or("null seed row")?;
            let tail = table[row][4].pop().ok_or("empty seed")?;
            table[row][4].push(if tail == '0' { '1' } else { '0' });
            streams = join(&table);
        }
        "cost" => {
            let mut table = rows(&costs);
            let row = table
                .iter()
                .position(|cells| cells.first().map(String::as_str) == Some("primary_expansion"))
                .ok_or("cost row")?;
            increment(&mut table[row][2], u64::MAX)?;
            costs = join(&table);
        }
        _ => return Err(format!("unknown mutation {kind}")),
    }

    for (key, content) in [
        ("ledger_sha256", ledger.as_bytes()),
        ("calibration_sha256", calibration.as_bytes()),
        ("seed_streams_sha256", streams.as_bytes()),
        ("costs_sha256", costs.as_bytes()),
    ] {
        result = replace_json_string(&result, key, &hex(&sha256(content)))?;
    }
    fs::write(output.join("ledger.tsv"), ledger).map_err(|e| e.to_string())?;
    fs::write(output.join("calibration.tsv"), calibration).map_err(|e| e.to_string())?;
    fs::write(output.join("seed-streams.tsv"), streams).map_err(|e| e.to_string())?;
    fs::write(output.join("costs.tsv"), costs).map_err(|e| e.to_string())?;
    fs::write(output.join("result.json"), result).map_err(|e| e.to_string())?;
    Ok(())
}

fn self_test() -> Result<(), String> {
    if hex(&sha256(b"abc")) != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" {
        return Err("SHA-256".into());
    }
    if replace_json_string("{\"x\":\"a\"}\n", "x", "b")? != "{\"x\":\"b\"}\n" {
        return Err("JSON replacement".into());
    }
    println!("H123 mutator self-test: PASS");
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let result = if args.len() == 2 && args[1] == "--self-test" {
        self_test()
    } else if args.len() == 4 {
        mutate(Path::new(&args[1]), &args[2], Path::new(&args[3]))
    } else {
        eprintln!("usage: h123_mutate INPUT KIND OUTPUT | --self-test");
        std::process::exit(2);
    };
    if let Err(error) = result {
        eprintln!("H123 mutator failure: {error}");
        std::process::exit(1);
    }
}
