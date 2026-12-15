#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

use std::env;
use std::fs;
use std::path::Path;

use sha256_impl::sha256;

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

fn replace_json_string(text: &str, key: &str, value: &str) -> Result<String, String> {
    let needle = format!("\"{key}\":\"");
    let start = text.find(&needle).ok_or_else(|| format!("missing {key}"))? + needle.len();
    let end = text[start..].find('"').ok_or_else(|| format!("bad {key}"))? + start;
    Ok(format!("{}{}{}", &text[..start], value, &text[end..]))
}

fn rows(text: &str) -> Vec<Vec<String>> {
    text.lines().map(|line| line.split('\t').map(str::to_string).collect()).collect()
}

fn join_rows(rows: &[Vec<String>]) -> String {
    let mut out = rows.iter().map(|row| row.join("\t")).collect::<Vec<_>>().join("\n");
    out.push('\n');
    out
}

fn mutate(input: &Path, kind: &str, output: &Path) -> Result<(), String> {
    fs::create_dir_all(output).map_err(|e| e.to_string())?;
    let mut ledger = fs::read_to_string(input.join("ledger.tsv")).map_err(|e| e.to_string())?;
    let mut streams = fs::read_to_string(input.join("seed-streams.tsv")).map_err(|e| e.to_string())?;
    let mut result = fs::read_to_string(input.join("result.json")).map_err(|e| e.to_string())?;

    if kind == "seed" {
        let mut lines = streams.lines().map(str::to_string).collect::<Vec<_>>();
        let row = lines.get_mut(5).ok_or_else(|| "missing first null seed".to_string())?;
        let last = row.pop().ok_or_else(|| "empty seed row".to_string())?;
        row.push(if last == '0' { '1' } else { '0' });
        streams = lines.join("\n") + "\n";
    } else {
        let mut table = rows(&ledger);
        let find = |table: &[Vec<String>], curve: &str, d: &str| -> Result<usize, String> {
            table.iter().position(|row| row.len() == 13 && row[0] == "primary" && row[1] == curve && row[2] == d)
                .ok_or_else(|| format!("missing primary {curve}/{d}"))
        };
        let first = find(&table, "0", "1")?;
        match kind {
            "selected" => {
                let p = 43_u64;
                let x0 = table[first][5].parse::<u64>().map_err(|e| e.to_string())?;
                table[first][5] = ((x0 + 1) % p).to_string();
            }
            "determinant" => {
                let p = 43_u64;
                let det = table[first][11].parse::<u64>().map_err(|e| e.to_string())?;
                table[first][11] = (det % (p - 1) + 1).to_string();
            }
            "bit" => {
                table[first][12] = if table[first][12] == "0" { "1" } else { "0" }.to_string();
            }
            "pair" => {
                let last = find(&table, "0", "46")?;
                let selected = table[first][5..11].to_vec();
                table[last][5..11].clone_from_slice(&selected);
            }
            _ => return Err(format!("unknown mutation {kind}")),
        }
        ledger = join_rows(&table);
    }

    result = replace_json_string(&result, "ledger_sha256", &hex(&sha256(ledger.as_bytes())))?;
    result = replace_json_string(&result, "seed_streams_sha256", &hex(&sha256(streams.as_bytes())))?;
    fs::write(output.join("ledger.tsv"), ledger).map_err(|e| e.to_string())?;
    fs::write(output.join("seed-streams.tsv"), streams).map_err(|e| e.to_string())?;
    fs::write(output.join("result.json"), result).map_err(|e| e.to_string())?;
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() == 2 && args[1] == "--self-test" {
        assert_eq!(hex(&sha256(b"abc")), "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
        assert_eq!(replace_json_string("{\"x\":\"a\"}\n", "x", "b").unwrap(), "{\"x\":\"b\"}\n");
        println!("H122 mutator self-test: PASS");
        return;
    }
    if args.len() != 4 {
        eprintln!("usage: h122_mutate INPUT_DIR KIND OUTPUT_DIR | --self-test");
        std::process::exit(2);
    }
    if let Err(error) = mutate(Path::new(&args[1]), &args[2], Path::new(&args[3])) {
        eprintln!("H122 mutation failure: {error}");
        std::process::exit(1);
    }
}
