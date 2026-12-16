#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

use std::fs;
use std::path::Path;

fn sha_hex(bytes: &[u8]) -> String {
    sha256_impl::sha256(bytes)
        .iter()
        .map(|x| format!("{x:02x}"))
        .collect()
}

fn render(table: &[Vec<String>]) -> String {
    let mut out = table
        .iter()
        .map(|row| row.join("\t"))
        .collect::<Vec<_>>()
        .join("\n");
    out.push('\n');
    out
}

fn rebind(result: &str, old_hash: &str, bytes: &[u8]) -> Result<String, String> {
    let replacement = sha_hex(bytes);
    let mutated = result.replacen(old_hash, &replacement, 1);
    if mutated == result {
        return Err("H120 mutation binding absent".to_string());
    }
    Ok(mutated)
}

fn alter_first_recurrence(result: &str) -> Result<String, String> {
    let tag = "\"recurrence\":[";
    let start = result
        .find(tag)
        .ok_or("H120 recurrence mutation field absent")?
        + tag.len();
    let end = result[start..]
        .find(|c: char| !c.is_ascii_digit())
        .ok_or("H120 recurrence mutation terminator absent")?
        + start;
    let coefficient = result[start..end]
        .parse::<u64>()
        .map_err(|_| "H120 recurrence mutation number")?;
    let replacement = if coefficient == 0 { 1 } else { 0 }.to_string();
    Ok(format!(
        "{}{}{}",
        &result[..start],
        replacement,
        &result[end..]
    ))
}

fn mutate(
    result_path: &Path,
    ledger_path: &Path,
    streams_path: &Path,
    output_dir: &Path,
) -> Result<(), String> {
    let result = fs::read_to_string(result_path).map_err(|e| e.to_string())?;
    let ledger = fs::read_to_string(ledger_path).map_err(|e| e.to_string())?;
    let streams = fs::read_to_string(streams_path).map_err(|e| e.to_string())?;
    let ledger_hash = sha_hex(ledger.as_bytes());
    let streams_hash = sha_hex(streams.as_bytes());
    if !result.contains(&format!("\"ledger_sha256\":\"{ledger_hash}\""))
        || !result.contains(&format!("\"seed_streams_sha256\":\"{streams_hash}\""))
    {
        return Err("H120 mutation inputs not bound".to_string());
    }
    let rows: Vec<Vec<String>> = ledger
        .lines()
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect();
    if rows.len() != 8023 || rows[0].len() != 16 || rows[1].len() != 16 {
        return Err("H120 mutation ledger shape".to_string());
    }
    let stream_rows: Vec<Vec<String>> = streams
        .lines()
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect();
    if stream_rows.len() != 32769
        || stream_rows[0].len() != 5
        || stream_rows[1].len() != 5
        || stream_rows[2].len() != 5
    {
        return Err("H120 mutation stream shape".to_string());
    }
    fs::create_dir_all(output_dir).map_err(|e| e.to_string())?;

    let write_ledger = |name: &str, table: &[Vec<String>]| -> Result<(), String> {
        let text = render(table);
        let bound = rebind(&result, &ledger_hash, text.as_bytes())?;
        fs::write(output_dir.join(format!("ledger-{name}.tsv")), text)
            .map_err(|e| e.to_string())?;
        fs::write(output_dir.join(format!("result-{name}.json")), bound).map_err(|e| e.to_string())
    };

    let mut selected = rows.clone();
    let sx0 = selected[1][9]
        .parse::<u64>()
        .map_err(|_| "H120 selected mutation number")?;
    selected[1][9] = (sx0 + 1).to_string();
    write_ledger("selected", &selected)?;

    let mut index = rows.clone();
    let q = index[1][2]
        .parse::<u64>()
        .map_err(|_| "H120 index mutation modulus")?;
    let z = index[1][15]
        .parse::<u64>()
        .map_err(|_| "H120 index mutation number")?;
    index[1][15] = ((z + 1) % q).to_string();
    write_ledger("index", &index)?;

    let generator_before = "\"projection_generator\":\"6,0,0,34\"";
    let generator_after = "\"projection_generator\":\"6,0,0,429\"";
    let generator_result = result.replacen(generator_before, generator_after, 1);
    if generator_result == result {
        return Err("H120 generator mutation field absent".to_string());
    }
    fs::write(output_dir.join("result-generator.json"), generator_result)
        .map_err(|e| e.to_string())?;

    let recurrence_result = alter_first_recurrence(&result)?;
    fs::write(output_dir.join("result-recurrence.json"), recurrence_result)
        .map_err(|e| e.to_string())?;

    let mut seed_rows = stream_rows;
    let first_seed = seed_rows[1][4].clone();
    seed_rows[1][4] = seed_rows[2][4].clone();
    seed_rows[2][4] = first_seed;
    let seed_text = render(&seed_rows);
    let seed_result = rebind(&result, &streams_hash, seed_text.as_bytes())?;
    fs::write(output_dir.join("streams-seed.tsv"), seed_text).map_err(|e| e.to_string())?;
    fs::write(output_dir.join("result-seed.json"), seed_result).map_err(|e| e.to_string())?;

    println!(
        "h120 mutation builder: pass selected_sx0={sx0}->{} index={z}->{} generator=V->-V recurrence=changed seed_pair=swapped",
        sx0 + 1,
        (z + 1) % q
    );
    Ok(())
}

fn selftest() -> Result<(), String> {
    if sha_hex(b"abc") != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" {
        return Err("H120 mutation SHA selftest".to_string());
    }
    let fixture = "{\"recurrence\":[1,2,3]}";
    if alter_first_recurrence(fixture)? != "{\"recurrence\":[0,2,3]}" {
        return Err("H120 recurrence mutation selftest".to_string());
    }
    let rebound = rebind("hash=old", "old", b"abc")?;
    if !rebound.ends_with("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad") {
        return Err("H120 mutation binding selftest".to_string());
    }
    println!("h120 mutation builder selftest: pass cases=5");
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let result = match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, command, result, ledger, streams, output] if command == "mutate" => mutate(
            Path::new(result),
            Path::new(ledger),
            Path::new(streams),
            Path::new(output),
        ),
        _ => Err(
            "usage: h120_holonomy_cocycle_spectral_shift_mutate --selftest | mutate RESULT LEDGER STREAMS OUTPUT_DIR"
                .to_string(),
        ),
    };
    if let Err(error) = result {
        eprintln!("h120 mutation builder error: {error}");
        std::process::exit(1);
    }
}
