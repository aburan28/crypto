//! Create one deterministic corruption of a producer transcript.

use std::fs::{self, OpenOptions};
use std::io::Write as _;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [input_path, output_path] = args.as_slice() else {
        return Err("usage: invariant_norm_corrupt INPUT OUTPUT".into());
    };
    let input = fs::read_to_string(input_path)?;
    let mut changed = false;
    let mut output = String::new();
    for line in input.lines() {
        if !changed && line.starts_with("16\t") {
            let mut fields: Vec<String> = line.split('\t').map(str::to_string).collect();
            if fields.len() != 12 {
                return Err("n=16 row does not have 12 fields".into());
            }
            let value = fields[4].parse::<u128>()?;
            fields[4] = value
                .checked_add(1)
                .ok_or("corruption overflow")?
                .to_string();
            output.push_str(&fields.join("\t"));
            output.push('\n');
            changed = true;
        } else {
            output.push_str(line);
            output.push('\n');
        }
    }
    if !changed {
        return Err("frozen n=16 row not found".into());
    }
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output_path)?;
    file.write_all(output.as_bytes())?;
    println!("corruption=increment_n16_invariant_slots");
    println!("output={output_path}");
    Ok(())
}
