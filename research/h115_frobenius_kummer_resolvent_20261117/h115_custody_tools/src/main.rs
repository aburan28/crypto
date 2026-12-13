#[path = "../../h115_sha256.rs"]
mod h115_sha256;

use h115_sha256::{digest, hex};
use std::env;
use std::fs;
use std::path::Path;

const KINDS: [&str; 8] = [
    "extension-coefficient",
    "frobenius-image",
    "fiber-member",
    "moment",
    "scalar-label",
    "predicate-id",
    "raw-digest",
    "summary-count",
];

fn find_bytes(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    haystack
        .windows(needle.len())
        .position(|window| window == needle)
}

fn line_containing(lines: &[Vec<u8>], marker: &[u8]) -> Result<usize, String> {
    lines
        .iter()
        .position(|line| find_bytes(line, marker).is_some())
        .ok_or_else(|| format!("record marker not found: {}", String::from_utf8_lossy(marker)))
}

fn lines_containing(lines: &[Vec<u8>], marker: &[u8]) -> Vec<usize> {
    lines
        .iter()
        .enumerate()
        .filter_map(|(index, line)| find_bytes(line, marker).map(|_| index))
        .collect()
}

fn number_after(line: &[u8], marker: &[u8]) -> Result<u64, String> {
    let marker_start = find_bytes(line, marker)
        .ok_or_else(|| format!("numeric marker not found: {}", String::from_utf8_lossy(marker)))?;
    let start = marker_start + marker.len();
    let end = line[start..]
        .iter()
        .position(|byte| !byte.is_ascii_digit())
        .map(|offset| start + offset)
        .unwrap_or(line.len());
    if end == start {
        return Err(format!(
            "numeric marker has no digits: {}",
            String::from_utf8_lossy(marker)
        ));
    }
    let text = std::str::from_utf8(&line[start..end])
        .map_err(|error| format!("numeric field is not UTF-8: {error}"))?;
    text.parse::<u64>()
        .map_err(|error| format!("invalid numeric field {text:?}: {error}"))
}

fn set_number_after(line: &mut Vec<u8>, marker: &[u8], value: u64) -> Result<(), String> {
    let marker_start = find_bytes(line, marker)
        .ok_or_else(|| format!("numeric marker not found: {}", String::from_utf8_lossy(marker)))?;
    let start = marker_start + marker.len();
    let end = line[start..]
        .iter()
        .position(|byte| !byte.is_ascii_digit())
        .map(|offset| start + offset)
        .unwrap_or(line.len());
    if end == start {
        return Err(format!(
            "numeric marker has no digits: {}",
            String::from_utf8_lossy(marker)
        ));
    }
    line.splice(start..end, value.to_string().bytes());
    Ok(())
}

fn set_fixed_text_after(line: &mut [u8], marker: &[u8], value: &[u8]) -> Result<(), String> {
    let marker_start = find_bytes(line, marker)
        .ok_or_else(|| format!("text marker not found: {}", String::from_utf8_lossy(marker)))?;
    let start = marker_start + marker.len();
    let end = start + value.len();
    if end > line.len() {
        return Err("replacement extends past record".to_string());
    }
    line[start..end].copy_from_slice(value);
    Ok(())
}

fn split_records(payload: &[u8]) -> Result<Vec<Vec<u8>>, String> {
    if payload.is_empty() || !payload.ends_with(b"\n") {
        return Err("evidence must be nonempty and newline-terminated".to_string());
    }
    let mut lines = Vec::new();
    let mut start = 0;
    for (index, &byte) in payload.iter().enumerate() {
        if byte == b'\n' {
            lines.push(payload[start..=index].to_vec());
            start = index + 1;
        }
    }
    if lines.len() < 2 {
        return Err("evidence needs data and summary records".to_string());
    }
    if find_bytes(lines.last().expect("nonempty"), b"\"type\":\"summary\"").is_none() {
        return Err("last record is not a summary".to_string());
    }
    Ok(lines)
}

fn raw_payload(lines: &[Vec<u8>]) -> Vec<u8> {
    lines[..lines.len() - 1]
        .iter()
        .flat_map(|line| line.iter().copied())
        .collect()
}

fn refresh_integrity(lines: &mut [Vec<u8>]) -> Result<(), String> {
    let raw = raw_payload(lines);
    let raw_digest = hex(&digest(&raw));
    let last = lines.len() - 1;
    set_fixed_text_after(
        &mut lines[last],
        b"\"raw_sha256\":\"",
        raw_digest.as_bytes(),
    )?;
    set_number_after(
        &mut lines[last],
        b"\"raw_bytes\":",
        u64::try_from(raw.len()).map_err(|_| "raw evidence is too large".to_string())?,
    )?;
    Ok(())
}

fn mutate_semantic(lines: &mut [Vec<u8>], kind: &str) -> Result<(), String> {
    match kind {
        "extension-coefficient" => {
            let index = line_containing(lines, b"\"type\":\"curve\"")?;
            let old = number_after(&lines[index], b"\"modulus\":[")?;
            set_number_after(&mut lines[index], b"\"modulus\":[", old + 1)?;
        }
        "frobenius-image" => {
            let index = line_containing(lines, b"\"type\":\"curve\"")?;
            let old = number_after(&lines[index], b"\"kernel_generator\":[")?;
            set_number_after(&mut lines[index], b"\"kernel_generator\":[", old + 1)?;
        }
        "fiber-member" => {
            let indices = lines_containing(lines, b"\"type\":\"moment\",\"class\":\"candidate\"");
            if indices.len() < 2 {
                return Err("need two candidate moment records".to_string());
            }
            let first_scalar = number_after(&lines[indices[0]], b"\"scalar\":")?;
            let first_label = number_after(&lines[indices[0]], b"\"label\":")?;
            let second_scalar = number_after(&lines[indices[1]], b"\"scalar\":")?;
            let second_label = number_after(&lines[indices[1]], b"\"label\":")?;
            set_number_after(&mut lines[indices[0]], b"\"scalar\":", second_scalar)?;
            set_number_after(&mut lines[indices[0]], b"\"label\":", second_label)?;
            set_number_after(&mut lines[indices[1]], b"\"scalar\":", first_scalar)?;
            set_number_after(&mut lines[indices[1]], b"\"label\":", first_label)?;
        }
        "moment" => {
            let index = line_containing(lines, b"\"type\":\"moment\",\"class\":\"candidate\"")?;
            let old = number_after(&lines[index], b"\"moment\":{\"x\":[")?;
            set_number_after(&mut lines[index], b"\"moment\":{\"x\":[", old + 1)?;
        }
        "scalar-label" => {
            let index = line_containing(lines, b"\"type\":\"moment\",\"class\":\"candidate\"")?;
            let old = number_after(&lines[index], b"\"label\":")?;
            set_number_after(&mut lines[index], b"\"label\":", (old + 1) % 6)?;
        }
        "predicate-id" => {
            let index = line_containing(lines, b"\"type\":\"row_summary\"")?;
            let old = number_after(&lines[index], b"\"best_ids\":[")?;
            set_number_after(&mut lines[index], b"\"best_ids\":[", (old + 1) % 648)?;
        }
        _ => return Err(format!("not a semantic mutation: {kind}")),
    }
    refresh_integrity(lines)
}

fn mutate_payload(payload: &[u8], kind: &str) -> Result<Vec<u8>, String> {
    let mut lines = split_records(payload)?;
    match kind {
        "extension-coefficient" | "frobenius-image" | "fiber-member" | "moment"
        | "scalar-label" | "predicate-id" => mutate_semantic(&mut lines, kind)?,
        "raw-digest" => {
            let last = lines.len() - 1;
            let marker = b"\"raw_sha256\":\"";
            let start = find_bytes(&lines[last], marker)
                .ok_or_else(|| "summary raw digest not found".to_string())?
                + marker.len();
            lines[last][start] = if lines[last][start] == b'0' { b'1' } else { b'0' };
        }
        "summary-count" => {
            let last = lines.len() - 1;
            let old = number_after(&lines[last], b"\"records\":")?;
            set_number_after(&mut lines[last], b"\"records\":", old + 1)?;
        }
        _ => return Err(format!("unknown mutation kind: {kind}")),
    }
    Ok(lines.into_iter().flatten().collect())
}

fn write_mutation(kind: &str, input: &Path, output: &Path) -> Result<(), String> {
    if !KINDS.contains(&kind) {
        return Err(format!("unknown mutation kind: {kind}"));
    }
    let input_payload = fs::read(input)
        .map_err(|error| format!("read {}: {error}", input.display()))?;
    let output_payload = mutate_payload(&input_payload, kind)?;
    if input_payload == output_payload {
        return Err(format!("mutation {kind} did not change evidence"));
    }
    fs::write(output, &output_payload)
        .map_err(|error| format!("write {}: {error}", output.display()))?;
    println!(
        concat!(
            "{{\"schema\":\"h115.mutation/v1\",\"kind\":\"{}\",",
            "\"input_sha256\":\"{}\",\"output_sha256\":\"{}\",",
            "\"input_bytes\":{},\"output_bytes\":{}}}"
        ),
        kind,
        hex(&digest(&input_payload)),
        hex(&digest(&output_payload)),
        input_payload.len(),
        output_payload.len(),
    );
    Ok(())
}

fn sample_payload() -> Vec<u8> {
    let mut lines = vec![
        b"{\"type\":\"meta\"}\n".to_vec(),
        b"{\"type\":\"curve\",\"modulus\":[1,0,1],\"kernel_generator\":[2,3]}\n".to_vec(),
        b"{\"type\":\"moment\",\"class\":\"candidate\",\"scalar\":1,\"moment\":{\"x\":[4],\"y\":[5]},\"label\":1}\n".to_vec(),
        b"{\"type\":\"moment\",\"class\":\"candidate\",\"scalar\":2,\"moment\":{\"x\":[6],\"y\":[7]},\"label\":2}\n".to_vec(),
        b"{\"type\":\"row_summary\",\"best_ids\":[8]}\n".to_vec(),
        format!(
            "{{\"type\":\"summary\",\"raw_sha256\":\"{}\",\"records\":5,\"raw_bytes\":0}}\n",
            "0".repeat(64)
        )
        .into_bytes(),
    ];
    refresh_integrity(&mut lines).expect("sample integrity refresh");
    lines.into_iter().flatten().collect()
}

fn selftest() -> Result<(), String> {
    h115_sha256::selftest()?;
    let input = sample_payload();
    for kind in KINDS {
        let output = mutate_payload(&input, kind)?;
        if output == input {
            return Err(format!("selftest mutation {kind} was inert"));
        }
        let lines = split_records(&output)?;
        if !matches!(kind, "raw-digest" | "summary-count") {
            let raw = raw_payload(&lines);
            let last = lines.len() - 1;
            let marker = b"\"raw_sha256\":\"";
            let start = find_bytes(&lines[last], marker)
                .ok_or_else(|| "selftest summary digest missing".to_string())?
                + marker.len();
            let actual = std::str::from_utf8(&lines[last][start..start + 64])
                .map_err(|error| format!("selftest digest encoding: {error}"))?;
            if actual != hex(&digest(&raw)) {
                return Err(format!("selftest mutation {kind} has stale digest"));
            }
            if number_after(&lines[last], b"\"raw_bytes\":")?
                != u64::try_from(raw.len()).expect("small sample")
            {
                return Err(format!("selftest mutation {kind} has stale byte count"));
            }
        }
    }
    println!("h115 custody mutation selftest passed: 8/8 classes");
    Ok(())
}

fn usage(program: &str) {
    eprintln!("usage: {program} --selftest | --mutate KIND INPUT OUTPUT");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let result = match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, flag, kind, input, output] if flag == "--mutate" => {
            write_mutation(kind, Path::new(input), Path::new(output))
        }
        _ => {
            usage(&args[0]);
            Err("invalid arguments".to_string())
        }
    };
    if let Err(error) = result {
        eprintln!("h115 custody mutation error: {error}");
        std::process::exit(2);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_frozen_mutation_changes_the_packet_and_preserves_semantic_integrity() {
        selftest().expect("all eight mutation controls pass");
    }
}
