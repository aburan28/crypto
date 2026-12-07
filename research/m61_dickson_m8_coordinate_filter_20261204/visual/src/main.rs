//! Post-run visualization of an independently verified coordinate-filter receipt.
//! This code reads the frozen result; it performs no ECDLP search or replay.
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::fs;
use std::path::Path;

fn read(path: &str) -> Result<(Value, String), String> {
    let bytes = fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    let hash = format!("{:x}", Sha256::digest(&bytes));
    let value = serde_json::from_slice(&bytes).map_err(|e| format!("{path}: {e}"))?;
    Ok((value, hash))
}
fn number(v: &Value, key: &str) -> Result<u64, String> {
    v[key]
        .as_u64()
        .ok_or_else(|| format!("missing unsigned {key}"))
}
fn comma(value: u64) -> String {
    let s = value.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    out
}
fn run(args: &[String]) -> Result<(), String> {
    if args.len() != 5 {
        return Err(
            "usage: visual PRODUCER_STDOUT VERIFIER_STDOUT PANEL_SUMMARY OUTPUT_SVG QUANTIZED_PNG"
                .into(),
        );
    }
    let (producer, producer_hash) = read(&args[0])?;
    let (verifier, verifier_hash) = read(&args[1])?;
    let (panel, panel_hash) = read(&args[2])?;
    if producer["schema"] != "m61-dickson-m8-coordinate-filter/v1"
        || verifier["passed"] != true
        || panel["status"] != "verified_complete"
        || panel["custody_valid"] != true
    {
        return Err("complete independently verified panel required".into());
    }
    if panel["producer_stdout_sha256"] != producer_hash
        || panel["verifier_stdout_sha256"] != verifier_hash
    {
        return Err("panel and output hashes differ".into());
    }
    let a = &producer["aggregate"];
    let joins = number(a, "join_tests")?;
    let first = number(a, "first_hits")?;
    let sign_blind = number(a, "sign_blind_candidates")?;
    let second = number(a, "second_hits")?;
    let occurrences = number(a, "filtered_rows_with_multiplicity")?;
    let rows = number(a, "unique_rows")?;
    let rank = number(a, "rank")?;
    let coverage = number(a, "coverage")?;
    let query = number(&producer["target"], "query_join_tests_including_misses")?;
    let d = number(&producer["target"], "recovered_log_mod_59")?;
    let partitions = producer["partition_results"]
        .as_array()
        .ok_or("partition array missing")?
        .len();
    if joins != 14_976 || partitions != 18 || rank != 18 || coverage != 18 || rows == 0 {
        return Err("registered panel dimensions/rank mismatch".into());
    }
    let svg = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="1600" height="880" viewBox="0 0 1600 880" role="img" aria-labelledby="title desc">
<title id="title">E40 Dickson coordinate filter: exact toy rows and explicit discovery cost</title>
<desc id="desc">The source-frozen Rust control tested {joins} middle joins across {partitions} partitions, emitted {rows} distinct rows with rank {rank} of {coverage}, and descended a held-out coordinate target. It explicitly enumerated all candidate middle pairs, so this is not a fast extractor. Producer SHA-256 {producer_hash}; verifier SHA-256 {verifier_hash}; panel SHA-256 {panel_hash}.</desc>
<rect width="1600" height="880" fill="#f6f8fb"/>
<text x="66" y="70" font-family="DejaVu Sans,Arial,sans-serif" font-size="31" font-weight="700" fill="#132a44">D512 coordinate filter: valid rows, costly discovery</text>
<text x="68" y="110" font-family="DejaVu Sans,Arial,sans-serif" font-size="18" fill="#40546a">E: y² = x³ − 3x + 40 over F₈₁₉₁ · D32 base · one frozen Rust panel</text>

<rect x="60" y="150" width="1480" height="415" rx="18" fill="white" stroke="#d7e1ed"/>
<text x="86" y="190" font-family="DejaVu Sans,Arial,sans-serif" font-size="20" font-weight="700" fill="#132a44">One of {partitions} fixed partitions</text>
<rect x="86" y="215" width="270" height="108" rx="13" fill="#e9f3f9" stroke="#9fc8df"/>
<text x="106" y="252" font-family="DejaVu Sans,Arial,sans-serif" font-size="21" font-weight="700" fill="#115378">Four signed pair lists</text>
<text x="106" y="288" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#31556b">24 · 24 · 16 · 16 entries</text>
<path d="M365 268 H410" stroke="#678aa4" stroke-width="4" marker-end="url(#arrow)"/>
<rect x="420" y="215" width="270" height="108" rx="13" fill="#fff0e4" stroke="#e9ad77"/>
<text x="440" y="252" font-family="DejaVu Sans,Arial,sans-serif" font-size="21" font-weight="700" fill="#9d4a13">Explicit middle joins</text>
<text x="440" y="288" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#765032">576 first + 256 second</text>
<path d="M699 268 H744" stroke="#678aa4" stroke-width="4" marker-end="url(#arrow)"/>
<rect x="754" y="215" width="280" height="108" rx="13" fill="#f0eafa" stroke="#b69edc"/>
<text x="774" y="252" font-family="DejaVu Sans,Arial,sans-serif" font-size="21" font-weight="700" fill="#61418b">Coordinate tests</text>
<text x="774" y="288" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#66557b">T and translated R − T</text>
<path d="M1043 268 H1088" stroke="#678aa4" stroke-width="4" marker-end="url(#arrow)"/>
<rect x="1098" y="215" width="410" height="108" rx="13" fill="#e7f4ed" stroke="#9bceb0"/>
<text x="1118" y="252" font-family="DejaVu Sans,Arial,sans-serif" font-size="21" font-weight="700" fill="#26764b">Exact eight-leaf witnesses</text>
<text x="1118" y="288" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#37684c">Row IDs checked against full census</text>
<defs><marker id="arrow" markerWidth="10" markerHeight="10" refX="7" refY="5" orient="auto"><path d="M0 0 L10 5 L0 10 z" fill="#678aa4"/></marker></defs>
<line x1="86" y1="353" x2="1508" y2="353" stroke="#d7e1ed"/>
<text x="94" y="393" font-family="DejaVu Sans,Arial,sans-serif" font-size="19" fill="#40546a">All {joins_fmt} middle pairs were found and tested before the filter could keep a match.</text>
<text x="94" y="438" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#40546a">Filter hits: {first_fmt} first · {second_fmt} translated second · {sign_blind_fmt} sign-blind proxy candidates</text>
<text x="94" y="480" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#40546a">{occurrences} row occurrences → {rows} distinct rows · rank {rank}/{coverage} over F₅₉ · section u values all from pinned census metadata</text>
<text x="94" y="522" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#40546a">Held-out Q by coordinates: {query} query joins including misses → recovered d = {d} mod 59, verified by point multiplication</text>

<rect x="60" y="590" width="1480" height="228" rx="18" fill="#132a44"/>
<text x="88" y="635" font-family="DejaVu Sans,Arial,sans-serif" font-size="21" font-weight="700" fill="white">M61/B4096 extrapolation for the same balanced eight-chunk design</text>
<text x="88" y="681" font-family="DejaVu Sans,Arial,sans-serif" font-size="18" fill="#d7e8f7">Pair lists: 258,064 · 258,064 · 258,064 · 257,048   |   K = 2⁴³</text>
<text x="88" y="721" font-family="DejaVu Sans,Arial,sans-serif" font-size="22" font-weight="700" fill="#ffcf99">132,931,863,168 explicit joins per partition</text>
<text x="88" y="761" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#d7e8f7">Uniform-lift model: 0.00731 rows per partition. A compact predicate does not make an Õ(B²) extractor.</text>
<text x="65" y="856" font-family="DejaVu Sans,Arial,sans-serif" font-size="13" fill="#61758a">Exact toy counts and held-out target: independent native verifier. M61 relation yield: model only. No matched-rho claim.</text>
</svg>"##,
        joins = joins,
        partitions = partitions,
        rows = rows,
        rank = rank,
        coverage = coverage,
        producer_hash = producer_hash,
        verifier_hash = verifier_hash,
        panel_hash = panel_hash,
        joins_fmt = comma(joins),
        first_fmt = comma(first),
        second_fmt = comma(second),
        sign_blind_fmt = comma(sign_blind),
        occurrences = occurrences,
        query = query,
        d = d
    );
    let output = Path::new(&args[3]);
    fs::write(output, svg.as_bytes()).map_err(|e| format!("{}: {e}", output.display()))?;
    let png = fs::read(&args[4]).map_err(|e| format!("{}: {e}", args[4]))?;
    if png.len() >= 64 * 1024 || png.len() < 24 || &png[..8] != b"\x89PNG\r\n\x1a\n" {
        return Err("quantized PNG missing or above 64 KiB".into());
    }
    let png_width = u32::from_be_bytes(png[16..20].try_into().unwrap());
    let png_height = u32::from_be_bytes(png[20..24].try_into().unwrap());
    if (png_width, png_height) != (2500, 1375) {
        return Err("150-dpi PNG dimensions changed".into());
    }
    println!(
        "{}",
        serde_json::json!({"schema":"m61-m8-coordinate-filter-visual/v1",
        "producer_sha256":producer_hash,"verifier_sha256":verifier_hash,
        "panel_sha256":panel_hash,"svg_sha256":format!("{:x}",Sha256::digest(svg.as_bytes())),
        "png_sha256":format!("{:x}",Sha256::digest(&png)),"png_bytes":png.len(),
        "png_dimensions":[png_width,png_height],
        "joins":joins,"unique_rows":rows,"rank":rank,"target_log":d})
    );
    Ok(())
}
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if let Err(e) = run(&args) {
        eprintln!("VISUAL_ERROR {e}");
        std::process::exit(1);
    }
}
