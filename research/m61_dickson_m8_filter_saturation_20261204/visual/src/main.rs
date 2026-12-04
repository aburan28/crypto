//! Explanatory model-only figure for the fixed-filter saturation control.
//! It does not replay the toy census, measure a solver, or cite scratch counts.
use serde_json::json;
use sha2::{Digest, Sha256};
use std::{env, fs};

const PROTOCOL_BYTES: &[u8] = include_bytes!("../../PROTOCOL.md");
const SOURCE_BYTES: &[u8] = include_bytes!("main.rs");
const STUDY: &str = "research/m61_dickson_m8_filter_saturation_20261204";
const N_M61: f64 = 2_305_843_009_662_956_113.0;
const L_M61: f64 = 2031.0;

fn digest(bytes: &[u8]) -> String { format!("{:x}", Sha256::digest(bytes)) }
fn read(path: &str) -> Result<Vec<u8>, String> {
    fs::read(path).map_err(|e| format!("{path}: {e}"))
}
fn check_protocol(path: &str) -> Result<String, String> {
    let bytes = read(path)?;
    if bytes != PROTOCOL_BYTES { return Err("runtime protocol differs from compiled figure source".into()); }
    let text = std::str::from_utf8(&bytes).map_err(|e| e.to_string())?;
    for phrase in ["C(8,4)=70", "70-subset union", "209.96", "2^47"] {
        if !text.contains(phrase) { return Err(format!("protocol missing model fixture: {phrase}")); }
    }
    Ok(digest(&bytes))
}
fn model(k: f64) -> f64 {
    let mut choose = 1.0;
    for i in 1..=8 { choose *= (L_M61 + 1.0 - f64::from(i)) / f64::from(i); }
    let lambda = 256.0 * choose / N_M61;
    70.0 * lambda * k / N_M61
}
fn check_model() -> Result<(f64, f64), String> {
    let k43 = model(2f64.powi(43));
    let k47 = model(2f64.powi(47));
    if (k43 - 209.958_039_431_218).abs() > 1e-6
        || (k47 - 3359.328_630_899_488).abs() > 1e-6 {
        return Err("registered uniform-model arithmetic changed".into());
    }
    Ok((k43, k47))
}
fn diagram(protocol_hash: &str, k43: f64, k47: f64) -> String {
    let bar43 = 1220.0 * k43 / 3600.0;
    let bar47 = 1220.0 * k47 / 3600.0;
    let line_l = 240.0 + 1220.0 * L_M61 / 3600.0;
    format!(r##"<svg xmlns="http://www.w3.org/2000/svg" width="1600" height="880" viewBox="0 0 1600 880" role="img" aria-labelledby="title desc">
<title id="title">Fixed Dickson-filter saturation across m8 partitions</title>
<desc id="desc">Each signed m8 row has 70 directed first-four subset tests. Repeated partitions select among the same tests. The bars show a uniform/rational-lift M61 model upper bound of about 210 eligible rows for K43 and 3359 for K47, against L2031 base columns. No exact toy 70-subset count or solver result is depicted. Source: {STUDY}/visual/src/main.rs. Protocol SHA-256 {protocol_hash}.</desc>
<rect width="1600" height="880" fill="#f6f8fb"/>
<text x="58" y="67" font-family="DejaVu Sans,Arial,sans-serif" font-size="31" font-weight="700" fill="#132a44">Fixed-filter saturation: 70 subset tests per signed row</text>
<text x="59" y="107" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#4b6077">E: y² = x³ − 3x + 40 · fixed residual and Dickson coordinate filter · posthoc supply correction</text>

<rect x="52" y="139" width="1496" height="320" rx="18" fill="white" stroke="#d6e1ed"/>
<text x="79" y="177" font-family="DejaVu Sans,Arial,sans-serif" font-size="21" font-weight="700" fill="#132a44">Deterministic ceiling for any fixed base, residual R, and filter T<tspan baseline-shift="sub" font-size="15">K</tspan></text>
<rect x="77" y="202" width="300" height="104" rx="13" fill="#e8f2f8" stroke="#a5cadd"/>
<text x="100" y="240" font-family="DejaVu Sans,Arial,sans-serif" font-size="22" font-weight="700" fill="#115378">Signed m8 row</text>
<text x="100" y="277" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#34586e">8 distinct signed columns</text>
<path d="M384 254 H422" stroke="#708ba2" stroke-width="4" marker-end="url(#arrow)"/>
<rect x="432" y="202" width="330" height="104" rx="13" fill="#fff0e5" stroke="#ebbb8d"/>
<text x="454" y="240" font-family="DejaVu Sans,Arial,sans-serif" font-size="22" font-weight="700" fill="#a04e19">Choose first four</text>
<text x="454" y="277" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#7d573e">C(8,4) = 70 directed subsets</text>
<path d="M769 254 H807" stroke="#708ba2" stroke-width="4" marker-end="url(#arrow)"/>
<rect x="817" y="202" width="308" height="104" rx="13" fill="#f0eafa" stroke="#c3afe1"/>
<text x="839" y="240" font-family="DejaVu Sans,Arial,sans-serif" font-size="22" font-weight="700" fill="#65438b">Test D<tspan baseline-shift="sub" font-size="16">K</tspan>(x)=0</text>
<text x="839" y="277" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#67567b">Each signed four-sum</text>
<path d="M1132 254 H1170" stroke="#708ba2" stroke-width="4" marker-end="url(#arrow)"/>
<rect x="1180" y="202" width="340" height="104" rx="13" fill="#e7f4ec" stroke="#a4d1b3"/>
<text x="1202" y="240" font-family="DejaVu Sans,Arial,sans-serif" font-size="22" font-weight="700" fill="#247549">Fixed eligible union</text>
<text x="1202" y="277" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#426f55">Any subset passes the filter</text>
<path d="M1400 319 V345 H586 V317" fill="none" stroke="#bd7952" stroke-width="3" marker-end="url(#arrow-warm)"/>
<text x="677" y="377" font-family="DejaVu Sans,Arial,sans-serif" font-size="18" font-weight="700" fill="#9b512e">Repeat partitions: revisit choices inside these same 70 tests</text>
<text x="95" y="420" font-family="DejaVu Sans,Arial,sans-serif" font-size="16" fill="#455b71">A new partition cannot reveal a row that fails every directed four-subset test. This bound needs no uniformity assumption.</text>

<rect x="52" y="480" width="1496" height="350" rx="18" fill="#132a44"/>
<text x="78" y="521" font-family="DejaVu Sans,Arial,sans-serif" font-size="22" font-weight="700" fill="white">M61 uniform model · expected eligible distinct-row upper bound</text>
<text x="78" y="555" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#c9dcef">λ₈ = 256·C(2031,8)/N ≈ 786,275; bound = 70·λ₈·K/N. These are model values, not measured M61 rows.</text>
<line x1="240" y1="655" x2="1460" y2="655" stroke="#57708a" stroke-width="1"/>
<line x1="240" y1="723" x2="1460" y2="723" stroke="#57708a" stroke-width="1"/>
<line x1="{line_l:.1}" y1="595" x2="{line_l:.1}" y2="754" stroke="#ffcf99" stroke-width="3" stroke-dasharray="8 7"/>
<text x="{line_l:.1}" y="788" text-anchor="middle" font-family="DejaVu Sans,Arial,sans-serif" font-size="17" fill="#ffcf99">L = 2031 columns</text>
<text x="80" y="655" font-family="DejaVu Sans,Arial,sans-serif" font-size="19" fill="#dcebf9">K = 2⁴³</text>
<rect x="240" y="627" width="{bar43:.1}" height="44" rx="5" fill="#e5aa65"/>
<text x="{label43:.1}" y="655" font-family="DejaVu Sans,Arial,sans-serif" font-size="19" font-weight="700" fill="#ffcf99">≈ 210</text>
<text x="80" y="723" font-family="DejaVu Sans,Arial,sans-serif" font-size="19" fill="#dcebf9">K = 2⁴⁷</text>
<rect x="240" y="695" width="{bar47:.1}" height="44" rx="5" fill="#67bb9c"/>
<text x="{label47:.1}" y="723" text-anchor="end" font-family="DejaVu Sans,Arial,sans-serif" font-size="19" font-weight="700" fill="#113d3b">≈ 3359</text>
<text x="81" y="812" font-family="DejaVu Sans,Arial,sans-serif" font-size="16" fill="#c9dcef">K47 clears a model count threshold only; rank, explicit-join cost, and target descent remain unsolved.</text>
<text x="53" y="857" font-family="DejaVu Sans,Arial,sans-serif" font-size="14" fill="#53677d">Fixed-union ceiling: deterministic. M61 bars: uniform/rational-lift model. No formal toy saturation run or speedup claim.</text>
<defs><marker id="arrow" markerWidth="10" markerHeight="10" refX="7" refY="5" orient="auto"><path d="M0 0 L10 5 L0 10 z" fill="#708ba2"/></marker><marker id="arrow-warm" markerWidth="10" markerHeight="10" refX="7" refY="5" orient="auto"><path d="M0 0 L10 5 L0 10 z" fill="#bd7952"/></marker></defs>
</svg>"##,
        label43 = 240.0 + bar43 + 12.0,
        label47 = 240.0 + bar47 - 12.0,
    )
}
fn run(args: &[String]) -> Result<(), String> {
    if args.len() != 2 && args.len() != 5 {
        return Err("usage: visual PROTOCOL.md OUTPUT.svg | visual PROTOCOL.md OUTPUT.svg OUTPUT.png RECEIPT.json --receipt".into());
    }
    let protocol_hash = check_protocol(&args[0])?;
    let (k43, k47) = check_model()?;
    let svg = diagram(&protocol_hash, k43, k47);
    if args.len() == 2 {
        fs::write(&args[1], svg.as_bytes()).map_err(|e| e.to_string())?;
        println!("svg_sha256={}", digest(svg.as_bytes()));
        return Ok(());
    }
    if args[4] != "--receipt" { return Err("last argument must be --receipt".into()); }
    let on_disk_svg = read(&args[1])?;
    if on_disk_svg != svg.as_bytes() { return Err("SVG changed since model render".into()); }
    let png = read(&args[2])?;
    if png.len() < 24 || png.len() >= 64 * 1024 || &png[..8] != b"\x89PNG\r\n\x1a\n" {
        return Err("PNG missing, malformed, or at least 64 KiB".into());
    }
    let width = u32::from_be_bytes(png[16..20].try_into().unwrap());
    let height = u32::from_be_bytes(png[20..24].try_into().unwrap());
    if (width, height) != (2500, 1375) { return Err("PNG not 150 dpi at SVG dimensions".into()); }
    let receipt = json!({"schema":"m8-filter-saturation-visual/v1",
        "source":format!("{STUDY}/visual/src/main.rs"),
        "visual_source_sha256":digest(SOURCE_BYTES),"protocol_sha256":protocol_hash,
        "svg_sha256":digest(&on_disk_svg),"png_sha256":digest(&png),
        "png_bytes":png.len(),"png_dimensions":[width,height],
        "directed_subsets_per_row":70,"m61_k43_expected_union_upper":k43,
        "m61_k47_expected_union_upper":k47,"m61_model_only":true,
        "formal_toy_run_cited":false,"solver_claim":false});
    fs::write(&args[3], serde_json::to_vec_pretty(&receipt).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    println!("visual_receipt={}", args[3]);
    Ok(())
}
fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if let Err(e) = run(&args) { eprintln!("VISUAL_ERROR {e}"); std::process::exit(1); }
}
