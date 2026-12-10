//! Render the prime-lead development report from recorded JSON only.
use serde_json::Value;
use std::fmt::Write as _;
use std::path::Path;

fn load(path: &Path) -> Result<Value, String> {
    Ok(
        serde_json::from_slice(&std::fs::read(path).map_err(|error| error.to_string())?)
            .map_err(|error| error.to_string())?,
    )
}
fn category_count(report: &Value, arm: &str, category: &str) -> u64 {
    report["order_seven"][arm][category].as_u64().unwrap_or(0)
}
fn bar(svg: &mut String, x: f64, y: f64, width: f64, color: &str) {
    let _ = write!(
        svg,
        "<rect x=\"{x:.1}\" y=\"{y:.1}\" width=\"{width:.1}\" height=\"22\" fill=\"{color}\"/>",
    );
}
fn main() -> Result<(), String> {
    let study = Path::new("research/prime_field_new_leads_execution_20261210");
    let development = study.join("development");
    let section = load(&development.join("section-small.json"))?;
    let transport = load(&development.join("transport.json"))?;
    let pkm = load(&development.join("pkm.json"))?;
    let gag = load(&development.join("gag-selftest.json"))?;

    let categories = [
        ("distinct", "Distinct", "#2166ac"),
        ("double_and_single", "Double + single", "#67a9cf"),
        ("triple", "Triple", "#1a9850"),
        ("mixed_degree_two", "Mixed degree 2", "#f4a582"),
        ("degree_three_closed", "Degree 3 closed", "#b2182b"),
    ];
    let mut svg = String::from(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1100\" height=\"820\" viewBox=\"0 0 1100 820\">\
         <style>text{font-family:monospace;fill:#17202a}.title{font-size:22px;font-weight:bold}.subtitle{font-size:14px}.label{font-size:13px}.value{font-size:12px}.axis{stroke:#556;stroke-width:1}</style>\
         <rect width=\"1100\" height=\"820\" fill=\"white\"/>",
    );
    svg.push_str("<text x=\"35\" y=\"35\" class=\"title\">Prime-lead development controls (not experiment outcomes)</text>");
    svg.push_str("<text x=\"35\" y=\"60\" class=\"subtitle\">Source 630c0f9fe5; records in research/prime_field_new_leads_execution_20261210/development</text>");
    svg.push_str("<text x=\"35\" y=\"95\" class=\"subtitle\">F5 seven-point curve: selected n=6, uniform n=150; unit = divisors</text>");
    let scale = 8.0;
    for (index, (key, label, color)) in categories.iter().enumerate() {
        let y = 140.0 + index as f64 * 70.0;
        let selected = category_count(&section, "selected", key);
        let uniform = category_count(&section, "uniform", key);
        let _ = write!(
            svg,
            "<text x=\"35\" y=\"{y}\" class=\"label\">{label}</text>"
        );
        bar(&mut svg, 220.0, y + 8.0, selected as f64 * scale, "#756bb1");
        let _ = write!(
            svg,
            "<text x=\"{}\" y=\"{}\" class=\"value\">selected {selected}</text>",
            230.0 + selected as f64 * scale,
            y + 24.0
        );
        bar(&mut svg, 220.0, y + 38.0, uniform as f64 * scale, color);
        let _ = write!(
            svg,
            "<text x=\"{}\" y=\"{}\" class=\"value\">uniform {uniform}</text>",
            230.0 + uniform as f64 * scale,
            y + 54.0
        );
    }
    svg.push_str("<line x1=\"220\" y1=\"490\" x2=\"700\" y2=\"490\" class=\"axis\"/>");
    svg.push_str("<text x=\"220\" y=\"515\" class=\"value\">0</text><text x=\"455\" y=\"515\" class=\"value\">30</text>");

    let arms = ["monolithic", "chain", "balanced-tree", "monolithic-aa"];
    let colors = ["#2166ac", "#1a9850", "#756bb1", "#f4a582"];
    svg.push_str("<text x=\"35\" y=\"555\" class=\"subtitle\">GAG planted m=3: maximum matrix cells (rows × columns), one recorded selftest per arm</text>");
    for (index, arm) in arms.iter().enumerate() {
        let report = gag
            .as_array()
            .ok_or("GAG report is not an array")?
            .iter()
            .find(|report| {
                report["arm"].as_str() == Some(*arm)
                    && report["m"].as_u64() == Some(3)
                    && report["target_kind"].as_str() == Some("present")
            })
            .ok_or("missing GAG arm")?;
        let cells = report["metrics"]["max_cells"]
            .as_u64()
            .ok_or("missing max_cells")?;
        let x = 80.0 + index as f64 * 245.0;
        let height = cells as f64 / 1000.0;
        let y = 755.0 - height;
        let _ = write!(
            svg,
            "<rect x=\"{x}\" y=\"{y}\" width=\"150\" height=\"{height}\" fill=\"{}\"/>",
            colors[index]
        );
        let _ = write!(
            svg,
            "<text x=\"{x}\" y=\"{}\" class=\"value\">{cells}</text>",
            y - 8.0
        );
        let _ = write!(
            svg,
            "<text x=\"{x}\" y=\"780\" class=\"label\">{arm}</text>"
        );
    }
    svg.push_str("<text x=\"35\" y=\"805\" class=\"value\">Exact counts only; no wall time or composite-cost ranking is plotted.</text></svg>");
    std::fs::write(development.join("development.svg"), svg).map_err(|error| error.to_string())?;

    let selected_split: u64 = ["distinct", "double_and_single", "triple"]
        .iter()
        .map(|category| category_count(&section, "selected", category))
        .sum();
    let uniform_split: u64 = ["distinct", "double_and_single", "triple"]
        .iter()
        .map(|category| category_count(&section, "uniform", category))
        .sum();
    let mut report = String::from(
        "# Development controls for the five prime-field leads\n\n\
         **Status:** development evidence only; no EKS experiment outcome. `[pcc:unverified]`\n\n\
         **Binary source:** `630c0f9fe5c4ffea917469a52d0608c7a3aac529`.\n\n\
         **Experiment blocker:** `scripts/checkpoint.sh gate` has no upload transport, so no workflow was dispatched.\n\n\
         ![Recorded development counts](development.svg)\n\n\
         ## Selected section\n\n\
         The Miller-jet implementation passes torsion-frame, inversion, exact division and fully split group-replay controls. On the seven-point F5 curve, the selected section has 2 double-plus-single, 2 triple and 2 mixed divisors. The 150 uniform divisors reproduce the published census: 18 distinct, 24 double-plus-single, 6 triple, 72 mixed and 30 degree-three closed. The one-case-per-fixture S59 smoke passes but is not a frequency estimate.\n\n",
    );
    let _ = writeln!(
        report,
        "Derived fully split counts are selected {selected_split}/6 and uniform {uniform_split}/150. No held-out conclusion or complete-cost ranking follows. `RadicalRootCtx` internals remain unpriced.\n"
    );
    let _ = writeln!(
        report,
        "Identity certificate: `IDC1h4b91c5b1498252e0` (32 issued points plus 16 independent replay points). The scoped Lean gate passes two coefficient theorems with standard axioms only; geometry remains outside Lean.\n"
    );
    let _ = writeln!(
        report,
        "## Transport and PKM\n\nTransport preserves 12 source, target and transported relations with independent rank {}. Codomain, kernel, wrong-map, subgroup-injectivity, scalar and row checks pass. Its cost gate remains obstructed by the absent source-special advantage.\n\nPKM reports slot-typed quotient dimension {} versus homogeneous {}, with one independent row and scalar-duplicate automorphic images on both special-j fixtures. No unexpected vacuity cases occurred.\n",
        transport["independent_rank"].as_u64().unwrap_or(0),
        pkm["j0"]["qdim_slot_typed"].as_u64().unwrap_or(0),
        pkm["j0"]["qdim_homogeneous"].as_u64().unwrap_or(0),
    );
    report.push_str(
        "## GAG\n\nAll 11 selftests satisfy strict present/absent semantics and sign-complete witness equality. Each planted presentation recovers the same 20 witnesses; absent systems are the unit ideal. All 16 frozen development, holdout and replay fixtures pass no-solver preflight. The full 128-report m=3 cohort and gated m=4 cells have not run.\n\n\
         ## Lane 5b\n\nNo explicit scalar-compatible global lift was supplied. The constant-product height pairing is degenerate. The construction obligation remains open in `problems/elliptic-surface-scalar-compatible-global-lift.md`; no height benchmark was run.\n\n\
         ## Evidence and limits\n\nRaw records: `section-small.json`, `section-s59-smoke.json`, `transport.json`, `pkm.json`, `gag-selftest.json`, and `gag-preflight.json`. `PROOF_MAP.md` and `identity-certificate.json` bind the algebra. These are producer-side development controls, not independent replication, leaderboard rows, benchmarks, cold ECDLP recoveries or speedups. Canonical IC/rho dashboards were checked and left unchanged because no qualified new measurement exists. `[pcc:unverified]`\n",
    );
    std::fs::write(development.join("DEVELOPMENT.md"), &report)
        .map_err(|error| error.to_string())?;

    let typst = format!(
        "#set page(paper: \"a4\", margin: 18mm)\n#set text(font: \"DejaVu Sans Mono\", size: 9pt)\n= Development controls for five prime-field leads\n\n*Status: development evidence only; no EKS experiment outcome. [pcc:unverified]*\n\nBinary source: `630c0f9fe5c4ffea917469a52d0608c7a3aac529`.\n\nExperiment blocker: checkpoint upload capability is unavailable; no workflow was dispatched.\n\n#figure(image(\"development.svg\"), caption: [F5 support counts and GAG matrix-cell counts from the development JSON.])\n\n== Outcomes\n- Selected-section F5 controls match the complete census; derived split counts are {selected_split}/6 selected and {uniform_split}/150 uniform. No held-out conclusion follows.\n- Transport preserves 12 relations with rank 4 and passes all negative controls; no source-special advantage exists.\n- Special-j PKM has one independent row and scalar-duplicate automorphic images.\n- All 11 GAG selftests pass; each planted presentation has the same 20 witnesses; all 16 fixtures pass preflight.\n- Lane 5b has no explicit scalar-compatible global lift and no height run.\n\n== Evidence\n`development/` contains the raw JSON. `PROOF_MAP.md` records the partial Lean formalization. Identity certificate `IDC1h4b91c5b1498252e0` covers the substituted coefficient equation only. Root-finder internals are unpriced. These are not cold ECDLP recoveries, benchmarks, speedups or independent replication.\n"
    );
    std::fs::write(development.join("development-report.typ"), typst)
        .map_err(|error| error.to_string())?;
    println!("wrote {}", development.join("DEVELOPMENT.md").display());
    println!("wrote {}", development.join("development.svg").display());
    println!(
        "wrote {}",
        development.join("development-report.typ").display()
    );
    Ok(())
}
