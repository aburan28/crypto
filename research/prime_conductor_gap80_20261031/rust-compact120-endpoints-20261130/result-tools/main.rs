//! Audit complete scalar coverage and lay out the already observed timing data.
use serde_json::{json, Value};
use std::{
    collections::{BTreeMap, BTreeSet},
    error::Error,
    fs,
    path::Path,
};
type Result<T> = std::result::Result<T, Box<dyn Error>>;
const SCALARS: [u64; 9] = [
    0, 1, 2, 17, 65537, 2147483647, 2489023278, 2489023279, 2489023280,
];
const MODELS: [&str; 2] = ["source_affine", "compact_direct_affine"];
fn need(b: bool, s: &str) -> Result<()> {
    if b {
        Ok(())
    } else {
        Err(s.into())
    }
}
fn lines(p: impl AsRef<Path>) -> Result<Vec<Value>> {
    fs::read_to_string(p)?
        .lines()
        .map(|s| Ok(serde_json::from_str(s)?))
        .collect()
}
fn median(v: &mut [u128]) -> Result<u128> {
    need(v.len() == 192, "exact192 observed batches")?;
    v.sort_unstable();
    Ok((v[95] + v[96]) / 2)
}
fn audit(raw: &Path, out: &Path) -> Result<()> {
    let rows = lines(raw.join("scalar/rows.partial.jsonl"))?;
    need(rows.len() == 4032, "exact4032 rows")?;
    let reference_rows = lines(raw.join("scalar/references.jsonl"))?;
    need(reference_rows.len() == 288, "exact288 references")?;
    let mut refs = BTreeMap::new();
    for r in reference_rows {
        let i = r["point"].as_u64().ok_or("reference point")?;
        let k = r["scalar"].as_u64().ok_or("reference scalar")?;
        need(
            (1..=32).contains(&i) && SCALARS.contains(&k),
            "reference key bounds",
        )?;
        need(
            refs.insert((i, k), (r["source"].clone(), r["compact"].clone()))
                .is_none(),
            "duplicate reference key",
        )?;
    }
    let mut keys = BTreeSet::new();
    let mut bins: BTreeMap<(u64, usize), Vec<u128>> = BTreeMap::new();
    let mut counts = BTreeMap::new();
    for (index, r) in rows.iter().enumerate() {
        let cell = index / 2;
        let round = cell / (32 * 9);
        let point = cell % (32 * 9) / 9 + 1;
        let k = SCALARS[cell % 9];
        let model = (index % 2 + round + point) % 2;
        need(
            r["kind"] == "scalar"
                && r["round"] == round
                && r["point"] == point
                && r["scalar"] == k
                && r["model"] == MODELS[model],
            "complete ordered unique coverage",
        )?;
        need(
            r["repetitions"] == 8
                && r["warmup"] == (round == 0)
                && r["verified_against_canonical_lift"] == true,
            "batch and verification contract",
        )?;
        need(keys.insert((round, point, k, model)), "duplicate row UID")?;
        let reference = &refs[&(point as u64, k)];
        need(
            r["result"]
                == if model == 0 {
                    reference.0.clone()
                } else {
                    reference.1.clone()
                },
            "actual scalar coordinates disagree with independently replayed oracle",
        )?;
        need(
            r["counts_batch"]["miller_step_calls"] == 0,
            "no hidden Miller transport in timed calls",
        )?;
        let key = (point, k, model);
        if let Some(old) = counts.get(&key) {
            need(
                old == &r["counts_batch"],
                "deterministic operation counters disagree between rounds",
            )?;
        } else {
            counts.insert(key, r["counts_batch"].clone());
        }
        let ns: u128 = r["wall_ns_batch"].as_str().ok_or("time literal")?.parse()?;
        need(ns > 0, "positive clock")?;
        if round != 0 {
            bins.entry((k, model)).or_default().push(ns);
        }
    }
    let summary: Value = serde_json::from_slice(&fs::read(raw.join("scalar-summary.json"))?)?;
    need(
        summary["rows"] == 4032
            && summary["summary"].as_array().ok_or("summary array")?.len() == 18,
        "complete producer summary",
    )?;
    let mut table = Vec::new();
    let mut csv = String::from(
        "scalar,model,observed_batches,calls_per_batch,median_batch_ns,min_batch_ns,max_batch_ns\n",
    );
    for ((k, model), mut values) in bins {
        let m = median(&mut values)?;
        let lo = values[0];
        let hi = values[191];
        let producer = summary["summary"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["scalar"] == k && r["model"] == MODELS[model])
            .ok_or("missing producer bin")?;
        need(
            producer["median_batch_ns"] == m.to_string()
                && producer["min_batch_ns"] == lo.to_string()
                && producer["max_batch_ns"] == hi.to_string()
                && producer["batches"] == 192,
            "independent native median/range comparison",
        )?;
        csv.push_str(&format!("{k},{},192,8,{m},{lo},{hi}\n", MODELS[model]));
        table.push(json!({"scalar":k,"model":MODELS[model],"observed_batches":192,"calls_per_batch":8,"median_batch_ns":m.to_string(),"median_batch_ms":m as f64/1e6,"min_batch_ns":lo.to_string(),"max_batch_ns":hi.to_string()}));
    }
    for n in [
        "build",
        "unit",
        "qualification",
        "scalar",
        "independent",
        "reduction",
    ] {
        need(
            fs::read_to_string(raw.join(format!("{n}.exit")))?.trim() == "0",
            "successful producer stage",
        )?;
        if n != "build" && n != "unit" {
            need(
                fs::metadata(raw.join(format!("{n}.stderr")))?.len() == 0,
                "empty scientific stderr",
            )?;
        }
    }
    need(
        fs::read_to_string(raw.join("exit"))?.trim() == "0",
        "wrapper success",
    )?;
    let q: Value = serde_json::from_slice(&fs::read(raw.join("qualification/complete.json"))?)?;
    need(
        q["qualification_passed"] == true
            && q["native_large_pairs"] == 1089
            && q["inverse_pairs"] == 32
            && q["wrong_fiber_rejections"] == 32,
        "native qualification certificate",
    )?;
    fs::create_dir(out)?;
    fs::write(out.join("table.csv"), csv)?;
    fs::write(
        out.join("audit.json"),
        serde_json::to_vec_pretty(
            &json!({"schema":"conductor.direct120-scalar-audit/v1","qualification":q,"unique_verified_rows":4032,"full_reference_keys":288,"native_summary_agrees":true,"deterministic_counters_agree":true,"timed_Miller_steps":0,"warmup_rounds":1,"observed_rounds":6,"points":32,"scalars":SCALARS,"batches_per_scalar_model":192,"calls_per_batch":8,"table":table,"scope":"Warm operation diagnostic, shared local host, one q32subgroup with related points. Setup/decoder/reference verification excluded from timed batches. No exclusive isolation/A-A calibration/ECDLP/multiple-field/global-End claim."}),
        )?,
    )?;
    let max = table
        .iter()
        .map(|r| r["median_batch_ms"].as_f64().unwrap())
        .fold(0.0, f64::max)
        * 1.18;
    let mut svg=String::from("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"940\" height=\"640\" viewBox=\"0 0 940 640\"><rect width=\"940\" height=\"640\" fill=\"white\"/><g font-family=\"sans-serif\" fill=\"#172b3a\"><text x=\"25\" y=\"32\" font-size=\"20\">Actual120 candidate: paired local scalar diagnostic</text><text x=\"25\" y=\"58\" font-size=\"14\">Median eight-call batch (ms), 192 observed batches per scalar/model</text>");
    for (i, k) in SCALARS.iter().enumerate() {
        let y = 100 + i * 52;
        svg.push_str(&format!(
            "<text x=\"15\" y=\"{}\" font-size=\"13\">{k}</text>",
            y + 20
        ));
        for (j, model) in MODELS.iter().enumerate() {
            let value = table
                .iter()
                .find(|v| v["scalar"] == *k && v["model"] == *model)
                .unwrap()["median_batch_ms"]
                .as_f64()
                .unwrap();
            let width = value / max * 670.0;
            let yy = y + j * 20;
            let color = if j == 0 { "#286990" } else { "#bf7030" };
            svg.push_str(&format!("<rect x=\"125\" y=\"{yy}\" width=\"{width:.3}\" height=\"16\" fill=\"{color}\"/><text x=\"{:.3}\" y=\"{}\" font-size=\"12\">{value:.6}</text>",130.0+width,yy+13));
        }
    }
    svg.push_str("<text x=\"25\" y=\"592\" font-size=\"14\" fill=\"#286990\">Blue: source affine</text><text x=\"250\" y=\"592\" font-size=\"14\" fill=\"#bf7030\">Orange: direct compact affine</text><text x=\"25\" y=\"620\" font-size=\"13\">Shared host; setup, full decoder and reference verification excluded; q=2489023279 toy subgroup.</text></g></svg>");
    fs::write(out.join("scalar.svg"), svg)?;
    let mut tex = String::new();
    for k in SCALARS {
        let s = table
            .iter()
            .find(|v| v["scalar"] == k && v["model"] == MODELS[0])
            .unwrap()["median_batch_ms"]
            .as_f64()
            .unwrap();
        let c = table
            .iter()
            .find(|v| v["scalar"] == k && v["model"] == MODELS[1])
            .unwrap()["median_batch_ms"]
            .as_f64()
            .unwrap();
        tex.push_str(&format!("{k} & {s:.6} & {c:.6} \\\\\n"));
    }
    fs::write(out.join("timing-rows.tex"), tex)?;
    println!("PASS4032 unique paired rows,288 complete oracle keys,18 exact summary bins,deterministic counters,no timed Miller transport");
    Ok(())
}
fn journal_blocks(s: &str) -> (String, Vec<String>) {
    let mut header = String::new();
    let mut current = String::new();
    let mut blocks = Vec::new();
    for line in s.lines() {
        if line.starts_with("## ") {
            if current.is_empty() {
                header = header.trim_end().to_owned();
            } else {
                blocks.push(current.trim().to_owned());
                current.clear();
            }
        }
        if blocks.is_empty() && current.is_empty() && !line.starts_with("## ") {
            header.push_str(line);
            header.push('\n');
        } else {
            current.push_str(line);
            current.push('\n');
        }
    }
    if !current.trim().is_empty() {
        blocks.push(current.trim().to_owned());
    }
    (header, blocks)
}
fn block_counts(blocks: &[String]) -> BTreeMap<String, usize> {
    let mut counts = BTreeMap::new();
    for b in blocks {
        *counts.entry(b.clone()).or_default() += 1;
    }
    counts
}
fn journal_union(ours: &str, theirs: &str) -> Result<String> {
    let (_, left) = journal_blocks(ours);
    let (header, mut right) = journal_blocks(theirs);
    let left_counts = block_counts(&left);
    let mut present = block_counts(&right);
    for block in &left {
        let count = present.get(block).copied().unwrap_or(0);
        if count < left_counts[block] {
            let time = |b: &str| -> Option<(u8, u8)> {
                let first = b.strip_prefix("## ")?.split_whitespace().next()?;
                let (h, m) = first.split_once(':')?;
                let (h, m): (u8, u8) = (h.parse().ok()?, m.parse().ok()?);
                if h < 24 && m < 60 {
                    Some((h, m))
                } else {
                    None
                }
            };
            let at = time(block)
                .and_then(|t| right.iter().position(|b| time(b).is_some_and(|r| r > t)))
                .unwrap_or(right.len());
            right.insert(at, block.clone());
            present.insert(block.clone(), count + 1);
        }
    }
    let result = format!("{}\n\n{}\n", header.trim_end(), right.join("\n\n"));
    let (_, check) = journal_blocks(&result);
    let got = block_counts(&check);
    for (b, n) in left_counts
        .into_iter()
        .chain(block_counts(&journal_blocks(theirs).1))
    {
        need(
            got.get(&b).copied().unwrap_or(0) >= n,
            "complete journal block multiplicity",
        )?;
    }
    Ok(result)
}
fn merge_handoff(mode: &str, ours: &Path, theirs: &Path, output: &Path) -> Result<()> {
    let left = fs::read_to_string(ours)?;
    let right = fs::read_to_string(theirs)?;
    let result = if mode == "merge-journal" {
        journal_union(&left, &right)?
    } else {
        let own = |l: &str| {
            l.starts_with("- [ ] Continue prime End-conductor crossing")
                && l.contains("research/conductor120-cocycle-recovery-20261208")
        };
        let task = left.lines().find(|l| own(l)).ok_or("own active task")?;
        let mut result = String::new();
        let mut inserted = false;
        for line in right.lines() {
            if own(line) {
                continue;
            }
            result.push_str(line);
            result.push('\n');
            if line == "## Active items" {
                result.push('\n');
                result.push_str(task);
                result.push('\n');
                inserted = true;
            }
        }
        need(inserted, "active heading")?;
        result
    };
    fs::write(output, result)?;
    println!("PASS {mode}: complete main history and own current handoff retained");
    Ok(())
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    if a.len() == 5 && (a[1] == "merge-journal" || a[1] == "merge-active") {
        if let Err(e) = merge_handoff(&a[1], Path::new(&a[2]), Path::new(&a[3]), Path::new(&a[4])) {
            eprintln!("ERROR:{e}");
            std::process::exit(2);
        }
        return;
    }
    if a.len() != 3 {
        eprintln!("usage: result-tools raw-dir new-output-dir");
        std::process::exit(2);
    }
    if let Err(e) = audit(Path::new(&a[1]), Path::new(&a[2])) {
        eprintln!("ERROR:{e}");
        std::process::exit(2);
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn even_median_and_exact_coverage() {
        let mut v: Vec<u128> = (0..192).rev().collect();
        assert_eq!(median(&mut v).unwrap(), 95);
        assert!(median(&mut [0, 1]).is_err());
    }
    #[test]
    fn journal_preserves_full_blocks_and_duplicate_multiplicity() {
        let left="# Day\n\n## 01:00 UTC — same heading\n\nA\n\n## 01:00 UTC — same heading\n\nA\n\n## 01:00 UTC — same heading\n\nB\n";
        let right = "# Day\n\n## 01:00 UTC — same heading\n\nA\n\n## 02:00 UTC — other\n\nC\n";
        let merged = journal_union(left, right).unwrap();
        let (_, blocks) = journal_blocks(&merged);
        let counts = block_counts(&blocks);
        assert_eq!(counts["## 01:00 UTC — same heading\n\nA"], 2);
        assert_eq!(counts["## 01:00 UTC — same heading\n\nB"], 1);
        assert_eq!(counts["## 02:00 UTC — other\n\nC"], 1);
    }
}
