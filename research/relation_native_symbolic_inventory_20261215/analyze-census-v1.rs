//! Read actual stored artifacts, replay all proofs, and retain every stratum.
use serde_json::{json, Value};
use std::{
    collections::{BTreeMap, BTreeSet},
    error::Error,
    fs,
    io::Write,
    path::Path,
};
type Result<T> = std::result::Result<T, Box<dyn Error>>;
const KEYS: [&str; 7] = [
    "requests",
    "distinct_requests",
    "repeated_requests",
    "requested_shift_terms",
    "distinct_shift_terms",
    "repeated_shift_terms",
    "completed_shift_terms",
];
fn require(v: bool, message: &str) -> Result<()> {
    if v {
        Ok(())
    } else {
        Err(message.into())
    }
}
fn number(v: &Value) -> Result<u64> {
    v.as_u64()
        .ok_or_else(|| "missing/noninteger counter".into())
}
fn add(v: &mut u64, n: u64) -> Result<()> {
    *v = v.checked_add(n).ok_or("sum overflow")?;
    Ok(())
}
fn inspect(
    c: &Value,
    basis: &[Vec<(Vec<u32>, u64)>],
    native: &Value,
    n: usize,
) -> Result<([u64; 7], u64)> {
    require(
        c["complete"] == true
            && c["native_stats_and_independent_first_divisor_crosschecks"] == true,
        "incomplete census",
    )?;
    let entries = c["entries"].as_array().ok_or("missing entries")?;
    let mut counts = [0u64; 7];
    let mut seen = BTreeSet::new();
    let mut max_degree = 0;
    for e in entries {
        require(e["scope"] == 0, "entry scope")?;
        let m: Vec<u32> = serde_json::from_value(e["monomial"].clone())?;
        require(
            m.len() == n && seen.insert(m.clone()),
            "monomial shape or duplicate",
        )?;
        let mut degree = 0;
        for x in &m {
            add(&mut degree, u64::from(*x))?;
        }
        max_degree = max_degree.max(degree);
        let first = basis.iter().position(|g| {
            !g.is_empty() && g[0].0.len() == n && g[0].0.iter().zip(&m).all(|(a, b)| a <= b)
        });
        let i = usize::try_from(number(&e["divisor"])?)?;
        require(first == Some(i), "first divisor")?;
        let terms = u64::try_from(basis[i].len() - 1)?;
        require(number(&e["shift_terms"])? == terms, "shift support")?;
        let times = number(&e["occurrences"])?;
        require(times > 0, "empty occurrence")?;
        add(&mut counts[0], times)?;
        add(&mut counts[1], 1)?;
        add(&mut counts[2], times - 1)?;
        add(
            &mut counts[3],
            terms.checked_mul(times).ok_or("product overflow")?,
        )?;
        add(&mut counts[4], terms)?;
        add(
            &mut counts[5],
            terms.checked_mul(times - 1).ok_or("product overflow")?,
        )?;
    }
    counts[6] = number(&native["certification_multiplications"])?;
    require(
        counts[0] == number(&native["certification_term_steps"])? && counts[3] == counts[6],
        "native counter totals",
    )?;
    for (i, k) in KEYS.iter().enumerate() {
        require(
            number(&c["counts"][*k])? == counts[i],
            "entry counter aggregate",
        )?;
    }
    Ok((counts, max_degree))
}
fn maps(basis: &[Vec<(Vec<u32>, u64)>]) -> Vec<BTreeMap<Vec<usize>, u64>> {
    basis
        .iter()
        .map(|g| {
            g.iter()
                .map(|(m, c)| (m.iter().map(|x| *x as usize).collect(), *c))
                .collect()
        })
        .collect()
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    require(
        args.len() == 3,
        "usage: analyzer ACTUAL_CENSUS FRESH_RESULT",
    )?;
    let root = Path::new(&args[1]);
    let output = Path::new(&args[2]);
    require(!output.exists(), "result exists")?;
    let matrix: Value = serde_json::from_slice(&fs::read(root.join("matrix.json"))?)?;
    let cases = matrix["cases"].as_array().ok_or("case array")?;
    require(
        cases.len() == 648
            && matrix["clock_observations"] == 0
            && matrix["cache_implemented"] == false,
        "matrix scope",
    )?;
    let mut expected = BTreeSet::new();
    for p in [2147483647u64, 9007199254740881] {
        for n in [3, 4, 6] {
            for kind in ["root-exhaustive", "root-pairgraph"] {
                for form in [
                    "compact-sparse",
                    "compact-dag",
                    "packed-sparse",
                    "packed-dag",
                    "flat-sparse",
                    "flat-dag",
                ] {
                    for kernel in ["frontier103", "products231", "batch487"] {
                        for verifier in ["tree", "heap", "lazy"] {
                            expected.insert(format!("p{p}-n{n}-{kind}-{form}-{kernel}-{verifier}"));
                        }
                    }
                }
            }
        }
    }
    let mut actual = BTreeSet::new();
    let mut groups = BTreeMap::<(u64, usize, String), (usize, [u64; 7], [u64; 7], u64)>::new();
    let mut counter_tamper_rejected = false;
    for row in cases {
        let p = number(&row["prime"])?;
        let n = usize::try_from(number(&row["n"])?)?;
        let text =
            |k: &str| -> Result<&str> { row[k].as_str().ok_or_else(|| "case identity".into()) };
        let kind = text("native_kind")?;
        let form = text("form")?;
        let name = format!(
            "p{p}-n{n}-{kind}-{form}-{}-{}",
            text("kernel")?,
            text("wire_verifier")?
        );
        require(
            expected.contains(&name)
                && actual.insert(name.clone())
                && row["seed"] == 7
                && row["shape"] == "LAST-star",
            "roster identity/duplicate",
        )?;
        require(
            row["same_inactive_and_collecting_API_results"] == true
                && row["additional_Tree_and_Root_readback"] == true,
            "paired readbacks",
        )?;
        let dir = root.join(name);
        let original = fs::read(dir.join("original.json"))?;
        let proof = fs::read(dir.join("proof.json"))?;
        let system: Value = serde_json::from_slice(&original)?;
        require(
            number(&system["prime"])? == p
                && system["variables"].as_array().ok_or("variable list")?.len() == n,
            "stored input identity",
        )?;
        let checked = if form.ends_with("-dag") {
            relation_replay_checker::packed::verify_dag_json(&original, &proof)?
        } else {
            relation_replay_checker::packed::verify_json(&original, &proof)?
        };
        let basis: Vec<Vec<(Vec<u32>, u64)>> =
            serde_json::from_slice(&fs::read(dir.join("basis.json"))?)?;
        let checked_maps: Vec<BTreeMap<Vec<usize>, u64>> = checked
            .basis
            .iter()
            .map(|g| g.iter().cloned().collect())
            .collect();
        require(maps(&basis) == checked_maps, "stored proof/native basis")?;
        let replay: Value = serde_json::from_slice(&fs::read(dir.join("replay-stats.json"))?)?;
        require(
            replay == serde_json::to_value(&checked.stats)?,
            "stored replay Stats",
        )?;
        let native: Value = serde_json::from_slice(&fs::read(dir.join("native-stats.json"))?)?;
        let census: Value = serde_json::from_slice(&fs::read(dir.join("census.json"))?)?;
        require(
            census["prime"] == p
                && census["n"] == n
                && census["scope_kind"] == kind
                && row["counts"] == census["counts"],
            "stored census identity",
        )?;
        let (counts, degree) = inspect(&census, &basis, &native, n)?;
        if !counter_tamper_rejected {
            let mut bad = census.clone();
            bad["counts"]["requests"] = json!(counts[0].checked_add(1).ok_or("tamper overflow")?);
            counter_tamper_rejected = inspect(&bad, &basis, &native, n).is_err();
            require(counter_tamper_rejected, "counter tamper accepted")?;
        }
        let g = groups
            .entry((p, n, kind.into()))
            .or_insert((0, counts, counts, degree));
        g.0 += 1;
        for i in 0..7 {
            g.1[i] = g.1[i].min(counts[i]);
            g.2[i] = g.2[i].max(counts[i]);
        }
        g.3 = g.3.max(degree);
    }
    require(
        actual == expected && groups.len() == 12,
        "complete coverage",
    )?;
    let mut rows = Vec::new();
    for ((p, n, kind), (configurations, minimum, maximum, degree)) in groups {
        require(configurations == 54, "group coverage")?;
        let low: serde_json::Map<String, Value> = KEYS
            .iter()
            .enumerate()
            .map(|(i, k)| (k.to_string(), json!(minimum[i])))
            .collect();
        let high: serde_json::Map<String, Value> = KEYS
            .iter()
            .enumerate()
            .map(|(i, k)| (k.to_string(), json!(maximum[i])))
            .collect();
        println!(
            "p{p} n{n} {kind}: requests {}..{}, distinct {}..{}, repeated-shifts {}..{} / {}..{}",
            minimum[0],
            maximum[0],
            minimum[1],
            maximum[1],
            minimum[5],
            maximum[5],
            minimum[3],
            maximum[3]
        );
        rows.push(json!({"prime":p,"n":n,"native_kind":kind,"configurations":configurations,"counts_min":low,"counts_max":high,"maximum_observed_native_monomial_degree":degree,"degree_is_not_solving_degree_or_regularity":true}));
    }
    let result = json!({"schema":"independent-stored-native-census-readback/v1","configurations_verified":648,"independent_stored_proof_replays":648,"entry_aggregate_and_first_divisor_checks":648,"fixed_systems":6,"groups":rows,"counter_tamper_rejected":counter_tamper_rejected,"all_form_kernel_checker_rows_retained":true,"clock_observations":0,"cache_implemented":false,"speedup":null,"solving_degree":null,"regularity":null,"original15x_achieved":false});
    let mut f = fs::File::create_new(output)?;
    f.write_all(&serde_json::to_vec_pretty(&result)?)?;
    f.sync_all()?;
    Ok(())
}
