//! Export the Gröbner-basis workloads this repository's engines are timed
//! on, in the input languages of msolve, Singular and Magma, so the same
//! systems can be run through those systems and their bases checked
//! against ours.
//!
//! ```text
//! cargo run --release --example gb_cas_export -- fp <outdir> [repeats]
//! cargo run --release --example gb_cas_export -- bool <node_dump.jsonl> <outdir>
//! cargo run --release --example gb_cas_export -- coordinate <outdir> <source-commit>
//! cargo run --release --example gb_cas_export -- coordinate-sweep <outdir> <source-commit> <p> <a> <s1,s2,...>
//! ```
//!
//! `fp`: the random dense systems of `examples/f4_fp_bench.rs` (same
//! generator, same seeds; the basis fingerprints printed here equal the
//! bench's).  For each case it times `f4_fp::f4` (grevlex, the bench's
//! degree bound; median of `repeats`) and writes
//!
//! - `<case>.ms`: msolve input;
//! - `<case>.sing`: a Singular script that times `std` (reduced, `dp`)
//!   and checks that our basis is a reduced Gröbner basis of the same
//!   ideal (`ours ⊆ std(I)`, `I ⊆ ours` by normal forms, equal size and
//!   leading terms);
//! - `<case>.magma`: a Magma script that times `GroebnerBasis` (F4, the
//!   default) and compares with our basis;
//! - `<case>.m4gb`: M4GB's default text input (`$fieldsize p`, `$vars n X`,
//!   one polynomial per line, variables `X0 … X{n-1}`);
//!
//! and prints one JSON line with our timing and basis shape.
//!
//! `bool`: the root systems of a decomposition search, read from a node
//! dump (`KIC_F4_NODE_DUMP=<file>`, one line per reduced node; a root is
//! a line on which every variable occurs).  Each is written with the
//! field equations `x² + x` (msolve, Singular) or in Magma's Boolean
//! polynomial ring, and as a `<root>.m4gb` input (no field equations: M4GB adds
//! them); the decision to compare is whether the ideal is the
//! unit ideal (no decomposition of the target).
//!
//! The exporter only writes inputs and our own measured timings; the
//! external tools are run by `research/gb_cas_comparison_20261011/run.sh`.
//!
//! `coordinate` is intentionally solver-free. It exports the nine matched
//! systems from `ic_coordinate_degree` as canonical JSON plus msolve,
//! Singular, Magma and M4GB inputs. Its manifest records source and input
//! hashes and states that neither native F4 nor an external solver ran. This
//! prepares independent replay without bypassing the frozen study's
//! checkpoint gate or creating a solving-degree observation.
//!
//! `coordinate-sweep` exports the same nine systems on `v^2 = u^3 + a*u^2 + u`
//! over `F_p` with the factor base `{[s]G : s in <s1,s2,...>}` (which must
//! contain `9` and `27`), for size sweeps.  It writes the same five files per
//! system plus a manifest of its own schema; `coordinate` is unchanged.

use crypto_lib::cryptanalysis::f4_fp::{f4, F4Options, Ordering, Poly};
use crypto_lib::cryptanalysis::ic_coordinate_degree::{
    degree_cas_systems, degree_inventory, sweep_cas_systems, DegreeCasSystem, ExpectedOutcome,
    SweepSpec, DEGREE_STUDY_INSTRUMENT_COMMIT,
    DEGREE_STUDY_PROTOCOL_SHA256, FIXTURE_FIELD_SHA256, FIXTURE_ID,
};
use crypto_lib::cryptanalysis::pq_groebner_f2::mask_low64;
use crypto_lib::cryptanalysis::pq_groebner_f2::F2BoolPoly;
use serde::Serialize;
use serde_json::json;
use sha2::{Digest, Sha256};
use std::collections::hash_map::DefaultHasher;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::hash::{Hash, Hasher};
use std::io::Write as IoWrite;
use std::path::Path;

// ── the f4_fp_bench systems (copied verbatim: same generator, same seeds) ──

fn monomials(n: usize, d: u32) -> Vec<Vec<u32>> {
    fn rec(n: usize, d: u32, cur: &mut Vec<u32>, out: &mut Vec<Vec<u32>>) {
        if cur.len() == n {
            out.push(cur.clone());
            return;
        }
        let used: u32 = cur.iter().sum();
        for k in 0..=d - used {
            cur.push(k);
            rec(n, d, cur, out);
            cur.pop();
        }
    }
    let mut out = Vec::new();
    rec(n, d, &mut Vec::new(), &mut out);
    out
}

fn system(n: usize, m: usize, d: u32, p: u64, seed: u64) -> Vec<Poly> {
    let mut s = seed | 1;
    let mut rnd = move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        s
    };
    let monos = monomials(n, d);
    (0..m)
        .map(|_| monos.iter().map(|e| (e.clone(), rnd() % p)).collect())
        .collect()
}

fn fingerprint<T: Hash>(x: &T) -> String {
    let mut h = DefaultHasher::new();
    x.hash(&mut h);
    format!("{:016x}", h.finish())
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.total_cmp(b));
    v[v.len() / 2]
}

/// (name, n, m, deg, p, max_degree): `f4_fp_bench`'s cases, standard then
/// large.
const FP_CASES: &[(&str, usize, usize, u32, u64, u32)] = &[
    ("quad_n4_p31", 4, 4, 2, 31, 12),
    ("quad_n5_p31", 5, 5, 2, 31, 12),
    ("quad_n6_p65521", 6, 6, 2, 65521, 12),
    ("quad_n7_p65521", 7, 7, 2, 65521, 12),
    ("cubic_n3_p29", 3, 3, 3, 29, 12),
    ("cubic_n4_p31", 4, 4, 3, 31, 14),
    ("quart_n3_p31", 3, 3, 4, 31, 16),
    ("overdet_n6_m9_p101", 6, 9, 2, 101, 10),
    ("quad_n8_p65521", 8, 8, 2, 65521, 12),
    ("quad_n9_p65521", 9, 9, 2, 65521, 14),
    ("cubic_n5_p31", 5, 5, 3, 31, 16),
    ("overdet_n10_m15_p65521", 10, 15, 2, 65521, 10),
    ("overdet_n12_m24_p65521", 12, 24, 2, 65521, 10),
];

/// Larger cases, run after [`FP_CASES`] when `GB_CAS_LARGE=1`: where the
/// engines' scaling separates.
const FP_LARGE_CASES: &[(&str, usize, usize, u32, u64, u32)] = &[
    ("quad_n10_p65521", 10, 10, 2, 65521, 16),
    ("quad_n11_p65521", 11, 11, 2, 65521, 16),
    ("cubic_n6_p65521", 6, 6, 3, 65521, 18),
    ("quart_n4_p65521", 4, 4, 4, 65521, 18),
    ("overdet_n14_m28_p65521", 14, 28, 2, 65521, 10),
];

// ── writers ────────────────────────────────────────────────────────────

/// A term `c·x1^e1·…` in the shared syntax of msolve, Singular and Magma
/// (`*` and `^`); variables are `x1 … xn`.
fn term(c: u64, e: &[u32], out: &mut String) {
    let mut first = true;
    if c != 1 || e.iter().all(|&k| k == 0) {
        write!(out, "{c}").unwrap();
        first = false;
    }
    for (i, &k) in e.iter().enumerate() {
        if k == 0 {
            continue;
        }
        if !first {
            out.push('*');
        }
        first = false;
        write!(out, "x{}", i + 1).unwrap();
        if k > 1 {
            write!(out, "^{k}").unwrap();
        }
    }
}

fn poly_fp(p: &Poly) -> String {
    let mut s = String::new();
    let mut any = false;
    for (e, c) in p {
        if *c == 0 {
            continue;
        }
        if any {
            s.push('+');
        }
        term(*c, e, &mut s);
        any = true;
    }
    if !any {
        s.push('0');
    }
    s
}

fn term_named(c: u64, e: &[u32], names: &[String], out: &mut String) {
    assert_eq!(e.len(), names.len());
    let mut first = true;
    if c != 1 || e.iter().all(|&k| k == 0) {
        write!(out, "{c}").unwrap();
        first = false;
    }
    for (name, &exponent) in names.iter().zip(e) {
        if exponent == 0 {
            continue;
        }
        if !first {
            out.push('*');
        }
        first = false;
        out.push_str(name);
        if exponent > 1 {
            write!(out, "^{exponent}").unwrap();
        }
    }
}

fn poly_fp_named(polynomial: &Poly, names: &[String]) -> String {
    let mut output = String::new();
    for (index, (exponents, coefficient)) in polynomial.iter().enumerate() {
        if index != 0 {
            output.push('+');
        }
        term_named(*coefficient, exponents, names, &mut output);
    }
    if polynomial.is_empty() {
        output.push('0');
    }
    output
}

fn poly_m4gb(polynomial: &Poly, variables: usize) -> String {
    let names: Vec<String> = (0..variables).map(|index| format!("X{index}")).collect();
    poly_fp_named(polynomial, &names)
}

fn poly_bool(p: &F2BoolPoly, n: usize) -> String {
    let mut s = String::new();
    for (k, t) in p.terms.iter().enumerate() {
        if k > 0 {
            s.push('+');
        }
        let e: Vec<u32> = (0..n).map(|i| ((t.mask >> i) & 1) as u32).collect();
        term(1, &e, &mut s);
    }
    if p.terms.is_empty() {
        s.push('0');
    }
    s
}

fn vars(n: usize) -> String {
    (1..=n)
        .map(|i| format!("x{i}"))
        .collect::<Vec<_>>()
        .join(",")
}

/// M4GB's default input: `$fieldsize p`, `$vars n X`, then one polynomial
/// a line.  The shared syntax writes `x1 … xn`; M4GB names them `X0 … X{n-1}`.
fn write_m4gb(path: &Path, n: usize, p: u64, polys: &[String]) {
    let mut s = format!("$fieldsize {p}\n$vars {n} X\n");
    for poly in polys {
        s.push_str(&rename_vars_m4gb(poly));
        s.push('\n');
    }
    std::fs::write(path, s).expect("write M4GB input");
}

/// `x7` -> `X6` in a polynomial string of the shared syntax.
fn rename_vars_m4gb(poly: &str) -> String {
    let mut out = String::with_capacity(poly.len());
    let mut chars = poly.chars().peekable();
    while let Some(c) = chars.next() {
        if c == 'x' {
            let mut digits = String::new();
            while let Some(d) = chars.peek().filter(|d| d.is_ascii_digit()) {
                digits.push(*d);
                chars.next();
            }
            let i: usize = digits.parse().expect("variable index");
            write!(out, "X{}", i - 1).unwrap();
        } else {
            out.push(c);
        }
    }
    out
}

fn write_msolve(path: &Path, n: usize, p: u64, polys: &[String]) {
    let mut s = format!("{}\n{p}\n", vars(n));
    s.push_str(&polys.join(",\n"));
    s.push('\n');
    std::fs::write(path, s).expect("write msolve input");
}

/// Singular: time `std` of the input (reduced, `dp`), then check `ours`
/// against it.  Prints `std_ms`, the basis size and `same_ideal` /
/// `same_reduced_basis` (1 or 0).
fn write_singular(path: &Path, n: usize, p: u64, input: &[String], ours: &[String]) {
    let s = format!(
        "ring r = {p},({vars}),dp;\noption(redSB);\nsystem(\"--ticks-per-sec\",1000);\n\
         ideal I = {input};\n\
         int t0 = rtimer;\nideal G = std(I);\nint t = rtimer - t0;\n\
         ideal O = {ours};\n\
         int sub1 = (size(reduce(O, G)) == 0);\n\
         int sub2 = (size(reduce(I, std(O))) == 0);\n\
         int same = 0;\nif (size(G) == size(O)) {{ same = (size(reduce(O, G)) == 0) && (size(reduce(G, std(O))) == 0) && (size(simplify(lead(G),1)) == size(simplify(lead(O),1))); }}\n\
         print(\"std_ms \" + string(t));\nprint(\"std_size \" + string(size(G)));\n\
         print(\"ours_size \" + string(size(O)));\n\
         print(\"same_ideal \" + string(sub1 && sub2));\nprint(\"same_size \" + string(same));\nquit;\n",
        vars = vars(n),
        input = input.join(",\n  "),
        ours = ours.join(",\n  "),
    );
    std::fs::write(path, s).expect("write Singular script");
}

/// Magma: time `GroebnerBasis` (F4 is Magma's default for these
/// coefficient rings) and compare with our basis.  Not run here: Magma
/// is not installed in this container.
fn write_magma(path: &Path, n: usize, p: u64, input: &[String], ours: &[String]) {
    let names = (1..=n)
        .map(|i| format!("x{i}"))
        .collect::<Vec<_>>()
        .join(",");
    let s = format!(
        "// {name}: run as `magma -b {name}`; prints wall and CPU seconds of GroebnerBasis.\n\
         K := GF({p});\nP<{names}> := PolynomialRing(K, {n}, \"grevlex\");\n\
         I := ideal<P | {input}>;\n\
         t := Cputime(); w := Realtime();\nG := GroebnerBasis(I);\n\
         printf \"magma_gb_cpu_s %o\\nmagma_gb_wall_s %o\\n\", Cputime(t), Realtime(w);\n\
         O := [P | {ours}];\n\
         printf \"magma_basis_size %o\\nours_size %o\\n\", #G, #O;\n\
         printf \"same_ideal %o\\n\", ideal<P | O> eq I;\n\
         printf \"same_reduced_basis %o\\n\", Set(G) eq Set(O);\n\
         quit;\n",
        name = path.file_name().unwrap().to_string_lossy(),
        input = input.join(",\n  "),
        ours = ours.join(",\n  "),
    );
    std::fs::write(path, s).expect("write Magma script");
}

#[derive(Serialize)]
struct CanonicalCoordinateInput<'a> {
    schema: &'static str,
    modulus: u64,
    monomial_order: &'static str,
    variables: &'a [String],
    equations: &'a [Poly],
}

#[derive(Serialize)]
struct FileDigest {
    format: &'static str,
    path: String,
    sha256: String,
}

#[derive(Serialize)]
struct CoordinateSystemManifest {
    name: &'static str,
    coordinate_model: &'static str,
    control_role: &'static str,
    expected_outcome: &'static str,
    variables: usize,
    equations: usize,
    input_monomials: usize,
    max_input_degree: u32,
    known_solution_valid: bool,
    input_sha256: String,
    duplicate_of: Option<String>,
    files: Vec<FileDigest>,
}

#[derive(Serialize)]
struct CoordinateExportControls {
    system_count: usize,
    all_planted_solutions_validate: bool,
    raw_norm_radical_matches_squarefree: bool,
    aa_inputs_identical: bool,
    subgroup_map_passed: bool,
    raw_norm_identity_passed: bool,
    native_solver_invoked: bool,
    external_solver_invoked: bool,
}

#[derive(Serialize)]
struct CoordinateExportManifest {
    schema: &'static str,
    evidence_status: &'static str,
    fixture_id: &'static str,
    fixture_field_sha256: &'static str,
    protocol_sha256: &'static str,
    frozen_instrument_commit: &'static str,
    exporter_source_commit: String,
    exporter_source_sha256: String,
    coordinate_system_source_sha256: String,
    monomial_order: &'static str,
    systems: Vec<CoordinateSystemManifest>,
    controls: CoordinateExportControls,
    external_replay_required: bool,
    scope_boundary: &'static str,
    limitations: Vec<&'static str>,
}

fn sha256_hex(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn write_new(path: &Path, bytes: &[u8]) {
    let mut file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .unwrap_or_else(|error| panic!("refuse to replace {}: {error}", path.display()));
    file.write_all(bytes)
        .unwrap_or_else(|error| panic!("write {}: {error}", path.display()));
}

fn write_artifact(
    outdir: &Path,
    filename: String,
    format: &'static str,
    bytes: &[u8],
) -> FileDigest {
    write_new(&outdir.join(&filename), bytes);
    FileDigest {
        format,
        path: filename,
        sha256: sha256_hex(bytes),
    }
}

fn coordinate_msolve_source(names: &[String], p: u64, input: &[String]) -> String {
    let mut source = format!("{}\n{p}\n", names.join(","));
    source.push_str(&input.join(",\n"));
    source.push('\n');
    source
}

fn coordinate_singular_source(
    name: &str,
    names: &[String],
    p: u64,
    input: &[String],
    expected_outcome: &str,
) -> String {
    format!(
        "// {name}: input-only independent replay; expected {expected_outcome}.\n\
         ring r = {p},({vars}),dp;\noption(redSB);\n\
         ideal I = {input};\n\
         ideal G = std(I);\n\
         int unit = (size(G) == 1) && (G[1] == 1);\n\
         print(\"basis_size \" + string(size(G)));\n\
         print(\"unit_ideal \" + string(unit));\n\
         print(\"basis_begin\");\nprint(G);\nprint(\"basis_end\");\nquit;\n",
        vars = names.join(","),
        input = input.join(",\n  "),
    )
}

fn coordinate_magma_source(
    name: &str,
    names: &[String],
    p: u64,
    input: &[String],
    expected_outcome: &str,
) -> String {
    format!(
        "// {name}: input-only independent replay; expected {expected_outcome}.\n\
         K := GF({p});\nP<{names}> := PolynomialRing(K, {n}, \"grevlex\");\n\
         I := ideal<P | {input}>;\n\
         G := GroebnerBasis(I);\n\
         unit := (#G eq 1) and (G[1] eq P!1);\n\
         printf \"basis_size %o\\nunit_ideal %o\\nbasis_begin\\n\", #G, unit;\n\
         for g in G do printf \"%o\\n\", g; end for;\n\
         printf \"basis_end\\n\";\nquit;\n",
        names = names.join(","),
        n = names.len(),
        input = input.join(",\n  "),
    )
}

fn coordinate_m4gb_source(p: u64, variables: usize, equations: &[Poly]) -> String {
    let mut source = format!("$fieldsize {p}\n$vars {variables} X\n");
    for polynomial in equations {
        source.push_str(&poly_m4gb(polynomial, variables));
        source.push('\n');
    }
    source
}

fn expected_outcome_name(outcome: ExpectedOutcome) -> &'static str {
    match outcome {
        ExpectedOutcome::PlantedSolution => "planted_solution",
        ExpectedOutcome::Inconsistent => "inconsistent",
    }
}

fn run_coordinate(outdir: &Path, source_commit: &str) {
    assert!(
        source_commit.len() == 40 && source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()),
        "source commit must be a full 40-character hexadecimal Git commit"
    );
    std::fs::create_dir_all(outdir).expect("create coordinate CAS output directory");

    let inventory = degree_inventory();
    let systems = degree_cas_systems();
    assert_eq!(systems.len(), inventory.systems.len());
    let mut first_by_input = BTreeMap::<String, String>::new();
    let mut records = Vec::with_capacity(systems.len());

    for (system, inventory_row) in systems.iter().zip(&inventory.systems) {
        assert_eq!(system.name, inventory_row.name);
        assert_eq!(system.variable_names.len(), inventory_row.variables);
        assert_eq!(system.equations.len(), inventory_row.equations);
        assert_eq!(system.input_monomials, inventory_row.input_monomials);
        assert_eq!(system.max_input_degree, inventory_row.max_input_degree);

        let mut record = export_coordinate_system(outdir, system);
        record.duplicate_of = first_by_input.get(&record.input_sha256).cloned();
        first_by_input
            .entry(record.input_sha256.clone())
            .or_insert_with(|| record.name.to_owned());
        records.push(record);
    }
    let reference_sha = records
        .iter()
        .find(|record| record.name == "montgomery-u-semaev")
        .expect("reference input")
        .input_sha256
        .clone();
    let aa_sha = records
        .iter()
        .find(|record| record.name == "montgomery-u-aa")
        .expect("A/A input")
        .input_sha256
        .clone();
    let manifest = CoordinateExportManifest {
        schema: "ic.coordinate_rosetta.cas_export/v1",
        evidence_status: "pcc:unverified",
        fixture_id: FIXTURE_ID,
        fixture_field_sha256: FIXTURE_FIELD_SHA256,
        protocol_sha256: DEGREE_STUDY_PROTOCOL_SHA256,
        frozen_instrument_commit: DEGREE_STUDY_INSTRUMENT_COMMIT,
        exporter_source_commit: source_commit.to_owned(),
        exporter_source_sha256: sha256_hex(include_bytes!("gb_cas_export.rs")),
        coordinate_system_source_sha256: sha256_hex(include_bytes!(
            "../src/cryptanalysis/ic_coordinate_degree.rs"
        )),
        monomial_order: "grevlex",
        systems: records,
        controls: CoordinateExportControls {
            system_count: systems.len(),
            all_planted_solutions_validate: inventory.controls.all_planted_solutions_validate,
            raw_norm_radical_matches_squarefree: inventory
                .controls
                .raw_norm_radical_matches_squarefree,
            aa_inputs_identical: inventory.controls.aa_equations_identical
                && reference_sha == aa_sha,
            subgroup_map_passed: inventory.fixture.subgroup_map_passed,
            raw_norm_identity_passed: inventory.fixture.raw_norm_identity_passed,
            native_solver_invoked: false,
            external_solver_invoked: false,
        },
        external_replay_required: true,
        scope_boundary: "Input export only: no basis, solving degree, solver cost, wall time, Curve25519-scale result, or ECDLP advantage is produced.",
        limitations: vec![
            "the exported fixture is the deterministic F_1019 qualification fixture, not production Curve25519",
            "external CAS outputs must be retained and compared with a checkpoint-admitted native run before solver-cost wording",
            "basis equality and solving-degree conventions differ across engines and require an explicit replay reducer",
        ],
    };
    let mut manifest_bytes = serde_json::to_vec_pretty(&manifest).expect("serialize manifest");
    manifest_bytes.push(b'\n');
    write_new(&outdir.join("manifest.json"), &manifest_bytes);
    println!(
        "{}",
        json!({
            "schema": manifest.schema,
            "fixture_id": manifest.fixture_id,
            "systems": manifest.controls.system_count,
            "native_solver_invoked": false,
            "external_solver_invoked": false,
            "manifest_sha256": sha256_hex(&manifest_bytes),
        })
    );
}

/// Write the five files of one coordinate system and return its manifest
/// row.  Shared by `coordinate` and `coordinate-sweep`.
fn export_coordinate_system(
    outdir: &Path,
    system: &DegreeCasSystem,
) -> CoordinateSystemManifest {
    let canonical = CanonicalCoordinateInput {
        schema: "ic.coordinate_rosetta.cas_input/v1",
        modulus: system.modulus,
        monomial_order: "grevlex",
        variables: &system.variable_names,
        equations: &system.equations,
    };
    let mut canonical_bytes = serde_json::to_vec_pretty(&canonical).expect("serialize input");
    canonical_bytes.push(b'\n');
    let input_sha256 = sha256_hex(&canonical_bytes);

    let input: Vec<String> = system
        .equations
        .iter()
        .map(|polynomial| poly_fp_named(polynomial, &system.variable_names))
        .collect();
    let expected_outcome = expected_outcome_name(system.expected_outcome);
    let mut files = Vec::new();
    files.push(write_artifact(
        outdir,
        format!("{}.input.json", system.name),
        "canonical-json",
        &canonical_bytes,
    ));
    files.push(write_artifact(
        outdir,
        format!("{}.ms", system.name),
        "msolve",
        coordinate_msolve_source(&system.variable_names, system.modulus, &input).as_bytes(),
    ));
    files.push(write_artifact(
        outdir,
        format!("{}.sing", system.name),
        "singular",
        coordinate_singular_source(
            system.name,
            &system.variable_names,
            system.modulus,
            &input,
            expected_outcome,
        )
        .as_bytes(),
    ));
    files.push(write_artifact(
        outdir,
        format!("{}.magma", system.name),
        "magma",
        coordinate_magma_source(
            system.name,
            &system.variable_names,
            system.modulus,
            &input,
            expected_outcome,
        )
        .as_bytes(),
    ));
    files.push(write_artifact(
        outdir,
        format!("{}.m4gb", system.name),
        "m4gb",
        coordinate_m4gb_source(
            system.modulus,
            system.variable_names.len(),
            &system.equations,
        )
        .as_bytes(),
    ));

CoordinateSystemManifest {
    name: system.name,
        coordinate_model: system.coordinate_model,
        control_role: system.control_role,
        expected_outcome,
        variables: system.variable_names.len(),
        equations: system.equations.len(),
        input_monomials: system.input_monomials,
        max_input_degree: system.max_input_degree,
        known_solution_valid: system.known_solution_valid,
        input_sha256,
        duplicate_of: None,
        files,
    }
}

fn run_coordinate_sweep(outdir: &Path, source_commit: &str, spec: &SweepSpec) {
    assert!(
        source_commit.len() == 40 && source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()),
        "source commit must be a full 40-character hexadecimal Git commit"
    );
    std::fs::create_dir_all(outdir).expect("create coordinate CAS output directory");
    let systems = sweep_cas_systems(spec);
    let mut first_by_input = BTreeMap::<String, String>::new();
    let mut records = Vec::with_capacity(systems.len());
    for system in &systems {
        let mut record = export_coordinate_system(outdir, system);
        record.duplicate_of = first_by_input.get(&record.input_sha256).cloned();
        first_by_input
            .entry(record.input_sha256.clone())
            .or_insert_with(|| record.name.to_owned());
        records.push(record);
    }
    let manifest = json!({
        "schema": "ic.coordinate_rosetta.cas_sweep/v1",
        "evidence_status": "pcc:unverified",
        "sweep": {
            "p": spec.p,
            "a": spec.a,
            "base_scalars": spec.base_scalars,
            "base_size": spec.base_scalars.len(),
        },
        "exporter_source_commit": source_commit,
        "exporter_source_sha256": sha256_hex(include_bytes!("gb_cas_export.rs")),
        "coordinate_system_source_sha256": sha256_hex(include_bytes!(
            "../src/cryptanalysis/ic_coordinate_degree.rs"
        )),
        "monomial_order": "grevlex",
        "systems": records,
        "controls": {
            "system_count": systems.len(),
            "all_planted_solutions_validate": systems.iter().all(|system| system.known_solution_valid),
            "native_solver_invoked": false,
            "external_solver_invoked": false,
        },
        "external_replay_required": true,
        "scope_boundary": "Input export only for a size sweep: no subgroup is selected; no basis, solving degree, solver cost, wall time or ECDLP advantage is produced.",
    });
    let mut manifest_bytes = serde_json::to_vec_pretty(&manifest).expect("serialize manifest");
    manifest_bytes.push(b'\n');
    write_new(&outdir.join("manifest.json"), &manifest_bytes);
    println!(
        "{}",
        json!({
            "schema": manifest["schema"],
            "p": spec.p,
            "base_size": spec.base_scalars.len(),
            "systems": systems.len(),
            "manifest_sha256": sha256_hex(&manifest_bytes),
        })
    );
}

fn run_fp(outdir: &Path, repeats: usize) {
    let large = std::env::var("GB_CAS_LARGE").is_ok_and(|v| v == "1");
    // `GB_CAS_ONLY=<case>` runs that case alone (for profiling)
    let only = std::env::var("GB_CAS_ONLY").ok();
    let cases = FP_CASES
        .iter()
        .chain(FP_LARGE_CASES.iter().filter(|_| large))
        .filter(|c| only.as_deref().is_none_or(|o| o == c.0));
    for &(name, n, m, d, p, dmax) in cases {
        let sys = system(
            n,
            m,
            d,
            p,
            0x9e37_79b9_7f4a_7c15 ^ (n as u64 * 131 + d as u64),
        );
        let opts = F4Options::new(Ordering::Grevlex, dmax);
        let mut times = Vec::new();
        let mut report = None;
        for _ in 0..repeats {
            let r = f4(&sys, n, p, &opts);
            times.push(r.ms);
            report = Some(r);
        }
        let r = report.expect("repeats ≥ 1");
        let input: Vec<String> = sys.iter().map(poly_fp).collect();
        let ours: Vec<String> = r.basis.iter().map(poly_fp).collect();
        write_msolve(&outdir.join(format!("{name}.ms")), n, p, &input);
        write_singular(&outdir.join(format!("{name}.sing")), n, p, &input, &ours);
        write_magma(&outdir.join(format!("{name}.magma")), n, p, &input, &ours);
        write_m4gb(&outdir.join(format!("{name}.m4gb")), n, p, &input);
        println!(
            "{}",
            json!({
                "case": name, "n": n, "m": m, "deg": d, "p": p, "max_degree": dmax,
                "ours_f4_ms_median": median(times.clone()), "ours_f4_ms_all": times,
                "repeats": repeats, "basis_len": r.basis.len(), "basis_fp": fingerprint(&r.basis),
                "steps": r.steps, "max_rows": r.max_rows, "max_cols": r.max_cols,
                "inconsistent": r.inconsistent,
            })
        );
    }
}

fn run_bool(dump: &Path, outdir: &Path) {
    let text = std::fs::read_to_string(dump).expect("read node dump");
    let mut k = 0;
    for line in text.lines() {
        let v: serde_json::Value = serde_json::from_str(line).expect("dump line");
        let n = v["n_vars"].as_u64().expect("n_vars") as usize;
        let system: Vec<F2BoolPoly> = serde_json::from_value(v["system"].clone()).expect("system");
        let occurring = system
            .iter()
            .flat_map(|p| p.terms.iter())
            .fold(0u64, |a, t| a | mask_low64(t.mask));
        if occurring.count_ones() as usize != n {
            continue; // not a root: some variable already assigned
        }
        k += 1;
        let name = format!("root{k}");
        let input: Vec<String> = system.iter().map(|p| poly_bool(p, n)).collect();
        let mut with_field = input.clone();
        with_field.extend((1..=n).map(|i| format!("x{i}^2+x{i}")));
        write_msolve(&outdir.join(format!("{name}.ms")), n, 2, &with_field);
        write_m4gb(&outdir.join(format!("{name}.m4gb")), n, 2, &input);
        let sing = format!(
            "ring r = 2,({vars}),dp;\noption(redSB);\nsystem(\"--ticks-per-sec\",1000);\n\
             ideal I = {input};\n\
             int t0 = rtimer;\nideal G = std(I);\nint t = rtimer - t0;\n\
             print(\"std_ms \" + string(t));\nprint(\"std_size \" + string(size(G)));\n\
             print(\"unit_ideal \" + string(G[1] == 1));\nquit;\n",
            vars = vars(n),
            input = with_field.join(",\n  "),
        );
        std::fs::write(outdir.join(format!("{name}.sing")), sing).expect("write");
        let names = vars(n);
        let magma = format!(
            "// {name}.magma: root decomposition system, Boolean ring (field equations implicit).\n\
             B<{names}> := BooleanPolynomialRing({n}, \"grevlex\");\n\
             I := ideal<B | {input}>;\n\
             t := Cputime(); w := Realtime();\nG := GroebnerBasis(I);\n\
             printf \"magma_gb_cpu_s %o\\nmagma_gb_wall_s %o\\n\", Cputime(t), Realtime(w);\n\
             printf \"unit_ideal %o\\n\", G eq [B!1];\nquit;\n",
            input = input.join(",\n  "),
        );
        std::fs::write(outdir.join(format!("{name}.magma")), magma).expect("write");
        println!(
            "{}",
            json!({"root": name, "n_vars": n, "generators": system.len(),
                   "terms": system.iter().map(|p| p.terms.len()).sum::<usize>(),
                   "max_degree": system.iter().filter_map(|p| p.terms.first()).map(|t| t.mask.count_ones()).max()})
        );
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("fp") => {
            let outdir = Path::new(args.get(2).expect("outdir"));
            std::fs::create_dir_all(outdir).expect("outdir");
            let repeats = args.get(3).map_or(3, |s| s.parse().expect("repeats"));
            run_fp(outdir, repeats);
        }
        Some("bool") => {
            let dump = Path::new(args.get(2).expect("node dump"));
            let outdir = Path::new(args.get(3).expect("outdir"));
            std::fs::create_dir_all(outdir).expect("outdir");
            run_bool(dump, outdir);
        }
        Some("coordinate") => {
            let outdir = Path::new(args.get(2).expect("outdir"));
            let source_commit = args.get(3).expect("source commit");
            run_coordinate(outdir, source_commit);
        }
        Some("coordinate-sweep") => {
            let outdir = Path::new(args.get(2).expect("outdir"));
            let source_commit = args.get(3).expect("source commit");
            let p: u64 = args.get(4).expect("p").parse().expect("prime");
            let a: u64 = args.get(5).expect("a").parse().expect("coefficient a");
            let base_scalars: Vec<u64> = args
                .get(6)
                .expect("base scalars, comma-separated")
                .split(',')
                .map(|s| s.trim().parse().expect("base scalar"))
                .collect();
            run_coordinate_sweep(outdir, source_commit, &SweepSpec { p, a, base_scalars });
        }
        _ => eprintln!(
            "usage: gb_cas_export fp <outdir> [repeats] | bool <dump.jsonl> <outdir> | coordinate <outdir> <source-commit> | coordinate-sweep <outdir> <source-commit> <p> <a> <s1,s2,...>"
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn coordinate_sweep_writes_nine_hash_bound_systems() {
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("clock")
            .as_nanos();
        let outdir = std::env::temp_dir().join(format!(
            "crypto-gb-cas-coordinate-sweep-{}-{nonce}",
            std::process::id()
        ));
        run_coordinate_sweep(
            &outdir,
            "1111111111111111111111111111111111111111",
            &SweepSpec { p: 4_099, a: 5, base_scalars: vec![9, 27, 1] },
        );
        let manifest: serde_json::Value = serde_json::from_slice(
            &std::fs::read(outdir.join("manifest.json")).expect("read manifest"),
        )
        .expect("parse manifest");
        assert_eq!(manifest["schema"], "ic.coordinate_rosetta.cas_sweep/v1");
        assert_eq!(manifest["sweep"]["base_size"], 3);
        assert_eq!(manifest["systems"].as_array().map(Vec::len), Some(9));
        assert_eq!(manifest["controls"]["native_solver_invoked"], false);
        assert_eq!(manifest["controls"]["all_planted_solutions_validate"], true);
        assert_eq!(manifest["systems"][1]["duplicate_of"], "montgomery-u-semaev");
        for system in manifest["systems"].as_array().expect("systems") {
            assert_eq!(system["files"].as_array().map(Vec::len), Some(5));
            for file in system["files"].as_array().expect("files") {
                let bytes =
                    std::fs::read(outdir.join(file["path"].as_str().expect("artifact path")))
                        .expect("read artifact");
                assert_eq!(file["sha256"], sha256_hex(&bytes));
            }
        }
        let ms = std::fs::read_to_string(outdir.join("montgomery-u-semaev.ms")).expect("ms");
        assert!(ms.contains("4099"), "field characteristic in the input: {ms}");
        std::fs::remove_dir_all(&outdir).expect("remove test output");
    }

    #[test]
    fn named_polynomial_syntax_preserves_coordinate_variables() {
        let polynomial = vec![(vec![2, 0], 3), (vec![0, 1], 1), (vec![0, 0], 7)];
        let names = vec!["u1".to_owned(), "lambda".to_owned()];
        assert_eq!(poly_fp_named(&polynomial, &names), "3*u1^2+lambda+7");
        assert_eq!(poly_m4gb(&polynomial, 2), "3*X0^2+X1+7");
    }

    #[test]
    fn coordinate_export_is_solver_free_and_hash_bound() {
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock")
            .as_nanos();
        let outdir = std::env::temp_dir().join(format!(
            "crypto-gb-cas-coordinate-{}-{nonce}",
            std::process::id()
        ));
        run_coordinate(&outdir, "1111111111111111111111111111111111111111");
        let manifest: serde_json::Value = serde_json::from_slice(
            &std::fs::read(outdir.join("manifest.json")).expect("read manifest"),
        )
        .expect("parse manifest");
        assert_eq!(manifest["schema"], "ic.coordinate_rosetta.cas_export/v1");
        assert_eq!(manifest["systems"].as_array().map(Vec::len), Some(9));
        assert_eq!(manifest["controls"]["native_solver_invoked"], false);
        assert_eq!(manifest["controls"]["external_solver_invoked"], false);
        assert_eq!(manifest["controls"]["aa_inputs_identical"], true);
        assert_eq!(
            manifest["systems"][1]["duplicate_of"],
            "montgomery-u-semaev"
        );
        for system in manifest["systems"].as_array().expect("systems") {
            assert_eq!(system["files"].as_array().map(Vec::len), Some(5));
            for file in system["files"].as_array().expect("files") {
                let bytes =
                    std::fs::read(outdir.join(file["path"].as_str().expect("artifact path")))
                        .expect("read artifact");
                assert_eq!(file["sha256"], sha256_hex(&bytes));
            }
        }
        std::fs::remove_dir_all(&outdir).expect("remove test output");
    }
}
