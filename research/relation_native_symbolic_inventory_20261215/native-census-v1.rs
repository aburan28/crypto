//! Actual full Root API observation, never a cache or a timing experiment.
use certified_relations::workload;
use crypto_lib::cryptanalysis::f4_fp::{
    certified::{self, NativeCertification, ReplayForm, ReplayKernels, ReplayVerification},
    Poly,
};
use relation_native_symbolic_inventory::{collect, Limits, Snapshot};
use serde_json::{json, Value};
use std::{
    collections::{BTreeMap, BTreeSet},
    error::Error,
    fs,
    io::Write,
    path::Path,
};
type Result<T> = std::result::Result<T, Box<dyn Error>>;
fn require(condition: bool, message: &str) -> Result<()> {
    if condition {
        Ok(())
    } else {
        Err(message.into())
    }
}
fn write(root: &Path, name: &str, bytes: &[u8]) -> Result<()> {
    require(bytes.len() <= 16 << 20, "artifact cap")?;
    let mut file = fs::File::create_new(root.join(name))?;
    file.write_all(bytes)?;
    file.sync_all()?;
    Ok(())
}
fn census(
    s: &Snapshot,
    basis: &[Poly],
    p: u64,
    n: usize,
    kind: &str,
    steps: u64,
    multiplications: u64,
) -> Result<Value> {
    require(s.complete && s.reasons.is_empty(), "censored census")?;
    require(
        s.scopes.len() == 1,
        "exactly one real native certification scope required",
    )?;
    let scope = &s.scopes[0];
    require(
        scope.accepted && scope.ended,
        "native scope did not complete successfully",
    )?;
    require(
        scope.kind == kind
            && scope.prime == p
            && scope.variables == n
            && scope.basis_rows == basis.len(),
        "native scope identity",
    )?;
    require(
        s.lookup_events == steps && s.shift_events == multiplications,
        "actual native counter/event mismatch",
    )?;
    let c = &scope.counts;
    require(
        c.requests == steps && c.completed_shift_terms == multiplications,
        "native scope counter mismatch",
    )?;
    require(s.entries.len() == s.retained_entries, "retained key count")?;
    let mut seen = BTreeSet::new();
    let (mut requests, mut repeated, mut requested_terms, mut distinct_terms, mut repeated_terms) =
        (0u64, 0u64, 0u64, 0u64, 0u64);
    for e in &s.entries {
        require(
            e.scope == 0 && e.monomial.len() == n && e.occurrences > 0,
            "entry identity or occurrence count",
        )?;
        require(seen.insert(e.monomial.clone()), "duplicate entry key")?;
        let selected = basis.iter().position(|row| {
            !row.is_empty()
                && row[0].0.len() == n
                && row[0].0.iter().zip(&e.monomial).all(|(a, b)| a <= b)
        });
        require(
            e.divisor == selected && selected.is_some(),
            "actual first-divisor mismatch",
        )?;
        let terms = basis[selected.unwrap()].len() - 1;
        require(e.shift_terms == terms, "actual divisor support mismatch")?;
        requests = requests
            .checked_add(e.occurrences)
            .ok_or("request overflow")?;
        repeated = repeated
            .checked_add(e.occurrences - 1)
            .ok_or("repeat overflow")?;
        let terms = u64::try_from(terms)?;
        requested_terms = requested_terms
            .checked_add(terms.checked_mul(e.occurrences).ok_or("term overflow")?)
            .ok_or("term overflow")?;
        distinct_terms = distinct_terms.checked_add(terms).ok_or("term overflow")?;
        repeated_terms = repeated_terms
            .checked_add(
                terms
                    .checked_mul(e.occurrences - 1)
                    .ok_or("term overflow")?,
            )
            .ok_or("term overflow")?;
    }
    require(
        c.requests == requests
            && c.distinct_requests == u64::try_from(seen.len())?
            && c.repeated_requests == repeated
            && c.requested_shift_terms == requested_terms
            && c.distinct_shift_terms == distinct_terms
            && c.repeated_shift_terms == repeated_terms,
        "entry aggregates differ from observed census",
    )?;
    require(
        requested_terms == multiplications,
        "accepted native call has unfinished shifts",
    )?;
    Ok(
        json!({"schema":"actual-native-symbolic-census/v1","scope_kind":scope.kind,
        "prime":p,"n":n,"basis_rows":basis.len(),"complete":true,
        "counts":{"requests":c.requests,"distinct_requests":c.distinct_requests,
            "repeated_requests":c.repeated_requests,"requested_shift_terms":c.requested_shift_terms,
            "distinct_shift_terms":c.distinct_shift_terms,"repeated_shift_terms":c.repeated_shift_terms,
            "completed_shift_terms":c.completed_shift_terms},
        "limits":{"max_scopes":s.limits.max_scopes,"max_entries":s.limits.max_entries,"max_arity":s.limits.max_arity},
        "entries":s.entries.iter().map(|e| json!({"scope":e.scope,"monomial":e.monomial,
            "divisor":e.divisor,"shift_terms":e.shift_terms,"occurrences":e.occurrences})).collect::<Vec<_>>(),
        "native_stats_and_independent_first_divisor_crosschecks":true,
        "cache_implemented":false,"clock_observations":0,"degree_claim":null}),
    )
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    // Refuse before generation, input, files or calls. There is no clock path.
    require(
        args.len() == 3 && args[1] == "--qualify",
        "usage: native-census --qualify fresh-output; no timing mode",
    )?;
    let output = Path::new(&args[2]);
    fs::create_dir(output)?;
    let mut rows = Vec::new();
    for p in [2147483647, 9007199254740881] {
        for n in [3, 4, 6] {
            let edges: Vec<_> = (0..n - 1).map(|i| (i, n - 1)).collect();
            let system = workload::generate_graph(p, n, 7, &edges)?.system;
            let input: Vec<Poly> = system
                .decode()?
                .into_iter()
                .map(|f| {
                    f.into_iter()
                        .map(|(m, c)| {
                            Ok((
                                m.into_iter()
                                    .map(u32::try_from)
                                    .collect::<std::result::Result<Vec<_>, _>>()?,
                                c,
                            ))
                        })
                        .collect::<Result<Poly>>()
                })
                .collect::<Result<_>>()?;
            for (kind, kind_name) in [
                (NativeCertification::Exhaustive, "root-exhaustive"),
                (NativeCertification::PairGraph, "root-pairgraph"),
            ] {
                for (form, name, dag) in [
                    (ReplayForm::CompactSparse, "compact-sparse", false),
                    (ReplayForm::CompactDag, "compact-dag", true),
                    (ReplayForm::PackedSparse, "packed-sparse", false),
                    (ReplayForm::PackedDag, "packed-dag", true),
                    (ReplayForm::FlatSparse, "flat-sparse", false),
                    (ReplayForm::FlatDag, "flat-dag", true),
                ] {
                    for (kernel, kernel_name) in [
                        (ReplayKernels::BothUpdatesFrontier, "frontier103"),
                        (ReplayKernels::FrontierPackedProducts, "products231"),
                        (ReplayKernels::FrontierPackedBatch, "batch487"),
                    ] {
                        for (verifier, verifier_name) in [
                            (ReplayVerification::Tree, "tree"),
                            (ReplayVerification::Heap, "heap"),
                            (ReplayVerification::LazyHeap, "lazy"),
                        ] {
                            let baseline = certified::try_packed_replay_basis_with_checks(
                                &input, n, p, form, kernel, kind, verifier,
                            )?;
                            let (result, snapshot) = collect(Limits::default(), || {
                                certified::try_packed_replay_basis_with_checks(
                                    &input, n, p, form, kernel, kind, verifier,
                                )
                            })
                            .map_err(|e| format!("collector refused: {e:?}"))?;
                            let report = result?;
                            require(
                                report.original_json == baseline.original_json
                                    && report.witness_json == baseline.witness_json
                                    && report.basis == baseline.basis
                                    && serde_json::to_value(&report.replay_stats)?
                                        == serde_json::to_value(&baseline.replay_stats)?
                                    && serde_json::to_value(&report.native_checks)?
                                        == serde_json::to_value(&baseline.native_checks)?
                                    && report.observed_solving_degree.is_none()
                                    && baseline.observed_solving_degree.is_none(),
                                "observation changed actual API result",
                            )?;
                            require(
                                certified::verify_packed_replay_basis(&report, &input)
                                    && certified::verify_packed_replay_basis(&baseline, &input),
                                "Root public readback",
                            )?;
                            let checked = if dag {
                                relation_replay_checker::packed::verify_dag_json(
                                    &report.original_json,
                                    &report.witness_json,
                                )?
                            } else {
                                relation_replay_checker::packed::verify_json(
                                    &report.original_json,
                                    &report.witness_json,
                                )?
                            };
                            let native: Vec<BTreeMap<Vec<usize>, u64>> = report
                                .basis
                                .iter()
                                .map(|f| {
                                    f.iter()
                                        .map(|(m, c)| (m.iter().map(|e| *e as usize).collect(), *c))
                                        .collect()
                                })
                                .collect();
                            let checked_basis: Vec<BTreeMap<Vec<usize>, u64>> = checked
                                .basis
                                .iter()
                                .map(|f| f.iter().cloned().collect())
                                .collect();
                            require(
                                native == checked_basis
                                    && serde_json::to_value(&report.replay_stats)?
                                        == serde_json::to_value(&checked.stats)?,
                                "additional complete Tree readback",
                            )?;
                            let observed = census(
                                &snapshot,
                                &report.basis,
                                p,
                                n,
                                kind_name,
                                u64::try_from(report.native_checks.certification_term_steps)?,
                                u64::try_from(report.native_checks.certification_multiplications)?,
                            )?;
                            let case = output.join(format!(
                                "p{p}-n{n}-{kind_name}-{name}-{kernel_name}-{verifier_name}"
                            ));
                            fs::create_dir(&case)?;
                            write(&case, "original.json", &report.original_json)?;
                            write(&case, "proof.json", &report.witness_json)?;
                            write(&case, "basis.json", &serde_json::to_vec(&report.basis)?)?;
                            write(
                                &case,
                                "native-stats.json",
                                &serde_json::to_vec(&report.native_checks)?,
                            )?;
                            write(
                                &case,
                                "replay-stats.json",
                                &serde_json::to_vec(&report.replay_stats)?,
                            )?;
                            write(&case, "census.json", &serde_json::to_vec(&observed)?)?;
                            rows.push(json!({"prime":p,"n":n,"seed":7,"shape":"LAST-star","native_kind":kind_name,
                                "form":name,"kernel":kernel_name,"wire_verifier":verifier_name,"counts":observed["counts"],
                                "same_inactive_and_collecting_API_results":true,"additional_Tree_and_Root_readback":true}));
                        }
                    }
                }
            }
        }
    }
    require(rows.len() == 648, "prospective roster incomplete")?;
    write(
        output,
        "matrix.json",
        &serde_json::to_vec(&json!({"schema":"native-symbolic-fixed-six-census/v1",
        "cases":rows,"observed_configurations":648,"paired_constructor_calls":1296,
        "additional_Root_public_readbacks":1296,"additional_complete_Tree_readbacks":648,
        "all_prior_qualification_gates_still_required":true,"clock_observations":0,
        "cache_implemented":false,"original15x_achieved":false}))?,
    )?;
    Ok(())
}
