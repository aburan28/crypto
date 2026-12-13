//! Full native Tree/Heap/Lazy parity; no comparative clocks or degree claims.
use certified_relations::workload;
use crypto_lib::cryptanalysis::f4_fp::{
    certified::{self, NativeCertification, ReplayForm, ReplayKernels, ReplayVerification},
    Poly,
};
use std::{fs, io::Write, path::Path};
fn artifact(root: &Path, name: &str, bytes: &[u8]) {
    assert!(bytes.len() <= 16 * 1024 * 1024);
    let mut f = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(root.join(name))
        .unwrap();
    f.write_all(bytes).unwrap();
    f.sync_all().unwrap();
}
#[test]
fn lazy_preserves_every_wire_basis_and_public_receipt_obligation() {
    let output = std::env::var_os("RELATION_LAZY_OUT").map(std::path::PathBuf::from);
    if let Some(root) = &output {
        fs::create_dir(root).unwrap();
    }
    let mut cases = vec![];
    let mut mutations = 0;
    for p in [2147483647, 9007199254740881] {
        for n in [3, 4, 6] {
            let edges: Vec<_> = (0..n - 1).map(|i| (i, n - 1)).collect();
            let system = workload::generate_graph(p, n, 7, &edges).unwrap().system;
            let input: Vec<Poly> = system
                .decode()
                .unwrap()
                .into_iter()
                .map(|f| {
                    f.into_iter()
                        .map(|(m, c)| (m.into_iter().map(|e| e as u32).collect(), c))
                        .collect()
                })
                .collect();
            for (form, name) in [
                (ReplayForm::CompactSparse, "compact-sparse"),
                (ReplayForm::CompactDag, "compact-dag"),
                (ReplayForm::PackedSparse, "packed-sparse"),
                (ReplayForm::PackedDag, "packed-dag"),
                (ReplayForm::FlatSparse, "flat-sparse"),
                (ReplayForm::FlatDag, "flat-dag"),
            ] {
                for (kernel, kernel_name) in [
                    (ReplayKernels::BothUpdatesFrontier, "frontier103"),
                    (ReplayKernels::FrontierPackedProducts, "products231"),
                    (ReplayKernels::FrontierPackedBatch, "batch487"),
                ] {
                    for (native, native_name) in [
                        (NativeCertification::Exhaustive, "exhaustive"),
                        (NativeCertification::PairGraph, "pairgraph"),
                    ] {
                        let tree = certified::try_packed_replay_basis_with_native_check(
                            &input, n, p, form, kernel, native,
                        )
                        .unwrap();
                        let eager = certified::try_packed_replay_basis_with_checks(
                            &input,
                            n,
                            p,
                            form,
                            kernel,
                            native,
                            ReplayVerification::Heap,
                        )
                        .unwrap();
                        let mut lazy = certified::try_packed_replay_basis_with_checks(
                            &input,
                            n,
                            p,
                            form,
                            kernel,
                            native,
                            ReplayVerification::LazyHeap,
                        )
                        .unwrap();
                        assert_eq!(tree.original_json, eager.original_json);
                        assert_eq!(tree.witness_json, eager.witness_json);
                        assert_eq!(tree.basis, eager.basis);
                        assert_eq!(
                            serde_json::to_value(&tree.replay_stats).unwrap(),
                            serde_json::to_value(&eager.replay_stats).unwrap()
                        );
                        assert_eq!(tree.native_checks, eager.native_checks);
                        assert_eq!(eager.observed_solving_degree, None);
                        assert!(certified::verify_packed_replay_basis(&eager, &input));
                        assert_eq!(tree.original_json, lazy.original_json);
                        assert_eq!(tree.witness_json, lazy.witness_json);
                        assert_eq!(tree.basis, lazy.basis);
                        assert_eq!(
                            serde_json::to_value(&tree.replay_stats).unwrap(),
                            serde_json::to_value(&lazy.replay_stats).unwrap()
                        );
                        assert_eq!(tree.native_checks, lazy.native_checks);
                        assert_eq!(tree.observed_solving_degree, None);
                        assert_eq!(lazy.observed_solving_degree, None);
                        assert!(certified::verify_packed_replay_basis(&tree, &input));
                        assert!(certified::verify_packed_replay_basis(&lazy, &input));
                        let before = mutations;
                        let value = lazy.basis[0][0].1;
                        lazy.basis[0][0].1 = (value + 1) % p;
                        assert!(!certified::verify_packed_replay_basis(&lazy, &input));
                        mutations += 1;
                        lazy.basis[0][0].1 = value;
                        lazy.replay_stats.cofactor_terms += 1;
                        assert!(!certified::verify_packed_replay_basis(&lazy, &input));
                        mutations += 1;
                        lazy.replay_stats.cofactor_terms -= 1;
                        lazy.native_checks.certification_pairs += 1;
                        assert!(!certified::verify_packed_replay_basis(&lazy, &input));
                        mutations += 1;
                        lazy.native_checks.certification_pairs -= 1;
                        if native == NativeCertification::PairGraph {
                            lazy.native_checks.pair_graph.as_mut().unwrap().chain_edges += 1;
                            assert!(!certified::verify_packed_replay_basis(&lazy, &input));
                            mutations += 1;
                            lazy.native_checks.pair_graph.as_mut().unwrap().chain_edges -= 1;
                        }
                        lazy.observed_solving_degree = Some(0);
                        assert!(!certified::verify_packed_replay_basis(&lazy, &input));
                        mutations += 1;
                        lazy.observed_solving_degree = None;
                        let value = lazy.original_json[0];
                        lazy.original_json[0] = b'!';
                        assert!(!certified::verify_packed_replay_basis(&lazy, &input));
                        mutations += 1;
                        lazy.original_json[0] = value;
                        let value = lazy.witness_json[0];
                        lazy.witness_json[0] = b'!';
                        assert!(!certified::verify_packed_replay_basis(&lazy, &input));
                        mutations += 1;
                        lazy.witness_json[0] = value;
                        let saved = lazy.witness_json.clone();
                        let mut proof: serde_json::Value = serde_json::from_slice(&saved).unwrap();
                        let coefficient = &mut proof["basis"][0]["polynomial"][0]["coefficient"];
                        *coefficient = serde_json::json!((coefficient.as_u64().unwrap() + 1) % p);
                        lazy.witness_json = serde_json::to_vec(&proof).unwrap();
                        assert!(!certified::verify_packed_replay_basis(&lazy, &input));
                        mutations += 1;
                        lazy.witness_json = saved;
                        let mut changed = input.clone();
                        changed[0][0].1 = (changed[0][0].1 + 1) % p;
                        assert!(!certified::verify_packed_replay_basis(&lazy, &changed));
                        mutations += 1;
                        assert!(certified::verify_packed_replay_basis(&lazy, &input));
                        let outcome = serde_json::json!({"prime":p,"n":n,"seed":7,"graph":"LAST-star","form":name,"kernel":kernel_name,"native":native_name,"native_checks":lazy.native_checks,"same_original_proof_basis_and_all_stats":true,"mutations_rejected":mutations-before,"observed_solving_degree":null,"timing_claim":false,"independent_signed_verdict":false});
                        if let Some(root) = &output {
                            let dir =
                                root.join(format!("p{p}-n{n}-{name}-{kernel_name}-{native_name}"));
                            fs::create_dir(&dir).unwrap();
                            artifact(&dir, "original.json", &lazy.original_json);
                            artifact(&dir, "proof.json", &lazy.witness_json);
                            artifact(
                                &dir,
                                "basis.json",
                                &serde_json::to_vec(&lazy.basis).unwrap(),
                            );
                            artifact(
                                &dir,
                                "outcome.json",
                                &serde_json::to_vec_pretty(&outcome).unwrap(),
                            );
                        }
                        cases.push(outcome);
                    }
                }
            }
        }
    }
    assert_eq!(cases.len(), 216);
    assert_eq!(mutations, 1836);
    if let Some(root) = &output {
        artifact(root,"matrix.json",&serde_json::to_vec_pretty(&serde_json::json!({"schema":"production-lazy-native-parity/v1","triple_cases":216,"constructions":648,"mutations_rejected":mutations,"cases":cases,"timing_claim":false,"original15x_achieved":false})).unwrap());
    }
}
#[test]
fn lazy_preserves_unsupported_input_refusals() {
    for native in [
        NativeCertification::Exhaustive,
        NativeCertification::PairGraph,
    ] {
        for replay in [
            ReplayVerification::Tree,
            ReplayVerification::Heap,
            ReplayVerification::LazyHeap,
        ] {
            assert!(certified::try_packed_replay_basis_with_checks(
                &[],
                3,
                2147483647,
                ReplayForm::FlatSparse,
                ReplayKernels::FrontierPackedBatch,
                native,
                replay
            )
            .is_err());
            assert!(certified::try_packed_replay_basis_with_checks(
                &[vec![(vec![0, 0, 0], 1)]],
                3,
                101,
                ReplayForm::FlatDag,
                ReplayKernels::FrontierPackedBatch,
                native,
                replay
            )
            .is_err());
        }
    }
}
