// New scan source, closed over every preceding implementation. No timing.
mod previous {
    include!("../historical/scan_native_roster.rs");
    pub(super) fn all_arms() -> Vec<(String, &'static str, &'static str, usize, bool)> {
        supervised_roster("AB")
            .unwrap()
            .into_iter()
            .map(|a| (a.name, a.kind, a.kernel, a.worker, a.native))
            .collect()
    }
    pub(super) fn root_forms(
        graph: bool,
    ) -> Vec<(String, &'static str, &'static str, usize, bool)> {
        root_arms(graph)
            .into_iter()
            .map(|a| (a.name, a.kind, a.kernel, a.worker, a.native))
            .collect()
    }
}
const PRIMARY: &str = "heap-scan-root-pairgraph-flat-dag-487-native";
const ROUNDS: usize = 5;
const PLANNED_CALLS: usize = 25920;
#[derive(Clone, Debug, PartialEq, Eq)]
struct SupervisedArm {
    name: String,
    kind: &'static str,
    kernel: &'static str,
    worker: usize,
    native: bool,
}
fn root_arms(graph: bool) -> Vec<SupervisedArm> {
    previous::root_forms(graph)
        .into_iter()
        .map(|(name, kind, kernel, _, native)| SupervisedArm {
            name,
            kind,
            kernel,
            worker: 4,
            native,
        })
        .collect()
}
// Both new worker builds share one source and call the same explicit API.
fn qualified_tree_arms(graph: bool) -> Vec<SupervisedArm> {
    root_arms(graph)
        .into_iter()
        .map(|mut a| {
            a.name = format!("qualified-tree-{}", a.name);
            a.worker = 5;
            a
        })
        .collect()
}
fn heap_arms(graph: bool) -> Vec<SupervisedArm> {
    root_arms(graph)
        .into_iter()
        .map(|mut a| {
            a.name = format!("heap-{}", a.name);
            a.worker = 6;
            a
        })
        .collect()
}
fn supervised_controls() -> Vec<SupervisedArm> {
    let mut out: Vec<_> = previous::all_arms()
        .into_iter()
        .map(|(name, kind, kernel, worker, native)| SupervisedArm {
            name,
            kind,
            kernel,
            worker,
            native,
        })
        .collect();
    out.extend(qualified_tree_arms(false));
    out.extend(qualified_tree_arms(true));
    out
}
fn supervised_roster(stage: &str) -> std::result::Result<Vec<SupervisedArm>, &'static str> {
    match stage {
        "AA" => Ok(supervised_controls()
            .into_iter()
            .flat_map(|a| {
                let mut b = a.clone();
                b.name += "-copy";
                [a, b]
            })
            .collect()),
        "AB" => {
            let mut out = supervised_controls();
            out.extend(heap_arms(false));
            out.extend(heap_arms(true));
            Ok(out)
        }
        _ => Err("unknown comparison stage"),
    }
}
fn worker_identity_valid(v: &serde_json::Value, arm: &SupervisedArm, p: u64, n: usize) -> bool {
    v["status"] == "complete"
        && v["prime"] == p
        && v["variables"] == n
        && v["checker"] == "packed"
        && v["kernel"] == arm.kernel
        && v["S_pair_and_input_containment_checks"] == true
        && match arm.worker {
            5 => {
                v["wire_replay_verifier"] == "tree"
                    && v["additional_wire_replay_verifier"] == "tree"
            }
            6 => {
                v["wire_replay_verifier"] == "heap"
                    && v["additional_wire_replay_verifier"] == "tree"
            }
            _ => v.get("wire_replay_verifier").is_none_or(|v| v == "tree"),
        }
        && (!arm.kind.starts_with("root-")
            || (v["constructor"] == arm.kind
                && v["root_api_contains_wire_replay_and_native_checks"] == true
                && v["native_check_kind"]
                    == if arm.kind.starts_with("root-pairgraph-") {
                        "pairgraph"
                    } else {
                        "exhaustive"
                    }))
}
fn root_native_basis_matches(
    v: &serde_json::Value,
    arm: &SupervisedArm,
    checked: &relation_replay_checker::Checked,
    p: u64,
    n: usize,
) -> bool {
    if !arm.kind.starts_with("root-") {
        return true;
    }
    let Ok(native) =
        serde_json::from_value::<Vec<Vec<(Vec<usize>, u64)>>>(v["native_basis"].clone())
    else {
        return false;
    };
    if native.len() != checked.basis.len() {
        return false;
    }
    native.iter().zip(&checked.basis).all(|(row, expected)| {
        let map: std::collections::BTreeMap<_, _> = row.iter().cloned().collect();
        map.len() == row.len()
            && row.iter().all(|(m, c)| m.len() == n && *c > 0 && *c < p)
            && map == expected.iter().cloned().collect()
    })
}

#[cfg(test)]
mod heap_control_tests {
    use super::*;
    use std::collections::BTreeSet;
    #[test]
    fn every_previous_arm_keeps_name_constructor_kernel_worker_and_launcher() {
        let old = previous::all_arms();
        let controls = supervised_controls();
        assert_eq!(old.len(), 192);
        assert_eq!(controls.len(), 264);
        for (name, kind, kernel, worker, native) in old {
            assert!(controls.contains(&SupervisedArm {
                name,
                kind,
                kernel,
                worker,
                native
            }));
        }
        let ab = supervised_roster("AB").unwrap();
        assert_eq!(ab.len(), 336);
        assert_eq!(
            ab.iter().map(|a| &a.name).collect::<BTreeSet<_>>().len(),
            336
        );
        assert!(controls
            .iter()
            .any(|a| a.name == "scan-root-pairgraph-flat-dag-487-native"));
    }
    #[test]
    fn every_heap_arm_has_same_source_tree_control_and_preserved_native_gate() {
        let controls = supervised_controls();
        for a in heap_arms(false).into_iter().chain(heap_arms(true)) {
            let name = a.name.replacen("heap-", "qualified-tree-", 1);
            let b = controls.iter().find(|b| b.name == name).unwrap();
            assert_eq!((a.kind, a.kernel, a.native), (b.kind, b.kernel, b.native));
            assert_eq!((a.worker, b.worker), (6, 5));
        }
    }
    #[test]
    fn complete_aa_roster_and_prespecified_primary_are_closed() {
        let aa = supervised_roster("AA").unwrap();
        assert_eq!(aa.len(), 528);
        for pair in aa.chunks_exact(2) {
            let mut b = pair[0].clone();
            b.name += "-copy";
            assert_eq!(pair[1], b);
        }
        assert_eq!(
            (aa.len() + supervised_roster("AB").unwrap().len()) * ROUNDS * 6,
            PLANNED_CALLS
        );
        assert_eq!(PLANNED_CALLS, 25920);
        assert!(!supervised_controls().iter().any(|a| a.name == PRIMARY));
        assert_eq!(
            supervised_roster("AB")
                .unwrap()
                .iter()
                .filter(|a| a.name == PRIMARY)
                .count(),
            1
        );
        assert!(supervised_roster("typo").is_err());
    }
    #[test]
    fn verifier_identity_cannot_be_substituted_or_omit_extra_tree_readback() {
        for a in qualified_tree_arms(true).into_iter().chain(heap_arms(true)) {
            let verifier = if a.worker == 5 { "tree" } else { "heap" };
            let v = serde_json::json!({"status":"complete","prime":2147483647u64,"variables":3,"checker":"packed","kernel":a.kernel,"constructor":a.kind,"root_api_contains_wire_replay_and_native_checks":true,"native_check_kind":"pairgraph","S_pair_and_input_containment_checks":true,"wire_replay_verifier":verifier,"additional_wire_replay_verifier":"tree"});
            assert!(worker_identity_valid(&v, &a, 2147483647, 3));
            for field in [
                "wire_replay_verifier",
                "additional_wire_replay_verifier",
                "native_check_kind",
            ] {
                let mut bad = v.clone();
                bad[field] = serde_json::json!("forged");
                assert!(!worker_identity_valid(&bad, &a, 2147483647, 3));
                bad.as_object_mut().unwrap().remove(field);
                assert!(!worker_identity_valid(&bad, &a, 2147483647, 3));
            }
        }
    }
}
