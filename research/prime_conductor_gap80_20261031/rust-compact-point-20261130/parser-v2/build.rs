//! Select unchanged production Rust items; never rewrite an arithmetic body.
use quote::ToTokens;
use std::{env, fs, path::Path};
fn item_name(item: &syn::Item) -> Option<String> {
    match item {
        syn::Item::Fn(x) => Some(x.sig.ident.to_string()),
        syn::Item::Struct(x) => Some(x.ident.to_string()),
        syn::Item::Enum(x) => Some(x.ident.to_string()),
        syn::Item::Trait(x) => Some(x.ident.to_string()),
        syn::Item::Type(x) => Some(x.ident.to_string()),
        syn::Item::Const(x) => Some(x.ident.to_string()),
        syn::Item::Impl(x) => match x.self_ty.as_ref() {
            syn::Type::Path(p) => Some(p.path.segments.last()?.ident.to_string()),
            _ => None,
        },
        _ => None,
    }
}
fn select(root: &Path, source: &str, names: &[&str], prelude: &str, out: &str) {
    let path = root.join(source);
    println!("cargo:rerun-if-changed={}", path.display());
    let parsed = syn::parse_file(&fs::read_to_string(&path).unwrap()).unwrap();
    let mut generated = String::from(prelude);
    let mut selected = Vec::new();
    for item in parsed.items {
        if let Some(name) = item_name(&item) {
            if names.contains(&name.as_str()) {
                selected.push(name);
                generated.push_str(&item.into_token_stream().to_string());
                generated.push('\n');
            }
        }
    }
    for name in names {
        assert!(
            selected.iter().any(|s| s == name),
            "missing source item {source}::{name}"
        );
    }
    fs::write(
        Path::new(&env::var("OUT_DIR").unwrap()).join(out),
        &generated,
    )
    .unwrap();
    let snapshot_dir =
        env::var("CONDUCTOR_BENCH_SNAPSHOT").expect("fresh generated-source snapshot directory");
    fs::create_dir_all(&snapshot_dir).unwrap();
    let snapshot = Path::new(&snapshot_dir).join(out);
    if snapshot.exists() {
        assert_eq!(
            fs::read_to_string(&snapshot).unwrap(),
            generated,
            "use a new snapshot after changing source"
        );
    } else {
        fs::write(snapshot, generated).unwrap();
    }
}
fn main() {
    let frozen_root =
        env::var("CONDUCTOR_BENCH_SOURCE_ROOT").expect("frozen f13 backend source root");
    let root = Path::new(&frozen_root);
    let direct = [
        ("mont", "src/ecc/mont_vt.rs"),
        ("curve_id", "src/cryptanalysis/curve_id.rs"),
        ("generic", "src/cryptanalysis/ecbench/generic.rs"),
        ("isolation", "src/cryptanalysis/ecbench/isolation.rs"),
        ("prime_mont4", "src/cryptanalysis/ecbench/prime_mont4.rs"),
        ("signals", "src/cryptanalysis/ecbench/signals.rs"),
    ];
    let mut declarations = String::new();
    for (name, relative) in direct {
        let path = root.join(relative);
        assert!(path.is_file(), "missing frozen backend {relative}");
        declarations.push_str(&format!(
            "#[allow(dead_code, clippy::all)]\n#[path = {:?}]\npub mod {};\n",
            path.to_str().unwrap(),
            name
        ));
    }
    fs::write(
        Path::new(&env::var("OUT_DIR").unwrap()).join("direct_bindings.rs"),
        declarations,
    )
    .unwrap();
    let names = [
        "FieldOps",
        "JUMP_SELECT_WORD_OPS",
        "JUMP_SELECTIONS",
        "RelationGuard",
        "prefetch_cache_line",
        "any_key_equals_avx2",
        "GroupOps",
        "RhoResult",
        "MixHasher",
        "FastMap",
        "fast_map",
        "OpenCoefMap",
        "generic_floor_ops",
        "mulmod",
        "mulmod_u32",
        "addmod",
        "submod",
        "invmod",
        "invmod_u32",
        "invmod_u64",
        "euclid_u32",
        "euclid_u32_x86",
        "SiblingPair",
        "CountedGroup",
        "serial_add_each",
        "mix",
        "RhoWalk",
        "WalkPolicy",
        "rho_jumps_for",
        "jump_coefficient_bits",
        "joint_mul",
        "pick_word",
        "negmod",
        "any_key_equals",
        "RhoClasses",
        "PointClasses",
        "NegationClasses",
        "rho_canon",
        "rho_reference_walk",
        "WalkShape",
        "WalkTally",
        "LostHow",
        "WINDOW_WORD_OPS",
        "BRENT_WORD_OPS",
        "WalkEnd",
        "TunedWalker",
        "tuned_counters",
        "extra_walk_counters",
        "rho_walk_with",
        "rho_walk_with_policy",
        "RhoSetup",
        "TauOrbitCheck",
        "tau_naf",
        "tau_orbit_mul",
        "ladder_mul",
        "rho_search_from",
        "rho_search_from_partition_counted",
        "rho_search_from_with_partition_tally",
        "chained_jumps",
        "rho_reference_negation",
        "rho_cap",
    ];
    select(root, "src/cryptanalysis/ic_boundary.rs", &names,
        "use std::collections::{BTreeMap,HashMap};\nuse std::hash::{BuildHasherDefault,Hasher};\nuse std::time::Instant;\nuse num_bigint::BigUint;\nuse num_traits::ToPrimitive;\nuse rand::{Rng,SeedableRng};\nuse rand::rngs::StdRng;\nuse serde::{Serialize,Deserialize};\n",
        "contracts.rs");
    select(
        root,
        "src/cryptanalysis/residual_walk.rs",
        &["mul_mod", "pow_mod", "is_prime_u64"],
        "",
        "primality.rs",
    );
    select(
        root,
        "src/cryptanalysis/ecbench/canonical.rs",
        &["splitmix64"],
        "",
        "canonical.rs",
    );
    select(
        root,
        "src/binary_ecc/f2m.rs",
        &["IrreduciblePoly"],
        "",
        "binary_metadata.rs",
    );
}
