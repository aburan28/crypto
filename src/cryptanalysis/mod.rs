//! # Cryptanalysis — toolkit for analysing novel ciphers and hashes.
//!
//! This module gives security researchers a set of building blocks for
//! evaluating proposed symmetric primitives **before** they are deployed.
//! The intent is to make the kinds of analysis that used to require
//! ad-hoc Python scripts (DDT / LAT printouts, Walsh transforms, SAC
//! matrices, chi-squared distinguishers) into a single library that
//! plugs cleanly into a cipher's existing Rust implementation.
//!
//! ## What's included
//!
//! - [`sbox::Sbox`] — generic n-in / m-out S-box with the full modern
//!   distinguishing-table battery:
//!   [`Sbox::ddt`] (Differential Distribution Table),
//!   [`Sbox::lat`] (Linear Approximation Table),
//!   [`Sbox::bct`] (Boomerang Connectivity Table — Cid et al.,
//!   EUROCRYPT 2018),
//!   [`Sbox::dlct`] (Differential-Linear Connectivity Table —
//!   Bar-On et al., EUROCRYPT 2019),
//!   [`Sbox::truncated_ddt`] (Knudsen, FSE 1994),
//!   plus the derived metrics
//!   [`Sbox::differential_uniformity`],
//!   [`Sbox::max_differential_probability`],
//!   [`Sbox::max_linear_bias`],
//!   [`Sbox::nonlinearity`],
//!   [`Sbox::boomerang_uniformity`],
//!   [`Sbox::max_dlct_bias`],
//!   [`Sbox::is_balanced`],
//!   [`Sbox::is_bijective`],
//!   and [`Sbox::algebraic_degree`].
//!
//! - [`boolean`] — Boolean-function helpers: Walsh–Hadamard transform,
//!   algebraic normal form, algebraic degree.  These are the
//!   primitives the S-box analysis is layered on top of, exposed
//!   independently because designers of stream ciphers and
//!   non-table-based round functions often want them.
//!
//! - [`avalanche`] — diffusion measurements over arbitrary functions
//!   (`fn(&[u8]) -> Vec<u8>`).  Full avalanche matrix, Strict
//!   Avalanche Criterion (SAC) score, Bit-Independence Criterion
//!   (BIC) score.  Works on any function you can call from Rust —
//!   useful for end-to-end testing of your full cipher, not just
//!   individual components.
//!
//! - [`statistical`] — chi-squared, monobit, runs, and byte-frequency
//!   distinguishers over the output of an arbitrary cipher / hash /
//!   PRF.  These are the classic "is the output statistically
//!   distinguishable from random?" tests.
//!
//! ## How to use it
//!
//! 1. Wrap your S-box(es) in [`Sbox::new`] and call [`Sbox::report`]
//!    to get a one-page summary of differential / linear strength.
//! 2. For your full round function or full cipher, expose it as a
//!    closure `|input: &[u8]| -> Vec<u8>` and pass it to
//!    [`avalanche::full_avalanche`] or
//!    [`statistical::chi_squared_byte_test`].
//! 3. For a Boolean function (say, a tap from your nonlinear filter),
//!    convert it to a truth table (`Vec<u8>` of 0s/1s) and call
//!    [`boolean::walsh_hadamard`] or [`boolean::algebraic_degree`].
//!
//! ## What this is NOT
//!
//! - **Not a full automated trail-search engine.**  Searching for the
//!   best `r`-round differential trail in a cipher with state larger
//!   than ~16 bits is genuinely hard (MILP / SAT).  We give you the
//!   per-round building blocks (DDT, LAT) so you can plug them into
//!   your own search; we do not ship a CP/SAT/MILP backend.
//! - **Not a substitute for academic peer review.**  Passing every
//!   test in this module does NOT mean a cipher is secure.  Lots of
//!   broken ciphers had clean DDT/LAT and high SAC scores.  These
//!   tools are necessary, not sufficient.
//! - **Not constant-time.**  This module is *analytical*, not
//!   operational — it is meant to be run on a designer's workstation
//!   against a candidate cipher, not on a production server.  The
//!   code uses `Vec` allocations and `match`-based dispatch
//!   throughout.
//!
//! ## Example: analyse a 4-bit S-box
//!
//! ```
//! use crypto_lib::cryptanalysis::sbox::Sbox;
//!
//! // Serpent S0 — Anderson/Biham/Knudsen 1998.
//! let s0 = Sbox::new(4, 4, vec![3, 8, 15, 1, 10, 6, 5, 11, 14, 13, 4, 2, 7, 0, 9, 12]).unwrap();
//!
//! assert!(s0.is_bijective());
//! assert!(s0.is_balanced());
//! // Serpent's S-boxes have differential uniformity 4 (i.e. max DDT entry = 4).
//! assert_eq!(s0.differential_uniformity(), 4);
//! // ... and max DP = 4/16 = 0.25.
//! assert!((s0.max_differential_probability() - 0.25).abs() < 1e-9);
//! ```

pub mod aes;
pub mod ai_schoof;
pub mod algebra_cache;
pub mod aps_hybrid;
pub mod aps_pair_root_join;
pub mod aps_receipts;
pub mod aps_rr_divisor;
pub mod aps_rr_native;
pub mod aps_single_relation;
pub mod aut_folded_rho;
pub mod auto_attack;
pub mod aux_tower_solver;
pub mod avalanche;
pub mod b_seed_profile;
pub mod b_weak_class_battery;
pub mod bielliptic_quartic;
pub mod biext_k2;
pub mod binary_field_basis;
pub mod binary_hyperelliptic_index_calculus;
pub mod binary_isogeny;
pub mod binary_root_trace;
pub mod binary_semaev;
pub mod binary_semaev_chain_sat;
pub mod binary_semaev_s4;
pub mod binary_small_x;
pub mod binary_torsion_walk;
pub mod binary_velu;
pub mod bipartite_2lp_directleaf_streamed_ic;
pub mod bitop_tally;
pub mod bitops;
pub mod bleichenbacher;
pub mod boolean;
pub mod boomerang;
pub mod bsgs_fast;
pub mod canonical_lift;
pub mod certicom131_symlp;
pub mod certicom_dlp;
pub mod certicom_dlp_cli;
pub mod cga_hnc;
pub mod chain_pivot_rules;
pub mod chain_trace;
pub mod chained_transfer;
pub mod challenge_ladder;
pub mod cheon_attack;
pub mod cheon_counted;
pub mod cipher_registry;
pub mod class_number_estimate;
pub mod closure_checkpoint;
pub mod cm_canonical_lift;
pub mod coleman_integration;
pub mod coordinate_descent;
pub mod coordinate_quotients;
pub mod coordinate_search;
pub mod coupled_divisors;
pub mod coupled_divisors_bench;
pub mod cover_catalog;
pub mod crossbred;
pub mod curve25519_ic;
pub mod curve25519_wide;
pub mod curve_catalog;
pub mod curve_construction;
pub mod curve_id;
pub mod curve_traits;
pub mod cyclotomic_factor_base;
pub mod d4_weighted_s5;
pub mod degree_reduction;
pub mod degree_reduction_anf;
pub mod delta_method;
pub mod descent_algebraic;
pub mod descent_expansion;
pub mod descent_lowgamma;
pub mod descent_treewidth;
pub mod diem_descent;
pub mod diem_kgrow;
pub mod diem_kgrow_linelog;
pub mod diem_kgrow_semaev;
pub mod diem_quartic;
pub mod ec_ic_graph;
pub mod ec_index_calculus;
pub mod ec_index_calculus_curves;
pub mod ec_index_calculus_j0;
pub mod ec_trapdoor;
pub mod ecbench;
pub mod ecbench_large_prime;
pub mod ecc2k130_guard;
#[cfg(unix)]
pub mod ecc2k130_merge;
pub mod ecc2k130_pyjson;
pub mod ecc2k130_status;
pub mod ecdlp_challenges;
pub mod ecdlp_nist;
pub mod ecdlp_variants;
pub mod ecdsa_audit;
pub mod ecm;
pub mod eds_mov;
pub mod eds_net;
pub mod elliptic_net_lhalf;
pub mod eds_residue;
pub mod eds_tate;
pub mod efd_representations;
pub mod endo_rho;
pub mod exact_modular_matrix;
pub mod exotic_fp_smoothness_pure_ic;
pub mod ext_curve;
pub mod f4_fp;
pub mod f4_fp_tower;
pub mod f4_fp_tower_radix;
pub mod f4_fp_tower_rootslope;
pub mod f4_gf2;
pub mod f4_refutation_cone_pkm_ic;
pub mod f4_tower_generic;
pub mod f6_wide_geometry;
pub mod fes_gpu;
pub mod ffd_fp;
pub mod ffd_harness;
pub mod fghr_full;
pub mod fghr_line;
pub mod fght_snfs;
pub mod fp_backend;
pub mod fp_backend_ifma;
pub(crate) mod fx_hash;
pub mod gaudry_cubic;
pub mod gaudry_quartic;
pub mod gaudry_quartic_bin;
pub mod gaudry_quartic_bin_wide;
pub mod gaudry_quartic_d4;
pub mod genus2_fp;
pub mod gf2_elim;
pub mod gf3m;
pub mod ghs_class_coverage;
pub mod ghs_descent;
pub mod ghs_full_attack;
pub mod ghs_generalized;
pub mod ghs_ic;
pub mod ghs_quadratic;
pub mod ghs_screen;
pub mod ghs_smooth;
pub mod ghs_transport;
pub mod gls_fp2;
pub mod glv_gaudry;
pub mod glv_invariant_base;
pub mod glv_invariant_experiments;
pub mod gpu_offload;
pub mod gpu_rootfind;
pub mod groebner_cache;
pub mod groebner_f4;
pub mod group_op_count;
pub mod growing_arity;
pub mod hash_attacks;
pub mod hashed_ecdl;
pub mod quartic_diem_solver;
pub mod trace_zero_linearized;
pub mod trace_zero_point_chain;
pub mod trace_zero_relations;
pub mod trace_zero_subspace_relations;
mod trace_zero_word_field;
pub mod transfer_closure;
pub mod transfer_frontier;
/// Toy index calculus with tensor-contraction relation finding
/// (`crates/ecdl-tensor-ic`, Rust port of the Go `ecdltensor` prototype).
pub use ecdl_tensor_ic as tensor_ic;
pub mod binary_factored_wide;
pub mod binary_radical_root;
pub mod cado_bwc_io;
pub mod dreg_forecast;
pub mod dreg_prior_table;
pub(crate) mod fast_mu4;
pub mod fp_gemm;
pub mod genus_ladder;
pub mod genus_ladder_fastgroup;
pub mod genus_ladder_harvest;
pub mod genus_ladder_sieve;
pub mod hec_dlp;
mod hec_two_large_prime_graph;
pub mod hilbert_class_poly;
pub mod hky_closure_io;
pub mod hky_fp_tower;
pub mod hky_fp_tower_fast;
pub mod hky_fp_tower_fast2;
pub mod hnp_ecdsa;
pub mod hwcost;
pub mod hyperelliptic_ic_bench;
pub mod hyperelliptic_index_calculus;
pub mod hyperelliptic_word;
pub mod ic_boundary;
pub mod ic_coordinate_degree;
pub mod ic_corpus;
pub mod ic_descent_degrees;
pub mod ic_engine;
pub mod ic_framework;
pub mod ic_matrix_fiber_slope_tree;
pub mod ic_measurement;
pub mod ic_oracle_pricing;
pub mod ic_progress;
pub mod ic_run;
pub mod ic_wide;
pub mod identity_certificate;
pub mod inherited_f4;
pub mod invalid_curve_attack;
pub mod isogeny_class_search;
pub mod isogeny_degree_search;
pub mod isogeny_eval;
pub mod isogeny_walk;
pub mod j0_twists;
pub mod jacobian_transfer;
pub mod joux_vitse;
pub mod joux_vitse_edwards;
pub mod jv_action_operator;
pub mod jv_anchored_descent;
pub mod jv_bitops;
pub mod jv_cover;
pub mod jv_forced_divisor;
pub mod jv_forced_divisor_unit;
pub mod jv_forced_graph;
pub mod jv_isogeny_walk;
pub mod jv_nagao_template;
pub mod jv_nagao_template_solver;
pub mod jv_quartic;
pub mod jv_quintic;
pub mod jv_quintic_edwards;
pub mod jv_rho_strong;
pub mod jv_sieve;
pub mod jv_sieve_fast_m9;
pub mod jv_signed_matroid_graph;
pub mod jv_sparse_markowitz;
pub mod jv_trace_replay;
pub mod k163_endpoint_cost;
pub mod k163_isogeny_admission;
pub mod klein_v4;
pub mod koblitz_bench;
pub mod koblitz_big;
pub mod koblitz_factor_base_search;
pub mod koblitz_fast;
pub mod koblitz_fast_arith;
pub mod koblitz_greedy_base;
pub mod koblitz_greedy_sampled;
pub mod koblitz_groebner;
pub mod koblitz_ic_leads;
pub mod koblitz_index_calculus;
pub mod koblitz_isogeny_cost;
pub mod koblitz_large_prime;
pub mod koblitz_log_store;
pub mod koblitz_pdp_phase_a;
pub mod koblitz_relation_solver;
pub mod koblitz_rotated_chain;
pub mod koblitz_sixsum_extract;
pub mod koblitz_sparse_la;
pub mod koblitz_strong_rho;
pub mod koblitz_sym_s4;
pub mod koblitz_symmetrised;
pub mod koblitz_wide;
pub mod large_prime_filter;
pub mod large_prime_graph;
pub mod lattice;
pub mod legacy_curve_attacks;
pub mod line_oracle;
pub mod line_s4_oracle;
pub mod lopsided_thin_product;
pub mod m31_p256_resultant_multiradix_ic;
pub mod m4gb_oracle;
pub mod macaulay_profile;
pub mod macaulay_tails;
pub mod matmul_exponent;
pub mod matrix_f5_f2;
pub mod mazur_tate_sigma;
pub mod md5_chosen_prefix;
pub mod md5_differential;
pub mod md5_hashclash_ffi;
pub mod ml_dsa_fault;
pub mod ml_dsa_leakage;
pub mod ml_kem_pco;
pub mod ml_rho_walks;
pub mod mlwe;
pub mod modular_polynomial;
pub mod mov_attack;
pub mod mq_fes;
pub mod mq_monica;
pub mod native_signed_mitm;
pub mod nist_cover_quartic;
pub mod nist_seed_provenance;
pub mod nonanom_formal_log;
pub mod ntt_multiradix_resultant_weighted_cone_ic;
pub mod orbit_homology;
pub mod orbit_pair_table;
pub mod order_free_hyperelliptic_ic;
pub mod p192_cm_norm_sieve;
pub mod p192_cm_relation_search;
pub mod p192_interval_bsgs;
pub mod p192_isogeny_tower;
pub mod p192_native;
pub mod p192_singular_recovery;
pub mod p224_hypotheses;
pub mod p256_attacks;
pub mod p256_backdoor_map;
pub mod p256_bitbox_factor_base;
pub mod p256_cuberoot_pure_ic;
pub mod p256_dickson_factor_base;
pub mod p256_isogeny_campaign;
pub mod p256_isogeny_cover;
pub mod p256_isogeny_task;
pub mod p256_isogeny_walk;
pub mod p256_structural;
pub mod p256_trapdoor_round2;
pub mod p256_trapdoor_round3;
pub mod pair_table_relations;
pub mod partial_enlargement;
pub mod pc_degree_avg;
pub mod pc_degree_harness;
pub mod pdp_split;
pub mod pdp_split_fp;
pub mod petit_quisquater;
pub mod pkm_criterion;
pub mod pkm_smooth_tower;
pub mod plane_curve_geometry;
pub mod plane_curve_sparse;
pub mod plane_quartic_pic;
pub mod plane_quartic_pic64;
pub mod plane_quartic_transfer;
pub mod pohlig_hellman;
pub mod pollard_collab;
pub mod pollard_rho;
pub mod polynomial_reuse;
pub mod pq_descent;
pub mod pq_descent_symbolic;
pub mod pq_f4_f2;
pub mod pq_groebner_f2;
pub mod pq_sparse_la;
pub mod pq_wiedemann;
pub mod pq_xl;
pub mod prepared_control_archive;
pub mod prepared_sat_control;
pub mod preprocessing_rho;
pub mod prime_factor_base_controls;
pub mod prime_fast;
pub mod prime_field_smt;
pub mod prime_orbit_index_calculus;
pub mod prime_radical_root;
pub mod prime_root_trace;
pub mod prime_signed_mitm;
pub mod prime_small_x;
pub mod prime_summation_roots;
pub mod prime_swu_sym;
pub mod q_curve;
pub mod quantum_estimator;
pub mod quartic_folds;
pub mod quartic_ladder;
pub mod quasi_subfield;
pub mod recursive_descent;
pub mod relation_yield_pruning;
pub mod research_bench;
pub mod residual_walk;
pub mod rr_laurent_tower;
pub mod sat;
pub mod sbox;
pub mod secg_small_x;
pub mod secg_standards;
pub mod sect113r1_audit;
pub mod seed_grind_trapdoor;
pub mod semaev_corpus;
pub mod semaev_decomp;
pub mod semaev_field_profile;
pub mod semaev_higher;
pub mod semaev_leading_form;
pub mod semaev_linear;
pub mod semaev_prime_poly;
pub mod semaev_projection;
pub mod semaev_s3_cost;
pub mod semaev_sat;
pub mod semaev_selector;
pub mod sha1_differential;
pub mod shared_macaulay;
pub mod shor;
pub mod sig_fp_tower;
pub mod signal_ratchet;
pub mod signature_corpus;
pub mod six_class_rho;
pub mod smith_canonical;
pub mod smith_elliptic_walk;
pub mod smith_isogeny;
pub mod smith_isogeny_divisor_map;
pub mod smith_kernel_coverage;
pub mod smith_prop24;
pub mod smith_route_s;
pub mod smith_trigonal;
pub mod smt_oracle;
pub mod solinas_correlations;
pub mod sparse_macaulay;
pub mod statistical;
pub mod subfield_fp3;
pub mod symmetrized_semaev;
pub mod t2_rootfind;
pub mod three_leads;
pub mod three_leads_followup;
pub mod tls12_kdf;
pub mod tls13_kdf;
pub mod twist24_rep;
pub mod twist24_shortfall;
pub mod two_rank_null;
pub mod two_sylow_search;
pub mod uncollapsed_rr_norm;
pub mod vieta_coset;
pub mod visual_demos;
pub mod visualize;
pub mod volcano;
pub mod wdsat_oracle;
pub mod weil_charts;
pub mod wide_gf2m;
pub mod wide_groebner;
pub mod wide_sixsum;
pub mod zero_dim_la;

pub use aut_folded_rho::{
    apply_aut, aut_folded_rho_dlp, canonical_form, AutElt, FoldedRhoOptions, FoldedRhoSolution,
    J0CurveAut,
};
pub use avalanche::{bit_independence_score, full_avalanche, sac_score, AvalancheReport};
pub use bleichenbacher::{
    bias_magnitude, bleichenbacher_direct, signature_to_sample, BleichenbacherPeak,
    BleichenbacherSample,
};
pub use boolean::{algebraic_degree, anf_coefficients, walsh_hadamard};
pub use boomerang::{
    boomerang_distinguisher, boomerang_trail_search, differential_trail_search, rectangle_attack,
    sandwich_distinguisher, BlockCipher, BoomerangResult, BoomerangTrailPair, DifferentialTrail,
    RectangleResult, SandwichResult, SpnTrailModel, ToySpn,
};
pub use canonical_lift::{
    find_anomalous_curve, hensel_lift_point, smart_attack_anomalous, ZpCurve, ZpInt, ZpPoint,
};
pub use ec_index_calculus::{
    build_factor_base, ec_index_calculus_dlp, find_one_relation, find_roots_fp,
    gaussian_eliminate_mod_n, gaussian_eliminate_mod_n_particular, pollard_rho_ecdlp, semaev_s3,
    semaev_s3_in_x3, semaev_s4_in_x4, sqrt_mod_p, FactorBaseEntry, ModNSolution, Relation,
};
pub use ec_index_calculus_j0::{
    build_eisenstein_factor_base, eisenstein_smooth_ic_dlp, j0_index_calculus_dlp,
};
pub use ecdlp_variants::{
    bsgs_average_case, bsgs_interleaving, bsgs_interleaving_block, bsgs_interleaving_negation,
    bsgs_negation, bsgs_textbook, demo_group_mid, demo_group_small, gaudry_schost,
    gaudry_schost_montgomery, gaudry_schost_negation, grumpy_giants, grumpy_giants_block,
    grumpy_giants_negation, DlpSolution, EcGroup, GaudrySchostOptions,
};
pub use ecdsa_audit::{
    audit_ecdsa_transcript, quick_bias_score, AuditOptions, AuditResult, EcdsaSample,
};
pub use hnp_ecdsa::{
    hnp_recover_key, hnp_recover_key_with_reduction, BiasedSignature, HnpReduction,
};
pub use j0_twists::{
    enumerate_twists, factorise_small, format_twist_table, max_prime_factor, naive_point_count,
    primitive_root, twist_coefficients, TwistInfo,
};
pub use koblitz_bench::{
    bench_instance, ffd_summary, format_ffd_table, format_oracle_table, format_system_table,
    max_m_within_budget, n_vars_for, profile_system, subspace_ladder, sweep_ffd, sweep_systems,
    FfdSummary, InstanceBench, OracleRun, SystemProfile,
};
pub use koblitz_groebner::{
    build_decomposition_system, first_fall_degree, macaulay_profile, matrix_f4_f2,
    matrix_f4_f2_counted, solve_boolean_system, solve_boolean_system_filtered, sym_semaev_s3,
    DecompositionSystem, FieldStructure, MacaulayProfile, SolveOptions, SolveStats, SolverEngine,
    SymElement,
};
pub use koblitz_index_calculus::{
    all_factors_of_x_n_minus_1, available_subspace_dimensions,
    build_explicit_frobenius_orbit_factor_base, build_frobenius_factor_base,
    build_frobenius_factor_base_from_divisor, build_frobenius_union_factor_base,
    build_subgroup_orbit_factor_base, cyclotomic_cosets, enumerate_decompose, factor_x_n_minus_1,
    find_irreducible, find_irreducible_sparse, frobenius_eigenvalue, frobenius_eigenvalue_q,
    groebner_decompose, individual_log, individual_log_with_pair_table, invariant_factors,
    invariant_subspace_basis, is_irreducible_f2, koblitz_index_calculus_dlp,
    koblitz_index_calculus_dlp_with_factor_base,
    koblitz_index_calculus_dlp_with_factor_base_and_progress, koblitz_point_count,
    koblitz_signed_frobenius_rho_reference, koblitz_signed_frobenius_rho_with_progress,
    koblitz_speedup_model, linearised_kernel, linearised_kernel_basis, order_of_2_mod_n,
    pack_point, point_key, points_with_x, probe_scalar, q_linearised_kernel_basis,
    restrict_factor_base_to_orbits, sat_decompose, saturate_factor_base_two_torsion,
    solve_factor_base_logs, solve_factor_base_logs_from_relations, span_f2, subfield_group_order,
    subspace_basis_for_divisor, subspace_basis_for_factors, top_factor_indices,
    verify_collected_relation, CollectedRelation, CollectionReport, DecompositionStrategy,
    FactorBaseDomain, FactorBaseLogSolver, FactorBaseLogTable, FrobeniusFactorBase,
    IndividualLogReport, IndividualLogSolver, KoblitzCurve, KoblitzIcEvent, KoblitzIcOptions,
    KoblitzIcReport, KoblitzRankRecord, KoblitzRelation, KoblitzRelationAttemptDisposition,
    KoblitzRelationAttemptRecord, KoblitzSignedRhoCharges, KoblitzSignedRhoEvent,
    KoblitzSignedRhoOptions, KoblitzSignedRhoReport, KoblitzSpeedup, LinearAlgebra, LogTableReport,
    PairSumTable, RelationCollector, RelationWorkUnit, SatDecompositionOptions,
    SatDecompositionStats, MAX_SUBFIELD_DEGREE, PRECOMPUTE_BATCH_TRIALS,
};
pub use koblitz_sparse_la::{
    block_lanczos_solve, block_wiedemann_kernel, filter_relations, solve_sparse_system,
    BlockLanczosOptions, BlockLanczosReport, BlockWiedemannOptions, BlockWiedemannReport,
    CsrMatrix, FilterOptions, FilterReport, FilterStrategy, FilteredSystem, ModWord,
    SparseCoreSolver, SparseRow, SparseRows, SparseSolveOptions, SparseSolveOutcome,
    SparseSolveReport, SpmvBackend, SpmvOptions, Wide, WideModulus, WordWidth, U128, U192, U256,
};
pub use lattice::{bkz_reduce, lll_reduce};
pub use legacy_curve_attacks::{
    bounded_bsgs_binary, bounded_bsgs_prime, legacy_curve_attack_report,
    run_legacy_curve_attack_demos, BoundedDlpSolution, LegacyCurveAttackDemo,
};
pub use pollard_rho::{
    pollard_rho_dlp, pollard_rho_dlp_zp, pollard_rho_dlp_zp_multi, pollard_rho_dp_dlp_zp,
    pollard_rho_dp_dlp_zp_multi, DpRhoOptions, RhoOptions, RhoSolution,
};
pub use preprocessing_rho::{
    build_preprocessing_table, expected_online_cost, online_solve, preprocessing_rho_dlp,
    PreprocessingOptions, PreprocessingTable,
};
pub use sbox::{Sbox, SboxReport};
pub use sha1_differential::{
    estimate_differential, find_near_collision, round_function_truth_table, sha1, sha1_avalanche,
    sha1_compress, DifferentialEstimate, NearCollision,
};
pub use shor::{shor_factor, shor_order_find};
pub use signature_corpus::{
    CorpusAnalyzer, CorpusReport, Finding, ReportRow, Severity, SignatureRecord,
};
pub use statistical::{chi_squared_byte_test, monobit_test, runs_test, ChiSquaredReport};
