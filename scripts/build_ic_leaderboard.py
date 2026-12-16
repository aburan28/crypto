#!/usr/bin/env python3
"""Build the index-calculus leaderboard from frozen evidence.

    python3 scripts/build_ic_leaderboard.py                 # write the three outputs
    python3 scripts/build_ic_leaderboard.py --check         # fail if any is stale
    python3 scripts/build_ic_leaderboard.py --artifact P    # also a publishable copy
    python3 scripts/build_ic_leaderboard.py --refresh-p192-round72  # scoped component only
    python3 scripts/build_ic_leaderboard.py --check-p192-round72    # scoped rendering check

Outputs, all derived and never measured here:

- docs/ic/leaderboard.json    the rows, with the SHA-256 of every source file
- docs/ic/LEADERBOARD.md      the same tables in Markdown
- docs/ic-leaderboard.html    the page

The board has no single unit.  It is three tables (A, B, C), each priced in
its own unit against its own reference and floor, and the outputs state
those at the head of each table; see FAMILIES.

Every curve is named by its ICV1 slug (docs/curves/ICV1.md) through the
curve registry.  Every number is read from a frozen file named in
`SOURCES`; operation exponents are log2 of frozen total GAE counts.  The
other arithmetic averages recorded repetitions, divides operations by
sqrt(r) to express S, and takes a phase's share of its row's total.
"""
from __future__ import annotations

import argparse
import difflib
import hashlib
import html
import json
import math
import re
import statistics
import subprocess
import sys
from itertools import islice
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import curve_id as cid  # noqa: E402
import validation_gate as gate  # noqa: E402

REPO = cid.REPO
OUT_JSON = REPO / "docs/ic/leaderboard.json"
OUT_MD = REPO / "docs/ic/LEADERBOARD.md"
OUT_HTML = REPO / "docs/ic-leaderboard.html"

# The ledger section the page is current through (AGENTS.md §7b).  A round
# that adds a later section must update the page, or confirm that the round
# changes nothing on it, and then raise this number; `--check` fails until it
# does, because it cannot otherwise see evidence the builder does not read.
LEDGER = "research/notes/index-calculus/RESEARCH_IC_BOUNDARY_LEDGER.md"
LEDGER_COVERED_THROUGH = 24

SOURCES = {
    "p192_basefield_component": "research/p192_fp5_velu_20261129/basefield/local-20261129-a/result.json",
    "p192_basefield_replay": "research/p192_fp5_velu_20261129/replay/runs/local-20261129-a/result.json",
    "p192_basefield_pari": "research/p192_fp5_velu_20261129/pari/runs/local-20261129-a/result.json",
    "p192_external_matrix": "research/p192_fp5_velu_20261129/external/runs/local-20261130-a/result.json",
    "p192_external_audit": "research/p192_fp5_velu_20261129/external/AUDIT.json",
    "p192_resultant_matrix": "research/p192_fp5_velu_20261129/resultant/runs/local-20261130-a/result.json",
    "p192_resultant_audit": "research/p192_fp5_velu_20261129/resultant/AUDIT.json",
    "p192_round72_timing": "research/p192_round72_tail_multipoint_20261130/publication/timing.json",
    "p192_round72_scope": "research/p192_round72_tail_multipoint_20261130/publication/SCOPE.json",
    "p192_round72_audit": "research/p192_round72_tail_multipoint_20261130/publication/AUDIT.json",
    "relation_identity_component": "research/relation_degree_trace_20261115/native-identity-20261117/report-01/audit.json",
    "n83_basis_cold": "research/n83_basis_setup_20261015/reports/run-20261015T1842Z/native_statistics.json",
    "n83_basis_final": "research/n83_basis_setup_20261015/reports/final-20261016/native_final.json",
    "round5": "docs/ic/runs/ic-boundary-ledger-round5-2026-09-22.json",
    "matched_rho": "research/ic_rho_reference_20260923/reprice/ic-boundary-ledger-round5-2026-09-22.json",
    "matched_rho_analysis": "research/ic_rho_reference_20260923/analysis.json",
    "progress_timeline": "docs/ic/progress-timeline.json",
    "native_tournament26": "research/ic_candidate_tournament_20260915/runs/round-0026/measurements.json",
    "koblitz_s20": "research/ic_exponent_20260926/analysis.json",
    "koblitz_s21": "research/ic_constructions_20260926/analysis.json",
    "koblitz_s22": "research/ic_descent_20260930/analysis-isolated.json",
    "koblitz_s23": "research/ic_single_target_20260930/analysis.json",
    "koblitz_rule_v7": "research/ic_tool_program/rule/v7/analysis.json",
    "koblitz_rule_v9": "research/ic_tool_program/rule/v9/analysis.json",
    "oracles": "docs/ic/runs/ic-oracle-pricing-lifted-2026-09-21.json",
    "n37_rank_columns": "research/ecbench_n37_rank_columns_20261004/RESULT.json",
    "n37_k8_k16": "research/ecbench_n37_k8_k16_20261004/DECISION.json",
    "n37_online_ir": "research/ecbench_n37_online_ir_20261004/DECISION.json",
    "n37_online_k8_claim": "research/ecbench_n37_online_ir_20261004/candidate_claims/ic-k8-0.json",
    "n37_online_k16_claim": "research/ecbench_n37_online_ir_20261004/candidate_claims/ic-k16-0.json",
    "n37_native_wall": "research/ecbench_n37_native_online_wall_20261004/DECISION.json",
    "n37_native_wall_evidence": "research/ecbench_n37_native_online_wall_20261004/EVIDENCE.json",
    "f6_small_cold_rows": "research/f6_ic_geometric_closure_20261003/small_cold/measurements.jsonl",
    "f6_small_cold_replay": "research/f6_ic_geometric_closure_20261003/small_cold/replay-certificate.json",
    "f6_ecbench_ladder": "research/f6_ic_ecbench_ladder_20261005/ANALYSIS.json",
    "f4_f5_f6_cross_family": "research/f4_f5_f6_cross_family_20261011/ANALYSIS.json",
    "frontier_establishment": "research/ecbench_e2e_frontier_20261031/establishment/certificate.json",
    "pfdr_other_families": "research/pfdr_other_families_20261101/results/analysis-main.json",
    "pfdr_other_families_readme": "research/pfdr_other_families_20261101/README.md",
    "n83_fourbyte_pair_plain_fp2": "research/n83_fourbyte_pair_20261027/runs/plain_fp2/independent_replay.json",
    "n83_fourbyte_pair_fp2_plain": "research/n83_fourbyte_pair_20261027/runs/fp2_plain/independent_replay.json",
    "n83_fourbyte_pair_readme": "research/n83_fourbyte_pair_20261027/README.md",
    "n83_image_closed_degree2": "research/n83_image_closed_degree2_20261101/ASSESSMENT.json",
    "n83_image_closed_degree2_readme": "research/n83_image_closed_degree2_20261101/README.md",
    "n41_n53_counted": "research/ecbench_n41_n53_shared_rank_20261005/DECISION.json",
    "conductor_gap_counts": "research/ecbench_conductor_gap_20261012/analysis.json",
    "f4_fp_ic_effect": "research/f4_fp_ic_effect_20261018/summary.json",
    "f4_fp_ic_main": "research/f4_fp_ic_effect_20261018/reports/run-20261018T1548Z/raw/dlp_main.json",
    "f4_fp_ic_new": "research/f4_fp_ic_effect_20261018/reports/run-20261018T1548Z/raw/dlp_new.json",
    "la_engines": "research/la_engines_20261014/summary.json",
    "glv_k4": "research/glv_k4_pipeline_d4_20261017/summary.json",
    "glv_gls": "research/glv_gls_v4_20261018/summary.json",
    "glv_e31": "research/e31_chain_solve_20261024/summary.json",
    "glv_e27": "experiments/32_walk_karatsuba/summary.json",
    "glv_e30": "experiments/35_invariants_lite/summary.json",
    "glv_e32": "experiments/36_handover_ladder/summary.json",
    "glv_e33": "experiments/37_solver_b_pivot_count/summary.json",
    "glv_e34": "experiments/38_twist24_cheap_rep/summary.json",
    "glv_e40": "experiments/47_macaulay_entries/summary.json",
    "glv_e41": "experiments/48_twist24_shortfall/summary.json",
    "glv_e39": "experiments/46_pivot_rules_confirm3/summary.json",
    "lazy_members": "research/ecbench_lazy_orbit_members_20261018/figures/ratios.json",
    "generator_orbit": "research/ecbench_generator_orbit_20261022/figures/summary.json",
    "jv_cover_sparse_fglm": "research/jv_cover_sparse_fglm_20261018/summary.json",
    "lazy_columns2": "research/ecbench_lazy_columns2_20261018/figures/ratios.json",
    "postgb_linear_stage": "research/postgb_linear_stage_20261026/analysis/summary.json",
    "ic_cover_weakclass": "research/ic_cover_weakclass_20261023/summary.json",
    "ic_cover_weakclass_rho_neg": "research/ic_cover_weakclass_20261023/validation/rho-neg.json",
    "jv_sieve_line_vs_rho": "research/jv_sieve_line_vs_rho_20261103/fit.json",
    "k1_pt_lgrow": "research/ml_cryptanalysis_pt_lgrow_k1_20261114/summary.json",
    "tableb_ksum": "research/ic_tableb_ksum_20261115/summary.json",
    "tableb_binary_ksum": "research/ic_tableb_binary_ksum_20261115/summary.json",
    "ksum_prune": "research/ic_ksum_prune_20261115/summary.json",
    "tableb_fewcol": "research/ic_tableb_fewcol_20261118/summary.json",
    "tableb_sib": "research/ic_tableb_sib_20261119/summary.json",
    "tableb_sib_ablation": "research/ic_tableb_sib_20261119/ablation/summary.json",
    "d4_char2_m12": "research/ic_d4_char2_lever_20261023/results/table-m12.tsv",
    "d4_char2_m14": "research/ic_d4_char2_lever_20261023/results/table-m14.tsv",
    "d4_char2_cmp_m12": "research/ic_d4_char2_lever_20261023/results/cmp-m12-ic-base__ic-lever.json",
    "d4_char2_cmp_m14": "research/ic_d4_char2_lever_20261023/results/cmp-m14-ic-base__ic-lever.json",
    "ic_m2_linear_ladder": "research/ic_m2_linear_ladder_20261024/fit.json",
    "pair_table_setup": "research/ic_oracle_setup_blocked_20261020/RESULT.json",
    "aimed_gather": "research/ic_aimed_gather_20261023/aa2_20261029/summary.json",
    "aimed_gather_first": "research/ic_aimed_gather_20261023/summary.json",
    "aimed_gather_corrected": "research/ic_aimed_gather_20261023/aa2_20261029/summary-corrected.json",
    "quartic_tagged_p13": "research/twist_index_calculus_20261020/quartic_twist_pair_tagged_direct_p13_v1.json",
    "quartic_tagged_p37": "research/twist_index_calculus_20261020/quartic_twist_pair_tagged_direct_p37_v1.json",
    "quartic_tagged_p13_aa": "research/twist_index_calculus_20261020/quartic_twist_pair_tagged_direct_p13_aa_v1.json",
    "quartic_tagged_p37_aa": "research/twist_index_calculus_20261020/quartic_twist_pair_tagged_direct_p37_aa_v1.json",
    "quartic_dense_p13": "research/twist_index_calculus_20261020/quartic_twist_2d_dense_p13_v1.json",
    "quartic_dense_p37": "research/twist_index_calculus_20261020/quartic_twist_2d_dense_p37_v1.json",
    "quartic_dense_p13_aa": "research/twist_index_calculus_20261020/quartic_twist_2d_dense_p13_aa_v1.json",
    "quartic_dense_p37_aa": "research/twist_index_calculus_20261020/quartic_twist_2d_dense_p37_aa_v1.json",
    "quartic_dense_p13_audit": "research/twist_index_calculus_20261020/quartic_twist_2d_dense_p13_native_audit_v1.json",
    "quartic_dense_p37_audit": "research/twist_index_calculus_20261020/quartic_twist_2d_dense_p37_native_audit_v1.json",
    "quartic_dense_p13_prior": "research/twist_index_calculus_20261020/quartic_twist_2d_p13_v1.json",
    "quartic_dense_p37_prior": "research/twist_index_calculus_20261020/quartic_twist_2d_p37_v1.json",
    "quartic_dense_tagged_p37": "research/twist_index_calculus_20261020/quartic_twist_2d_dense_tagged_p37_v2.json",
    "quartic_dense_tagged_p37_aa": "research/twist_index_calculus_20261020/quartic_twist_2d_dense_tagged_p37_aa_v2.json",
    "quartic_dense_tagged_p37_audit": "research/twist_index_calculus_20261020/quartic_twist_2d_dense_tagged_p37_native_audit_v2.json",
    "quartic_dense_tagged_p37_previous": "research/twist_index_calculus_20261020/quartic_twist_2d_dense_tagged_p37_v1.json",
    "quartic_poly_k123": "research/twist_index_calculus_20261020/quartic_twist_mixed_polynomial_ic_p37_v3.json",
    "quartic_poly_k123_audit": "research/twist_index_calculus_20261020/quartic_twist_mixed_polynomial_ic_audit_p37_v3.json",
    "quartic_poly_k12": "research/twist_index_calculus_20261020/quartic_twist_mixed_polynomial_ic_k12_p37_v1.json",
    "quartic_poly_k12_aa": "research/twist_index_calculus_20261020/quartic_twist_mixed_polynomial_ic_k12_p37_aa_v1.json",
    "quartic_poly_k12_audit": "research/twist_index_calculus_20261020/quartic_twist_mixed_polynomial_ic_k12_audit_p37_v1.json",
    "quartic_poly_k1": "research/twist_index_calculus_20261020/quartic_twist_mixed_polynomial_ic_k1_p37_v1.json",
    "quartic_poly_k1_aa": "research/twist_index_calculus_20261020/quartic_twist_mixed_polynomial_ic_k1_p37_aa_v1.json",
    "quartic_poly_k1_audit": "research/twist_index_calculus_20261020/quartic_twist_mixed_polynomial_ic_k1_audit_p37_v1.json",
    "quartic_thin_validation": "research/twist_index_calculus_20261020/K1_THIN_NATIVE_VALIDATION.json",
    "quartic_peeled_reuse": "research/twist_index_calculus_20261020/K1_PEELED_ORBIT_REUSE_v1.json",
    "planner_validation": "research/ic_planner_validation_20261020/analysis/summary.json",
    "bitop_ladder": "research/bitop_ladder_20261019/summary.json",
    "hec_bitop": "research/hec_bitop_20261020/analysis/analysis.json",
    "hec_round7_rows": "experiments/hyperelliptic_sparse_solve_r7/fbwalk_rows.json",
    "hec_round7_fits": "experiments/hyperelliptic_sparse_solve_r7/fits.json",
    "s5_c4_component": "research/s5_plain_c4_options_20261019/raw/summary_r13.json",
    "pkm_symmetric_component": "research/pkm_symmetric_lead1_20261026/rows_m4_uncontended.jsonl",
    "mt_fieldops_component": "research/mt_fieldops_v5_20261112/results/holdout/summary.json",
    "genus4_followup": "research/genus4_followup_20261118/analysis.json",
    "genus4_followup_sens": "research/genus4_followup_20261118/sensitivity.json",
    "genus4_followup_curves": "research/genus4_followup_20261118/per_curve.json",
    "genus4_prime_order": "research/genus4_prime_order_20261118/analysis.json",
    "fes_then_batched": "research/fes_then_batched_20261112/validation/headline.json",
    "fes_then_batched_readme": "research/fes_then_batched_20261112/README.md",
    "gpu_fes_e2e": "research/ic_gpu_e2e_20261113/results.json",
    "gpu_fes_e2e_report": "research/ic_gpu_e2e_20261113/REPORT.md",
    "gpu_kernel_round1": "research/ic_gpu_measure_20261112/results.json",
    "gpu_kernel_round2": "research/ic_gpu_measure_20261112/results2.json",
    "rust_deep_audit": "docs/perf/20261112-rust-deep-audit.md",
    "transfer_negation_remeasure": "research/negation_remeasure_20261113/summary.json",
    "transfer_negation_validation": "research/negation_remeasure_20261113/VALIDATION.json",
    "full_jacobian_ic": "research/full_jacobian_ic_20261113/full_jacobian.json",
    "groebner_free": "research/groebner_free_matched_20261113/SUMMARY.json",
    "folded_build_steps": "research/ic_tool_program/explorations/build-steps-20261113/summary.json",
    "folded_filter_layout": "research/ic_tool_program/explorations/filter-layout-20261113/ab/summary.json",
    "prime_leads_chase": "research/prime_leads_chase_20261113/README.md",
    "ecbench_methods_source": "src/cryptanalysis/ecbench/methods.rs",
    "solver_registry_source": "src/cryptanalysis/ic_framework/solvers.rs",
    "primo_readme": "integrations/primo/README.md",
    "optimization_source": "src/cryptanalysis/ecbench/optimization.rs",
    "ghs_weak_n4": "research/quartic_n4_20261019/results/summary_all.json",
    "ghs_weak_n4_primary": "research/quartic_n4_20261019/results/summary_primary.json",
    "ghs_weak_n4v2": "research/quartic_n4v2_20261020/results/summary.json",
    "ghs_weak_cd_chain": "research/quartic_dl1_cd_sqrt_20261113/combo/analysis.json",
    "ghs_weak_relstage": "research/ic_gw_fasthash_20261114/analysis.json",
    "ghs_weak_blreuse": "research/ic_gw_bl_reuse_20261115/amendment-1/analysis.json",
    "ghs_weak_nrmlz": "research/ic_gw_nrm_lz_20261115/analysis.json",
    "frontier_audit": "research/ecbench_frontier_20261013/frontier-data.json",
    "n83_tier1_cold_holdout": "research/n83_e2e_holdout_20261016/ic1_rows_38955665283.json",
    "rho_optimization": "research/ecbench_rho_optimized_20261014/RESULT.json",
    "n83_matched": "research/n83_matched_20261014/records/postprocess-20261015T0018Z/statistics.json",
    "n83_matched_replay": "research/n83_matched_20261014/records/postprocess-20261015T0018Z/independent_replay_v3_receipt.json",
    "n83_matched_supplement": "research/n83_matched_20261014/records/postprocess-20261015T0018Z/presentation_supplement.json",
    "jv_sieve_strong_rho": "research/jv_sieve_strong_rho_20261019/review-20261020/summary.json",
    "n83_tier1_finalist_rows": "research/n83_e2e_final_holdout_20261016/ic1_rows_39005111289.json",
    "n83_tier1_finalist_validated": "research/n83_e2e_final_holdout_20261016/validated_rows.json",
    "n83_tier1_finalist_selection": "research/n83_e2e_final_holdout_20261016/selection.json",
    "n83_tier1_finalist_plot": "research/n83_e2e_finalist_results_20261017/plot_data.json",
    "registry": "docs/curves/registry.json",
    "curves_schema": "docs/curves/ic/curves.schema.json",
    "curves_yaml": "docs/curves/ic/curves.yaml",
}
for _p, _max_orbits in ((73, 4), (97, 3)):
    for _seed in range(3):
        for _j in range(1, _max_orbits + 1):
            for _suffix in ("v1", "aa_v1", "audit_v1", "audit_aa_v1"):
                _key = f"quartic_thin_p{_p}_seed{_seed}_j{_j}_{_suffix}"
                SOURCES[_key] = ("research/twist_index_calculus_20261020/"
                                 f"quartic_twist_k1_thin_p{_p}_seed{_seed}_j{_j}_{_suffix}.json")
GITHUB = "https://github.com/aburan28/crypto/blob/main/"
S22_RUNS = "research/ic_descent_20260930/runs-isolated/main"
S23_RUNS = "research/ic_single_target_20260930/runs"
RULE_V7_RUNS = "research/ic_tool_program/rule/v7/runs"
RULE_V9_RUNS = "research/ic_tool_program/rule/v9/runs"

# Phases, in pipeline order, as the page groups them.
PHASES = [
    ("precomputation", "Reusable set-up", "Base, pair table, relations and logs, built once and reusable across targets (one-target Koblitz rows, §23)"),
    ("setup", "Curve and subgroup", "Point count, factoring #E, generator, cofactor clearing"),
    ("constructions", "Workflow constructions", "Orbit maps, point index, collectors and solvers built around the work (Koblitz rows)"),
    ("factor_base", "Factor base", "Choose and materialise the base points, or their orbit representatives"),
    ("table", "Pair table", "Every pair sum of the base, stored for meet-in-the-middle lookups"),
    ("relations", "Relations (PDP)", "Draw targets and decompose each over the base: the point decomposition problem"),
    ("linear_algebra", "Linear algebra", "Eliminate over Z/rZ until the target's column, or every base log, is pinned"),
    ("descent", "Descent", "Decompose each target over the logged base (Koblitz rows; the ladder puts the target in the matrix)"),
    ("verify", "Verification", "Re-add every relation and check [d]G = Q"),
]

VARIANTS = {
    "semaev_s3_roots_m2": "Semaev S3 roots, m = 2",
    "direct_subtraction_m2": "direct subtraction, m = 2",
    "semaev_s4_pairs_and_solve_m3": "Semaev S4 pairs-and-solve, m = 3",
    "mitm_m2": "pair table, m = 2",
    "mitm_m3": "pair table, m = 3",
    "mitm_m2_negfold": "negation-folded table, m = 2",
    "mitm_m3_negfold": "negation-folded table, m = 3",
    "mitm_m2_negfold_walk": "folded table, walked targets, m = 2",
    "mitm_m3_negfold_walk": "folded table, walked targets, m = 3",
    "mitm_m2_negfold_walk_balanced": "folded, walked, base at the family optimum, m = 2",
}
REGIME_NAME = {"prime": "Prime field", "char2": "Random binary", "koblitz": "Koblitz",
               "koblitz_batch": "Koblitz, 32-target batch"}

# The board mixes three unit families.  Their S, × reference and × floor are
# different quantities: a different unit (a count of group-addition
# equivalents, or a clock reading in batched additions), a different
# reference (one-target rho on the matched instance, one-target rho measured
# as built, or 32-target batch rho) and a different floor (a one-target
# bound in additions, a one-target bound in steps, or its 32-target batch
# share).  Every table, chart and summary below reads inside one family.
# The texts are the unit and reference definitions of the sources named in
# SOURCES: ledger §12 and §18 (table B), §20 and §22 (table C), §23 (table A);
# research/ic_exponent_20260926/PROTOCOL.md and
# research/ic_single_target_20260930/PROTOCOL.md.
FAMILY_OF = {"koblitz": "A", "prime": "B", "char2": "B", "koblitz_batch": "C"}
FAMILIES = {
    "A": {
        "title": "Koblitz, one target", "regimes": ["koblitz"], "section": "§23, re-run at main as rule v9 against a matched rho",
        "status": "primary comparison: one target, as AGENTS.md's one-target rule requires",
        "targets": "one unseen public point per process, 64 per size; §23's figures on the same curve are the before marks",
        "unit": "one batched affine addition (`add_many` over 1,024 subgroup points), per √r",
        "unit_how": "A clock reading, not a count: `ic price` times each phase exclusively, on one thread, "
                    "and divides by this unit, measured around each repetition (§20, §23). Each process measures its own "
                    "unit, so S here is not "
                    "compared with §23's; the ratios carry no unit (research/ic_tool_program/rule/v7/README.md; rule/v9/PROTOCOL.md).",
        "reference": "One-target rho on the same point, measured as built (its set-up plus its walk), "
                     "in the same unit and the same process; its answer replayed and verified (§23; rule v9 at main, with rule v8's matched rho: batched canonicalisation).",
        "floor": "√(π/4n) rho steps per √r: generic, one target, no precomputation, A = 2n by signed "
                 "Frobenius and negation, n the extension degree. Stated in steps and not rescaled to "
                 "units, so × floor here divides units by steps.",
        "unit_short": "batched-addition units", "ref_short": "one-target rho",
    },
    "B": {
        "title": "Prime and random-binary ladder", "regimes": ["prime", "char2"], "section": "§18",
        "status": "primary comparison: one target per instance",
        "targets": "one planted target per instance",
        "unit": "one group-addition equivalent (GAE), per √r",
        "unit_how": "A count, not a clock: exact native operation counts converted to additions at the "
                    "dimensionless ratios pinned per instance in `docs/ic/calibration.json` (ns per native "
                    "operation over ns per group addition; all 13 instances used the pinned ratios; "
                    "`ic boundary`, ledger §12). No conversion to table A's or C's unit is applied or "
                    "claimed.",
        "reference": "Matched Pollard rho on the same instance, one target: the negation-map r-adding "
                     "walk (A = 2), counted in GAE, verified [d]G = Q (§18).",
        "floor": "√(π/4) ≈ 0.886 GAE per √r: generic, one target, no precomputation, A = 2 usable "
                 "automorphisms (negation).",
        "unit_short": "GAE", "ref_short": "matched negation-map rho",
    },
    "C": {
        "title": "Koblitz, 32-target batch", "regimes": ["koblitz_batch"], "section": "§19–§22",
        "status": "historical diagnostic under AGENTS.md's one-target rule: 32 targets solved together",
        "targets": "32 targets solved together, priced per target",
        "unit": "one batched affine addition (`add_many` over 1,024 subgroup points), per √r, per target",
        "unit_how": "A clock reading, not a count: `ic price` times each phase exclusively, on one thread, "
                    "and divides by this unit (§20, §22 isolated re-run).",
        "reference": "Batch rho on the same 32 targets (signed Frobenius and negation), its counted "
                     "operations priced at the canonical step, one batched addition plus the table "
                     "canonicalisation, in the same process (§20). Collisions shared across the 32 "
                     "targets are in its cost per target.",
        "floor": "L(32)·√(π/4n) steps per √r per target, with L(32) = 0.19869: the one-target floor of "
                 "table A times Kuhn–Struik's batch share. Stated in steps and not rescaled to units, "
                 "and a smaller object than table A's floor, so × floor in C and in A do not compare.",
        "unit_short": "batched-addition units, per target", "ref_short": "32-target batch rho",
    },
}


def rng(lo: float, hi: float) -> str:
    return g3(lo) if lo == hi else f"{g3(lo)}–{g3(hi)}"


def step_line(f: dict) -> str | None:
    """What one rho step costs in the family's unit, where the unit prices a step."""
    parts = []
    if f.get("rho_step_units_as_built"):
        parts.append(f"rho's walk as built costs {rng(*f['rho_step_units_as_built'])} units a step")
    if f.get("canonical_step_units"):
        parts.append(f"the canonical step costs {rng(*f['canonical_step_units'])}")
    return "; ".join(parts) or None


def sha256(rel: str) -> str:
    return hashlib.sha256((REPO / rel).read_bytes()).hexdigest()


def load(rel: str):
    return json.loads((REPO / rel).read_text())


class Names:
    def __init__(self) -> None:
        self.reg = load(SOURCES["registry"])
        self.by = {}
        for c in self.reg["curves"]:
            for a in c["aliases"] + c["standard_names"] + [c["slug"]]:
                self.by[cid.normalise_alias(a)] = c

    def __call__(self, legacy: str) -> dict:
        c = self.by.get(cid.normalise_alias(legacy))
        if c is None:
            raise SystemExit(f"{legacy!r} is not in docs/curves/registry.json")
        return c


def curve_records() -> dict:
    """The IC curve records in docs/curves/ic/curves.yaml, keyed by ICV1 slug.

    The CI interpreter has no YAML parser, so this reads only the fields the
    page cites (record key, ICV1 slug, factor-base references and their link
    status) from the file's fixed two-space layout, and refuses to build if
    the layout is not the one it expects.
    """
    return parse_curve_records((REPO / SOURCES["curves_yaml"]).read_text().splitlines())


def parse_curve_records(lines: list[str]) -> tuple[dict, int]:
    """Parse the leaderboard fields from curves.yaml: (records by ICV1 slug, total)."""
    if "schema_version: 1" not in lines or "curves:" not in lines:
        raise SystemExit(f"{SOURCES['curves_yaml']}: expected schema_version 1 with a top-level curves map")
    recs, cur, in_icv1, in_refs = [], None, False, False
    for line in lines[lines.index("curves:") + 1:]:
        if line and not line.startswith(" "):
            break
        m = re.fullmatch(r"  ([A-Za-z0-9_]+):", line)
        if m:
            cur = {"key": m.group(1), "slug": None, "factor_base_refs": None, "factor_base_link_status": None}
            recs.append(cur)
            in_icv1 = in_refs = False
            continue
        if cur is None:
            continue
        if re.fullmatch(r"    [A-Za-z0-9_]+:.*", line):
            in_icv1 = line == "    icv1_identity:"
            in_refs = False
            m = re.fullmatch(r"    factor_base_refs:(.*)", line)
            if m:
                v = m.group(1).strip()
                if v == "[]":
                    cur["factor_base_refs"] = []
                elif v == "":
                    cur["factor_base_refs"], in_refs = [], True
                else:
                    raise SystemExit(f"{SOURCES['curves_yaml']}: unreadable factor_base_refs for {cur['key']}")
            m = re.fullmatch(r"    factor_base_link_status: (\S+)", line)
            if m:
                cur["factor_base_link_status"] = m.group(1)
        elif in_icv1 and (m := re.fullmatch(r"      slug: (\S+)", line)):
            cur["slug"] = None if m.group(1) == "null" else m.group(1)
        elif in_refs and (m := re.fullmatch(r"    - (.+)", line)):
            cur["factor_base_refs"].append(m.group(1).strip().strip("'\""))
    if not recs or any(r["factor_base_refs"] is None or r["factor_base_link_status"] is None for r in recs):
        raise SystemExit(f"{SOURCES['curves_yaml']}: every record needs factor_base_refs and factor_base_link_status")
    by_slug = {}
    for record in recs:
        slug = record["slug"]
        if not slug:
            continue
        if slug in by_slug:
            raise SystemExit(f"{SOURCES['curves_yaml']}: duplicate ICV1 slug {slug}")
        by_slug[slug] = record
    return by_slug, len(recs)


def validation_cell(v: dict) -> str:
    """Standing, plus the validation sweep's verdict and caveat fields when it has one."""
    return v["status"] + (f" (sweep: {gate.sweep_text(v['sweep'])})" if "sweep" in v else "")


def curve_record(records: dict, slug: str) -> dict:
    """Where a curve's identity and factor base are recorded."""
    rec = records.get(slug)
    return {"registry": SOURCES["registry"], "schema": SOURCES["curves_schema"],
            "curves_yaml": SOURCES["curves_yaml"], "curves_yaml_key": rec["key"] if rec else None,
            "factor_base_refs": rec["factor_base_refs"] if rec else [],
            "factor_base_link_status": rec["factor_base_link_status"] if rec else "no_curves_yaml_record"}


def ec1_of(c: dict) -> str | None:
    reps = c.get("representations") or []
    return reps[0]["ec1"] if reps else None


def preserve_frozen_curve_metadata(board: list[dict], pre_gate: dict[str, str]) -> None:
    """Retain the old missing-link metadata only for an exact frozen payload.

    The earlier reader missed the digit in icv1_identity, so its board rows
    recorded no registry link. Current registry links belong in the separate
    registry overview. No measurement change can use this compatibility path:
    the complete candidate row must still match its original admission hash.
    """
    for row in board:
        historical = {
            **row,
            "curve_record": curve_record({}, row["slug"]),
            "factor_base": {**row["factor_base"], "refs": [],
                            "link_status": "no_curves_yaml_record"},
        }
        expected = pre_gate.get(gate.board_key(row))
        if expected is not None and gate.row_digest(stable(historical)) == expected:
            row["curve_record"] = historical["curve_record"]
            row["factor_base"] = historical["factor_base"]


# ---------------------------------------------------------------------------
# The prime and random-binary ladder: Round 5, priced against the matched rho.
# ---------------------------------------------------------------------------


def ladder_rows(names: Names) -> list[dict]:
    r5 = load(SOURCES["round5"])
    mr = {i["instance"]: i for i in load(SOURCES["matched_rho"])["instances"]
          if i["regime"] in ("prime", "char2")}
    rows = []
    for inst in r5["ledger"]["instances"]:
        if inst["regime"] not in ("prime", "char2"):
            continue
        legacy = inst["curve"]["name"]
        c = names(legacy)
        ref = mr[legacy]
        rho_s = ref["matched_reference"]["mean_s"]
        sqrt_r = math.sqrt(inst["r"])
        by_variant: dict[str, list] = {}
        for v in inst["variants"]:
            by_variant.setdefault(v["name"], []).append(v)
        recipes = []
        for name, reps in by_variant.items():
            mean = lambda f: statistics.fmean(f(x) for x in reps)  # noqa: E731
            phases = {
                "factor_base": mean(lambda x: x["factor_base"]["gae"]) / sqrt_r,
                "relations": mean(lambda x: x["relations"]["gae"]) / sqrt_r,
                "linear_algebra": mean(lambda x: x["linear_algebra"]["gae"]) / sqrt_r,
                "verify": mean(lambda x: x["verify"]["gae"]) / sqrt_r,
            }
            s = mean(lambda x: x["s"])
            recipes.append({
                "variant": name, "label": VARIANTS.get(name, name),
                "m": reps[0]["summands"], "base_points": reps[0]["signed_points"],
                "columns": reps[0]["columns"], "table": reps[0]["table"],
                "targets": reps[0]["targets"], "trials": mean(lambda x: x["trials"]),
                "relations": mean(lambda x: x["relations_found"]),
                "yield_over_ceiling": mean(lambda x: x["yield_over_ceiling_exact"]),
                "s": s, "phases_s": phases, "ratio_rho": s / rho_s,
                "ratio_floor": s / math.sqrt(math.pi / 4),
                "verified": all(x["verified"] for x in reps), "repetitions": len(reps),
            })
        recipes.sort(key=lambda x: x["s"])
        rows.append({
            "regime": inst["regime"], "slug": c["slug"], "ec1": ec1_of(c),
            "legacy": legacy, "log2_r": inst["log2_r"], "cofactor": inst["cofactor"],
            "reference": "matched rho, negation map (A = 2), one target",
            "reference_s": rho_s, "floor_s": math.sqrt(math.pi / 4),
            "targets": 1, "recipes": recipes, "best": recipes[0],
            "source": SOURCES["round5"], "round": "Round 5 (2026-09-22), reference §18 (2026-09-23)",
            "class": "accounting",
        })
    return rows


def attach_display_operation_costs(board: list[dict], names: Names) -> None:
    """Add direct counted totals after the gate hashes the frozen leaderboard rows.

    These display fields cannot change a pre-gate measurement identity.
    The ladder's total_gae and matched rho's per-run gae both charge setup.
    """
    by_slug = {r["slug"]: r for r in board if r["regime"] in ("prime", "char2")}
    refs = {x["instance"]: x for x in load(SOURCES["matched_rho"])["instances"]}
    for inst in load(SOURCES["round5"])["ledger"]["instances"]:
        if inst["regime"] not in ("prime", "char2"):
            continue
        row = by_slug[names(inst["curve"]["name"])["slug"]]
        ref_runs = refs[inst["curve"]["name"]]["matched_reference"]["per_run"]
        rho_gae = statistics.fmean(run["gae"] for run in ref_runs)
        row["reference_mean_total_gae"] = rho_gae
        row["reference_log2_total_gae"] = math.log2(rho_gae)
        row["operation_unit"] = "GAE, counted group-addition equivalents"
        variants: dict[str, list] = {}
        for v in inst["variants"]:
            variants.setdefault(v["name"], []).append(v)
        for recipe in row["recipes"]:
            total_gae = statistics.fmean(v["total_gae"] for v in variants[recipe["variant"]])
            if not math.isclose(total_gae / rho_gae, recipe["ratio_rho"], rel_tol=1e-9):
                raise SystemExit(f"counted operation quotient disagrees with S on {row['slug']}: {recipe['variant']}")
            recipe["mean_total_gae"] = total_gae
            recipe["log2_total_gae"] = math.log2(total_gae)


# These engineering components also carry validation gates outside tables A-C.
COMPONENT_EVIDENCE_DIRS = ("benchmarks/20261029-ic-aimed-gather", "benchmarks/20261111-mt-fieldops-ic4",
                           "benchmarks/20261111-mt-fieldops-v3", "benchmarks/20261112-mt-fieldops-v4",
                           "benchmarks/20261112-mt-fieldops-v5",
                           "research/quartic_dl1_cd_sqrt_20261113/combo/validation",
                           "research/ic_gw_fasthash_20261114/validation",
                           "research/ic_gw_bl_reuse_20261115/validation",
                           "research/ic_gw_nrm_lz_20261115/validation",
                           "benchmarks/20261115-tableb-binary-ksum",
                           "benchmarks/20261115-ksum-prune-tableb",
                           "research/ml_cryptanalysis_pt_lgrow_k1_20261114/fb-pt-lgrow-k1",
                           "benchmarks/20261115-tableb-ksum",
                           "benchmarks/20261118-genus4-followup",
                           "benchmarks/20261118-genus4-prime-order")


def gate_inputs(evidence: Path) -> set[str]:
    """Repository paths the validation gate reads for `evidence`: its manifest,
    certificate, validator report and the report's raw data."""
    manifest = evidence / gate.MANIFEST
    needed = {str(manifest.relative_to(REPO))}
    if not manifest.is_file():
        return needed
    document = json.loads(manifest.read_text())
    for key in ("replay_certificate", "validator_report"):
        spec = document.get(key)
        if not isinstance(spec, dict) or not isinstance(spec.get("path"), str):
            continue
        path = (evidence / spec["path"]).resolve()
        if not path.is_relative_to(REPO):
            continue  # validation_gate reports the invalid path
        needed.add(str(path.relative_to(REPO)))
        if key == "validator_report" and path.is_file():
            report = json.loads(path.read_text())
            for item in report.get("raw_data", []):
                name = item.get("path") if isinstance(item, dict) else item
                if isinstance(name, str):
                    raw_path = (evidence / name).resolve()
                    if raw_path.is_relative_to(REPO):
                        needed.add(str(raw_path.relative_to(REPO)))
    return needed


def refuse_unpulled_store_inputs(needed: set[str]) -> None:
    """Do not demote validated rows because their inputs are still in the artifact store.

    tools/artifacts moves data files out of Git and leaves a `.artifacts.json`
    pointer beside them.  A checkout that has not pulled them would otherwise
    see "not a file" gate errors and demote a validated row (or abort on a
    component that refuses to render unvalidated), so the generated page would
    disagree with CI, which pulls first.
    """
    stored = []
    for path in sorted(needed):
        local = REPO / path
        pointer = local.parent / ".artifacts.json"
        if local.is_file() or not pointer.is_file():
            continue
        try:
            files = json.loads(pointer.read_text()).get("files", {})
        except (OSError, ValueError, AttributeError):
            continue
        if isinstance(files, dict) and local.name in files:
            stored.append(path)
    if stored:
        raise SystemExit("leaderboard validation inputs live in the artifact store and are not "
                         "pulled here; run `python3 tools/artifacts/artifacts.py pull` on these "
                         "paths (as .github/workflows/ic-leaderboard.yml does) before generating:\n"
                         + "\n".join(stored))


def checked_evidence_dir(evidence: Path, repo: Path | None = None, *args) -> list[str]:
    """gate.check_evidence_dir, after refusing unpulled artifact-store inputs."""
    refuse_unpulled_store_inputs(gate_inputs(evidence))
    return gate.check_evidence_dir(evidence, REPO if repo is None else repo, *args)


def require_materialized_gate_inputs(board: list[dict]) -> None:
    """Do not demote validated rows because their certificates are sparse-excluded.

    The validation gate reads ordinary files.  In a sparse worktree, a pinned
    certificate can be tracked at HEAD but absent on disk, which otherwise
    makes the generated page disagree with a complete CI checkout.
    """
    raw = subprocess.check_output(["git", "ls-files", "-t", "-z"], cwd=REPO)
    sparse = {item[2:].decode("utf-8", "surrogateescape")
              for item in raw.split(b"\0") if item.startswith(b"S ")}
    needed = {gate.PRE_GATE_LEADERBOARD, gate.SWEEPS["leaderboard"]}
    evidence_dirs = {gate.board_evidence_dir(row) for row in board} | set(COMPONENT_EVIDENCE_DIRS)
    for directory in sorted(evidence_dirs):
        needed |= gate_inputs(REPO / directory)
    missing = sorted(path for path in needed & sparse if not (REPO / path).is_file())
    if missing:
        raise SystemExit("leaderboard validation inputs are sparse-excluded; hydrate these "
                         "committed paths before generating:\n" + "\n".join(missing))
    refuse_unpulled_store_inputs(needed)


# ---------------------------------------------------------------------------
# The Koblitz thread: §20's sweep at nine sizes, §21's constructions built once.
# ---------------------------------------------------------------------------

KOBLITZ_GROUPS = {
    "setup": ("setup",),
    "constructions": ("select_projection", "collect_setup", "logs_setup", "descent_setup"),
    "factor_base": ("select",),
    "table": ("build",),
    "relations": ("collect",),
    "linear_algebra": ("la",),
    "descent": ("descent",),
    "verify": ("verify", "verify_final", "other"),
}


def koblitz_phase_shares(a: int, n: int) -> tuple[dict, dict]:
    """Shares of each phase in §22's candidate reports (the isolated
    re-run): the median over five rounds within each set, then the mean
    over the four sets."""
    per_set = []
    counts = None
    for s in ("M1", "M2", "M3", "M4"):
        d = REPO / S22_RUNS / f"k{a}n{n}" / s
        reports = sorted(d.glob("r*-candidate.price.json"))
        if not reports:
            continue
        docs = [json.loads(p.read_text()) for p in reports]
        counts = counts or docs[0]["counts"]
        med = {}
        for g, keys in KOBLITZ_GROUPS.items():
            med[g] = statistics.median(sum(x["median"]["phases_units"].get(k, 0.0) for k in keys)
                                       for x in docs)
        tot = sum(med.values())
        per_set.append({g: v / tot for g, v in med.items()})
    shares = {g: statistics.fmean(p[g] for p in per_set) for g in KOBLITZ_GROUPS}
    return shares, counts or {}


def koblitz_rows(names: Names) -> list[dict]:
    """The Koblitz thread on current evidence (§22, isolated), with §21 and
    §22's own baseline as the before marks and §20's one-target cold ratio.

    These rows solve 32 targets together and are priced per target against
    batch rho on the same 32.  AGENTS.md ("Primary comparison uses one
    target") makes that a historical diagnostic, not a primary comparison,
    so each row carries its target count and the one-target figure §20
    measured beside it."""
    s20 = {x["curve"]: x for x in load(SOURCES["koblitz_s20"])["sizes"]}
    s21 = {x["curve"]: x for x in load(SOURCES["koblitz_s21"])["sizes"]}
    rows = []
    for x in load(SOURCES["koblitz_s22"])["sizes"]:
        c = names(x["curve"])
        a, n = x["a"], x["n"]
        before = s20[x["curve"]]
        shares, counts = koblitz_phase_shares(a, n)
        s = x["s_after"]
        floor_s = before["sets"][0]["floor"]  # L(32)·√(π/4n), per target
        logs = counts.get("logs", {})
        la = logs.get("linear_algebra", {})
        recipe = {
            "variant": "koblitz_collection_m3_aimed",
            "label": f"aimed m = 3 collection, m = {before['chosen']['descent_summands']} descent",
            "m": 3, "descent_summands": before["chosen"]["descent_summands"],
            "base_points": before["sets"][0]["points"], "columns": before["chosen"]["columns"],
            "table": before["sets"][0]["tier"], "stored_pairs": before["sets"][0]["stored_pairs"],
            "targets": "32 targets, batch", "relations": before["sets"][0]["relations"],
            "summands_scanned": before["sets"][0]["summands_scanned"],
            "descent_trials_per_target": before["sets"][0]["descent_trials"] / 32,
            "la_rows_in": la.get("filter", {}).get("rows_in"),
            "la_core_dimension": la.get("core_dimension"),
            "trials": counts.get("collect", {}).get("trials"),
            "s": s, "s_before": x["s_before"],
            "phases_s": {g: shares[g] * s for g in shares},
            "ratio_rho": x["ratio_after"],
            "ratio_rho_ci": [x["ratio_after_ci"]["lo"], x["ratio_after_ci"]["hi"]],
            "ratio_rho_before": x["ratio_before"],
            "ratio_rho_section21": s21[x["curve"]]["ratio_after"],
            "ratio_rho_section20": before["ratio"],
            "one_target_cold_ratio_section20": before["cold_ratio_M1"],
            "speedup": x["speedup"]["geomean"], "speedup_ci": [x["speedup"]["lo"], x["speedup"]["hi"]],
            "canonical_step_units": before["canonical_step_units"],
            "ratio_floor": s / floor_s, "verified": bool(x["pins"] and x["control1"]),
        }
        rows.append({
            "regime": "koblitz_batch", "slug": c["slug"], "ec1": ec1_of(c), "legacy": x["curve"],
            "log2_r": x["log2_r"], "cofactor": None,
            "reference": "batch rho, signed Frobenius and negation, the same 32 targets "
                         "(a 32-target batch: a historical diagnostic under AGENTS.md's one-target rule)",
            "reference_s": x["s_rho_s20"], "floor_s": floor_s, "targets": 32,
            "recipes": [recipe], "best": recipe, "source": SOURCES["koblitz_s22"],
            "round": "§22 isolated re-run (2026-09-30); before marks §21 and §22's baseline on main",
            "class": "engineering",
        })
    return rows


def koblitz_one_target_rows(names: Names) -> list[dict]:
    """Ledger §23's comparison: one unseen public point per process, 64 per
    size, re-run at main as rule v9 against rule v8's matched rho (rule v7's
    figures, against rho as then, are the before marks).  The
    primary comparison under AGENTS.md's one-target rule.  S here is cold,
    the reusable set-up plus the online interval, against one-target rho's
    set-up plus its walk; the online speedup, the canonical-step reading and
    the Bernstein–Lange precomputation model ride beside it, never alone.
    §23 still fixes each size's curve.  Each
    process prices S in its own batched addition, so a row's S is not
    compared with §23's; the ratios carry no unit."""
    rows = []
    s23 = {(x["a"], x["n"]): x for x in load(SOURCES["koblitz_s23"])["sizes"]}
    v7 = {(x["a"], x["n"]): x for x in load(SOURCES["koblitz_rule_v7"])["sizes"]}
    for x in load(SOURCES["koblitz_rule_v9"])["sizes"]:
        a, n = x["a"], x["n"]
        s23_row, before = s23[(a, n)], v7[(a, n)]
        c = names(s23_row["curve"])
        if c["slug"] != x["curve"] or before["curve"] != x["curve"]:
            raise SystemExit(f"rule v9's {x['curve']} is not §23's {s23_row['curve']} or rule v7's {before['curve']}")
        par = json.loads((REPO / RULE_V9_RUNS / f"k{a}n{n}" / "T01.params.json").read_text())
        columns = int(re.search(r"-c(\d+)-", par["name"]).group(1))
        d = x["diagnostics"]
        sh = d["online_phase_shares"]
        online, setup = x["s_ic_online_mean"], x["s_setup"]
        s = setup + online
        floor_s = math.sqrt(math.pi / (4 * n))
        artefact = d["s_curve_construction"] > x["s_rho_online_mean"]
        recipe = {
            "variant": "koblitz_one_target",
            "label": f"aimed m = {par['summands']} collection, m = {par['descent_summands']} descent; one target",
            "m": par["summands"], "descent_summands": par["descent_summands"],
            "base_points": par["factor_base"]["spec"]["points"], "columns": columns,
            "targets": "one public point per process, 64 per size",
            "s": s, "s_online": online, "s_setup": setup,
            "phases_s": {"precomputation": setup,
                         "descent": online * (sh["target_query"] + sh["target_pdp"]
                                              + sh["target_descent"] + sh["target_relation_check"]),
                         "verify": online * sh["recovery_check"]},
            "ratio_rho": x["cold_ratio_ic_over_rho"]["value"],
            "ratio_rho_ci": list(x["cold_ratio_ic_over_rho"]["ci95"]),
            "ratio_rho_rule_before": before["cold_ratio_ic_over_rho"]["value"],
            "online_speedup_rule_before": before["online_speedup"]["mean_ratio"],
            "before_label": "rule v7, rho as then",
            "online_speedup": x["online_speedup"]["mean_ratio"],
            "online_speedup_ci": list(x["online_speedup"]["ci95"]),
            "online_speedup_canonical_step": x["online_speedup_rho_model"]["mean_ratio"],
            "ic_online_over_precomputation_model": x["precomputation_boundary_model"]["ic_online_over_bl"],
            "break_even_targets": x["break_even_targets"]["value"],
            "construction_artefact": artefact,
            "canonical_step_units": x["canonical_step_units"],
            "rho_step_units_as_built": x["rho_units_per_step_median"],
            "cold_ratio_without_curve_construction": d["cold_ratio_without_curve_construction"],
            "ratio_floor": s / floor_s,
            "verified": bool(x["all_rows_pass_the_check"]),
        }
        rows.append({
            "regime": "koblitz", "slug": c["slug"], "ec1": x.get("curve_id") or ec1_of(c),
            "legacy": before["curve"], "log2_r": x["log2_r"], "cofactor": None,
            "reference": "one-target matched rho on the same point, its set-up plus its walk (§23's rule; rule v8's batched canonicalisation, at main)",
            "reference_s": x["s_rho_online_mean"] + x["s_rho_setup"], "floor_s": floor_s,
            "targets": 1, "recipes": [recipe], "best": recipe, "source": SOURCES["koblitz_rule_v9"],
            "before_source": SOURCES["koblitz_rule_v7"],
            "round": "rule v9: §23's comparison at main f465f2fb against a matched rho (2026-11-11, Iso Lab EKS); before marks rule v7 (2026-10-16, rho as then)",
            "class": "measurement",
        })
    return rows


# ---------------------------------------------------------------------------
# The decomposition oracles, per target.
# ---------------------------------------------------------------------------

ORACLE_LABEL = {
    "enumerate_m2": "enumerate", "enumerate_m3": "enumerate",
    "meet_in_the_middle_m2": "pair table", "meet_in_the_middle_m3": "pair table",
    "semaev_s4_pairs_and_solve": "S4 pairs-and-solve",
    "matrix_f4_splitting": "matrix F4", "cdcl_sat_native_xor": "CDCL SAT",
}


def oracle_rows(names: Names) -> list[dict]:
    rows = []
    for cell in load(SOURCES["oracles"])["oracle_pricing"]["cells"]:
        c = names(cell["curve"]["name"])
        rows.append({
            "slug": c["slug"], "n": cell["n"], "m": cell["m"], "dimension": cell["dimension"],
            "unknowns": cell["unknowns"], "equations": cell["equations"],
            "ffd": [cell["ffd_min"], cell["ffd_max"]], "hit_rate": cell["hit_rate"],
            "log2_r": cell["log2_r"], "disagreements": cell["disagreements"],
            "oracles": {ORACLE_LABEL.get(o["oracle"], o["oracle"]): {
                "gae_per_target": o["gae_per_target_mean"], "found": o["found"],
                "refuted": o.get("refuted", 0), "inconclusive": o.get("inconclusive", 0)}
                for o in cell["oracles"]},
        })
    return rows


# ---------------------------------------------------------------------------
# Exponents.
# ---------------------------------------------------------------------------


def exponents() -> dict:
    fits = load(SOURCES["round5"])["ledger"]["fits"]
    lead = {"prime": "mitm_m2_negfold_walk_balanced", "char2": "mitm_m2_negfold_walk_balanced"}
    out: dict = {}
    for regime, variant in lead.items():
        ph = {f["phase"]: {"alpha": f["alpha"], "r2": f["r_squared"], "points": f["points"]}
              for f in fits if f["regime"] == regime and f["variant"] == variant}
        out[regime] = {"variant": variant, "phases": ph,
                       "variants_total": {f["variant"]: {"alpha": f["alpha"], "r2": f["r_squared"]}
                                          for f in fits if f["regime"] == regime
                                          and f["phase"] == "total" and f["variant"] != "rho_reference"}}
    rho = load(SOURCES["matched_rho_analysis"])["tables"]["rho_exponent_round5_ladder"]
    for regime in ("prime", "char2"):
        out[regime]["rho_matched"] = {"alpha": rho[f"{regime}/rho_matched"]["alpha"],
                                      "r2": rho[f"{regime}/rho_matched"]["r_squared"]}
    s22 = load(SOURCES["koblitz_s22"])["exponent_refit"]
    out["koblitz"] = {"quantity": "ratio to batch rho times sqrt(n), against r, four largest sizes",
                      "beta": s22["after"]["beta"], "ci": [s22["after"]["lo"], s22["after"]["hi"]],
                      "points": s22["after"]["points"], "law": 1 / 6, "model": 0.141}
    return out


def roster(names: Names, measured: set[str]) -> list[dict]:
    out = []
    for c in names.reg["curves"]:
        p = c["params"]
        if c["family"] == "prime":
            p_text = str(p["p"])
            field = f"GF(p), p = {p_text}" if len(p_text) < 40 else f"GF(p), {int(p_text).bit_length()}-bit p"
            coeff = f"a = {p['a']}, b = {p['b']}" if len(p_text) < 40 else "standard coefficients"
        elif c["family"] == "extension":
            degree = p.get("k", p.get("degree"))
            if degree is None:
                raise ValueError(f"extension curve {c['slug']} has no field degree")
            field = f"GF({p['p']}^{degree})"
            coeff = f"a = {p['a']}, b = {p['b']}"
        else:
            m = p.get("n", p.get("m"))
            field = f"GF(2^{m})"
            a = p.get("a")
            coeff = (f"a = {a}, b = 1" if c["family"] == "koblitz"
                     else f"a = {a}, b = {p.get('b')}")
        out.append({
            "slug": c["slug"], "family": c["family"], "field": field, "coefficients": coeff,
            "order_bits": int(c["order"]).bit_length(), "standard": c["standard_names"],
            "ec1": [r["ec1"] for r in c.get("representations", [])],
            "ec1_unresolved": c.get("ec1_unresolved"), "legacy": c["aliases"][:4],
            "on_board": c["slug"] in measured,
        })
    return out


def families(board: list[dict]) -> dict:
    out = {}
    for code, f in FAMILIES.items():
        rows = [r for r in board if r["family"] == code]
        canon = [r["best"]["canonical_step_units"] for r in rows if "canonical_step_units" in r["best"]]
        built = [r["best"]["rho_step_units_as_built"] for r in rows if "rho_step_units_as_built" in r["best"]]
        out[code] = {**f, "rows": len(rows),
                     "canonical_step_units": [min(canon), max(canon)] if canon else None,
                     "rho_step_units_as_built": [min(built), max(built)] if built else None}
    return out


# Sizes the linear-algebra component panel shows, a subset of the study's
# frozen amendment-5 grid (research/la_engines_20261014/PROTOCOL_AMENDMENT_5.md).
LA_COLUMNS = (16384, 65536, 131072, 262144)


def la_component() -> dict:
    """The linear-algebra phase on its own: the amendment-5 session of
    research/la_engines_20261014, copied from its summary.json (medians and
    per-seed ratio ranges computed there from raw/grid_amend5.jsonl). A
    component speed-up on synthetic relation matrices: it moves no row of
    tables A-C, which keep the solver each was measured with."""
    sm = load(SOURCES["la_engines"])

    def cell(key: str, d: int):
        return (sm.get(key) or {}).get(str(d))

    rows = []
    for d in LA_COLUMNS:
        rows.append({
            "columns": d,
            "legacy_s": cell("amend5_solve_s|legacy-bw", d),
            "cado_style_s": cell("amend5_solve_s|cado-bw", d),
            "legacy_over_cado_style": cell("amend5_ratio|legacy-bw/cado-bw", d),
            "cado_nfs_s": cell("amend5_solve_s|cado-nfs", d),
            "cado_nfs_over_ours": cell("amend5_ratio|cado-nfs/cado-bw-pos", d),
            "core_legacy": cell("amend5_core_dim|legacy-bw", d),
            "core_cado_style": cell("amend5_core_dim|cado-bw", d),
            "core_cado_nfs": cell("amend5_core_dim|cado-nfs", d),
        })
    return {"rows": rows, "study": "research/la_engines_20261014/",
            "report": "research/la_engines_20261014/REPORT.pdf",
            "class": "engineering",
            # Rule G5 of the 2026-10-16 audit: the R10 ledger re-rated this claim.
            "annotation_20261019": (
                "R10 ledger (research/ic_tool_program/ledger/r10-20261019/README.md): "
                "the 10.40x at 262,144 columns holds at >= 8,192 synthetic columns. "
                "Below 4,096 the shipped `ic logs` default (CADO-style filter) is the "
                "slower one (0.40x at 1,024), and the default is unvalidated at the "
                "sizes real IC matrices have (repair R11).")}


NOT_VALIDATED = ("Validation standing: not validated under the 2026-10-19 gate. No replay certificate, "
                 "validator report or §5a-banded matched-rho reference is filed for this study (no "
                 "VALIDATION.json), so this is an engineering component, not a validated row, and its "
                 "benchmarks/README.md row is withheld until it validates.")


def prime_base_size_component() -> dict:
    """Prime-field factor-base size and oracle tuning, research/prime_base_oracle_tuning_20261029
    (backlog XP-20261016, frozen protocol, holdout decided per size): the paired selected/incumbent
    ratio of totals and the gap to the same-session rho.negation at w = 0, 0.1 and 1, copied from
    the study's saved `ecbench compare --weight` outputs, and the holdout means from its
    `ecbench band` table. Selected cells use the incumbent ic-pair oracle; only N changes. Its
    standing comes from the study's VALIDATION.json."""
    study = "research/prime_base_oracle_tuning_20261029"
    means = {}
    for r in load(f"{study}/analysis/band-holdout.json")["rows"]:
        means[(int(r["curve"].split("-fp")[1].split("-")[0]), r["arm"])] = r["mean_s"]
    rows = []
    for bits, n_inc, n_sel, reading in ((20, 32, 45, "improvement: new prime-field IC baseline"),
                                        (24, 162, 115, "relabelling (falls at w = 0, rises at w = 1); incumbent kept"),
                                        (28, 407, 288, "relabelling (falls at w = 0, rises at w = 1); incumbent kept"),
                                        (32, 1024, 1024, "selection = incumbent; null")):
        ratio, inc_rho, sel_rho = [], [], []
        for w in ("0", "0.1", "1"):
            for key, acc in (("inc__sel", ratio), ("rho-neg__inc", inc_rho), ("rho-neg__sel", sel_rho)):
                o = load(f"{study}/analysis/compare-P{bits}-{key}-w{w}.json")["ops"]
                if o.get("status") != "ok" or not o.get("same_seeds") or o.get("censored_pairs"):
                    raise SystemExit(f"{study}: compare P{bits} {key} w={w} not ok")
                acc.append({"ratio": o["ratio_b_over_a"], "ci95": o["ci95_bootstrap"], "pairs": o["pairs"]})
        rows.append({"bits": bits, "n_inc": n_inc, "n_sel": n_sel, "reading": reading,
                     "inc": means[(bits, "inc")], "sel": means[(bits, "sel")], "ratio": ratio,
                     "inc_over_rho": inc_rho, "sel_over_rho": sel_rho})
    m = load(f"{study}/second-host/analysis/match-original.json")
    sh = {w: load(f"{study}/second-host/analysis/compare-inc__sel-w{w}.json")["ops"] for w in ("0", "0.1", "1")}
    second_host = (f"Second-host replay (PROTOCOL.md §13): the 20-bit holdout re-executed on isolab-eks (L2, another "
                   f"host class and ecbench build); {m['matched_identical']} of {m['original_records']} original records "
                   "identical in every counted and band-priced field. Over its 5 rounds, selected ÷ incumbent "
                   + " / ".join(f"{sh[w]['ratio_b_over_a']:.3f}" for w in ("0", "0.1", "1"))
                   + f" at w = 0 / 0.1 / 1 ({sh['0']['pairs']} pairs); report {study}/second-host/README.pdf.")
    errs = checked_evidence_dir(REPO / study, REPO)
    return {"rows": rows, "class": "engineering", "study": study + "/", "report": study + "/README.pdf",
            "second_host": second_host,
            "unit": "S = counted cost in GAE per sqrt(r), ecbench, native work priced at w GAE per operation",
            "validation": ("Validated with caveats: replay certificate, validator report and the matched rho "
                           f"reference with the §5a band are filed in `{study}/VALIDATION.json`. The promoted "
                           "result is the 20-bit `N=45` engineering baseline only; it is one curve, counted "
                           "pricing-band evidence, and not a scaling or wall-time claim.") if not errs else NOT_VALIDATED,
            "validated": not errs}


def prime_ksum_component() -> dict:
    """Pooled k-sum decomposition tables against the tuned mitm incumbent on 16 fresh prime-field
    holdout curves, research/prime_ksum_pooled_20261029 (frozen protocol, selection hashed before the
    holdout): per size the holdout mean S (mean over the size's 4 curves of the per-curve mean in the
    study's `ecbench band` table, band.json) and, at w = 0, 0.1 and 1, the paired ratios of totals
    ksum5-sel / inc-sel, ksum4-sel / inc-sel, ksum5-sel / rho-neg and ksum4-sel / rho-neg with ci95 and
    pairs, copied from the study's saved `ecbench compare --weight` outputs. Generic decomposition
    track: bounded by sqrt(r), it cannot beat rho; rho stays ahead (distance remaining). The saved
    comparisons are the study's pre-2026-11-08 pricing reading (table_insert_attempts not priced).
    Its standing comes from the study's VALIDATION.json."""
    study = "research/prime_ksum_pooled_20261029"
    per = {}
    for r in load(f"{study}/analysis/band.json")["rows"]:
        per.setdefault((int(r["curve"].split("-fp")[1].split("-")[0]), r["arm"]), []).append(r["mean_s"])
    rows = []
    for bits in (20, 24, 28, 32):
        means = {}
        for arm in ("inc-sel", "ksum4-sel", "ksum5-sel", "rho-neg"):
            ms = per[(bits, arm)]
            if len(ms) != 4:
                raise SystemExit(f"{study}: band.json has {len(ms)} curves for P{bits} {arm}, expected 4")
            means[arm] = [sum(m[i] for m in ms) / len(ms) for i in range(3)]
        cmps = {}
        for name, key in (("ksum5_over_inc", "inc-sel__ksum5-sel"), ("ksum4_over_inc", "inc-sel__ksum4-sel"),
                          ("ksum5_over_rho", "rho-neg__ksum5-sel"), ("ksum4_over_rho", "rho-neg__ksum4-sel")):
            acc = []
            for w in ("0", "0.1", "1"):
                o = load(f"{study}/analysis/compare-P{bits}-{key}-w{w}.json")["ops"]
                if o.get("status") != "ok" or not o.get("same_seeds") or o.get("censored_pairs"):
                    raise SystemExit(f"{study}: compare P{bits} {key} w={w} not ok")
                acc.append({"ratio": o["ratio_b_over_a"], "ci95": o["ci95_bootstrap"], "pairs": o["pairs"]})
            cmps[name] = acc
        rows.append({"bits": bits, "mean_s": means, **cmps})
    errs = checked_evidence_dir(REPO / study, REPO)
    return {"rows": rows, "class": "engineering", "study": study + "/", "report": study + "/report.pdf",
            "readme": study + "/README.md",
            "track": "generic decomposition, bounded by sqrt(r), cannot beat rho",
            "unit": ("S = counted cost in GAE per sqrt(r), ecbench, native work priced at w GAE per operation, in "
                     "the study's pre-2026-11-08 pricing reading (counted table work, table_insert_attempts, is not "
                     "charged); under the 2026-11-08 default no rank changes but the w > 0 figures move, and the w = 1 "
                     "distance to rho grows to 6.30x-8.52x"),
            "validation": ("Validated with caveats: replay certificate (count-identical replay of all 8 sessions, "
                           "9,216 of 9,216 replays identical, on an x86 Linux host with an ecbench built from a clean "
                           "archive of 6edb2cb36d), validator report (independent recompute) and the matched rho "
                           f"reference with the §5a band are filed in `{study}/VALIDATION.json`. Scope: the counted "
                           "unit under the pre-2026-11-08 reading; 16 fresh public synthetic curves, one recording "
                           "host, isolation L0, no external ECDLP tool run. One non-blocking discrepancy in the "
                           "validator report: README §4(c) gives inc-w0 / inc-rec at 32 bits as 0.88, the records "
                           "give 0.87 (0.8737); a secondary derived remark, no registered test or headline uses it.")
            if not errs else NOT_VALIDATED,
            "validated": not errs}


def packed_filter_component() -> dict:
    """The membership filter on the packed pair table, research/ic_packed_filter_20261029
    (backlog XP-20261029-packed-filter, frozen protocol, decided at 32 bits): the corrected
    whole-solve wall per charged GAE copied from the size's native `ecbench compare` output,
    the bitop ratio from its `ecbench work` totals, and the counted S′ band against the
    same-session rho.negation from the independent validator's j4.json. A wall component
    speed-up at identical charged GAE; it moves no row of tables A-C. Its standing comes
    from the study's VALIDATION.json (REVIEW-P32 (3.4))."""
    study = "research/ic_packed_filter_20261029"
    wall = load(f"{study}/P32/wall/analysis/compare-dgb__dgbf-w0.json")["wall"]
    if wall.get("aa_arms") != ["dgb", "dgb-aa"] or wall.get("pairs") != 288 or wall.get("pairs_below_level"):
        raise SystemExit(f"{study}: P32 wall comparison is not the frozen decision pair")
    work = load(f"{study}/P32/wall/analysis/work_checks.json")
    j4 = load(f"{study}/validation/code/out/j4.json")["P32-counted"]
    ws = ("0.0", "0.1", "1.0")
    band = {k: [j4[k][w]["ratio_b_over_a"] for w in ws] for k in ("dgbf/dgb", "dgb/rho-neg", "dgbf/rho-neg")}
    if not (j4["dgb/rho-neg"]["strict_same_order_across_band_every_curve"]
            and j4["dgbf/rho-neg"]["strict_same_order_across_band_every_curve"]):
        raise SystemExit(f"{study}: rho-neg order does not hold across the band")
    errs = checked_evidence_dir(REPO / study, REPO)
    return {"study": study + "/", "readme": study + "/README.md", "report": study + "/REPORT.pdf",
            "class": "engineering", "track": "generic (prime-table; docs/ic/SWEEPER.md, Tracks)",
            "label": "whole-solve wall per charged GAE at N_inc, filtered against unfiltered packed table",
            "candidate": "mitm-prime-blocked:m=2,filter=1", "incumbent": "mitm-prime-blocked:m=2", "bits": 32,
            "pairs": wall["pairs"], "corrected": wall["corrected_ratio"], "corrected_ci95": wall["corrected_ci95"],
            "bitop_ratio": float(work["ratio_dgbf_over_dgb_measured_verified_repr"]),
            "sprime": band, "host": "c8a.2xlarge (AMD EPYC 9R45) on EKS, L2",
            "other_sizes": ("At 24 bits the same comparison read a regression (1.0032 [1.0006, 1.0058]); "
                            "28 bits is undecidable (infrastructure); see the README."),
            "validation": ("validated with caveats: replay certificate, validator report and the matched rho reference "
                           f"with the §5a band ({study}/VALIDATION.json); single session, not replicated. Caveats: the "
                           "validator re-priced the bitops with its own code rather than re-running `ecbench work`; "
                           "the image digest is bound through the binary hashes, not pod status")
            if not errs else NOT_VALIDATED,
            "validated": not errs}


def lazy_members_component() -> dict:
    """The lazy orbit-member index of research/ecbench_lazy_orbit_members_20261018:
    ratios copied from the study's saved ecbench comparisons (figures/ratios.json).
    A component improvement of the Frobenius-folded pair table's set-up. The
    ranked tables A-C keep the oracle each row was measured with."""
    d = load(SOURCES["lazy_members"])
    if d.get("schema") != "crypto.lazy_orbit_members/v1" or d.get("class") != "engineering":
        raise SystemExit(f"{SOURCES['lazy_members']}: unexpected schema or class")
    return {"rows": d["rows"], "unit": d["unit"], "class": d["class"], "note": d["note"],
            "study": d["study"] + "/", "report": d["study"] + "/REPORT.pdf",
            "source": SOURCES["lazy_members"], "validation": NOT_VALIDATED}


def generator_orbit_component() -> dict:
    """The orbit-layout table and generator-orbit base of
    research/ecbench_generator_orbit_20261022: paired ratios and §5a band rows
    copied from the study's saved ecbench comparisons and `ecbench band` JSON
    (figures/summary.json). Engineering; the ranked tables A-C keep the
    oracle each row was measured with. Its validation standing is the gate's
    own verdict on the study directory's VALIDATION.json."""
    d = load(SOURCES["generator_orbit"])
    if d.get("schema") != "crypto.generator_orbit_study/v1":
        raise SystemExit(f"{SOURCES['generator_orbit']}: unexpected schema")
    study = "research/ecbench_generator_orbit_20261022"

    def arm(c, prefix):
        return next(a["arm"] for a in c["arms"] if a["arm"].startswith(prefix))

    def cmp(c, a, b):
        m = next(x for x in c["comparisons"] if x["a"] == a and x["b"] == b)
        return {"ratio": m["ratio"], "ci95": m["ci95"], "pairs": m["pairs"]}

    def band(c, name):
        return next(r["mean_s"] for r in c["band"] if r["arm"] == name)

    rows = []
    for c in d["curves"]:
        lazy, layout, gen = arm(c, "ic-lazy-"), arm(c, "ic-layout-"), arm(c, "ic-gen-layout-")
        rows.append({"session": c["session"], "curve": c["band"][0]["curve"], "a": c["a"], "n": c["n"],
                     "log2_r": c["log2r"], "columns": int(gen.rsplit("-c", 1)[1]),
                     "lazy_over_layout": cmp(c, layout, lazy), "layout_over_gen": cmp(c, gen, layout),
                     "lazy_over_gen": cmp(c, gen, lazy), "gen_over_rho_frob": cmp(c, "rho-frob", gen),
                     "band_gen": band(c, gen), "band_lazy": band(c, lazy), "band_rho_frob": band(c, "rho-frob")})
    errors = checked_evidence_dir(REPO / study)
    validation = ("Validation standing: validated under the 2026-10-19 gate (VALIDATION.json in the study "
                  "directory: replay certificate, validator report, §5a-banded rho-frob reference)."
                  if not errors else NOT_VALIDATED + " Gate: " + "; ".join(errors) + ".")
    return {"rows": rows, "unit": "ecbench.gae, paired by target, cluster-bootstrap 95% CI", "class": "engineering",
            "weights": d["weights"], "study": study + "/", "report": study + "/REPORT.pdf",
            "source": SOURCES["generator_orbit"], "validated": not errors, "validation": validation}


def lazy_columns2_component() -> dict:
    """Two orbit columns against the frozen per-curve column count, under the lazy oracle:
    research/ecbench_lazy_columns2_20261018, ratios copied from the study's saved ecbench
    comparisons (figures/ratios.json). A tuning result for one parameter of an unchanged
    algorithm; one cell of five improves. The ranked tables A-C are untouched."""
    d = load(SOURCES["lazy_columns2"])
    if d.get("schema") != "crypto.lazy_columns2/v1" or d.get("class") != "engineering":
        raise SystemExit(f"{SOURCES['lazy_columns2']}: unexpected schema or class")
    for r in d["rows"]:
        if r["rho_frob_aa"]["ratio"] != 1.0:
            raise SystemExit(f"{r['session']}: rho-frob A/A is not 1")
    return {"rows": d["rows"], "unit": d["unit"], "class": d["class"], "note": d["note"],
            "study": d["study"] + "/", "report": d["study"] + "/REPORT.pdf",
            "source": SOURCES["lazy_columns2"], "validation": NOT_VALIDATED}

def k4_v4_component() -> dict:
    """The k = 4 decomposition oracle on its own family: E19 (the tau_T line,
    weighted D4 solve) as the before figure and E24 (the full-2-torsion V4
    line and its invariant solve) as the after, end to end on curves over
    F_{p^4} with rational 2-torsion, copied from the study's summary.json
    (written by examples/glv_invariant_experiment_tables.rs --k4-summary from
    the raw records). A solver speed-up on curves no table A-C row prices:
    it moves no row there."""
    sm = load(SOURCES["glv_k4"])
    if (sm.get("schema") != "crypto.glv_k4_pipeline_summary/v1"
            or sm.get("all_verified") is not True
            or sm.get("class") != "engineering"):
        raise SystemExit("review the k = 4 V4-line summary before updating the leaderboard")
    gls = load(SOURCES["glv_gls"])
    if (gls.get("schema") != "crypto.glv_gls_v4_summary/v1"
            or gls.get("all_verified") is not True
            or gls.get("class") != "engineering"):
        raise SystemExit("review the E25 GLS summary before updating the leaderboard")
    e31 = load(SOURCES["glv_e31"])
    e2e = e31.get("end_to_end", {})
    if (e31.get("experiment") != "E31"
            or e31.get("class") != "engineering (phase speed-up)"
            or e2e.get("all_correct") is not True
            or e2e.get("all_replay_fields_identical") is not True
            or e2e.get("rho_ahead_every_row_every_weight") is not True):
        raise SystemExit("review the E31 chain-solve summary before updating the leaderboard")
    e27 = load(SOURCES["glv_e27"])
    e27_study = "research/e27_walk_20261030"
    if (e27.get("experiment") != "e27" or e27.get("all_walks_identical") is not True
            or not all(z["other_fields_equal"] for z in e27["rows"])
            or checked_evidence_dir(REPO / e27_study, REPO)):
        raise SystemExit("review the E27 walk summary and its VALIDATION.json before updating the leaderboard")
    span = lambda key, i: [min(z[key][i] for z in e27["rows"]), max(z[key][i] for z in e27["rows"])]
    e30 = load(SOURCES["glv_e30"])
    e30_study = "research/e30_invariants_lite_20261030"
    if (e30.get("experiment") != "e30" or not all(z["other_fields_equal"] for z in e30["rows"])
            or checked_evidence_dir(REPO / e30_study, REPO)):
        raise SystemExit("review the E30 audit summary and its VALIDATION.json before updating the leaderboard")
    span30 = lambda f: [min(f(z) for z in e30["rows"]), max(f(z) for z in e30["rows"])]
    e32 = load(SOURCES["glv_e32"])
    e32_study = "research/e32_handover_ladder_20261031"
    if (e32.get("experiment") != "e32" or e32.get("rows_at_or_below_rho_any_weight") != 0
            or not all(c["ic_correct"] and c["walks_correct"] for c in e32["curves"])
            or checked_evidence_dir(REPO / e32_study, REPO)):
        raise SystemExit("review the E32 ladder summary and its VALIDATION.json before updating the leaderboard")
    e33 = load(SOURCES["glv_e33"])
    e33_study = "research/e33_solver_b_pivot_count_20261031"
    if (e33.get("experiment") != "e33" or e33.get("e2e_identity_ok") is not True
            or checked_evidence_dir(REPO / e33_study, REPO)):
        raise SystemExit("review the E33 pivot-count summary and its VALIDATION.json before updating the leaderboard")
    e34 = load(SOURCES["glv_e34"])
    e34_study = "research/e34_twist24_cheap_rep_20261031"
    e34_val = load(f"{e34_study}/validator-report.json")
    if e34.get("experiment") not in ("e34", "E34") or e34_val.get("status") != "pass":
        raise SystemExit("review the E34 summary and its validator report before updating the leaderboard")
    e40 = load(SOURCES["glv_e40"])
    e40_study = "research/e40_macaulay_entries_20261102"
    v40 = e40.get("verdict", {})
    if (not v40.get("V_ranked_vs_A_registered_rule") or not v40.get("e2e_identity")
            or v40.get("G2.208_kill_fired") is not False
            or checked_evidence_dir(REPO / e40_study, REPO)):
        raise SystemExit("review the E40 Macaulay-entries summary and its VALIDATION.json before updating the leaderboard")
    e41 = load(SOURCES["glv_e41"])
    e41_study = "research/e41_twist24_shortfall_20261102"
    e41_val = load(f"{e41_study}/validator-report.json")
    if e41.get("experiment") not in ("e41", "E41") or e41_val.get("status") != "pass":
        raise SystemExit("review the E41 summary and its validator report before updating the leaderboard")
    b40 = e40["bands"]
    e39 = load(SOURCES["glv_e39"])
    e39_study = "research/e39_pivot_rules_confirm3_20261102"
    if (e39.get("experiment") != "e39" or e39.get("e2e_identity_ok") is not True
            or not all(ok for _, ok in e39["verdict_checks"]["G2.201_rank_with_gates"])
            or checked_evidence_dir(REPO / e39_study, REPO)):
        raise SystemExit("review the E39 pivot-rule summary and its VALIDATION.json before updating the leaderboard")
    rho39 = {}
    for r in e39["rho_ranges"]:
        cur = rho39.setdefault(r["x"], [[float("inf"), 0.0] for _ in range(3)])
        for i in range(3):
            cur[i] = [min(cur[i][0], r["ranges"][i][0]), max(cur[i][1], r["ranges"][i][1])]
    return {**sm, "source": SOURCES["glv_k4"],
            "report": "research/glv_k4_pipeline_d4_20261017/REPORT.pdf",
            "gls": {**gls, "source": SOURCES["glv_gls"],
                    "report": "research/glv_gls_v4_20261018/REPORT.pdf"},
            "e31": {"source": SOURCES["glv_e31"],
                    "report": "research/e31_chain_solve_20261024/REPORT.pdf",
                    "validation": "benchmarks/20261024-e31-chain-solve/VALIDATION.json",
                    "e25_over_a": e2e["E25_over_A_range_by_weight"],
                    "e25_over_b": e2e["E25_over_B_range_by_weight"],
                    "s_over_rho_e25": e2e["S_over_rho_E25_range_by_weight"],
                    "s_over_rho_a": e2e["S_over_rho_A_range_by_weight"],
                    "s_over_rho_b": e2e["S_over_rho_B_range_by_weight"],
                    "per_call_a": e31["stage_a"]["existing_over_A_range"],
                    "per_call_b": e31["stage_a"]["existing_over_B_range"],
                    "rows": [{k: z[k] for k in ("p", "seed", "arm", "log2_n", "S_E25", "S_A", "S_B",
                                                "E25_over_A", "E25_over_B", "S_over_rho_A")}
                             for z in e2e["rows"]]},
            "e27": {"source": SOURCES["glv_e27"],
                    "report": f"{e27_study}/REPORT.pdf",
                    "validation": f"{e27_study}/VALIDATION.json",
                    "add_cost": [e27["per_op_costs"]["schoolbook"]["add_distinct_unbatched"],
                                 e27["per_op_costs"]["karatsuba"]["add_distinct_unbatched"]],
                    "walk_ratio": e27["walk_ratio_range"],
                    "ic_ratio": [min(z["S_A"] / z["S_AK"] for z in e27["rows"]),
                                 max(z["S_A"] / z["S_AK"] for z in e27["rows"])],
                    "growth": [span("growth", i) for i in range(3)],
                    "dist_new": [span("dist_new", i) for i in range(3)],
                    "rows": [{k: z[k] for k in ("p", "seed", "arm", "S_A", "S_AK", "rho_e25", "rho_e27",
                                                "dist_old", "dist_new", "growth")}
                             for z in e27["rows"]]},
            "e30": {"source": SOURCES["glv_e30"],
                    "report": f"{e30_study}/REPORT.pdf",
                    "validation": f"{e30_study}/VALIDATION.json",
                    "share": span30(lambda z: 100 * z["saving_share"]),
                    "change": [span30(lambda z, i=i: 100 * z["distance_change"][i]) for i in range(3)],
                    "rows": [{k: z[k] for k in ("p", "seed", "arm", "S_K", "saving", "saving_share",
                                                "walk_saving", "distance_change")}
                             for z in e30["rows"]]},
            "e32": {"source": SOURCES["glv_e32"],
                    "report": f"{e32_study}/REPORT.pdf",
                    "validation": f"{e32_study}/VALIDATION.json",
                    "reached_log2n": e32["reached_log2n"],
                    "curves": len(e32["curves"]),
                    "best_d0": min(c["D"]["0"] for c in e32["curves"]),
                    "fits": {w: {"log2_nstar": e32["fits"][w]["M1"]["log2_nstar"],
                                 "ci": e32["fits"][w]["M1"]["ci95"]["log2_nstar"],
                                 "beta": e32["fits"][w]["M1"]["beta"],
                                 "beta_ci": e32["fits"][w]["M1"]["ci95"]["beta"]}
                             for w in ("0", "0.1", "1")},
                    "rows": [{"p": z["p"], "log2n": z["log2n"], "curves": z["curves"],
                              "d": [z[f"D_{w}"]["median"] for w in ("0", "0.1", "1")],
                              "d_min": z["D_0"]["min"], "d_max": z["D_0"]["max"]}
                             for z in e32["per_size"]]},
            "e33": {"source": SOURCES["glv_e33"],
                    "report": f"{e33_study}/REPORT.pdf",
                    "validation": f"{e33_study}/VALIDATION.json",
                    "ranks": [{"solver": r["solver"], "quantity": r["quantity"], "ranges": r["ranges"],
                               "rank": r["rank"], "rows": r["rows"], "rows_x_ahead": r["rows_x_ahead"]}
                              for r in e33["ranks"]],
                    "per_call": {sv: [min(z[sv]["selection_per_call"] for z in e33["e2e"]),
                                      max(z[sv]["selection_per_call"] for z in e33["e2e"])]
                                 for sv in ("chain-sparsest-counted", "chain-sparsest-inc", "chain-sparsest-est")}},
            "e34": {"source": SOURCES["glv_e34"],
                    "report": f"{e34_study}/REPORT.pdf",
                    "validator_report": f"{e34_study}/validator-report.json",
                    "certificate": f"{e34_study}/replay-certificate.json"},
            "e40": {"source": SOURCES["glv_e40"],
                    "report": f"{e40_study}/REPORT.pdf",
                    "validation": f"{e40_study}/VALIDATION.json",
                    "rows": len(e40["rows"]),
                    "bands": {key: b40[key] for key in ("a_over_v", "e25_over_v", "a_over_v_sigma1",
                                                       "a_over_v_sigma4", "v_over_rho", "a_over_rho")},
                    "cells_v": [min(z["v_cells_clean"] for z in e40["stage_a"]),
                                max(z["v_cells_clean"] for z in e40["stage_a"])],
                    "offset_ops": [min(z["v_ops"] for z in e40["stage_a"]),
                                   max(z["v_ops"] for z in e40["stage_a"])]},
            "e41": {"source": SOURCES["glv_e41"],
                    "report": f"{e41_study}/REPORT.pdf",
                    "validator_report": f"{e41_study}/validator-report.json"},
            "e39": {"source": SOURCES["glv_e39"],
                    "report": f"{e39_study}/REPORT.pdf",
                    "validation": f"{e39_study}/VALIDATION.json",
                    "ranks": [{k2: r[k2] for k2 in ("x", "reference", "order", "ranges", "rows", "rows_x_ahead")}
                              for r in e39["ranks"] if r["set"] == "all"],
                    "rho": rho39}}

def postgb_linear_stage_component() -> dict:
    """The linear stage after F4 across Gröbner-basis corpora, from
    research/postgb_linear_stage_20261026: per-family wall-time ratios of
    the incumbent (sparse FGLM) and the dense stage over zero_dim_la's
    fast_stage, and the jv_cover DLP run with each stage, copied from the
    study's summary.json (made from its run records). A component speed-up
    in wall time; counted multiplications ride beside it, and it moves no
    row of tables A-C. Its standing comes from the study's VALIDATION.json."""
    d = load(SOURCES["postgb_linear_stage"])
    if d.get("schema") != "postgb_linear_stage.summary/v1" or not d["gates"]["pass"]:
        raise SystemExit(f"{SOURCES['postgb_linear_stage']}: unexpected schema or a failed correctness gate")
    study = "research/postgb_linear_stage_20261026"
    errs = checked_evidence_dir(REPO / study / "validation", REPO)
    fams = []
    for f, v in d["sparse_over_fast"].items():
        dn = d["dense_over_fast"].get(f)
        fams.append({"family": f, "systems": v["systems"], "delta": v["delta"], "n": v["n"],
                     "sparse_ms": v["median_ms"]["sparse"], "fast_ms": v["median_ms"]["fast"],
                     "sparse_over_fast": v["geomean"], "ci95": v["ci95"],
                     "dense_over_fast": dn["geomean"] if dn else None,
                     "portable": d["ablation_sparse_over_portable_fast"][f]["geomean"],
                     "host_a": d["host_a_sparse_over_fast"].get(f, {}).get("geomean"),
                     "counted": [v["counted_ratio"]["min"], v["counted_ratio"]["max"]]})
    dlp = [{"p": r["p"], "seed": r["seed"], "relations": r["relations"][1],
            "lin_s": [x / 1e3 for x in r["lin_ms"]], "lin_ratio": r["lin_ms_ratio_sparse_over_fast"],
            "s": r["s"], "s_over_rho": r["s_over_rho"], "s_over_rho_neg": r["s_over_rho_neg"],
            "correct": all(r["correct"])} for r in d["dlp"]]
    counted = [x for f in fams for x in f["counted"]]
    s_change = [r["s"][1] / r["s"][0] - 1 for r in dlp]
    return {"families": fams, "dlp": dlp, "systems": d["gates"]["systems"],
            "counted_range": [min(counted), max(counted)], "s_change": [min(s_change), max(s_change)],
            "gave_up": d["gates"]["fast_gave_up"],
            "predictions": {k: v["held"] for k, v in d["predictions"].items()},
            "class": "engineering", "unit": "median wall time, single thread (host B)",
            "study": study + "/", "report": study + "/REPORT.pdf", "source": SOURCES["postgb_linear_stage"],
            "validation": ("validated: replay certificate, validator report and the matched rho reference "
                           f"with the §5a band ({study}/validation/VALIDATION.json)") if not errs else NOT_VALIDATED,
            "validated": not errs}


def ic_cover_weakclass_component() -> dict:
    """Hilbert early stop in the Joux-Vitse cover IC on the weak class, from
    research/ic_cover_weakclass_20261023: per-p mean S of the full-F4 arm (A)
    and the Hilbert arm (B), the paired S_A/S_B, and S over the negation-map
    rho reference added for validation, copied from the study's summary.json
    (made from its run records) and validation/rho-neg.json. A component
    improvement in the linear-algebra stage; these curves have no row in
    tables A-C. Its standing comes from the study's VALIDATION.json."""
    d = load(SOURCES["ic_cover_weakclass"])
    rho = load(SOURCES["ic_cover_weakclass_rho_neg"])
    study = "research/ic_cover_weakclass_20261023"
    per_p = {row["p"]: row for row in d["per_p"]}
    rows = []
    for p in sorted(per_p):
        cells = [c for c in d["cells"] if c["p"] == p]
        for c in cells:
            a, b = c["A"], c["B"]
            if not (a["solved"] and b["solved"] and a["correct"] and b["correct"]
                    and a["mismatches"] == 0 and b["mismatches"] == 0
                    and a["digest"] == b["digest"]
                    and a["residuals"] == b["residuals"] and a["relations"] == b["relations"]):
                raise SystemExit(f"{SOURCES['ic_cover_weakclass']}: p={p} seed={c['seed']} "
                                 "failed the equal-relations or verification gate")
        base = statistics.fmean(c["A"]["S"] for c in cells)
        lever = statistics.fmean(c["B"]["S"] for c in cells)
        r = rho["per_p"][str(p)]
        band = lambda s: [s / (r["s_rho"] * (1 + 2 * w * r["steps_per_op"]))
                          for w in (0.0, 0.1, 1.0)]
        rows.append({"p": p, "cells": len(cells), "base": base, "lever": lever,
                     "ratio": per_p[p]["ratio_S_A_over_S_B"]["mean"],
                     "ratio_min": per_p[p]["ratio_S_A_over_S_B"]["min"],
                     "ratio_max": per_p[p]["ratio_S_A_over_S_B"]["max"],
                     "before": band(base), "after": band(lever)})
    errs = checked_evidence_dir(REPO / study, REPO)
    return {"rows": rows, "slope": d["slope_A"][0], "slope_engineer": d["slope_B"][0],
            "class": "engineering",
            "unit": "S = counted F_p multiplications per sqrt(l) (c_add_E normalised), one thread",
            "study": study + "/", "report": study + "/REPORT.pdf", "source": SOURCES["ic_cover_weakclass"],
            "validation": ("validated with caveats: replay certificate, validator report and the "
                           "negation-map rho reference with the §5a band "
                           f"({study}/VALIDATION.json)") if not errs else NOT_VALIDATED,
            "validated": not errs}


def jv_sieve_line_vs_rho_component() -> dict:
    """The Joux-Vitse cover sieve route (arms P, H, U) against a matched negation-map
    rho on the same weak-class instances, p in {1009, 1511, 1823}, from
    research/jv_sieve_line_vs_rho_20261103/fit.json (made by the study's Rust tool
    from its records; every point recomputed independently by the validator,
    review/validator/recompute.json). Per-prime reference (the frozen homogeneity
    rule failed), unit U2, layer A of the §5a band (all unemitted cover F_p work
    priced as native). Weak class only, never prime order: outside tables A-C.
    Its standing comes from the study's VALIDATION.json."""
    f = load(SOURCES["jv_sieve_line_vs_rho"])
    study = "research/jv_sieve_line_vs_rho_20261103"
    if f["controls"]["primary"] != "per-prime" or not (f["controls"]["c1_pass"] and f["controls"]["c2_pass"]
                                                       and f["controls"]["replays_ok"]):
        raise SystemExit(f"{SOURCES['jv_sieve_line_vs_rho']}: controls or primary reference changed")
    rows = []
    for arm in "PHU":
        for scope in ("p=1009", "p=1511", "p=1823", "pooled (24 instances)"):
            cell = lambda m: f[f"per-prime|{arm}|{scope}|{m}"]
            band = [cell(f"band A U2 w={w}") for w in ("0", "0.1", "1")]
            rows.append({"arm": arm, "scope": scope.replace(" (24 instances)", ""),
                         "s": cell("S/rho U2")["point"], "lo": cell("S/rho U2")["lo"], "hi": cell("S/rho U2")["hi"],
                         "band": [b["point"] for b in band], "band_hi": max(b["hi"] for b in band),
                         "below": all(b["verdict"] == "below" for b in band)})
    errs = checked_evidence_dir(REPO / study, REPO)
    walk = load("research/jv_walk_charge_20261111/analysis.json")
    w512 = walk["by_M"]["512"]["pooled"]
    walk_note = (f"The isogeny walk into the class from a non-weak start (M = 512 random moves) is charged separately in "
                 f"research/jv_walk_charge_20261111 ({walk['verdict']}): pooled {w512['0']['point']:.4f} / "
                 f"{w512['0.1']['point']:.4f} / {w512['1']['point']:.4f} at w = 0 / 0.1 / 1 with the walk, against "
                 f"{w512['0']['uncharged_point']:.4f} / {w512['0.1']['uncharged_point']:.4f} / {w512['1']['uncharged_point']:.4f} without it. "
                 "That charge covers starts within the implemented walk's reach: from a random admitted curve it "
                 "reaches a weak curve in 3 of 60 classes at p = 1009 and 0 of 60 at p = 1511 and 1823, about 1 % "
                 "operational coverage of all curves (research/jv_weak_coverage_20261111). Classes without a weak "
                 "curve (all depth-1 2-volcanoes) cannot use the route.")
    return {"rows": rows, "class": "transfer (weak class only)", "walk_note": walk_note,
            "unit": "U2: textbook F_p multiplications / (331 sqrt l); native operations at w GAE each",
            "study": study + "/", "report": study + "/REPORT.pdf", "source": SOURCES["jv_sieve_line_vs_rho"],
            "validation": ("validated with caveats (weak class only; the isogeny walk is charged in a separate study): "
                           "replay certificate, validator report and the matched negation-map rho reference "
                           f"with the §5a band ({study}/VALIDATION.json)") if not errs else NOT_VALIDATED,
            "validated": not errs}


K1_PT_LGROW_EVIDENCE = "research/ml_cryptanalysis_pt_lgrow_k1_20261114/fb-pt-lgrow-k1"


def k1_pt_lgrow_component(names: Names) -> dict:
    """Two K1 Koblitz one-target cold rows in ecbench's counted GAE: the ic.pipeline pair-table
    factor base sized for n (dimension 9 at n = 23, 10 at n = 29) against the fixed dimension 7
    (the before mark) and strong signed-Frobenius rho, all three arms on the same 8 targets x 5
    rounds in the same ecbench session (ml-cryptanalysis experiments/fb-pt-lgrow-k1, copied with
    its validation into research/ml_cryptanalysis_pt_lgrow_k1_20261114).  The numbers are copied
    from the directory's summary.json (recomputed there from the session records with the
    section 5a band) and cross-checked here against the validated VALIDATION.json.  The unit is
    not table A's (a clock reading in batched additions), table B's (GAE from the ic boundary
    calibration, prime and random-binary curves, negation rho) or table C's (32-target batch), so
    the rows sit in their own section outside tables A-C and are never ranked against them."""
    summ = load(SOURCES["k1_pt_lgrow"])
    errs = checked_evidence_dir(REPO / K1_PT_LGROW_EVIDENCE, REPO)
    if errs:
        raise SystemExit(f"{K1_PT_LGROW_EVIDENCE}: not validated; the K1 pair-table rows cannot be shown: "
                         + "; ".join(errs))
    man = json.loads((REPO / K1_PT_LGROW_EVIDENCE / gate.MANIFEST).read_text())
    ref = man["rho_reference"]
    if (summ.get("schema") != "crypto.ic_k1_pt_lgrow_summary/v1" or ref.get("kind") != "negation_frobenius"
            or ref.get("order_holds_across_band") is not True or len(summ["rows"]) != 2):
        raise SystemExit(f"{SOURCES['k1_pt_lgrow']}: review the summary and its VALIDATION.json")
    rows = []
    for r in summ["rows"]:
        n = str(r["n"])
        c = names(r["slug"])
        if c["slug"] != r["slug"] or int(c["order"]) != r["group_order"] or r["r"] * r["cofactor"] != r["group_order"]:
            raise SystemExit(f"{r['slug']}: curve identity disagrees with docs/curves/registry.json")
        if abs(r["log2_r"] - ref["log2_r_by_n"][n]) > 5e-5:
            raise SystemExit(f"{r['slug']}: log2 r disagrees with VALIDATION.json")
        for w, b in r["band"].items():
            checks = ((b["gap_after_bits"], ref["gap_to_rho_bits"]["ic_lstar"][n][w]),
                      (b["gap_before_bits"], ref["gap_to_rho_bits"]["ic_pt_l7"][n][w]),
                      (b["delta_bits"], ref["R_lstar_vs_l7_bits"][f"n{n}"][w]["R"]),
                      (b["s_after"], ref["gae_band_by_n"][n][w]["ic_lstar"]),
                      (b["s_before"], ref["gae_band_by_n"][n][w]["ic_pt_l7"]),
                      (b["s_rho"], ref["gae_band_by_n"][n][w]["rho"]))
            if any(not math.isclose(x, y, rel_tol=5e-5, abs_tol=5e-5) for x, y in checks):
                raise SystemExit(f"{r['slug']} w = {w}: summary.json disagrees with VALIDATION.json")
            if not (b["gap_after_ci95"][0] > 0 and b["delta_ci95"][0] > 0):
                raise SystemExit(f"{r['slug']} w = {w}: the row's order no longer holds")
        rows.append({**r, "ec1": c.get("ec1"), "first_ic_on_curve": r["n"] == 29})
    return {"rows": rows, "source": SOURCES["k1_pt_lgrow"], "unit": summ["unit"], "isolation": summ["isolation"],
            "provenance": summ["source"], "class": "engineering (parameter re-selection at fixed n)",
            "study": "research/ml_cryptanalysis_pt_lgrow_k1_20261114/",
            "report": K1_PT_LGROW_EVIDENCE + "/report.md",
            "figure": K1_PT_LGROW_EVIDENCE + "/figures/fig_lgrow_gap.png",
            "not_a_row": summ["not_a_row"],
            "validation": ("validated: replay certificate, validator report (VAL-20261114-d9190c) and the matched "
                           "strong signed-Frobenius rho reference with the §5a band "
                           f"({K1_PT_LGROW_EVIDENCE}/VALIDATION.json)"),
            "validated": True}


def k1_pt_lgrow_text(k: dict) -> dict:
    """The K1 pair-table section's prose and cells, shared by the Markdown and the HTML."""
    W = ("0", "0.1", "1")
    cells = []
    for r in k["rows"]:
        b = r["band"]
        cells.append({
            "slug": r["slug"], "n": r["n"],
            "r": f"2^{r['log2_r']:.2f} ({r['r']}, cofactor {r['cofactor']})",
            "recipe": f"{r['recipe']['method']}: {r['recipe']['factor_base']}, {r['recipe']['oracle']}",
            "gap": " / ".join(f"{b[w]['gap_after_bits']:.2f}" for w in W),
            "gap_ci": " / ".join(f"[{b[w]['gap_after_ci95'][0]:.2f}, {b[w]['gap_after_ci95'][1]:.2f}]" for w in W),
            "before": " / ".join(f"{b[w]['gap_before_bits']:.2f}" for w in W),
            "delta": " / ".join(f"{b[w]['delta_bits']:.2f}" for w in W),
            "delta_ci": " / ".join(f"[{b[w]['delta_ci95'][0]:.2f}, {b[w]['delta_ci95'][1]:.2f}]" for w in W),
            "s": " / ".join(f"{b[w]['s_after']:.2f}" for w in W),
            "s_rho": " / ".join(f"{b[w]['s_rho']:.3f}" for w in W),
            "bitop": f"{r['bitop']['gap_after_bits']:.2f} (before {r['bitop']['gap_before_bits']:.2f})",
            "targets": f"{r['targets']} × {r['rounds']}",
        })
    pv = k["provenance"]
    intro = ("One target per process, cold (every phase, the pair table included, priced for the one target), on two "
             "K1 Koblitz curves. Unit: " + k["unit"] + ". Reference: strong signed-Frobenius rho (all 2n automorphisms, "
             "negation × Frobenius) on the same targets in the same ecbench session and binary; every solve of every "
             "arm verified. The before mark is the same pipeline with the fixed pair-table dimension 7 on the same "
             "targets, the figure this row supersedes. Gap = log2(S_IC / S_rho) at w = 0 / 0.1 / 1 GAE per native "
             "operation: the distance remaining to rho, not a pass/fail gate. " + k["isolation"] + ". Class: "
             + k["class"] + ".")
    caveats = [
        "Rho is cheaper than both rows at every weight and in bitop/v1: these gaps are the distance remaining.",
        "The improvement over dimension 7 is an engineering improvement at fixed n. " + k["not_a_row"]
        + "; it is not shown as a row.",
        "These rows rank only against their own before mark, never against tables A–C or other sections: table C's "
        "K1 n = 23 figure is a 32-target batch, pre-gate figure in another unit (a batched-addition clock against batch "
        "rho), table A is a clock reading too, and the Frobenius-orbit component sections above measure other methods "
        "on K1 n = 29 under other protocols.",
        "K1 n = 29 has r = 2^15.37 (cofactor 12646), a smaller prime subgroup than K1 n = 17's 2^16.0, so n here is "
        "the field degree, not a problem size; at n = 29 rho is set-up dominated.",
        "Dimensions 9 and 10 were chosen on two disclosed sizing targets per n, separate from the measured targets. "
        "Records are L0 (counted cost; wall time not certified); the replays used the producer's binary.",
    ]
    prov = (f"Evidence copied from {pv['repository']} {pv['path']} at {pv['branch']} {pv['commit'][:8]} "
            f"({pv['validation_id']})"
            + (f"; validator files from {pv['validator_files_redacted_at']}" if pv.get("validator_files_redacted_at") else "") + ".")
    return {"cells": cells, "intro": intro, "caveats": caveats, "provenance": prov}


TABLEB_KSUM_EVIDENCE = "benchmarks/20261115-tableb-ksum"
TABLEB_KSUM_STUDY = "research/ic_tableb_ksum_20261115"
TABLEB_KSUM_TITLE = ("Table B prime rows re-measured with the k = 5 sum table (2026-11-15, counted component "
                     "improvement, outside tables A-C)")


def tableb_ksum_component() -> dict:
    """Three Table B prime rows re-measured with the k = 5 sum table (frozen study
    research/ic_tableb_ksum_20261115), in ecbench's counted GAE with native work priced at
    w = 0, 0.1 and 1.  Everything is copied from the study's summary.json; nothing is recomputed
    here.  Table B's recorded figures are another harness's before marks and are shown, never
    divided into the new S.  Requires the validation gate's VALIDATION.json."""
    summ = load(SOURCES["tableb_ksum"])
    errs = checked_evidence_dir(REPO / TABLEB_KSUM_EVIDENCE, REPO)
    if errs:
        raise SystemExit(f"{TABLEB_KSUM_EVIDENCE}: not validated (VALIDATION.json missing or failing); "
                         "the Table B k = 5 rows cannot be shown: " + "; ".join(errs))
    man = json.loads((REPO / TABLEB_KSUM_EVIDENCE / gate.MANIFEST).read_text())
    ref = man.get("rho_reference")
    if not isinstance(ref, dict) or not all(isinstance(ref.get(k), str) and ref[k].strip()
                                            for k in ("kind", "protocol", "unit", "binary_or_process")):
        raise SystemExit(f"{TABLEB_KSUM_EVIDENCE}/VALIDATION.json: rho_reference descriptors are missing")
    check_tableb_ksum_summary(summ)
    return {"rows": summ["rows"], "source": SOURCES["tableb_ksum"], "study": TABLEB_KSUM_STUDY + "/",
            "report": TABLEB_KSUM_STUDY + "/report.pdf", "protocol": summ["protocol"],
            "unit": summ["unit"], "isolation": summ["isolation"], "track": summ["track"],
            "binary_sha256": summ["binary_sha256"], "commit": summ["commit"],
            "registered_at": summ["registered_at"], "replay": summ["replay"],
            "sessions": summ["sessions"], "targets_per_curve": summ["targets_per_curve"],
            "rounds": summ["rounds"], "replicates": summ["replicates"],
            "l1_holds_on_a_primary_row": summ["l1_holds_on_a_primary_row"],
            "l1_falsified": summ["l1_falsified"], "class": "counted component improvement",
            "title": TABLEB_KSUM_TITLE,
            "validation": ("validated: replay certificate, validator report and the matched rho reference with "
                           f"the section 5a band ({TABLEB_KSUM_EVIDENCE}/VALIDATION.json)"),
            "validated": True}


def check_tableb_ksum_summary(summ: dict) -> None:
    """Sanity checks on the frozen summary (schema, registered verdict, shape)."""
    if (summ.get("schema") != "crypto.ic_tableb_ksum_summary/v1"
            or summ.get("l1_holds_on_a_primary_row") is not True or summ.get("l1_falsified") is not False
            or len(summ.get("rows", [])) != 3
            or [r["role"] for r in summ["rows"]].count("primary") != 2):
        raise SystemExit(f"{SOURCES['tableb_ksum']}: review the summary (schema, L1 verdict, rows)")
    for r in summ["rows"]:
        if set(r["weights"]) != {"0", "0.1", "1"}:
            raise SystemExit(f"{r['slug']}: weights must be exactly 0, 0.1 and 1")
        for w, b in r["weights"].items():
            if (len(b["per_replicate"]) != summ["replicates"] or "ksum5" not in b["s"]
                    or "rho-neg" not in b["s"] or b["strictest_incumbent"] not in b["s"]):
                raise SystemExit(f"{r['slug']} w = {w}: summary.json is incomplete")


def tableb_ksum_text(k: dict) -> dict:
    """The Table B k = 5 section's prose and cells, shared by the Markdown and the HTML."""
    W = ("0", "0.1", "1")
    cells = []
    for r in k["rows"]:
        tb = r["table_b"]
        for w in W:
            b = r["weights"][w]
            s = b["s"]
            cells.append({
                "slug": r["slug"], "role": r["role"], "w": w,
                "before": f"S_IC {tb['s_ic']:.3f}, S_rho {tb['s_rho']:.3f}",
                "incumbent": f"{b['strictest_incumbent']}: {s[b['strictest_incumbent']]:.3f}",
                "ksum5": f"{s['ksum5']:.3f}",
                "ratio": f"{b['ksum5_over_incumbent']:.4f}",
                "ci": f"[{b['ci95'][0]:.4f}, {b['ci95'][1]:.4f}]",
                "reps": " / ".join(f"{x:.4f}" for x in b["per_replicate"]),
                "gap_rho": f"{b['gap_to_rho']:.3f}",
                "rho_s": f"{s['rho-neg']:.3f}",
                "over_bsgs": f"{b['ksum5_over_bsgs']:.3f}",
            })
    rule = ("Registered rule L1 (PROTOCOL.md): L1 holds on a row if the upper end of the 95% interval of "
            "R_w = cost(ksum5) / cost(strictest incumbent) is below 1 at all three weights, pooled and in each "
            "replicate session alone, and the improvement exceeds the replicate noise delta (1 - max_w R_w(upper) "
            "> delta - 1); L1 is falsified if on both primary rows the pooled upper bound is at or above 1 at any "
            "weight. Result: "
            f"l1_holds_on_a_primary_row = {str(k['l1_holds_on_a_primary_row']).lower()}, "
            f"l1_falsified = {str(k['l1_falsified']).lower()}; replicate noise delta per row: "
            + "; ".join(f"{r['slug']} ({r['role']}) {r['delta']:.4f}" for r in k["rows"]) + ".")
    intro = ("Three Table B prime rows re-measured with the k = 5 sum table (ksum5) against the strictest "
             "in-session incumbent, matched negation-map rho (rho-neg) and BSGS (bsgs-neg), same ecbench session "
             "and binary. Unit: " + k["unit"] + ". Table B's recorded before-mark is another harness's figure: "
             "it is shown for reference and never divided into the new S. S, ratios and the distance remaining "
             "to rho (ksum5 S / rho-neg S) are in the new unit only; the distance remaining is not a pass/fail gate. "
             "It is read under the section 5a band: the independent validator found it depends on how uncharged "
             "native work is priced (bitop/v1: 5.6-5.8x; all work_native priced at w: 3.0-3.2x at w = 0.1 and "
             "1.4x at w = 1); rho stays ahead in every reading.")
    rp = k["replay"]
    scope = [
        "Unit: " + k["unit"] + ".",
        "Isolation: " + k["isolation"] + "; wall time is not claimed.",
        "Track: " + k["track"] + "; it cannot beat rho or BSGS.",
        f"Binary sha256 `{k['binary_sha256']}`, commit `{k['commit']}`, registered at {k['registered_at']}.",
        f"{k['sessions']} sessions, {k['targets_per_curve']} targets per curve, {k['rounds']} rounds, "
        f"{k['replicates']} replicates; replay: {rp['records']} records, {rp['replays']} replays ({rp['host']}).",
    ]
    return {"cells": cells, "intro": intro, "rule": rule, "scope": scope}


def tableb_ksum_markdown(doc: dict) -> list[str]:
    tk = doc["tableb_ksum_component"]
    tt = tableb_ksum_text(tk)
    L = [f"## {tk['title']}", "", tt["intro"], "",
         "| curve | role | w | Table B before-mark (another harness) | strictest incumbent: S | S, ksum5 | "
         "ksum5 / incumbent [95%] | per-replicate ratios | S, rho-neg | distance remaining: ksum5 / rho-neg | "
         "ksum5 / bsgs-neg |",
         "|:--|:--|:--|:--|:--|--:|:--|:--|--:|--:|--:|"]
    for c in tt["cells"]:
        L.append(f"| `{c['slug']}` | {c['role']} | {c['w']} | {c['before']} | {c['incumbent']} | {c['ksum5']} | "
                 f"**{c['ratio']}** {c['ci']} | {c['reps']} | {c['rho_s']} | {c['gap_rho']} | {c['over_bsgs']} |")
    L += ["", tt["rule"], ""] + [f"- {x}" for x in tt["scope"]]
    L += ["", f"[Report](../../{tk['report']}) · [protocol](../../{tk['protocol']}) · "
              f"[data](../../{tk['source']}).", "", tk["validation"], ""]
    return L


def d4_char2_frob_roots_component() -> dict:
    """Frobenius-semilinear squaring in the F_q root finding of the char-2 D4
    index calculus (`frob_roots=1`), from research/ic_d4_char2_lever_20261023:
    per-target S of the base and lever arms and the matched rho.negation priced
    at w = 0, 0.1 and 1 GAE per unpriced native operation, copied from the
    study's tabulate.sh tables (made from the session records), and the paired
    lever/base ratio from its ecbench comparisons. A component improvement: the
    same trials, relations and logarithms, fewer counted multiplications; these
    curves have no row in tables A-C. Its standing comes from the study's
    VALIDATION.json."""
    study = "research/ic_d4_char2_lever_20261023"
    rows = []
    for key, m in (("d4_char2_m12", 12), ("d4_char2_m14", 14)):
        arms: dict[int, dict] = {}
        for line in (REPO / SOURCES[key]).read_text().splitlines():
            f = line.split("\t")
            if int(f[0]) != m or f[4] != "verified":
                raise SystemExit(f"{SOURCES[key]}: unexpected curve or an unverified run")
            arms.setdefault(int(f[1]), {})[f[2]] = [float(x) for x in f[3:4] + f[6:9]]
        for t, a in sorted(arms.items()):
            if a["ic-base-aa"][0] != a["ic-base"][0]:
                raise SystemExit(f"{SOURCES[key]}: A/A arm differs from the base on target {t}")
            base, lever, rho = a["ic-base"][0], a["ic-lever"][0], a["ic-base"][1:]
            rows.append({"m": m, "target": t, "base": base, "lever": lever, "ratio": lever / base,
                         "base_over_rho": [base / r for r in rho], "lever_over_rho": [lever / r for r in rho]})
    paired = {}
    for key, m in (("d4_char2_cmp_m12", 12), ("d4_char2_cmp_m14", 14)):
        o = load(SOURCES[key])["ops"]
        if o.get("status") != "ok" or not o.get("same_seeds"):
            raise SystemExit(f"{SOURCES[key]}: comparison not ok or seeds differ")
        paired[m] = {"ratio": o["ratio_b_over_a"], "ci95": o["ci95"], "pairs": o["pairs"]}
    errs = checked_evidence_dir(REPO / study, REPO)
    return {"rows": rows, "paired": paired, "class": "engineering",
            "unit": "S = counted cost in GAE per sqrt(r), ecbench",
            "study": study + "/", "report": study + "/REPORT.pdf", "source": SOURCES["d4_char2_m12"],
            "validation": ("validated with caveats: replay certificate, validator report and the matched rho "
                           f"reference with the §5a band ({study}/VALIDATION.json)") if not errs else NOT_VALIDATED,
            "validated": not errs}


def secs(x: float) -> str:
    """Seconds to three significant figures, trailing zeros kept: 8.00 s, 224 s."""
    return f"{x:.0f} s" if x >= 100 else f"{x:#.3g} s"


def pair_table_component() -> dict:
    """The ic.pipeline oracle set-up (the |F|² pair table) on its own:
    research/ic_oracle_setup_blocked_20261020, copied from its RESULT.json
    (means and per-pair ratio ranges computed there by scripts/analyze.jq from
    the session records). A component speed-up: every arm counts the same
    additions and recovers the same logarithm, so no row of tables A-C moves."""
    res = load(SOURCES["pair_table_setup"])
    if res.get("schema") != "ic_oracle_setup_blocked.result/v1" or not res.get("equality_all_identical"):
        raise SystemExit("pair-table set-up result: unexpected schema or an equality failure")
    return {**res, "study": "research/ic_oracle_setup_blocked_20261020/",
            "report": "research/ic_oracle_setup_blocked_20261020/REPORT.pdf",
            "class": "engineering"}


AIMED_GATHER_EVIDENCE = "benchmarks/20261029-ic-aimed-gather"


def aimed_gather_component() -> dict:
    """The per-unit gather of aimed-subset coordinates in relation collection
    (#2448), from research/ic_aimed_gather_20261023: the 2026-10-29 session's
    paired native ratios against its own 42-round A/A, with the first
    session's 5-pair A/A kept as the before mark. Medians, intervals and
    verdicts are copied from summary-corrected.json (correct_bootstrap.sh,
    from the session records): the as-run bootstrap drew only odd-numbered
    rounds (CORRECTION.md). On the measured params every arm counts the
    same operations and recovers the same logarithm, so no row of tables A-C
    moves. Its standing comes from the benchmarks directory's VALIDATION.json."""
    d = load(SOURCES["aimed_gather"])
    first = load(SOURCES["aimed_gather_first"])
    corr = load(SOURCES["aimed_gather_corrected"])
    if corr.get("schema") != "ic_aimed_gather.bootstrap_correction/v2":
        raise SystemExit(f"{SOURCES['aimed_gather_corrected']}: unexpected schema")
    if not d.get("identity_ok") or d.get("rounds_kept") != 42:
        raise SystemExit(f"{SOURCES['aimed_gather']}: an identity failure or an incomplete session")
    errs = checked_evidence_dir(REPO / AIMED_GATHER_EVIDENCE, REPO)

    def pick(s, metric):
        def one(q):
            return {"median": q["median"], "ci95": [q["ci95"]["lo"], q["ci95"]["hi"]], "n": q["n"],
                    "above_one": q["above_one"], "ci95_as_run": [q["ci95_as_run"]["lo"], q["ci95_as_run"]["hi"]]}
        return {"ab": one(s[f"ab_{metric}"]), "aa": one(s[f"aa_{metric}"]), "margin": s[f"margin_{metric}"],
                "established": s[f"established_{metric}"], "established_as_run": s[f"established_{metric}_as_run"]}
    sess = corr["sessions"]
    rows = [{"metric": label, "session": pick(sess["2026-10-29"], m), "before": pick(sess["2026-10-23"], m)}
            for m, label in (("collect", "collect phase"), ("total", "whole set-up"))]
    cg = {r["params"]: r["ratio"] for r in first["callgrind"]}
    return {"rows": rows, "curve": "icv1-f2m53-tm56619371-dac20a85", "callgrind_ratio": cg,
            "median_ms": d["median_ms"], "processes": d["processes"], "refused": d["refused_then_retried"],
            "class": "engineering", "study": "research/ic_aimed_gather_20261023/",
            "report": "research/ic_aimed_gather_20261023/aa2_20261029/report/report.pdf",
            "source": SOURCES["aimed_gather"],
            "validation": ("validated: replay certificate, validator report and the matched rho reference "
                           f"with the §5a band ({AIMED_GATHER_EVIDENCE}/VALIDATION.json)") if not errs else NOT_VALIDATED,
            "validated": not errs}


def quartic_twist_pair_component() -> dict:
    """Copy the frozen exact-oracle component results, outside priced IC rows."""
    rows = []
    timing = {"full_setup_ms_l0", "full_query_ms_l0", "tagged_setup_ms_l0", "tagged_query_ms_l0"}
    for prime in (13, 37):
        record = load(SOURCES[f"quartic_tagged_p{prime}"])
        replay = load(SOURCES[f"quartic_tagged_p{prime}_aa"])
        if ({k: v for k, v in record.items() if k not in timing}
                != {k: v for k, v in replay.items() if k not in timing}):
            raise SystemExit(f"quartic tagged pair p={prime}: A/A mismatch")
        if (record["status"] != "pass" or record["p"] != prime
                or any(not query["sets_equal"] for query in record["queries"])
                or record["full_pair_entries"] != record["tagged_postings"]
                or record["full_pair_entries"] != 12 * record["tagged_pair_representatives"]
                or record["full_query_fp_muls"] != record["tagged_query_fp_muls"]
                or record["full_query_group_ops"] != record["tagged_query_group_ops"]):
            raise SystemExit(f"quartic tagged pair p={prime}: incomplete/equality failure")
        rows.append({k: record[k] for k in (
            "p", "base_points", "full_pair_entries", "tagged_pair_representatives",
            "full_setup_fp_muls", "tagged_setup_fp_muls", "full_setup_group_ops",
            "tagged_setup_group_ops", "full_query_fp_muls", "tagged_query_fp_muls",
            "full_table_live_requested_bytes", "tagged_table_live_requested_bytes")}
                    | {"queries": len(record["queries"])})
    return {"rows": rows, "class": "counted component improvement; no priced IC/rho row",
            "study": "research/twist_index_calculus_20261020/",
            "report": "research/twist_index_calculus_20261020/QUARTIC_TWIST24_REPORT.pdf"}


def quartic_dense_component() -> dict:
    """Copy the audited one-target exact-oracle before/after counts."""
    rows = []
    phases = ("model", "base", "input", "eigen", "map", "table", "stream", "verification")
    def count(data, unit):
        return sum(data.get(f"{phase}_{unit}", 0) for phase in phases)
    for prime, order in ((13, 28_753), (37, 1_873_633)):
        after = load(SOURCES[f"quartic_dense_p{prime}"])
        repeat = load(SOURCES[f"quartic_dense_p{prime}_aa"])
        before = load(SOURCES[f"quartic_dense_p{prime}_prior"])
        audit = load(SOURCES[f"quartic_dense_p{prime}_audit"])
        if ({k: v for k, v in after.items() if k != "wall_ms_l0"}
                != {k: v for k, v in repeat.items() if k != "wall_ms_l0"}):
            raise SystemExit(f"quartic dense p={prime}: A/A mismatch")
        if (after["status"] != "pass" or after["p"] != prime or after["n"] != order
                or after["residuals"] != 1 or after["recovered"] != 271
                or before["recovered"] != 271
                or after["query_trace"][0] != before["query_trace"][0]
                or after["rank"] != after["folded_columns"]
                or after["unanchored_rank_first_query"] != after["folded_columns"]
                or len(after["selected_relations"]) != after["folded_columns"]
                or after["known_log_column"] != 0 or after["known_log_value"] != 1
                or audit["status"] != "pass" or audit["recovered"] != 271
                or audit["anchored_rank"] != after["rank"]
                or audit["decompositions_replayed"] != after["decompositions"]
                or audit["point_logs_enumerated"] != order):
            raise SystemExit(f"quartic dense p={prime}: audit/rank mismatch")
        rows.append({"p": prime, "base_points": after["physical_base"],
                     "folded_columns": after["folded_columns"],
                     "before_queries": before["residuals"], "after_queries": after["residuals"],
                     "first_query_decompositions": after["decompositions"],
                     "candidates_to_rank": after["decompositions_examined_to_rank"],
                     "before_fp_muls": count(before, "fp_muls"),
                     "after_fp_muls": count(after, "fp_muls"),
                     "before_group_ops": count(before, "group_ops"),
                     "after_group_ops": count(after, "group_ops")})
    tagged = load(SOURCES["quartic_dense_tagged_p37"])
    tagged_aa = load(SOURCES["quartic_dense_tagged_p37_aa"])
    tagged_audit = load(SOURCES["quartic_dense_tagged_p37_audit"])
    tagged_previous = load(SOURCES["quartic_dense_tagged_p37_previous"])
    dense_p37 = load(SOURCES["quartic_dense_p37"])
    timing = {"wall_ms_l0", "table_ms_l0", "tagged_path_ms_l0"}
    if ({k: v for k, v in tagged.items() if k not in timing}
            != {k: v for k, v in tagged_aa.items() if k not in timing}
            or {k: v for k, v in tagged.items() if k not in timing}
            != {k: v for k, v in tagged_previous.items() if k not in timing}):
        raise SystemExit("quartic tagged dense p=37: A/A or source-parity mismatch")
    if (tagged["status"] != "pass" or tagged["p"] != 37 or tagged["n"] != 1_873_633
            or tagged["recovered"] != 271 or tagged["residuals"] != 1
            or tagged["physical_base"] != 624 or tagged["folded_columns"] != 52
            or tagged["rank"] != 52 or tagged["decompositions"] != 53_551
            or tagged["decompositions_examined_to_rank"] != 115
            or tagged["query_trace"] != dense_p37["query_trace"]
            or tagged["selected_relations"] != dense_p37["selected_relations"]
            or tagged["factor_logs"] != dense_p37["factor_logs"]
            or not tagged["first_residual_signed_sets_equal"]
            or tagged["pair_representatives"] * 12 != tagged["pair_postings"]
            or tagged["pair_postings"] != 624 * 623
            or tagged["table_group_ops"] != tagged["pair_representatives"]
            or tagged_audit["status"] != "pass" or tagged_audit["recovered"] != 271
            or tagged_audit["anchored_rank"] != 52
            or tagged_audit["decompositions_replayed"] != tagged["decompositions"]
            or tagged_audit["point_logs_enumerated"] != 1_873_633
            or tagged_audit["selected_rows_replayed"] != 52
            or count(tagged, "fp_muls") != 89_828_606
            or count(tagged, "group_ops") != 848_000):
        raise SystemExit("quartic tagged dense p=37: audit/count mismatch")
    tagged_row = {"p": 37, "base_points": 624, "folded_columns": 52,
                  "residuals": 1, "decompositions": tagged["decompositions"],
                  "candidates_to_rank": tagged["decompositions_examined_to_rank"],
                  "full_fp_muls": count(dense_p37, "fp_muls"),
                  "tagged_fp_muls": count(tagged, "fp_muls"),
                  "full_group_ops": count(dense_p37, "group_ops"),
                  "tagged_group_ops": count(tagged, "group_ops"),
                  "table_live_requested_bytes": tagged["table_live_requested_bytes"],
                  "tagged_lookup_calls": tagged["tagged_lookup_calls"]}
    return {"rows": rows, "tagged_followup": tagged_row,
            "class": "counted exact-oracle one-target improvement; no priced IC/rho row",
            "study": "research/twist_index_calculus_20261020/",
            "report": "research/twist_index_calculus_20261020/QUARTIC_TWIST24_REPORT.pdf"}


def quartic_polynomial_component() -> dict:
    """Copy native one-target polynomial observations outside priced rows."""
    def without_l0(value):
        if isinstance(value, dict):
            return {k: without_l0(v) for k, v in value.items() if not k.endswith("_ms_l0")}
        if isinstance(value, list):
            return [without_l0(v) for v in value]
        return value

    rows = []
    for arm in ("k123", "k12", "k1"):
        record = load(SOURCES[f"quartic_poly_{arm}"])
        audit = load(SOURCES[f"quartic_poly_{arm}_audit"])
        if arm != "k123":
            repeat = load(SOURCES[f"quartic_poly_{arm}_aa"])
            if without_l0(record) != without_l0(repeat):
                raise SystemExit(f"quartic polynomial {arm}: A/A mismatch")
        if (record["status"] != "pass" or audit["status"] != "pass"
                or record["p"] != audit["p"] != 37
                or record["n"] != audit["n"] != 1_873_633
                or record["recovered"] != audit["recovered"] != 271
                or record["anchored_rank"] != audit["anchored_rank"] != 4
                or record["counted_ic_fp_muls"] != audit["ic_counted_fp_muls"]
                or record["counted_ic_group_ops"] != audit["ic_counted_group_ops"]
                or record["rho"]["fp_muls"] != audit["rho_counted_fp_muls"]
                or record["rho"]["group_ops"] != audit["rho_counted_group_ops"]
                or len(record["trace"]) != audit["queries"]
                or len(record["selected_relations"]) != audit["selected_rows"]):
            raise SystemExit(f"quartic polynomial {arm}: incomplete replay")
        rows.append({"patterns": record["enabled_patterns"],
                     "queries": audit["queries"], "rank": audit["anchored_rank"],
                     "relations": audit["audited_signed_relations"],
                     "ic_fp_muls": audit["ic_counted_fp_muls"],
                     "ic_group_ops": audit["ic_counted_group_ops"],
                     "rho_fp_muls": audit["rho_counted_fp_muls"],
                     "rho_group_ops": audit["rho_counted_group_ops"]})
    return {"rows": rows, "class": "counted native polynomial path; no priced IC/rho row",
            "report": "research/twist_index_calculus_20261020/MIXED_POLYNOMIAL_REPORT.pdf"}


def quartic_thin_component() -> dict:
    """Show the complete preregistered native thinning grid outside priced rows."""
    def strip_timing(value):
        if isinstance(value, dict):
            return {key: strip_timing(item) for key, item in value.items()
                    if not key.endswith("_ms_l0")}
        if isinstance(value, list):
            return [strip_timing(item) for item in value]
        return value

    summary = load(SOURCES["quartic_thin_validation"])
    if summary["status"] != "pass" or summary["workloads"] != 21 or len(summary["rows"]) != 21:
        raise SystemExit("quartic thinning: incomplete validation grid")
    rows = []
    for item in summary["rows"]:
        p, seed, j = (item[k] for k in ("p", "seed", "retained_l2_orbits"))
        stem = f"quartic_thin_p{p}_seed{seed}_j{j}_"
        raw = load(SOURCES[stem + "v1"])
        aa = load(SOURCES[stem + "aa_v1"])
        audit = load(SOURCES[stem + "audit_v1"])
        audit_aa = load(SOURCES[stem + "audit_aa_v1"])
        if (sha256(SOURCES[stem + "v1"]) != item["raw_sha256"]
                or sha256(SOURCES[stem + "audit_v1"]) != item["audit_sha256"]
                or raw["status"] != item["status"] != audit["status"]
                or raw["recovered"] != audit["recovered"] != 271
                or raw["anchored_rank"] != audit["anchored_rank"] != raw["folded_columns"]
                or raw["counted_ic_fp_muls"] != item["ic_counted_fp_muls"]
                or raw["counted_ic_group_ops"] != item["ic_counted_group_ops"]
                or raw["rho"]["fp_muls"] != item["rho_counted_fp_muls"]
                or raw["trace"][-1]["query_index"] + 1 != item["processed_queries"]
                or audit["expected_signed_relations"] != item["exact_prefix_relations"]
                or audit["polynomial_signed_relations"] != item["polynomial_prefix_relations"]
                or audit != audit_aa
                or strip_timing(raw) != strip_timing(aa)):
            raise SystemExit(f"quartic thinning: source/summary mismatch at {p}/{seed}/{j}")
        rows.append({"p": p, "seed": seed, "l2_orbits": j,
                     "physical_base": raw["base_size"], "folded_columns": raw["folded_columns"],
                     "queries": item["processed_queries"], "rank": item["rank"],
                     "exact_relations": item["exact_prefix_relations"],
                     "polynomial_relations": item["polynomial_prefix_relations"],
                     "system_failures": item["system_failures"], "status": item["status"],
                     "ic_fp_muls": item["ic_counted_fp_muls"],
                     "ic_group_ops": item["ic_counted_group_ops"],
                     "full_over_candidate_fp_ratio": item["full_base_over_candidate_fp_ratio"],
                     "rho_fp_muls": item["rho_counted_fp_muls"]})
    if (summary["full_rank_recoveries"] != 21 or summary["full_base_parity_checks"] != 6
            or not summary["mutation_rejected"]):
        raise SystemExit("quartic thinning: incomplete rank/parity/mutation checks")
    reuse = load(SOURCES["quartic_peeled_reuse"])
    if (reuse["status"] != "pass" or len(reuse["runs"]) != 6
            or reuse["total_finite_peels"] != 142_248
            or reuse["total_intra_query_duplicates"] != 2
            or reuse["total_cross_query_duplicates"] != 788
            or not all(reuse["controls"].values())):
        raise SystemExit("quartic thinning: peeled-orbit reuse record invalid")
    return {"rows": rows, "class": "counted native polynomial base-shape path; no priced IC/rho row",
            "report": "research/twist_index_calculus_20261020/K1_THIN_NATIVE_REPORT.pdf",
            "peeled_reuse": {"finite_peels": reuse["total_finite_peels"],
                             "local_duplicates": reuse["total_intra_query_duplicates"],
                             "cross_duplicates": reuse["total_cross_query_duplicates"],
                             "report": "research/twist_index_calculus_20261020/K1_PEELED_ORBIT_REUSE.pdf"}}


PLANNER_ARMS = ["half-base", "double-base", "rootfind", "full-rank", "random-targets"]


def planner_component() -> dict:
    """The `ic plan` / `ic bench --auto` planner checked on six prime curves
    outside its evidence: research/ic_planner_validation_20261020, copied from
    analysis/summary.json (jq over ecbench compare/band/table output) and the
    plan arm of each frozen spec. Tooling validation: the plan is the existing
    best recipe, chosen automatically, so no row of tables A-C moves. The
    supplementary curves are prime_search curves outside the registry and are
    named by tag only (the study's amendment 1)."""
    rows = []
    for r in load(SOURCES["planner_validation"]):
        alts = {a["arm"]: a for a in r["alternatives"]}
        if sorted(alts) != sorted(PLANNER_ARMS) or r["aa"]["ratio"] != 1.0:
            raise SystemExit(f"planner validation {r['curve_tag']}: unexpected arms or a failed A/A")
        spec = load(f"research/ic_planner_validation_20261020/specs/{r['curve_tag']}.json")
        plan = next(a for a in spec["arms"] if a["name"] == "plan")["method"]["params"]
        primary = r["set"].startswith("primary")
        rows.append({"tag": r["curve_tag"], "primary": primary,
                     "curve": r["curve"] if primary else None, "log2_r": r["log2_r"],
                     "plan": plan,
                     "alternatives": [{k: alts[a][k] for k in ("arm", "ops_ratio", "ci95", "band_ratio", "verdict")}
                                      for a in PLANNER_ARMS],
                     "plan_over_rho": r["plan_over_rho"],
                     "predicted_plan_over_rho": r["predicted_plan_over_rho"],
                     "weights": r["weights"]})
    return {"rows": rows, "planner": "ic-planner/1",
            "study": "research/ic_planner_validation_20261020/",
            "report": "research/ic_planner_validation_20261020/REPORT.pdf",
            "class": "engineering"}

# Arms and fit ranges the bitop/v1 prime-ladder section shows, in the order
# research/bitop_ladder_20261019/PROTOCOL.md lists them.  rho-neg-aa is left
# out: it is rho-neg run again by construction (the study's A/A control).
BITOP_ARMS = ("rho-neg", "bsgs-neg", "kangaroo", "ic-pair-rule", "ic-pair-b32", "ic-rootfind-m3-rule")
BITOP_FITS = ("16-26", "16-28", "16-32", "33-40")


def bitop_ladder() -> dict:
    """Index calculus with a per-size base on the 16-40-bit prime ladder in
    bitop/v1: research/bitop_ladder_20261019, copied from its summary.json
    (ecbench bound fits and per-curve mean bitop/v1 over rho-neg, both
    computed there).  A parameter-selection result in its own unit: it moves
    no row of tables A-C."""
    sm = load(SOURCES["bitop_ladder"])
    fits = []
    for arm in BITOP_ARMS:
        for rng_key in BITOP_FITS:
            f = sm["fits"].get(f"{arm}-{rng_key}")
            if f is None:
                continue
            fits.append({
                "arm": arm, "bits": rng_key, "tier": f["tier"], "sizes": f["sizes"], "runs": f["runs"],
                "alpha_additions": f["alpha_additions"], "alpha_additions_ci95": f["alpha_additions_ci95"],
                "alpha_bitops": f["alpha_bitops"], "alpha_bitops_ci95": f["alpha_bitops_ci95"],
                "ratio_to_floor": f["ratio_to_floor"], "ratio_to_floor_ci95": f["ratio_to_floor_ci95"],
                "bound_id": f["bound_id"],
            })
    gap = sm["gap_to_rho"]
    return {"fits": fits, "gap_to_rho": {"arms": gap["arms"], "rows": gap["rows"], "note": gap["note"]},
            "before_arm": "ic-pair-b32", "after_arm": "ic-pair-rule", "unit": sm["unit"],
            "study": "research/bitop_ladder_20261019/", "source": SOURCES["bitop_ladder"],
            "protocol": "research/bitop_ladder_20261019/PROTOCOL.md",
            "class": "parameter selection (base size per size, chosen on a separate train panel in bitop/v1)"}


def hec_bitop() -> dict:
    """The hyperelliptic genus-2/3/4 rows of round seven re-priced in bitop/v1
    with both arms counted and a full-width rho walk: research/hec_bitop_20261020,
    copied from its analysis.json (ratios, bootstrap intervals and slopes
    computed there by examples/hec_bitop_analyse.rs).  The before mark is round
    seven's renormalised in-situ genus-4 figure and fit, copied from its frozen
    files.  Not an elliptic curve and a re-pricing (accounting): it moves no row
    of tables A-C."""
    an = load(SOURCES["hec_bitop"])
    if an.get("schema") != "hec-bitop-analysis/v1":
        raise SystemExit(f"{SOURCES['hec_bitop']}: unexpected schema {an.get('schema')!r}")
    rows = [{
        "genus": r["genus"], "p": r["p"], "n": int(r["n"]), "log2_n": r["log2_n"],
        "ic_runs": r["ic_runs"], "rho_runs": r["rho_runs"], "verified": r["verified"],
        "ic_over_rho": r["ic_over_rho"], "ic_over_rho_ci95": r["ic_over_rho_ci95"],
        "excluding_validation": r["ic_over_rho_excluding_validation"],
        "post_hoc_without_rho_precompute": r["post_hoc_ic_over_rho_without_rho_precompute"],
        "post_hoc_oracle_doubled": r["post_hoc_ic_over_rho_oracle_doubled"],
        "in_situ_full_width_rho": r["in_situ_s_ic_over_s_rho"],
        "rho_precompute_share": r["rho_precompute_share"],
    } for r in an["rows"]]
    slopes = [{"genus": int(g), "rows": f["rows"], "slope": f["slope"], "slope_ci95": f["slope_ci95"],
               "degenerate_resamples": f["degenerate_resamples"]}
              for g, f in sorted(an["fits"].items(), key=lambda kv: int(kv[0]))]
    r7 = next(r for r in load(SOURCES["hec_round7_rows"]) if r["genus"] == 4 and r["p"] == 61)
    r7fit = load(SOURCES["hec_round7_fits"])["4"]["ratio_corr_B"]
    return {"rows": rows, "slopes": slopes, "unit": an["unit"], "resamples": an["resamples"],
            "before": {"genus": 4, "p": 61, "n": r7["N"], "ic_over_rho": r7["ratio_corr_B"],
                       "unit": "in-situ group operations, wall-clock-calibrated linear algebra and oracle, "
                               "rho renormalised to its ideal, 8-bit rho walk (round seven)",
                       "slope": r7fit["slope"], "slope_ci95": r7fit["ci95"],
                       "source": SOURCES["hec_round7_rows"], "fits_source": SOURCES["hec_round7_fits"]},
            "study": "research/hec_bitop_20261020/", "readme": "research/hec_bitop_20261020/README.md",
            "source": SOURCES["hec_bitop"], "protocol": "research/hec_bitop_20261020/PROTOCOL.md",
            "class": "accounting"}


def s5_c4_component() -> dict:
    """The plain-S5 C4 solver-stage improvement, separate from full-pipeline rows."""
    summary = load(SOURCES["s5_c4_component"])
    arms = {row.get("arm"): row for row in summary.get("arms", [])}
    before = arms.get("committed", {})
    after = arms.get("sparsest+chains+replay", {})
    if (before.get("n") != 13 or before.get("solves") != 13
            or after.get("n") != 12 or after.get("solves") != 13
            or after.get("agree") != 13 or after.get("replays", []).count("Replayed") != 11
            or after.get("replays", []).count("FellBack") != 1):
        raise SystemExit("plain-S5 C4 component summary is incomplete or changed")
    ratio = after["ratio_of_means"]
    if not after["paired_min"] <= ratio <= after["paired_max"]:
        raise SystemExit("plain-S5 C4 ratio of means is outside its paired range")
    return {
        "before_muls": before["mean"]["total_muls"],
        "before_n": before["n"],
        "after_muls": after["mean"]["total_muls"],
        "after_n": after["n"],
        "executions": after["solves"],
        "oracle_equal": after["agree"],
        "shape_replays": after["replays"].count("Replayed"),
        "fallbacks": after["replays"].count("FellBack"),
        "ratio": ratio,
        "paired_min": after["paired_min"],
        "paired_max": after["paired_max"],
        "log2_before": before["log2_mean_c4"],
        "log2_after": after["log2_mean_c4"],
        "study": "research/s5_plain_c4_options_20261019/",
        "report": "research/s5_plain_c4_options_20261019/REPORT.pdf",
        "source": SOURCES["s5_c4_component"],
        "class": "engineering",
    }
def pkm_symmetric_component() -> dict:
    """The symmetric PKM tower's F4 stage against the plain S3-chain tower at m = 4,
    copied from the uncontended rows of research/pkm_symmetric_lead1_20261026 (f4_fp,
    p = 786433, two random targets per cell). A solver-stage diagnostic: no pipeline
    is priced and no row of tables A-C moves."""
    rows = _jsonl(SOURCES["pkm_symmetric_component"])
    cells = {}
    for r in rows:
        cells.setdefault((r["N"], r["arm"]), []).append(r)
    out = []
    for (n, arm), rs in sorted(cells.items()):
        if len(rs) != 2 or len({(r["D"], r["max_cols"], r["last_productive"]) for r in rs}) != 1:
            raise SystemExit(f"pkm symmetric component: cell N={n} {arm} is incomplete or its targets disagree")
        if any(r["timed_out"] or not r["inconsistent"] for r in rs):
            raise SystemExit(f"pkm symmetric component: cell N={n} {arm} did not finish")
        out.append({"m": rs[0]["m"], "N": n, "arm": arm, "D": rs[0]["D"],
                    "last_productive": rs[0]["last_productive"], "max_input_degree": rs[0]["max_input_degree"],
                    "max_cols": rs[0]["max_cols"], "field_ops": max(r["field_ops"] for r in rs),
                    "s_max": max(r["ms"] for r in rs) / 1000})
    by = {(r["N"], r["arm"]): r for r in out}
    before, after = by.get((12, "plain-chain")), by.get((12, "symmetric"))
    if not before or not after:
        raise SystemExit("pkm symmetric component: the N = 12 pair is missing")
    return {"rows": out, "before": before, "after": after,
            "ops_ratio": before["field_ops"] / after["field_ops"],
            "time_ratio": before["s_max"] / after["s_max"],
            "width_ratio": before["max_cols"] / after["max_cols"],
            "study": "research/pkm_symmetric_lead1_20261026/",
            "report": "research/pkm_symmetric_lead1_20261026/README.md",
            "source": SOURCES["pkm_symmetric_component"],
            "class": "solver-stage diagnostic", "validation": NOT_VALIDATED}


MT_FIELDOPS_EVIDENCE = "benchmarks/20261112-mt-fieldops-v5"


def mt_fieldops_component() -> dict:
    """Multi-target IC (icbest = cheapest of ic5, ic5ks, ic5w, ic5rw per configuration and price) against the
    cheapest multi-target rho of the same counted field layer (rhobest = best of 10 runs of Kuhn-Struik retention
    rho rho2xks and distinguished-point rho rhodpu) and a paired BSGS, with every arm's native work (step-index
    hashes, canonicalisations, offset-step indices) counted and priced at h as section 5a requires, from
    research/mt_fieldops_v5_20261112 (33 fresh prime-order curves at 24-32 bits, 3366 runs). Supersedes v4
    (research/mt_fieldops_v4_20261112), v3 and v2. Medians and bootstrap intervals are copied from summary.json
    (analyze.py); I/M = 10, h in {0, 0.1, 1}. A multi-target regime outside tables A-C; its standing comes from the
    benchmarks directory's VALIDATION.json."""
    summary = load(SOURCES["mt_fieldops_component"])
    errs = checked_evidence_dir(REPO / MT_FIELDOPS_EVIDENCE, REPO)
    cells = sorted({(x["bits"], x["T"]) for x in summary})
    rows = []
    for bits, t in cells:
        def q(vs, h):
            x = next(y for y in summary if y["cand"] == "icbest" and y["vs"] == vs and y["cI"] == 10 and y["bits"] == bits
                     and y["T"] == t and y["h"] == h)
            return {"median": x["median"], "ci95": [x["lo"], x["hi"]], "n": x["n"]}
        band = {str(h): q("rhobest", h) for h in (0, 0.1, 1)}
        verdict = ("cheaper" if all(v["ci95"][1] < 1 for v in band.values())
                   else "dearer" if all(v["ci95"][0] > 1 for v in band.values()) else "unranked")
        rows.append({"bits": bits, "T": t, "rho": band, "bsgs": {str(h): q("bsgs2", h) for h in (0, 1)},
                     "verdict": verdict})
    return {"rows": rows, "study": "research/mt_fieldops_v5_20261112/",
            "report": "research/mt_fieldops_v5_20261112/REPORT.pdf", "source": SOURCES["mt_fieldops_component"],
            "v4": "research/mt_fieldops_v4_20261112/",
            "previous": "research/mt_fieldops_v3_20261111/",
            "correction": "research/mt_rho_start_fix_20261111/",
            "class": "multi-target method",
            "validation": ("validated: replay certificate, validator report and the rho reference (cheapest standard "
                           "multi-target rho of this harness: retention rho or distinguished-point rho) with the §5a band "
                           f"({MT_FIELDOPS_EVIDENCE}/VALIDATION.json)") if not errs else (
                f"not validated: the gate refuses {MT_FIELDOPS_EVIDENCE}/VALIDATION.json (validator status "
                "insufficient_evidence for a ranking, strongest_available false); the measurement itself replays "
                "exactly and recomputes"),
            "validated": not errs}


GENUS4_FOLLOWUP_EVIDENCE = "benchmarks/20261118-genus4-followup"


def genus4_followup_component() -> dict:
    """Genus-4 hyperelliptic IC (genus_ladder arm x: double large prime, parity prefilter, coordinate Wiedemann,
    unit-T walk, Ferrari quartic test, SGE; arm w without Ferrari and SGE) against window-free plain rho measured in
    the same binary and against the ideal negation-rho bound sqrt(pi r/4), at p = 16411 on 54 targets of 3 curves
    (research/genus4_followup_20261118, frozen protocol; validator: benchmarks/20261118-genus4-followup).  Ratios at
    w GAE per native F_p operation; the frozen Q3 reading, the post-hoc closed-form references and the per-curve
    split (validator finding F7) are copied from the study's JSON."""
    an = load(SOURCES["genus4_followup"])
    sens = load(SOURCES["genus4_followup_sens"])
    pc = load(SOURCES["genus4_followup_curves"])
    errs = checked_evidence_dir(REPO / GENUS4_FOLLOWUP_EVIDENCE, REPO)
    if an.get("n_keys") != 108 or not all(an["gates"].values()):
        raise SystemExit(f"{SOURCES['genus4_followup']}: expected 108 keys and passing gates")
    arms = {}
    for a in ("x", "w"):
        v = an["arms"][a]
        arms[a] = {"q3": {n: v[f"Q3_w{n}"] for n in ("0", "0.1", "1")}, "q4_w1": v["Q4_w1"],
                   "plain_theory_w1": sens[a]["vs_plain_theory_w1"], "neg_ideal": {n: sens[a][f"vs_neg_ideal_w{n}"] for n in ("0.1", "1")},
                   "seed_stability": sens[a]["q3_w1_hi_over_50_seeds"], "la_share": v["share_la"]}
    po = load(SOURCES["genus4_prime_order"])
    po_errs = checked_evidence_dir(REPO / "benchmarks/20261118-genus4-prime-order", REPO)
    prime_order = {"validated": not po_errs, "tune": po["tune"], "rows": [], "slope": po["slope"],
                   "study": "research/genus4_prime_order_20261118/",
                   "results": "research/genus4_prime_order_20261118/RESULTS.md",
                   "errata": "research/genus4_prime_order_20261118/ERRATA.md",
                   "validator": "benchmarks/20261118-genus4-prime-order/validator-report.md"}
    for pr, cell in po["primes"].items():
        for arm, v in cell["arms"].items():
            prime_order["rows"].append({"p": int(pr), "arm": arm,
                                        "neg": {n: v[f"neg_w{n}"] for n in ("0", "0.1", "1")},
                                        "below_all_w": v["below_neg_all_w"]})
    return {"prime_order": prime_order, "arms": arms, "curves": pc["curves"], "n_targets": an["n_targets"], "n_keys": an["n_keys"],
            "q_over_theory": an["q_mean_over_theory"], "cc_star": an["cc_star"],
            "study": "research/genus4_followup_20261118/", "report": "research/genus4_followup_20261118/REPORT.pdf",
            "results": "research/genus4_followup_20261118/RESULTS.md", "source": SOURCES["genus4_followup"],
            "validator": f"{GENUS4_FOLLOWUP_EVIDENCE}/validator-report.md",
            "class": "algorithmic variant (relation test and linear algebra)",
            "validation": (f"validated: replay certificate, validator report and the ideal negation-rho bound with the "
                           f"§5a band ({GENUS4_FOLLOWUP_EVIDENCE}/VALIDATION.json)") if not errs else
                          f"not validated: the gate refuses {GENUS4_FOLLOWUP_EVIDENCE}/VALIDATION.json",
            "validated": not errs}


def nov13_frontier_diagnostics() -> dict:
    """Dated reconciliation of live implementations and recent diagnostics.

    These studies do not alter tables A-C: several are component-only, and
    the end-to-end GPU/full-Jacobian studies are not independently admitted.
    Keeping them in the generated document makes that boundary auditable.
    """
    methods = (REPO / SOURCES["ecbench_methods_source"]).read_text()
    method_registry = methods.split("pub fn registry()", 1)[1].split("pub fn resolve", 1)[0]
    top_level = len(re.findall(r"MethodDecl\s*\{", method_registry))

    solvers = (REPO / SOURCES["solver_registry_source"]).read_text()
    solver_registry = solvers.split("pub fn solver_registry()", 1)[1].split(
        "pub fn solver_by_name", 1
    )[0]
    solver_count = len(re.findall(r"Box::new\(", solver_registry))
    if '"primo-smt"' not in solvers:
        raise SystemExit("live census: current Primo solver backend is absent")

    optimization = (REPO / SOURCES["optimization_source"]).read_text()

    def rust_string_array(name: str) -> list[str]:
        m = re.search(rf"const {name}:.*?=\s*&\[(.*?)\];", optimization, re.S)
        if not m:
            raise SystemExit(f"live census: cannot find {name}")
        return re.findall(r'"([^"]+)"', m.group(1))

    pdp3 = rust_string_array("PDP3_ENGINES")
    pkm = rust_string_array("PKM_TOWER_ENGINES")
    if min(top_level, solver_count, len(pdp3), len(pkm)) <= 0:
        raise SystemExit("live census unexpectedly found an empty implementation class")

    ftb = load(SOURCES["fes_then_batched"])
    ftb_range = [x["recomputed"] for x in ftb["secondary"]["ftb_over_if4_range"]]
    ftb_rho = [{"cell": x["name"].split("/", 1)[0], "ratio": x["recomputed"]}
               for x in ftb["secondary"]["distance_to_rho"]]

    gpu_raw = load(SOURCES["gpu_fes_e2e"])
    gpu_rows = []
    for instance, rec in sorted(gpu_raw.items()):
        by_solver = {r["solver"]: r for r in rec["rows"]}
        inherited, gpu = by_solver["inherited-f4"], by_solver["fes-f2-gpu"]
        mean = statistics.mean
        row = {
            "instance": instance,
            "gpu_over_inherited_counted": mean(gpu["s"]) / mean(inherited["s"]),
            "inherited_over_gpu_wall": mean(inherited["row_wall_s"]) / mean(gpu["row_wall_s"]),
            "inherited_over_rho": mean(inherited["s_over_rho"]),
            "gpu_over_rho": mean(gpu["s_over_rho"]),
        }
        cpu = by_solver.get("fes-f2")
        row["cpu_fes_over_gpu_wall"] = (
            mean(cpu["row_wall_s"]) / mean(gpu["row_wall_s"]) if cpu else None
        )
        gpu_rows.append(row)

    kernel1, kernel2 = load(SOURCES["gpu_kernel_round1"]), load(SOURCES["gpu_kernel_round2"])
    gray = {k: v["ratio_cand_over_base"] for k, v in kernel1["fes_gray"].items()}
    block = {k: v["B6"]["ratio"] for k, v in kernel2["fes"].items()}
    mac1 = [v["ratio_cand_over_base"] for v in kernel1["macaulay_variants"]["S1024"].values()]
    mac2 = [v["D1024"]["ratio"] for v in kernel2["mac"].values()]

    audit = (REPO / SOURCES["rust_deep_audit"]).read_text()
    for required in ("1.043 [1.028, 1.058]", "wall ns/GAE ratio 0.486", "342.9 →"):
        if required not in audit:
            raise SystemExit(f"Rust audit changed; reconcile missing fragment {required!r}")

    transfer = load(SOURCES["transfer_negation_remeasure"])
    transfer_total = sum(transfer["counts"].values())
    transfer_unresolved = sum(v for k, v in transfer["counts"].items() if "unresolved" in k)

    full_j = load(SOURCES["full_jacobian_ic"])
    full_j_min_group = min(
        arm["ratio_best_band"][0]
        for row in full_j["rows"]
        for name, arm in row["arms"].items()
        if name in {"A", "B"}
    )

    groebner = load(SOURCES["groebner_free"])
    paired_cells = [c for c in groebner["cells"] if c["floor"] is not None]
    lin_over_floor = [c["floor"]["lin_over_floor_online"] for c in paired_cells]
    n41 = next(c for c in groebner["cells"] if c["n"] == 41)
    n59 = next(c for c in groebner["cells"] if c["n"] == 59)

    build_steps = load(SOURCES["folded_build_steps"])
    build_rows = []
    for cell, rec in sorted(build_steps.items()):
        med = {k: v["median"] for k, v in rec["per_pair_ns"].items()}
        build_rows.append({"cell": cell, "whole_ns_per_pair": med["whole"],
                           "stream_and_sort_ns_per_pair": med["stream_push"] + med["sort_fill"],
                           "stream_and_sort_share": (med["stream_push"] + med["sort_fill"]) / med["whole"]})

    layout = load(SOURCES["folded_filter_layout"])
    layout_rows = [{"cell": cell, "low_over_top_build": rec["ab_build"],
                    "rounds": rec["rounds"], "dropped": rec["dropped"],
                    "identity_mismatches": rec["identity_mismatches"]}
                   for cell, rec in sorted(layout.items()) if cell != "keep_top_default"]

    return {
        "as_of": "2026-11-14",
        "ranking_effect": "none: no row of tables A-C changes",
        "live_census": {"top_level_methods": top_level, "solver_backends": solver_count,
                        "pdp3_engines": len(pdp3), "pkm_tower_engines": len(pkm),
                        "nested_algorithms": solver_count + len(pdp3) + len(pkm),
                        "pdp3_names": pdp3, "pkm_tower_names": pkm,
                        "new_unbenchmarked_backends": [{
                            "id": "primo-smt",
                            "scope": "binary-field descent through descent-algebraic",
                            "status": "correctness-qualified; no matched performance record",
                            "prime_field_route": False,
                            "source": SOURCES["primo_readme"],
                        }]},
        "fes_then_batched": {"ftb_over_inherited_f4_range": ftb_range,
                             "distance_to_rho": ftb_rho, "validation": "validated arithmetic; no ranked row"},
        "gpu_fes_e2e": {"rows": gpu_rows, "validation": "pcc:unverified; one pod; no independent replay"},
        "gpu_components": {
            "gray_over_old": {k: gray[k] for k in ("fes26", "fes30")},
            "block_b6_over_gray": {k: block[k] for k in ("fes30", "fes32")},
            "fes30_block_b6_over_old": gray["fes30"] * block["fes30"],
            "macaulay_shared1024_over_old_range": [min(mac1), max(mac1)],
            "macaulay_2d_over_shared1024_range": [min(mac2), max(mac2)],
            "validation": "component-only; no end-to-end promotion",
        },
        "rust_diagnostics": {
            "rho_lanes8": {"ops_ratio": 1.043, "ops_ci95": [1.028, 1.058],
                           "e2e_wall_ratio": .761, "e2e_wall_ci95": [.735, .788]},
            "rho_lanes32": {"ops_ratio": 1.149, "ops_ci95": [1.100, 1.200],
                            "e2e_wall_ratio": .639, "e2e_wall_ci95": [.608, .670]},
            "rootfind_prime_batch": {"ops_ratio": 1.0, "wall_ns_per_gae_ratio": .486,
                                     "wall_ci95": [.468, .504],
                                     "mean_solve_wall_ms": [342.9, 166.5]},
            "validation": "pcc:unverified L0 diagnostics",
        },
        "transfer_remeasure": {"rows": transfer_total, "below": len(transfer["below_any"]),
                               "above": transfer_total - transfer_unresolved,
                               "unresolved_lower_bound": transfer_unresolved,
                               "validation": "admitted follow-up validator; pcc:unverified"},
        "full_jacobian": {"min_group_only_ratio": full_j_min_group,
                          "per_arm": full_j["verdict"]["per_arm"],
                          "verdict": full_j["verdict"]["verdict"],
                          "validation": "pcc:unverified L0"},
        "groebner_free": {"lin_over_pair_floor_range": [min(lin_over_floor), max(lin_over_floor)],
                          "n41_memory_mb": {"linear": n41["lin_vm_hwm_kb"] / 1000,
                                            "pair_floor": n41["floor"]["vm_hwm_kb"] / 1000},
                          "n59_linear_memory_mb": n59["lin_vm_hwm_kb"] / 1000,
                          "counted_slope_delta": groebner["counted_slopes"]["delta"],
                          "counted_slope_delta_ci95": groebner["counted_slopes"]["delta_ci95"],
                          "validation": "pcc:unverified stage diagnostic"},
        "folded_pair_build": {"steps": build_rows, "layout": layout_rows,
                              "keep_top_default": layout["keep_top_default"],
                              "validation": "component A/B; no E2E claim"},
        "prime_leads_chase": {"result": "prospective/inconclusive; no sub-sqrt prime result",
                              "validation": "desk analysis only"},
    }


def _jsonl(rel: str) -> list[dict]:
    return [json.loads(x) for x in (REPO / rel).read_text().splitlines() if x.strip()]


def ghs_weak_n4() -> dict:
    """Plane-quartic (Diem/GHS) index calculus on the GHS-weak family
    E0/F_{q^3} with 4 | #E0(K), from research/quartic_n4_20261019. Copied from
    its frozen summaries (rows, fits and phase exponents are computed there).
    A whole-method cold one-target measurement against a matched plain rho on
    one special family only; it is not a generic-curve or standard-curve row and
    enters none of tables A-C. Prices are in F_q-multiplication equivalents at
    0, 0.1 and 1 GAE per unpriced operation."""
    recs = _jsonl(SOURCES["ghs_weak_n4"])
    prim = _jsonl(SOURCES["ghs_weak_n4_primary"])
    rows = [{"arm": r["arm"], "q": r["q"], "units_ok": r["units_ok"], "units": r["units"],
             "rho_runs": r["rho_runs"], "ic_meq": r["ic_meq"], "rho_meq": r["rho_meq"],
             "ratio": r["ratio"], "ratio_lo": r["ratio_lo"], "ratio_hi": r["ratio_hi"],
             "resolved": r["resolved"]} for r in recs if "arm" in r and "q" in r]
    fits = {"all_sizes": [r for r in recs if "fit" in r],
            "all_sizes_phase_exponents": [r for r in recs if "phase_exponents" in r],
            "primary_range": [r for r in prim if "fit" in r],
            "primary_range_phase_exponents": [r for r in prim if "phase_exponents" in r]}
    return {"rows": rows, "fits": fits, "class": "advance (restricted to the GHS-weak family)",
            "baseline_arm": "A0r", "study": "research/quartic_n4_20261019/",
            "report": "research/quartic_n4_20261019/README.md"}


def ghs_weak_n4v2() -> dict:
    """N4 v2 (research/quartic_n4v2_20261020): the same GHS-weak family over q = 2^8..2^22, frozen
    B0 against four changes (sorted bucketing S, SGE + block Lanczos L, double large primes D, both
    DL) and against plain and negation-map rho. Copied from the frozen summary (computed there);
    restricted to one special family, outside tables A-C."""
    recs = _jsonl(SOURCES["ghs_weak_n4v2"])
    arms = ("B0", "DL")
    rows = [r for r in recs if r.get("kind") == "ratio" and r["ic"] in arms]
    fits = [r for r in recs if r.get("kind") == "fit" and r["range"] in ("full", "high")]
    paired = [r for r in recs if r.get("kind") == "paired" and r["ref"] == "B0" and r["arm"] in ("L", "D", "DL")]
    cross = [r for r in recs if r.get("kind") == "crossover" and r["ic"] in ("B0", "DL") and r["rho"] == "neg"]
    return {"rows": rows, "fits": fits, "paired": paired, "crossovers": cross,
            "class": "improvement over the frozen N4 B0 (restricted to the GHS-weak family)",
            "baseline_arm": "B0", "headline_arm": "DL", "study": "research/quartic_n4v2_20261020/",
            "report": "research/quartic_n4v2_20261020/README.md"}


GHS_CD_CHAIN_EVIDENCE = "research/quartic_dl1_cd_sqrt_20261113/combo/validation"


def ghs_weak_cd_chain() -> dict:
    """c_D = 1.7 with the fixed-exponent square-root chain against the frozen N4 v2 DL (c_D = 2.0), same instances,
    k = 18..22 (research/quartic_dl1_cd_sqrt_20261113/combo). Ratios copied from analysis.json (geometric means over
    seeds 1..3 of the per-seed cold M-eq ratio, frozen grid constants; additions priced at 0, 0.5 and 1 M-eq). Its
    standing comes from combo/validation/VALIDATION.json."""
    a = load(SOURCES["ghs_weak_cd_chain"])
    errs = checked_evidence_dir(REPO / GHS_CD_CHAIN_EVIDENCE, REPO)
    qs = (262111, 524287, 1048507, 2097091, 4194271)
    rows = []
    for y in ("DL", "DL1", "D"):
        for q in qs:
            r = {"arm": y, "q": q, "k": q.bit_length()}
            for w in ("0.0", "0.5", "1.0"):
                x = a["ratios"][f"B170/BASE/{y}/{q}/{w}"]
                r[w] = {"geomean": x["geomean"], "max": x["max"], "all_below_1": x["all_below_1"]}
            rows.append(r)
    manifest = json.loads((REPO / GHS_CD_CHAIN_EVIDENCE / gate.MANIFEST).read_text()) if not errs else {}
    band = manifest.get("rho_reference", {}).get("gae_band", {})
    return {"rows": rows, "headline": a["headline_DL_robust_all_k"], "rho_band_k22": band,
            "study": "research/quartic_dl1_cd_sqrt_20261113/",
            "report": "research/quartic_dl1_cd_sqrt_20261113/REPORT.pdf", "source": SOURCES["ghs_weak_cd_chain"],
            "class": "component improvement over the frozen N4 v2 DL (restricted to the GHS-weak family)",
            "validation": (f"validated: replay certificate, validator report and the negation-map rho reference with the "
                           f"§5a band ({GHS_CD_CHAIN_EVIDENCE}/VALIDATION.json)") if not errs else (
                "not validated: " + "; ".join(errs)),
            "validated": not errs}


def ghs_cd_chain_md(g: dict) -> list[str]:
    L = ["", "## GHS-weak E0/F_{q^3}: c_D = 1.7 with a fixed-exponent square root against the frozen DL, outside tables A–C", "",
         "Same instances as the N4 v2 section (k = 18..22, seeds 1–3): the double-large-prime factor base shrunk from "
         "c_D = 2.0 to 1.7 and the per-pair square root computed by a fixed addition chain (same values). Cold M-eq of the "
         "new configuration divided by the frozen DL on the same instance; geometric mean over seeds, with mod-ell and "
         "F_q additions priced at 0 (the frozen model), 0.5 and 1 M-eq each. ✓ = below 1 at every seed. "
         f"Class: {g['class']}. {g['validation']}.", "",
         "| IC arm | k | additions 0 | 0.5 | 1 |", "|:--|--:|--:|--:|--:|"]
    f = lambda x: f"{x['geomean']:.3f}" + (" ✓" if x["all_below_1"] else "")
    for r in g["rows"]:
        L.append(f"| {r['arm']} | {r['k']} | {f(r['0.0'])} | {f(r['0.5'])} | {f(r['1.0'])} |")
    b = g["rho_band_k22"]
    if b:
        L += ["", "DL with both changes against the frozen negation-map rho at k = 22 (mean cold M-eq, §5a band): "
              + ", ".join(f"w = {w}: {b[w]['ic'] / b[w]['rho']:.4f}" for w in ("0", "0.1", "1")) + "."]
    L += ["", f"Study: [{g['study']}](../../{g['study']}); [report](../../{g['report']}); source `{g['source']}`. "
          "Wall time is not claimed (local L0 runs; CPU diagnostic in the study).", ""]
    return L


def ghs_cd_chain_html(g: dict) -> str:
    md = ghs_cd_chain_md(g)
    body = "".join(f"<p>{rich(x)}</p>" if x and not x.startswith("|") and not x.startswith("##") else "" for x in md)
    tr = [x for x in md if x.startswith("| ") and not x.startswith("| IC arm")]
    rows = "".join("<tr>" + "".join(f"<td>{esc(c.strip())}</td>" for c in x.strip("|").split("|")) + "</tr>" for x in tr)
    return ('<section id="ghs-weak-cd-chain-20261114"><h2>GHS-weak E0/F<sub>q<sup>3</sup></sub>: c<sub>D</sub> = 1.7 with a '
            'fixed-exponent square root against the frozen DL</h2>' + body +
            '<div class="scroll"><table><thead><tr><th>IC arm</th><th>k</th><th>additions 0</th><th>0.5</th>'
            '<th>1</th></tr></thead><tbody>' + rows + '</tbody></table></div>' +
            gh(SOURCES["ghs_weak_cd_chain"], "Analysis") + '</section>')


GHS_RELSTAGE_EVIDENCE = "research/ic_gw_fasthash_20261114/validation"


def ghs_weak_relstage() -> dict:
    """Relation-stage CPU speed-up at identical counted work: COMBO (open-addressing hashing, no per-candidate
    allocation, prefetch, compiled square-root chain) against v3 at c_D = 1.7 on the GHS-weak instances, k = 18..22
    (research/ic_gw_fasthash_20261114). Ratios copied from analysis.json (relations.cpu, geometric mean over seeds 1..3
    of the two-pass mean; total CPU geometric mean). Standing from validation/VALIDATION.json."""
    a = load(SOURCES["ghs_weak_relstage"])
    errs = checked_evidence_dir(REPO / GHS_RELSTAGE_EVIDENCE, REPO)
    qs = (262111, 524287, 1048507, 2097091, 4194271)
    rows = []
    for q in qs:
        cells = [a["primary_relations_cpu_ratio"][f"COMBO/{q}/{s}"]["mean"] for s in (1, 2, 3)]
        rows.append({"q": q, "k": q.bit_length(), "relations_geomean": a["relations_ratio_geomean_over_seeds"][f"COMBO/{q}"],
                     "relations_max": max(cells), "total_cpu_geomean": a["total_cpu_ratio"][f"COMBO/{q}"]["geomean"]})
    v = a["verdict"]["COMBO"]
    return {"rows": rows, "decision": v["decision"], "aa_floor": a["aa_floor"],
            "study": "research/ic_gw_fasthash_20261114/", "report": "research/ic_gw_fasthash_20261114/REPORT.pdf",
            "source": SOURCES["ghs_weak_relstage"],
            "class": "phase speed-up (relation stage, CPU time) at identical counted work; GHS-weak family only",
            "validation": (f"validated: replay certificate (counted replay and an independent timing replay), validator "
                           f"report and the negation-map rho reference ({GHS_RELSTAGE_EVIDENCE}/VALIDATION.json)")
            if not errs else ("not validated: " + "; ".join(errs)),
            "validated": not errs}


def ghs_relstage_md(g: dict) -> list[str]:
    L = ["", "## GHS-weak E0/F_{q^3}: relation-stage speed-up at identical counted work, outside tables A–C", "",
         "Same instances and configuration as the section above (c_D = 1.7, square-root chain): the relation stage "
         "rewritten with open-addressing hash tables, no per-candidate allocation, prefetch of large-prime vertex slots "
         "and a compiled square-root chain. Every counted field is identical to v3, so cold M-eq and the distance to rho "
         "do not move; the gain is CPU time. Ratio of relations-stage CPU (and DL phase-sum CPU) to v3 on the same unit, one "
         f"unit at a time on a shared 4-vCPU container (L0), two passes in reversed order; A/A floor {g['aa_floor']:.3f}. "
         f"Pre-registered decision: {g['decision']}. Class: {g['class']}. {g['validation']}.", "",
         "| k | relations CPU (geomean over seeds) | worst seed | DL phase-sum CPU |", "|--:|--:|--:|--:|"]
    for r in g["rows"]:
        L.append(f"| {r['k']} | {r['relations_geomean']:.3f} | {r['relations_max']:.3f} | {r['total_cpu_geomean']:.3f} |")
    L += ["", f"Study: [{g['study']}](../../{g['study']}); [report](../../{g['report']}); source `{g['source']}`. "
          "Times are L0 (local container, not an isolated host). The DL phase sum leaves out the instance search and the "
          "D and DL1 linear algebra; whole-process CPU fell only to 0.90–0.96 of v3 in the validator's timing replay "
          "(relation stage 0.43–0.50 there).", ""]
    return L


def ghs_relstage_html(g: dict) -> str:
    md = ghs_relstage_md(g)
    body = "".join(f"<p>{rich(x)}</p>" if x and not x.startswith("|") and not x.startswith("##") else "" for x in md)
    tr = [x for x in md if x.startswith("| ") and not x.startswith("| k ")]
    rows = "".join("<tr>" + "".join(f"<td>{esc(c.strip())}</td>" for c in x.strip("|").split("|")) + "</tr>" for x in tr)
    return ('<section id="ghs-weak-relstage-20261115"><h2>GHS-weak E0/F<sub>q<sup>3</sup></sub>: relation-stage speed-up '
            'at identical counted work</h2>' + body +
            '<div class="scroll"><table><thead><tr><th>k</th><th>relations CPU</th><th>worst seed</th><th>total CPU</th>'
            '</tr></thead><tbody>' + rows + '</tbody></table></div>' +
            gh(SOURCES["ghs_weak_relstage"], "Analysis") + '</section>')


GHS_BLREUSE_EVIDENCE = "research/ic_gw_bl_reuse_20261115/validation"


def ghs_weak_blreuse() -> dict:
    """Block Lanczos with two exact gram identities (MV_prev^T MV from this iteration's V^T MV; V_i^T V_0 by the
    three-term recurrence) against the previous best (COMBO) on the GHS-weak instances, c_D = 1.7, k = 18..22, seeds 1-6
    (research/ic_gw_bl_reuse_20261115). Ratios copied from analysis.json (DL cold M-eq, geometric mean and max over
    seeds; additions priced at 0, 0.5 and 1 M-eq; hash/cmp at 0). Standing from validation/VALIDATION.json."""
    a = load(SOURCES["ghs_weak_blreuse"])
    errs = checked_evidence_dir(REPO / GHS_BLREUSE_EVIDENCE, REPO)
    qs = (262111, 524287, 1048507, 2097091, 4194271)
    rows = []
    for q in qs:
        r = {"q": q, "k": q.bit_length(), "la_lmul": a["la_lmul_ratio"][str(q)]["geomean"]}
        for w in ("0.0", "0.5", "1.0"):
            x = a["ratios"][f"DL/{q}/{w}/0.0"]
            r[w] = {"geomean": x["geomean"], "max": x["max"]}
        rows.append(r)
    g = a["gap_k22"]["ic_mean_meq"]
    manifest = json.loads((REPO / GHS_BLREUSE_EVIDENCE / gate.MANIFEST).read_text()) if not errs else {}
    band = manifest.get("rho_reference", {}).get("gae_band", {})
    return {"rows": rows, "supported": a["supported"], "rho_band_k22": band, "ref_k22": g,
            "study": "research/ic_gw_bl_reuse_20261115/", "report": "research/ic_gw_bl_reuse_20261115/REPORT.pdf",
            "source": SOURCES["ghs_weak_blreuse"],
            "class": "component improvement (linear algebra) over the previous GHS-weak DL configuration; GHS-weak family only",
            "validation": (f"validated: replay certificate, validator report and the negation-map rho reference with the "
                           f"§5a band ({GHS_BLREUSE_EVIDENCE}/VALIDATION.json)") if not errs else (
                "not validated: " + "; ".join(errs)),
            "validated": not errs}


def ghs_blreuse_md(g: dict) -> list[str]:
    L = ["", "## GHS-weak E0/F_{q^3}: block Lanczos without two redundant products, outside tables A–C", "",
         "Same instances and configuration as the two sections above (c_D = 1.7, square-root chain, fast relation stage). "
         "The DL arm's block Lanczos (width 4) no longer computes MV_prev^T MV (it equals columns of this iteration's "
         "V^T MV by M-orthogonality, exact in every path) or V_i^T V_0 for i >= 2 (it follows from the three-term "
         "recurrence's k x k coefficients while no column has been narrowed away; the validator found the frozen guard "
         "too weak in general, and amendment 1, used here, falls back to the direct product from any narrowing on, "
         "costing at most 0.04% more). Every other counted field, the iteration "
         "count and every logarithm are unchanged. Cold M-eq of the DL arm divided by the previous configuration on the "
         "same instance, k = 18..22, seeds 1–6; geometric mean (worst seed) with additions priced at 0, 0.5 and 1 M-eq. "
         f"Pre-registered decision: {'improvement' if g['supported'] else 'not supported'}. Class: {g['class']}. "
         f"{g['validation']}.", "",
         "| k | additions 0 | 0.5 | 1 | mod-ell multiplications in linear algebra |", "|--:|--:|--:|--:|--:|"]
    f = lambda x: f"{x['geomean']:.3f} ({x['max']:.3f})"
    for r in g["rows"]:
        L.append(f"| {r['k']} | {f(r['0.0'])} | {f(r['0.5'])} | {f(r['1.0'])} | {r['la_lmul']:.3f} |")
    b = g["rho_band_k22"]
    if b:
        L += ["", "DL against the frozen negation-map rho at k = 22 (mean cold M-eq over seeds 1–3, §5a band): "
              + ", ".join(f"w = {w}: {b[w]['ic'] / b[w]['rho']:.5f}" for w in ("0", "0.1", "1"))
              + " (before: " + ", ".join(f"{g['ref_k22']['REF/' + w] / b[w]['rho']:.5f}" for w in ("0", "0.1", "1")) + ")."]
    L += ["", f"Study: [{g['study']}](../../{g['study']}); [report](../../{g['report']}); source `{g['source']}`. "
          "Counted operations (host-independent); local L0 runs.", ""]
    return L


def ghs_blreuse_html(g: dict) -> str:
    md = ghs_blreuse_md(g)
    body = "".join(f"<p>{rich(x)}</p>" if x and not x.startswith("|") and not x.startswith("##") else "" for x in md)
    tr = [x for x in md if x.startswith("| ") and not x.startswith("| k ")]
    rows = "".join("<tr>" + "".join(f"<td>{esc(c.strip())}</td>" for c in x.strip("|").split("|")) + "</tr>" for x in tr)
    return ('<section id="ghs-weak-blreuse-20261115"><h2>GHS-weak E0/F<sub>q<sup>3</sup></sub>: block Lanczos without two '
            'redundant products</h2>' + body +
            '<div class="scroll"><table><thead><tr><th>k</th><th>additions 0</th><th>0.5</th><th>1</th>'
            '<th>linear-algebra mod-ell mults</th></tr></thead><tbody>' + rows + '</tbody></table></div>' +
            gh(SOURCES["ghs_weak_blreuse"], "Analysis") + '</section>')


GHS_NRMLZ_EVIDENCE = "research/ic_gw_nrm_lz_20261115/validation"


def ghs_weak_nrmlz() -> dict:
    """Relation stage without the products by the normalised coordinate 1 (NRM) and scalar Lanczos with two reused dot
    products (LZ), together, against the previous best configuration on the GHS-weak instances, c_D = 1.7, k = 18..22,
    seeds 1-6 (research/ic_gw_nrm_lz_20261115). Ratios copied from analysis.json (cold M-eq, geometric mean and max over
    seeds; additions priced at 0, 0.5 and 1 M-eq; hash/cmp at 0). Standing from validation/VALIDATION.json."""
    a = load(SOURCES["ghs_weak_nrmlz"])
    errs = checked_evidence_dir(REPO / GHS_NRMLZ_EVIDENCE, REPO)
    qs = (262111, 524287, 1048507, 2097091, 4194271)
    rows = []
    for y in ("DL", "DL1", "D"):
        for q in qs:
            r = {"arm": y, "q": q, "k": q.bit_length()}
            for w in ("0.0", "0.5", "1.0"):
                x = a["ratios"][f"BOTH/{y}/{q}/{w}/0.0"]
                r[w] = {"geomean": x["geomean"], "max": x["max"]}
            rows.append(r)
    g = a["gap_k22"]["ic_mean_meq"]
    manifest = json.loads((REPO / GHS_NRMLZ_EVIDENCE / gate.MANIFEST).read_text()) if not errs else {}
    band = manifest.get("rho_reference", {}).get("gae_band", {})
    return {"rows": rows, "decision": a["decision"]["BOTH"] if "BOTH" in a["decision"] else a["decision"],
            "rho_band_k22": band, "ic_k22": g,
            "study": "research/ic_gw_nrm_lz_20261115/", "report": "research/ic_gw_nrm_lz_20261115/REPORT.pdf",
            "source": SOURCES["ghs_weak_nrmlz"],
            "class": "component improvement (relation stage; scalar linear algebra) over the previous GHS-weak configuration; "
                     "GHS-weak family only",
            "validation": (f"validated: replay certificate, validator report and the negation-map rho reference with the "
                           f"§5a band ({GHS_NRMLZ_EVIDENCE}/VALIDATION.json)") if not errs else (
                "not validated: " + "; ".join(errs)),
            "validated": not errs}


def ghs_nrmlz_md(g: dict) -> list[str]:
    L = ["", "## GHS-weak E0/F_{q^3}: normalised-coordinate relation stage and scalar Lanczos dot reuse, outside tables A–C", "",
         "Same instances and configuration as the sections above. (1) Factor-base and residual points have first coordinate 1, "
         "so the relation stage no longer multiplies by that coordinate (or by its square) and forms 4·g1 by two additions: "
         "waste removed from the baseline rather than a new algorithm, and the operations are really not executed. (2) Scalar "
         "Lanczos (arms D and DL1) takes v^T v_prev = s from local A-orthogonality and w^T y from the three-term recurrence "
         "(exact: scalar Lanczos never narrows). Same relations, graph, matrix, iterates and logarithms. Cold M-eq with both "
         "changes divided by the previous configuration on the same instance, k = 18..22, seeds 1–6; geometric mean (worst "
         "seed), additions priced at 0, 0.5 and 1 M-eq. The headline DL arm gains from (1) only. "
         f"Class: {g['class']}. {g['validation']}.", "",
         "| IC arm | k | additions 0 | 0.5 | 1 |", "|:--|--:|--:|--:|--:|"]
    f = lambda x: f"{x['geomean']:.3f} ({x['max']:.3f})"
    for r in g["rows"]:
        L.append(f"| {r['arm']} | {r['k']} | {f(r['0.0'])} | {f(r['0.5'])} | {f(r['1.0'])} |")
    b = g["rho_band_k22"]
    if b:
        L += ["", "DL against the frozen negation-map rho at k = 22 (mean cold M-eq over seeds 1–3, §5a band): "
              + ", ".join(f"w = {w}: {b[w]['ic'] / b[w]['rho']:.5f}" for w in ("0", "0.1", "1"))
              + " (before: " + ", ".join(f"{g['ic_k22']['REF/DL/' + w] / b[w]['rho']:.5f}" for w in ("0", "0.1", "1")) + ")."]
    L += ["", f"Study: [{g['study']}](../../{g['study']}); [report](../../{g['report']}); source `{g['source']}`. "
          "Counted operations (host-independent); local L0 runs.", ""]
    return L


def ghs_nrmlz_html(g: dict) -> str:
    md = ghs_nrmlz_md(g)
    body = "".join(f"<p>{rich(x)}</p>" if x and not x.startswith("|") and not x.startswith("##") else "" for x in md)
    tr = [x for x in md if x.startswith("| ") and not x.startswith("| IC arm")]
    rows = "".join("<tr>" + "".join(f"<td>{esc(c.strip())}</td>" for c in x.strip("|").split("|")) + "</tr>" for x in tr)
    return ('<section id="ghs-weak-nrmlz-20261115"><h2>GHS-weak E0/F<sub>q<sup>3</sup></sub>: normalised-coordinate relation '
            'stage and scalar Lanczos dot reuse</h2>' + body +
            '<div class="scroll"><table><thead><tr><th>IC arm</th><th>k</th><th>additions 0</th><th>0.5</th><th>1</th>'
            '</tr></thead><tbody>' + rows + '</tbody></table></div>' +
            gh(SOURCES["ghs_weak_nrmlz"], "Analysis") + '</section>')


TABLEB_BKSUM_EVIDENCE = "benchmarks/20261115-tableb-binary-ksum"
TABLEB_BKSUM_STUDY = "research/ic_tableb_binary_ksum_20261115"


def tableb_binary_ksum_component() -> dict:
    """Table B random-binary rows re-measured with the k-sum tables (frozen study
    research/ic_tableb_binary_ksum_20261115; ecbench runs the generic ksum oracle on binary curves
    since d87eb39548), counted GAE with native work at w = 0, 0.1, 1.  Copied from summary.json;
    requires the validation gate's VALIDATION.json."""
    summ = load(SOURCES["tableb_binary_ksum"])
    errs = checked_evidence_dir(REPO / TABLEB_BKSUM_EVIDENCE, REPO)
    if errs:
        raise SystemExit(f"{TABLEB_BKSUM_EVIDENCE}: not validated: " + "; ".join(errs))
    if (summ.get("schema") != "crypto.ic_tableb_binary_ksum_summary/v1"
            or summ.get("ksum5_l1_holds_on_a_primary_row") is not True or summ.get("ksum5_l1_falsified") is not False):
        raise SystemExit(f"{SOURCES['tableb_binary_ksum']}: review the summary (schema, L1 verdict)")
    rows = []
    for r in summ["rows"]:
        for w in ("0", "0.1", "1"):
            b = r["weights"][w]
            k5, k4 = b["ksum5"], b["ksum4"]
            rows.append({"slug": r["slug"], "role": r["role"], "w": w, "tb": r["table_b"],
                         "s_rho": b["s"]["rho-neg"], "s_tb": b["s"]["inc-tb"], "inc": b["strictest_incumbent"],
                         "s_inc": b["s"][b["strictest_incumbent"]], "s_k5": b["s"]["ksum5"], "s_k4": b["s"]["ksum4"],
                         "r5": k5["ratio"], "ci5": k5["ci95"], "r4": k4["ratio"], "gap": k5["gap_to_rho"],
                         "holds5": r["ksum5"]["holds"], "holds4": r["ksum4"]["holds"]})
    return {"rows": rows, "study": TABLEB_BKSUM_STUDY + "/", "report": TABLEB_BKSUM_STUDY + "/report.pdf",
            "source": SOURCES["tableb_binary_ksum"], "binary_sha256": summ["binary_sha256"],
            "sessions": summ["sessions"], "targets_per_curve": summ["targets_per_curve"],
            "rounds": summ["rounds"], "replicates": summ["replicates"], "track": summ["track"],
            "validation": ("validated: replay certificate, validator report and the matched rho reference with "
                           f"the section 5a band ({TABLEB_BKSUM_EVIDENCE}/VALIDATION.json)"),
            "validated": True}


def tableb_binary_ksum_md(k: dict) -> list[str]:
    L = ["", "## Table B random-binary rows re-measured with the k-sum tables (2026-11-15, counted component improvement, outside tables A-C)", "",
         "ecbench now runs the generic `ksum` oracle (one probe a target into a negation-folded table of every signed m-sum "
         "of the base) on binary curves. On Table B's five random-binary curves, each of three replicate sessions per curve "
         f"({k['targets_per_curve']} targets × {k['rounds']} rounds) runs matched negation-map rho (rho-neg), BSGS, Table B's "
         "own recipe base (inc-tb, binary-subspace at the row's dimension), three tuned pair-table incumbents on the "
         "smallest-abscissa base (binary-multiplier) and ksum:m=4 and m=5 at sizes fixed by a disclosed sizing pilot. "
         "Registered rule L1: the upper end of the 95% interval of cost(ksum5) / cost(strictest incumbent) below 1 at every "
         "weight, pooled and in every replicate, beyond the replicate noise. Primary rows n21, n24, n27; n15, n18 secondary. "
         f"Track: {k['track']}. {k['validation']}. Table B's recorded figures are another harness's before marks, shown, "
         "never divided into the new S. Part of the gain over Table B's own row comes from tuning the incumbent's base "
         "(inc-tb is 1.4–3.4× the tuned incumbent at w = 0, 1.5–3.9× at w = 1); the claim is only against the tuned incumbent.", "",
         "| curve | role | w | Table B before (S_IC, S_rho) | S rho-neg | S inc-tb | strictest incumbent: S | S ksum4 | S ksum5 | ksum5 / incumbent [95%] | ksum4 / incumbent | L1 ksum5 | distance remaining: ksum5 / rho-neg |",
         "|:--|:--|--:|:--|--:|--:|:--|--:|--:|:--|--:|:--|--:|"]
    for r in k["rows"]:
        L.append(f"| `{r['slug']}` | {r['role']} | {r['w']} | {r['tb']['s_ic']:.2f}, {r['tb']['s_rho']:.2f} | {r['s_rho']:.3f} | "
                 f"{r['s_tb']:.2f} | {r['inc']}: {r['s_inc']:.2f} | {r['s_k4']:.2f} | {r['s_k5']:.2f} | "
                 f"{r['r5']:.3f} [{r['ci5'][0]:.3f}, {r['ci5'][1]:.3f}] | {r['r4']:.3f} | {'holds' if r['holds5'] else 'does not hold'} | {r['gap']:.2f} |")
    L += ["", f"Study: [{k['study']}](../../{k['study']}); [report](../../{k['report']}); source `{k['source']}`. "
          f"Counted cost (L0), {k['sessions']} sessions, one ecbench binary (sha256 {k['binary_sha256'][:12]}…). [pcc:unverified]", ""]
    return L


def tableb_binary_ksum_html(k: dict) -> str:
    md = tableb_binary_ksum_md(k)
    body = "".join(f"<p>{rich(x)}</p>" if x and not x.startswith("|") and not x.startswith("##") else "" for x in md)
    hdr = [c.strip() for c in md[4].strip("|").split("|")]
    tr = [x for x in md if x.startswith("| `")]
    rows = "".join("<tr>" + "".join(f"<td>{esc(c.strip().strip('`'))}</td>" for c in x.strip("|").split("|")) + "</tr>" for x in tr)
    return ('<section id="tableb-binary-ksum-20261115"><h2>Table B random-binary rows re-measured with the k-sum tables</h2>' + body +
            '<div class="scroll"><table><thead><tr>' + "".join(f"<th>{esc(h)}</th>" for h in hdr) + '</tr></thead><tbody>' + rows +
            '</tbody></table></div>' + gh(SOURCES["tableb_binary_ksum"], "Analysis") + '</section>')


TABLEB_R23 = (("fewcol", "tableb_fewcol", "research/ic_tableb_fewcol_20261118"),
              ("sib", "tableb_sib", "research/ic_tableb_sib_20261119"),
              ("ablation", "tableb_sib_ablation", "research/ic_tableb_sib_20261119/ablation"))


def tableb_rounds23_component() -> dict:
    """Table B prime rows, round 2 (prune + sib stack, FEWCOL tw2l) and round 3 (sib8-p256, with its
    ablation addendum): counted GAE at w = 0, 0.1, 1, copied from each study's summary.json.  Each
    study needs its validation directory's VALIDATION.json (replay certificate, validator report, matched
    rho reference with the section 5a band)."""
    out = {"studies": {}}
    for key, src, study in TABLEB_R23:
        evidence = study + "/validation" if key != "ablation" else study.replace("/ablation", "") + "/validation/ablation"
        errs = checked_evidence_dir(REPO / evidence, REPO)
        if errs:
            raise SystemExit(f"{evidence}: not validated: " + "; ".join(errs))
        out["studies"][key] = {"data": load(SOURCES[src]), "study": study + "/", "source": SOURCES[src],
                               "evidence": evidence + "/VALIDATION.json"}
    out["validated"] = True
    return out


def _f3(x) -> str:
    return f"{x:.3f}"


def tableb_rounds23_md(k: dict) -> list[str]:
    st = k["studies"]
    L = ["", "## Table B prime rows, rounds 2 and 3: FEWCOL and sibling-pool walks (2026-11-18/19, counted component improvements, outside tables A-C)", "",
         "Three Table B prime curves (P20, P22, P24), 48 public targets each, 2 rounds, counted GAE with native work at "
         "w = 0, 0.1, 1 (section 5a), one ecbench binary, L0. Every cell is copied from the study's `summary.json`; each study "
         "is pinned to a `VALIDATION.json` (replay certificate, validator report, matched negation-map rho reference). "
         "The matched-rho order does not hold across the weight band for sib8-p256, so it is reported as a distance remaining, "
         "never as a win or a loss. [pcc:unverified]", "",
         "### Round 2: prune + sib stack (ksum5-ps) and the C = 2 wwalk arm (tw2l)", "",
         f"Study: [{st['fewcol']['study']}](../../{st['fewcol']['study']}); validation `{st['fewcol']['evidence']}`. "
         "Ratios are paired `ecbench compare` ratios of recorded S (below 1 is cheaper). The headline w = 0 column "
         "carries the 95% interval; the other weights are the band values.", "",
         "| curve | ksum5-ps / ksum5-sib, w = 0 [95%] | w = 0.1 | w = 1 | tw2l / ksum5-sib, w = 0 [95%] | w = 0.1 | w = 1 | S rho-neg (w = 0 / 1) | S tw2l (w = 0 / 1) | distance remaining: tw2l / rho-neg, w = 0 / 0.1 / 1 |",
         "|:--|--:|--:|--:|--:|--:|--:|:--|:--|:--|"]
    for b in ("20", "22", "24"):
        d = st["fewcol"]["data"][b]
        a, f, t = d["stack"], d["fewcol"], d["tw2l_over_rho"]
        L.append(f"| P{b} | {_f3(a['ratio'])} [{_f3(a['lo'])}, {_f3(a['hi'])}] | {_f3(a['w01'])} | {_f3(a['w1'])} | "
                 f"{_f3(f['ratio'])} [{_f3(f['lo'])}, {_f3(f['hi'])}] | {_f3(f['w01'])} | {_f3(f['w1'])} | "
                 f"{d['S']['rho-neg']['S0']:.2f} / {d['S']['rho-neg']['S1']:.2f} | {d['S']['tw2l']['S0']:.2f} / {d['S']['tw2l']['S1']:.2f} | "
                 f"{t['w0']:.2f} / {t['w01']:.2f} / {t['w1']:.2f} |")
    L += ["", "### Round 3: sibling-pool wwalk sib8-p256 against tw2l and matched rho", "",
          f"Study: [{st['sib']['study']}](../../{st['sib']['study']}); validation `{st['sib']['evidence']}`. "
          "sib8-p256 changes three parameters from tw2l at once (siblings, stride-generator targets, no `jumps=16`); the ablation below separates them. "
          "The distance to matched rho is the last two columns: about 0.89-1.11x at w = 0 and 1.6-1.7x at w = 1, order unresolved inside the band at P22 and P24.", "",
          "| curve | sib8-p256 / tw2l, w = 0 [95%] | w = 0.1 | w = 1 | band | sib8-p256 / rho-neg, w = 0 [95%] | w = 0.1 | w = 1 | band | bitop/v1 sib8-p256 / rho-neg [95%] |",
          "|:--|--:|--:|--:|:--|--:|--:|--:|:--|:--|"]
    for b in ("20", "22", "24"):
        g = st["sib"]["data"][b]["gae"]; bo = st["sib"]["data"][b]["bitop"]
        t, r, br = g["tw2l-vs-sib8-p256"], g["rho-neg-vs-sib8-p256"], bo["rho-neg-vs-sib8-p256"]
        L.append(f"| P{b} | {_f3(t['ratio'])} [{_f3(t['lo'])}, {_f3(t['hi'])}] | {_f3(t['w01'])} | {_f3(t['w1'])} | {t['band']} | "
                 f"{_f3(r['ratio'])} [{_f3(r['lo'])}, {_f3(r['hi'])}] | {_f3(r['w01'])} | {_f3(r['w1'])} | {r['band']} | "
                 f"{_f3(br['ratio'])} [{_f3(br['lo'])}, {_f3(br['hi'])}] |")
    L += ["", "S at w = 0 / w = 1:", "", "| curve | rho-neg | tw2l | sib8-p512 | sib8-p256 |", "|:--|:--|:--|:--|:--|"]
    for b in ("20", "22", "24"):
        S = st["sib"]["data"][b]["S"]
        L.append(f"| P{b} | " + " | ".join(f"{S[a]['S0']:.2f} / {S[a]['S1']:.2f}" for a in ("rho-neg", "tw2l", "sib8-p512", "sib8-p256")) + " |")
    L += ["", "### Round 3 addendum A: ablation (fresh seeds)", "",
          f"Study: [{st['ablation']['study']}](../../{st['ablation']['study']}); validation `{st['ablation']['evidence']}`.", "",
          "| curve | tw2l-sib / tw2l, w = 0 / 1 (band) | tw2l-sg / tw2l, w = 0 / 1 (band) | sib8-p256 / tw2l-sib, w = 0 / 1 (band) | sib8-p256 / rho-neg, w = 0 [95%] / 1 (band) | bitop/v1 sib8-p256 / rho-neg [95%] |",
          "|:--|:--|:--|:--|:--|:--|"]
    for b in ("20", "22", "24"):
        g = st["ablation"]["data"][b]["gae"]; bo = st["ablation"]["data"][b]["bitop"]["rho-neg-vs-sib8-p256"]
        def c(key):
            x = g[key]; return f"{_f3(x['w0'])} / {_f3(x['w1'])} ({x['band']})"
        r = g["rho-neg-vs-sib8-p256"]
        L.append(f"| P{b} | {c('tw2l-vs-tw2l-sib')} | {c('tw2l-vs-tw2l-sg')} | {c('tw2l-sib-vs-sib8-p256')} | "
                 f"{_f3(r['ratio'])} [{_f3(r['lo'])}, {_f3(r['hi'])}] / {_f3(r['w1'])} ({r['band']}) | {_f3(bo['ratio'])} [{_f3(bo['lo'])}, {_f3(bo['hi'])}] |")
    L += ["", "Generic table-and-walk C = 2 track; none of these rows breaks the sqrt(r) wall. Counted cost (L0), one host. [pcc:unverified]", ""]
    return L


def tableb_rounds23_html(k: dict) -> str:
    md = tableb_rounds23_md(k)
    out, tab = [], []
    def flush():
        if tab:
            hdr = [c.strip() for c in tab[0].strip("|").split("|")]
            rows = "".join("<tr>" + "".join(f"<td>{esc(c.strip())}</td>" for c in x.strip("|").split("|")) + "</tr>" for x in tab[2:])
            out.append('<div class="scroll"><table><thead><tr>' + "".join(f"<th>{esc(h)}</th>" for h in hdr) +
                       '</tr></thead><tbody>' + rows + '</tbody></table></div>')
            tab.clear()
    for x in md:
        if x.startswith("|"):
            tab.append(x); continue
        flush()
        if x.startswith("### "):
            out.append(f"<h3>{esc(x[4:])}</h3>")
        elif x and not x.startswith("## "):
            out.append(f"<p>{rich(x)}</p>")
    flush()
    return ('<section id="tableb-rounds23-20261118"><h2>Table B prime rows, rounds 2 and 3: FEWCOL and sibling-pool walks</h2>'
            + "".join(out) + gh(SOURCES["tableb_sib"], "Analysis") + '</section>')


KSUM_PRUNE_EVIDENCE = "benchmarks/20261115-ksum-prune-tableb"
KSUM_PRUNE_STUDY = "research/ic_ksum_prune_20261115"


def ksum_prune_component() -> dict:
    """ksum:m=k,prune=1 against the same table unpruned on Table B's eight k-sum rows (frozen study
    research/ic_ksum_prune_20261115; prune added in 6d6aa93b8f): the build skips the adds of partial sums
    that cannot reach k summands, so the table, inserts and probes are identical and only build adds drop.
    Copied from summary.json; requires the validation gate's VALIDATION.json."""
    summ = load(SOURCES["ksum_prune"])
    errs = checked_evidence_dir(REPO / KSUM_PRUNE_EVIDENCE, REPO)
    if errs:
        raise SystemExit(f"{KSUM_PRUNE_EVIDENCE}: not validated: " + "; ".join(errs))
    v = summ.get("verdict", {})
    if (summ.get("schema") != "crypto.ic_ksum_prune_summary/v1" or v.get("ksum5_p_holds_all_rows") is not True
            or v.get("correctness_ok") is not True or v.get("correctness_mismatches") != 0):
        raise SystemExit(f"{SOURCES['ksum_prune']}: review the summary (schema, verdict, correctness)")
    rows = []
    for r in summ["rows"]:
        for w in ("0", "0.1", "1"):
            b = r["weights"][w]
            k5, k4 = b["ksum5"], b["ksum4"]
            rows.append({"id": r["id"], "slug": r["slug"], "field": r["field"], "w": w, "s_rho": b["s_rho_neg"],
                         "s5": k5["s_unpruned"], "s5p": k5["s_pruned"], "r5": k5["ratio"], "ci5": k5["ci95"],
                         "s4": k4["s_unpruned"], "s4p": k4["s_pruned"], "r4": k4["ratio"],
                         "gap": k5["gap_to_rho_unpruned"], "gap_p": k5["gap_to_rho_pruned"],
                         "saved": r["build_adds"]["ksum5"]["saved_fraction"],
                         # Cheapest k-sum arm before against cheapest after (the validator's framing).
                         "best": min(k5["s_unpruned"], k4["s_unpruned"]),
                         "best_p": min(k5["s_pruned"], k4["s_pruned"])})
    return {"rows": rows, "study": KSUM_PRUNE_STUDY + "/", "report": KSUM_PRUNE_STUDY + "/report.pdf",
            "source": SOURCES["ksum_prune"], "binary_sha256": summ["binary_sha256"], "sessions": summ["sessions"],
            "targets_per_curve": summ["targets_per_curve"], "rounds": summ["rounds"], "track": summ["track"],
            "pairs": v["correctness_pairs_checked"],
            "validation": ("validated: replay certificate, validator report and the matched rho reference with "
                           f"the section 5a band ({KSUM_PRUNE_EVIDENCE}/VALIDATION.json)"),
            "validated": True}


def ksum_prune_md(k: dict) -> list[str]:
    L = ["", "## k-sum table build without dead-end partial sums (2026-11-15, component speed-up, outside tables A-C)", "",
         "`ksum:m=k,prune=1` (commit 6d6aa93b8f) stops each lower level of the k-sum table build where too few abscissae "
         "remain to complete k summands, so no add is spent on a partial sum that can never be inserted. The table, its keys, "
         "inserts, collisions and probes are unchanged; only build adds drop. Default off, so recorded sessions replay. "
         "Measured on Table B's eight k-sum rows (the prime and random-binary studies' curves, seeds and sizes), "
         f"{k['sessions']} sessions, {k['targets_per_curve']} targets × {k['rounds']} rounds, pruned and unpruned arms paired "
         f"by target; {k['pairs']} target pairs recover the same log with identical counters outside the table build. "
         f"Track: {k['track']}. {k['validation']}. Headline: the cheapest k-sum arm before (ksum4 or ksum5, unpruned) "
         "against the cheapest after, since unpruned ksum4 is the cheaper arm at w = 0 on 7 of 8 rows; the saving is a "
         "constant factor that shrinks as the base grows (about 1/a² of the build), no exponent changes.", "",
         "| curve | w | S rho-neg | best k-sum before → after | best after / before | distance remaining: best k-sum / rho-neg, before → after | S ksum5 → pruned | ksum5 pruned / unpruned [95%] | S ksum4 → pruned | ksum4 ratio | build adds saved (ksum5) |",
         "|:--|--:|--:|:--|--:|:--|:--|:--|:--|--:|--:|"]
    for r in k["rows"]:
        L.append(f"| `{r['slug']}` ({r['id']}) | {r['w']} | {r['s_rho']:.3f} | {r['best']:.2f} → {r['best_p']:.2f} | "
                 f"{r['best_p'] / r['best']:.3f} | {r['best'] / r['s_rho']:.2f} → {r['best_p'] / r['s_rho']:.2f} | "
                 f"{r['s5']:.2f} → {r['s5p']:.2f} | {r['r5']:.3f} [{r['ci5'][0]:.3f}, {r['ci5'][1]:.3f}] | "
                 f"{r['s4']:.2f} → {r['s4p']:.2f} | {r['r4']:.3f} | {100 * r['saved']:.0f}% |")
    L += ["", f"Study: [{k['study']}](../../{k['study']}); [report](../../{k['report']}); source `{k['source']}`. "
          f"Counted cost (L0), one ecbench binary (sha256 {k['binary_sha256'][:12]}…). [pcc:unverified]", ""]
    return L


def ksum_prune_html(k: dict) -> str:
    md = ksum_prune_md(k)
    body = "".join(f"<p>{rich(x)}</p>" if x and not x.startswith("|") and not x.startswith("##") else "" for x in md)
    hdr = [c.strip() for c in md[4].strip("|").split("|")]
    tr = [x for x in md if x.startswith("| `")]
    rows = "".join("<tr>" + "".join(f"<td>{esc(c.strip().strip('`'))}</td>" for c in x.strip("|").split("|")) + "</tr>" for x in tr)
    return ('<section id="ksum-prune-20261115"><h2>k-sum table build without dead-end partial sums</h2>' + body +
            '<div class="scroll"><table><thead><tr>' + "".join(f"<th>{esc(h)}</th>" for h in hdr) + '</tr></thead><tbody>' + rows +
            '</tbody></table></div>' + gh(SOURCES["ksum_prune"], "Analysis") + '</section>')


def ghs_weak_headline_dl1() -> dict:
    """Owner decision 2026-11-15: the GHS-weak headline arm is DL1 (SGE + scalar Lanczos), not DL (block Lanczos,
    width 4). An arm choice, not an improvement: both arms are measured in every study unit. DL1's k = 22 mean cold
    M-eq comes from research/ic_gw_nrm_lz_20261115/analysis.json (recomputed by its validator, VAL-20261115-5c7af8);
    the rho band and the study's standing come from that study's VALIDATION.json."""
    a = load(SOURCES["ghs_weak_nrmlz"])
    errs = checked_evidence_dir(REPO / GHS_NRMLZ_EVIDENCE, REPO)
    man = json.loads((REPO / GHS_NRMLZ_EVIDENCE / gate.MANIFEST).read_text()) if not errs else {}
    band = man.get("rho_reference", {}).get("gae_band", {})
    g = a["gap_k22"]["ic_mean_meq"]
    rows = []
    if band:
        for w in ("0", "0.1", "1"):
            rows.append({"w": w, "dl": g[f"BOTH/DL/{w}"], "dl1": g[f"BOTH/DL1/{w}"], "rho": band[w]["rho"]})
    return {"rows": rows, "validated": not errs,
            "validation": (f"evidence: {GHS_NRMLZ_EVIDENCE}/VALIDATION.json (validated)") if not errs else
                          ("not validated: " + "; ".join(errs))}


def ghs_headline_dl1_md(g: dict) -> list[str]:
    L = ["", "## GHS-weak E0/F_{q^3}: headline arm DL1 (owner decision 2026-11-15), outside tables A–C", "",
         "The double-large-prime IC on this family is measured with three linear-algebra arms in every unit: D (plain "
         "Lanczos), DL1 (structured Gaussian elimination + scalar Lanczos) and DL (structured Gaussian elimination + block "
         "Lanczos of width 4). Block Lanczos's vector work grows with its width while its matrix work is the same, so under "
         "the counted model DL1 is cheaper than DL at every size and addition price; block width buys parallel wall time, "
         "which the counted model does not value. By owner decision (2026-11-15) the headline arm of the GHS-weak sections "
         "is DL1 from now on. This is an arm choice, not an improvement: no cost changed, and the earlier sections keep "
         f"their DL figures. {g['validation']}.", "",
         "| w | DL, mean cold M-eq (k = 22) | DL1 | rho-neg (frozen band) | DL / rho | DL1 / rho |", "|--:|--:|--:|--:|--:|--:|"]
    for r in g["rows"]:
        L.append(f"| {r['w']} | {r['dl']:.4g} | {r['dl1']:.4g} | {r['rho']:.4g} | {r['dl'] / r['rho']:.5f} | {r['dl1'] / r['rho']:.5f} |")
    L += ["", "Configuration: the latest GHS-weak configuration (c_D = 1.7, square-root chain, fast relation stage, block "
          "Lanczos reuse, normalised-coordinate relation stage, scalar Lanczos reuse); seeds 1–3; [pcc:unverified].", ""]
    return L


def ghs_headline_dl1_html(g: dict) -> str:
    md = ghs_headline_dl1_md(g)
    body = "".join(f"<p>{rich(x)}</p>" if x and not x.startswith("|") and not x.startswith("##") else "" for x in md)
    tr = [x for x in md if x.startswith("| ") and not x.startswith("| w ")]
    rows = "".join("<tr>" + "".join(f"<td>{esc(c.strip())}</td>" for c in x.strip("|").split("|")) + "</tr>" for x in tr)
    return ('<section id="ghs-weak-headline-dl1"><h2>GHS-weak E0/F<sub>q<sup>3</sup></sub>: headline arm DL1 (owner decision '
            '2026-11-15)</h2>' + body + '<div class="scroll"><table><thead><tr><th>w</th><th>DL</th><th>DL1</th>'
            '<th>rho-neg</th><th>DL / rho</th><th>DL1 / rho</th></tr></thead><tbody>' + rows + '</tbody></table></div>' +
            gh(SOURCES["ghs_weak_nrmlz"], "Analysis") + '</section>')


def _ci(v, lo, hi, i):
    return f"{v[i]:.3g} [{lo[i]:.3g}, {hi[i]:.3g}]"


def ghs2_md(g: dict) -> list[str]:
    L = ["", "## GHS-weak E0/F_{q^3} (N4 v2): frozen B0 vs double large primes, SGE + block Lanczos; plain and negation-map rho", "",
         "Copied from `" + SOURCES["ghs_weak_n4v2"] + "`. Same restrictions as the N4 section: one special GHS-weak "
         "family, outside tables A–C, cold one-target cost in F_q-multiplication equivalents. Class: " + g["class"] +
         ". Headline (pre-registered) arm DL; baseline B0. Arm / B0 on the same instances (w = 0):", ""]
    for r in sorted(g["paired"], key=lambda r: (r["arm"], r["q"])):
        if r["q"] >= 65479:
            L.append(f"- {r['arm']} / B0 at q = {r['q']}: {_ci(r['ratio'], r['lo'], r['hi'], 0)} ({r['resolved']})")
    L += ["", "| IC arm | rho | q | IC/rho (w=0) | IC/rho (w=1) | resolved |", "|:--|:--|--:|:--|:--|:--|"]
    for r in g["rows"]:
        if r["ic"] in ("B0", "DL") and r["q"] in (4051, 65479, 1048507, 2097091, 4194271):
            L.append(f"| {r['ic']} | {r['rho']} | {r['q']} | {_ci(r['ratio'], r['lo'], r['hi'], 0)} | {_ci(r['ratio'], r['lo'], r['hi'], 2)} | {r['resolved']} |")
    L += ["", "Fitted exponents (w = 0):", ""]
    for f in g["fits"]:
        L.append(f"- {f['arm']}, {f['range']} (k {f['k0']}..{f['k1']}): {f['e'][0]:.3f} [{f['lo'][0]:.3f}, {f['hi'][0]:.3f}]")
    L += ["", "Crossover against negation-map rho:", ""]
    for c in g["crossovers"]:
        L.append(f"- {c['ic']}, {c['measure']}: resolved from q = {c['resolved_q']}, interpolated q* = {c['qstar']} [{c['qstar_lo']}, {c['qstar_hi']}]")
    L.append("")
    return L


def ghs2_html(g: dict) -> str:
    md = ghs2_md(g)
    body = "".join(f"<p>{rich(x)}</p>" if x and not x.startswith("|") and not x.startswith("##") else "" for x in md)
    tr = [x for x in md if x.startswith("| ") and not x.startswith("| IC arm")]
    rows = "".join("<tr>" + "".join(f"<td>{esc(c.strip())}</td>" for c in x.strip("|").split("|")) + "</tr>" for x in tr)
    return ('<section id="ghs-weak-n4v2-20261020"><h2>GHS-weak E0/F<sub>q<sup>3</sup></sub> (N4 v2): frozen B0 vs '
            'double large primes and SGE + block Lanczos; plain and negation-map rho</h2>' + body +
            '<div class="scroll"><table><thead><tr><th>IC arm</th><th>rho</th><th>q</th><th>IC/rho (w=0)</th>'
            '<th>IC/rho (w=1)</th><th>resolved</th></tr></thead><tbody>' + rows + '</tbody></table></div>' +
            gh(SOURCES["ghs_weak_n4v2"], "Frozen summary") + '</section>')


def latest_frontier_audit() -> dict:
    """Copy the latest performance handoff into the generated board.

    The latest implementation result and prior full synthesis remain separate
    from the ranked curve rows because no operation boundary or curve moved.
    """
    audit = load(SOURCES["frontier_audit"])
    rho_opt = load(SOURCES["rho_optimization"])
    effect = audit.get("leaderboard_effect", {})
    cold = audit.get("canonical_koblitz_medium", {}).get("ops_leader", {})
    online = {row.get("label"): row for row in audit.get("online_boundary", [])}
    n61 = online.get("n61 compact orbit", {})
    n83 = online.get("n83 dense K1798", {})
    failed = next((r for r in audit.get("current_replay_audit", {}).get("receipts", [])
                   if r.get("file") == "audits/rootfind-n13-replay-all-failed.json"), {})
    if (audit.get("schema") != "crypto.ecbench_frontier_synthesis/v1"
            or audit.get("classification") != "evidence synthesis; no new bound or challenge verdict"
            or effect.get("ranked_rows_changed") is not False
            or effect.get("generated_audit_record_required") is not True
            or cold.get("method") != "rho.signed_frobenius_strong"
            or cold.get("bound_id") != "ECBND1h05a2ea918f3c"
            or n61.get("status") != "superseded (empty-table rho)"
            or n61.get("targets") != 64
            or n83.get("status") != "superseded (empty-table rho)"
            or n83.get("targets") != 1
            or "not a matched cold ratio" not in n83.get("setup_inclusive_class", "")
            or failed.get("ok") is not False
            or failed.get("replays_identical") != 120
            or failed.get("replays_total") != 168
            or failed.get("failures") != 48
            or failed.get("current_main_replay", {}).get("identical") != 72
            or failed.get("current_main_replay", {}).get("total") != 168):
        raise SystemExit("review the ECBench frontier audit before updating the leaderboard")
    opt_callgrind = rho_opt.get("callgrind", {})
    opt_session = rho_opt.get("ecbench_session", {})
    opt_ops = opt_session.get("operation_comparison", {})
    opt_wall = opt_session.get("native_wall", {})
    opt_effect = rho_opt.get("frontier_effect", {})
    if (rho_opt.get("schema") != "crypto.ecbench_rho_optimization/v1"
            or rho_opt.get("classification")
            != "engineering improvement; deterministic instruction result; native wall not admitted"
            or rho_opt.get("implementation", {}).get("standing_method")
            != "rho.signed_frobenius_strong"
            or opt_callgrind.get("gate_passed") is not True
            or opt_callgrind.get("optimized_over_archived_baseline") >= 0.85
            or opt_callgrind.get("optimized_over_same_binary_legacy") >= 0.85
            or opt_ops.get("ratio_optimized_over_legacy") != 1.0
            or opt_ops.get("ci95") != [1.0, 1.0]
            or opt_ops.get("pairs") != 240
            or opt_session.get("replays_identical") != 720
            or opt_session.get("measured_replays") != 720
            or opt_wall.get("admitted_pairs") != 0
            or opt_wall.get("status") != "descriptive only; not a result"
            or opt_effect.get("ranked_rows_changed") is not False
            or opt_effect.get("operation_boundary_changed") is not False
            or opt_effect.get("implementation_throughput_improved") is not True
            or opt_effect.get("native_wall_claim_admitted") is not False):
        raise SystemExit("review the strong-rho optimization result before updating the leaderboard")
    return {
        "date": rho_opt["date"],
        "source": SOURCES["rho_optimization"],
        "previous_source": SOURCES["frontier_audit"],
        "classification": rho_opt["classification"],
        "ranked_rows_changed": opt_effect["ranked_rows_changed"],
        "reason": opt_effect["reason"],
        "rho_optimization": {
            "method": rho_opt["implementation"]["standing_method"],
            "archived_baseline_ir": opt_callgrind["archived_baseline"]["solve_ir"],
            "optimized_ir": opt_callgrind["optimized"]["solve_ir"],
            "optimized_over_archived_baseline": opt_callgrind["optimized_over_archived_baseline"],
            "optimized_over_same_binary_legacy": opt_callgrind["optimized_over_same_binary_legacy"],
            "same_binary_speedup": opt_callgrind["same_binary_speedup"],
            "ops_ratio": opt_ops["ratio_optimized_over_legacy"],
            "ops_ci95": opt_ops["ci95"],
            "ops_pairs": opt_ops["pairs"],
            "session_id": opt_session["session_id"],
            "replays_identical": opt_session["replays_identical"],
            "measured_replays": opt_session["measured_replays"],
            "wall_status": opt_wall["status"],
            "wall_level": opt_wall["earned_level"],
            "wall_median_ratio": opt_wall["optimized_over_legacy_median"],
            "aa_median_ratio": opt_wall["optimized_aa_median"],
            "admitted_wall_pairs": opt_wall["admitted_pairs"],
        },
        "cold": {
            "method": cold["method"], "bound_id": cold["bound_id"],
            "ops_over_floor": cold["ops_over_floor"], "ops_ci95": cold["ops_ci95"],
            "runs": cold["runs"], "sizes": cold["sizes"],
        },
        "admitted_online": {
            "label": n61["label"], "rho_over_ic": n61["online_rho_over_ic"],
            "ci95": n61["online_ci95"], "targets": n61["targets"],
            "setup_seconds_approx": n61["setup_seconds_approx"], "status": n61["status"],
            "correction": n61["correction"],
        },
        "exploratory_online": {
            "label": n83["label"], "rho_over_ic": n83["online_rho_over_ic"],
            "targets": n83["targets"], "complete_process_seconds": n83["complete_process_seconds"],
            "setup_inclusive_class": n83["setup_inclusive_class"],
            "first_integer_break_even_under_model": n83["first_integer_break_even_under_model"],
            "status": n83["status"], "correction": n83["correction"],
        },
        "replay_block": {
            "identical": failed["replays_identical"], "total": failed["replays_total"],
            "failures": failed["failures"], "scope": failed["failure_scope"],
            "current": failed["current_main_replay"],
        },
    }


def matched_n83_diagnostic() -> dict:
    """Quote native local-process observations outside every ranked table."""
    result = load(SOURCES["n83_matched"])
    replay = load(SOURCES["n83_matched_replay"])
    supplement = load(SOURCES["n83_matched_supplement"])
    if (result.get("schema") != "n83_matched_statistics_v1"
            or result.get("all_required_rows_valid") is not True
            or result.get("overall_primary_winner_eligible") is not True
            or replay.get("status") != "PASS"
            or replay.get("complete_panel_gate") is not True
            or replay.get("completed_verified_processes") != 32
            or replay.get("checked_target_rows") != 218
            or replay.get("IC_four_point_witness_replays") != 104
            or replay.get("checked_aa_semantic_pairs") != 5
            or replay.get("invalid_rows") != 0
            or supplement.get("schema") != "n83_matched_supplement_v1"
            or supplement.get("counts") != {"ic_targets": 104, "rho_targets": 114,
                                             "all_targets": 218, "processes": 32}
            or supplement["provenance"]["frozen_statistics"]["sha256"]
            != sha256(SOURCES["n83_matched"])
            or result["input_metadata"]["independent_verification_receipt_sha256"]
            != sha256(SOURCES["n83_matched_replay"])):
        raise SystemExit("matched N83 diagnostic requires the complete bound native replay and analysis")
    return {
        "source": SOURCES["n83_matched"],
        "replay_source": SOURCES["n83_matched_replay"],
        "presentation_source": SOURCES["n83_matched_supplement"],
        "curve": "icv1-f2m83-t6151469093347-9eba6cd5",
        "measurement_date": "2026-10-14",
        "class": "accounting",
        "admission": "local diagnostic only; no ranked recipe or ledger promotion",
        "S": None,
        "ratio_to_floor": None,
        "controlled_speedup": None,
        "cold": result["primary_actual_cold_singleton_process_wall"],
        "batch": result["primary_prepared_batch_process_wall"],
        "online": result["secondary_prepared_online_target_means"],
        "costs": result["costs"],
        "observed_counts": result["observed_counts"],
        "verification": {k: replay[k] for k in (
            "completed_verified_processes", "checked_target_rows",
            "IC_scalar_replays", "rho_scalar_replays", "IC_four_point_witness_replays",
            "checked_aa_semantic_pairs", "aa_semantic_gate", "invalid_rows", "missing_target_rows")},
        "limits": (
            "Eight actual one-target cold pairs and three actual 32-target shared-setup pairs, "
            "given retained K600; original base construction and OS-cold caching are unmeasured. "
            "Rho reuses curve/basis preparation with fresh seed-specific jumps and fresh DP state. "
            "Online is secondary because IC omits validation/output intervals charged by rho. "
            "One VM, three preparation clusters, fixed IC rank seed 29; no common S, "
            "sealed legacy-wide ecbench admission, physical-host or independent-host claim. "
            "Modeled workloads beyond 32 are not measured crossovers."
        ),
    }


def basis_n83_diagnostic() -> dict:
    """Copy native recorded diagnostics; no scientific arithmetic or admission."""
    cold, final = load(SOURCES["n83_basis_cold"]), load(SOURCES["n83_basis_final"])
    if (cold.get("stage") != "cold" or cold.get("stage_failures") != 0
            or final.get("status") != "COMPLETE_ACCOUNTING_WITH_UNRESOLVED_COHORT_REFERENCE"
            or (final.get("attempted"), final.get("completed"), final.get("canonical_answers"),
                final.get("rank_log_audits"), final.get("AA_pairs")) != (55, 50, 92, 30, 5)
            or final.get("cohort_IC_over_rho") is not None):
        raise SystemExit("N83 basis diagnostic requires bound actual evidence and unavailable cohort reference")
    return {"source": SOURCES["n83_basis_final"], "cold_source": SOURCES["n83_basis_cold"],
            "curve": "icv1-f2m83-t6151469093347-9eba6cd5", "measurement_date": "2026-10-15",
            "class": "engineering", "admission": "local diagnostic only; no ranked or ledger promotion",
            "S": None, "ratio_to_floor": None, "cohort_IC_over_rho": None,
            "counts": {k: final[k] for k in ("attempted", "completed", "failed", "canonical_answers", "ic_answers", "rho_answers", "rank_log_audits", "AA_pairs")},
            "cold": cold["comparisons"], "cold_processes": cold["process_summary"],
            "cohort_selected_over_control": final["cohort_selected_over_control"],
            "limits": "C3 selected before fresh holdouts. Eight actual cold blocks; three cohort rho workers rejected8-point input. Fifty complete and five failed processes,92answers. Cohort IC/rho unavailable; no replacement or projected timing. One guest/three prep clusters, no calibrated S/L2/independent-host or security claim. Original retained K600 construction and OS-cache flushing unpriced."}

def basis_n83_markdown(doc):
    b = doc["n83_basis_setup_diagnostic"]
    lines = ["## Bounded legacy degree-83 basis/setup diagnostic (measured2026-10-15)", "",
             "Training-selected C3 prefix1271dense, exact legacy a=1/tail149. Native complete-process ratios; below1 favors IC. Outside admitted tables.", "",
             "| Cold comparison (8 target blocks) | Mean-cost ratio | Conditional95% interval |", "|:--|--:|:--|"]
    for key, label in (("selected_over_rho", "C3/rho"), ("control_over_rho", "K600/rho"), ("selected_over_control", "C3/K600")):
        row = b["cold"][key]
        lines.append(f"| {label} | {row['mean_cost_ratio']:.9f} | [{row['conditional_95_percent_interval'][0]:.9f}, {row['conditional_95_percent_interval'][1]:.9f}] |")
    lines += ["", b["limits"], "", f"[Native full accounting](../../{b['source']}); [cold statistics](../../{b['cold_source']}).", ""]
    return lines


def jv_sieve_table() -> dict:
    """Read qualified native analysis; retain descriptive fields without treating
    missing control acceptance or incomplete original accounting as eligibility.
    Table D stays outside the other tables because its weak class excludes
    prime-order curves and uses its own reference and unit."""
    sm = load(SOURCES["jv_sieve_strong_rho"])
    rows = []
    for e in sm["sizes"]:
        r3 = e["rho"].get("R3")
        if r3 is None:
            continue
        rows.append({
            "p": e["p"], "log2_l": e["log2_l"], "ic_all_correct": e["ic_all_correct"],
            "ic_S": e["ic_S"], "ic_S_plus": e["ic_S_plus"], "ic_wall_s": e["ic_wall_s"],
            "rho_S_harness": r3["S_harness"], "rho_S_tuned": r3["S_tuned"],
            "rho_S_plus_harness": r3["S_plus_harness"], "rho_S_plus_tuned": r3["S_plus_tuned"],
            "rho_steps_over_sqrt_l": r3["steps_over_sqrt_l"], "rho_wall_s": r3["wall_s"],
            "rho_all_correct": r3["all_correct"],
            "ic_over_rho": r3["ic_over_rho"], "n_rho": r3["S_harness"]["n"], "verdict": r3["verdict"],
            "band_ratio": r3["band_ratio_ic_over_rho"],
            "ranked_across_band": r3["ranked_across_band_ic_below_rho"],
            "dense_vs_sparse": e.get("dense_vs_sparse"),
            "rho_arms": {k: v["S_harness"] for k, v in e["rho"].items()},
        })
    return {
        "source": SOURCES["jv_sieve_strong_rho"],
        "comparison_status": sm.get("comparison_status", "unqualified"),
        "comparison_blockers": sm.get("comparison_blockers", []),
        "qualification": "research/jv_sieve_strong_rho_20261019/review-20261020/README.md",
        "class": "historical measurement with comparison withheld; weak curve class only",
        "scope": "Curves y^2 = h(x)(x - a)(x - sigma a) over F_{p^6} with full rational 2-torsion whose "
                 "isogeny class contains a weak curve (about 55-63% of such curves, ledger 18.5). The class "
                 "never has prime order. The cover's Jacobian has genus 3. Not a statement about any "
                 "prime-order or generic curve.",
        "rows": rows,
        "exponent_ic": sm["exponent_ic_muls_vs_l"], "exponent_rho_harness": sm["exponent_rho_R3_harness_muls_vs_l"],
        "exponent_rho_tuned": sm["exponent_rho_R3_tuned_muls_vs_l"],
        "local_exponents_ic": sm["local_exponents_ic"],
        "K1_killed_at_p": sm.get("K1_killed_at_p"), "K2_narrowed_at_p": sm.get("K2_narrowed_at_p"),
    }


def f4_fp_ic_component() -> dict:
    """Display the frozen engineering result; native-audit checks its arithmetic."""
    return load(SOURCES["f4_fp_ic_effect"])


def p192_basefield_component() -> dict:
    """Copy native local observations; keep this outside ranked IC results."""
    raw = load(SOURCES["p192_basefield_component"])
    q, cert = raw["qualification"], raw["rational_certificate"]
    checks = ("infinity_pass", "off_curve_rejected", "extension_input_rejected",
              "noncanonical_rejected", "mutated_full_image_rejected")
    if (raw.get("schema") != "p192-degree311-base-polynomial-timing/v1"
            or raw.get("status") != "completed_output_checks_passed"
            or len(q["fixtures"]) != 28 or q["additivity_pairs"] != 8
            or not all(q.get(k) is True for k in checks)
            or cert.get("identity_zero") is not True
            or cert.get("mutated_y_numerator_rejected") is not True
            or len(raw["aa_controls"]) != 6
            or not all(c["accepted"] is True for c in raw["aa_controls"])):
        raise ValueError("complete local P-192 qualification and A/A evidence required")
    rows = []
    for clock, label in (("thread_cpu_ns_per_call", "Thread CPU"),
                         ("wall_ns_per_call", "Wall")):
        for arm in ("trace_a", "polynomial_a"):
            rows.append({"label": label + " / " + arm, "unit": "ns/call",
                         **raw["summary"][clock][arm]})
        paired = next(c for c in raw["paired_comparisons"]
                      if c["clock"] == clock and c["baseline"] == "trace_a")
        rows.append({"label": label + " / paired trace:polynomial", "unit": "ratio",
                     **paired["summary"]})
    if any(row["n"] != 9 for row in rows):
        raise ValueError("P-192 timing requires all nine frozen rounds")
    replay = load(SOURCES["p192_basefield_replay"])
    if (replay.get("schema") != "p192-degree311-gmp-replay/v1"
            or replay.get("status") != "all_replay_checks_passed"
            or replay.get("backend") != "GMP"
            or replay.get("input_sha256", {}).get("polynomial") != sha256(SOURCES["p192_basefield_component"])
            or len(replay.get("checks", {})) != 34
            or not all(value is True for value in replay["checks"].values())
            or len(replay.get("fixture_outputs", [])) != 28
            or len(replay.get("fresh_outputs", [])) != 12):
        raise ValueError("GMP replay must pass and bind this exact polynomial run")
    external = load(SOURCES["p192_basefield_pari"])
    if (external.get("schema") != "p192-degree311-pari-qualification/v1"
            or external.get("status") != "all_qualification_checks_passed"
            or external.get("backend") != "PARI"
            or external.get("input_sha256", {}).get("polynomial") != sha256(SOURCES["p192_basefield_component"])
            or external.get("input_sha256", {}).get("gmp_replay") != sha256(SOURCES["p192_basefield_replay"])
            or external.get("input_sha256", {}).get("reference") != replay["input_sha256"]["reference"]
            or len(external.get("checks", {})) != 16
            or not all(value is True for value in external["checks"].values())
            or len(external.get("stored_outputs", [])) != 28
            or len(external.get("additional_outputs", [])) != 12):
        raise ValueError("PARI qualification must pass and bind both exact input runs")
    matrix = load(SOURCES["p192_external_matrix"])
    audit = load(SOURCES["p192_external_audit"])
    if (audit.get("schema") != "p192-degree311-external-audit/v1"
            or audit.get("status") != "native_replay_passed"
            or audit.get("result_sha256") != sha256(SOURCES["p192_external_matrix"])
            or len(matrix.get("rounds", [])) != 594
            or len(audit.get("rows", [])) != 132
            or len(audit.get("comparisons", [])) != 36
            or matrix["setup"]["native_stage_detail"]["input_sha256"]["polynomial"] != sha256(SOURCES["p192_basefield_component"])):
        raise ValueError("external matrix audit must bind the exact complete native run")
    resultant = load(SOURCES["p192_resultant_matrix"])
    resultant_audit = load(SOURCES["p192_resultant_audit"])
    if (resultant_audit.get("schema") != "p192-degree311-resultant-audit/v1"
            or resultant_audit.get("status") != "native_replay_passed"
            or resultant_audit.get("result_sha256") != sha256(SOURCES["p192_resultant_matrix"])
            or len(resultant.get("rounds", [])) != 432
            or resultant.get("qualification", {}).get("passed") is not True
            or len(resultant_audit.get("rows", [])) != 96
            or len(resultant_audit.get("comparisons", [])) != 96):
        raise ValueError("resultant matrix audit must bind the exact complete native run")
    return {"source": SOURCES["p192_basefield_component"],
            "class": "engineering component; local diagnostic outside tables A–C",
            "report": "research/p192_fp5_velu_20261129/BASEFIELD_REPORT.pdf",
            "measurement_date": "2026-11-29", "rows": rows,
            "resultant_matrix": {"source": SOURCES["p192_resultant_matrix"],
                                 "audit_source": SOURCES["p192_resultant_audit"],
                                 "report": "research/p192_fp5_velu_20261129/resultant/RESULTS.pdf",
                                 "measurement_date": "2026-11-30", "audit": resultant_audit},
            "external_matrix": {"source": SOURCES["p192_external_matrix"],
                                "audit_source": SOURCES["p192_external_audit"],
                                "report": "research/p192_fp5_velu_20261129/external/REPORT.pdf",
                                "measurement_date": "2026-11-30", "audit": audit},
            "setup": raw["setup"], "aa_controls": raw["aa_controls"],
            "replay": {"source": SOURCES["p192_basefield_replay"],
                       "report": "research/p192_fp5_velu_20261129/replay/REPORT.pdf",
                       "checks": replay["checks"], "input_sha256": replay["input_sha256"],
                       "stored_fixtures": len(replay["fixture_outputs"]),
                       "additional_fixtures": len(replay["fresh_outputs"]),
                       "independence": replay["independence"]},
            "external_correctness": {"source": SOURCES["p192_basefield_pari"],
                       "report": "research/p192_fp5_velu_20261129/pari/REPORT.pdf",
                       "checks": external["checks"], "input_sha256": external["input_sha256"],
                       "version": external["version"], "stored_fixtures": 28,
                       "additional_fixtures": 12, "scope": external["scope"]},
            "limits": "28 signed full-point fixtures, eight additive pairs and exact target identity pass. "
                      "All six A/A controls pass. Setup is separately charged in the report. "
                      "Separate GMP replay reconstructs the kernel and coefficients and matches 28 stored "
                      "plus 12 additional signed outputs; same author and host, no external signature. "
                      "PARI 2.19.1 also constructs identical coefficients and matches all 40 outputs "
                      "from the source curve and D; external library correctness only. "
                      "Those historical timings used the older boundary. The separately frozen external "
                      "matrix below includes full guards/encoding and preserves all failed controls. "
                      "Partial host observability; no L2 admission. OpenSSL is only an addition reference. "
                      "Prior failed wall controls remain in their original record. "
                      "Round-72 and carrier/return/walk costs remain open."}


def p192_external_table(component: dict) -> list[str]:
    ext = component["external_matrix"]
    audit = ext["audit"]
    lines = ["### Matched external matrix — 2026-11-30", "",
             "594 batches and 40 signed fixtures pass; 55/66 A/A controls pass. "
             "All cells are retained below. Native arm-A medians in ns/call, nine rounds; "
             "FAIL means timing admission failed, not an arithmetic mismatch. "
             "Setup/import are separately charged in the report. No walk or L2 admission. [pcc:unverified]", "",
             "|Workload / family|CPU ns/call|CPU A/A|Wall ns/call|Wall A/A|",
             "|---|---:|---|---:|---|"]
    for item in audit["rows"]:
        if item["clock"] != "thread_cpu_ns_per_call" or not item["arm"].endswith("_a"):
            continue
        wall = next(x for x in audit["rows"] if x["workload"] == item["workload"]
                    and x["arm"] == item["arm"] and x["clock"] == "wall_ns_per_call")
        lines.append(f"|{item['workload']} / {item['arm'][:-2]}|{item['summary']['median']:.9g}|"
                     f"{'Pass' if item['admitted'] else 'FAIL'}|{wall['summary']['median']:.9g}|"
                     f"{'Pass' if wall['admitted'] else 'FAIL'}|")
    lines += ["", f"[Complete ranges, paired ratios, controls, setup and conditional models](../../{ext['report']}); "
              f"native result `{ext['source']}`, arithmetic replay `{ext['audit_source']}`. [pcc:unverified]", ""]
    return lines


def p192_resultant_table(component: dict) -> list[str]:
    ext = component["resultant_matrix"]
    lines = ["### Native resultant matrix — 2026-11-30", "",
             "All 432 batches and full signed-output checks pass; 30/48 A/A controls pass. "
             "Every map family passes A/A on the legacy-six workload. The resultant is slower there; "
             "single-point and signed-40 resultant comparisons fail admission. "
             "All native arm-A medians remain visible, in ns/call, nine rounds; "
             "FAIL denotes timing admission. Setup is separately charged. [pcc:unverified]", "",
             "|Workload / family|CPU ns/call|CPU A/A|Wall ns/call|Wall A/A|",
             "|---|---:|---|---:|---|"]
    for row in ext["audit"]["rows"]:
        if row["clock"] != "thread_cpu_ns_per_call" or not row["arm"].endswith("_a"):
            continue
        wall = next(x for x in ext["audit"]["rows"] if x["workload"] == row["workload"]
                    and x["arm"] == row["arm"] and x["clock"] == "wall_ns_per_call")
        lines.append(f"|{row['workload']} / {row['family']}|{row['summary']['median']:.9g}|"
                     f"{'Pass' if row['admitted'] else 'FAIL'}|{wall['summary']['median']:.9g}|"
                     f"{'Pass' if wall['admitted'] else 'FAIL'}|")
    return lines + ["", f"[Native resultant report, ranges, setup and controls](../../{ext['report']}); "
                    f"source `{ext['source']}`, replay `{ext['audit_source']}`. [pcc:unverified]", ""]


def p192_basefield_md(component: dict, include_external: bool = True) -> list[str]:
    lines = ["## P-192 degree-311 evaluation: local component comparison", "",
             component["class"] + ". " + component["limits"] + " [pcc:unverified]", "",
             "The trace arm is the same-run before reference. Ratios are native medians "
             "of paired rounds; ranges are observed min–max, not confidence intervals. "
             "Units stay as recorded; no model estimate enters this panel.", "",
             "|Clock / arm|Unit|Minimum|Median|Maximum|Rounds|",
             "|---|---|---:|---:|---:|---:|"]
    for row in component["rows"]:
        lines.append(f"|{row['label']}|{row['unit']}|{row['min']:.9g}|{row['median']:.9g}|{row['max']:.9g}|{row['n']}|")
    lines += ["", f"[Report and setup accounting](../../{component['report']}); "
              f"[separate GMP replay](../../{component['replay']['report']}); "
              f"[PARI qualification](../../{component['external_correctness']['report']}); "
              f"native source `{component['source']}`. [pcc:unverified]", ""]
    return lines + (p192_external_table(component) + p192_resultant_table(component) if include_external else [])


def p192_basefield_html(component: dict) -> str:
    lines = p192_basefield_md(component, include_external=False)
    header = next(line for line in lines if line.startswith("|Clock"))
    rows = [line for line in lines if line.startswith("|") and not line.startswith("|---") and line != header]
    cells = lambda line, tag: "".join(f"<{tag}>{html.escape(x)}</{tag}>" for x in line.strip("|").split("|"))
    ext = component["external_matrix"]
    extra = p192_external_table(component)
    extra_rows = [s for s in extra if s.startswith("|") and not s.startswith("|---")]
    external_html = ('<h3>Matched external matrix · 2026-11-30</h3><p>' + html.escape(extra[2])
                     + '</p><div class="scroll"><table><thead><tr>' + cells(extra_rows[0], "th")
                     + '</tr></thead><tbody>' + ''.join('<tr>' + cells(s, "td") + '</tr>' for s in extra_rows[1:])
                     + '</tbody></table></div><p><a href="https://github.com/isogeny-labs/crypto/blob/main/'
                     + ext["report"] + '">Full matrix report, ranges, setup and admission</a>. [pcc:unverified]</p>')
    newer = p192_resultant_table(component)
    newer_rows = [s for s in newer if s.startswith("|") and not s.startswith("|---")]
    resultant_html = ('<h3>Native resultant matrix · 2026-11-30</h3><p>' + html.escape(newer[2])
                      + '</p><div class="scroll"><table><thead><tr>' + cells(newer_rows[0], "th")
                      + '</tr></thead><tbody>' + ''.join('<tr>' + cells(s, "td") + '</tr>' for s in newer_rows[1:])
                      + '</tbody></table></div><p><a href="https://github.com/isogeny-labs/crypto/blob/main/'
                      + component["resultant_matrix"]["report"] + '">Resultant report and exact controls</a>. [pcc:unverified]</p>')
    return ('<section id="p192-basefield-20261129"><h2>P-192 degree-311 evaluation: local component comparison</h2><p>'
            + html.escape(component["class"] + ". " + component["limits"]) + ' [pcc:unverified]</p><p>'
            + html.escape(lines[4]) + '</p><div class="scroll"><table><thead><tr>'
            + cells(header, "th") + '</tr></thead><tbody>'
            + "".join('<tr>' + cells(row, "td") + '</tr>' for row in rows)
            + '</tbody></table></div><p><a href="https://github.com/isogeny-labs/crypto/blob/main/'
            + component["report"] + '">Report and setup accounting</a>; <a href="https://github.com/isogeny-labs/crypto/blob/main/'
            + component["replay"]["report"] + '">separate GMP replay</a>; <a href="https://github.com/isogeny-labs/crypto/blob/main/'
            + component["external_correctness"]["report"] + '">PARI qualification</a>. [pcc:unverified]</p>'
            + external_html + resultant_html + '</section>')


def refresh_p192_basefield() -> int:
    """Refresh only this diagnostic; do not certify unrelated full-build inputs."""
    original = load(str(OUT_JSON.relative_to(REPO)))
    component = p192_basefield_component()
    original["p192_basefield_component"] = component
    original["sources"]["p192_basefield_component"] = {
        "path": component["source"], "sha256": sha256(component["source"])}
    original["sources"]["p192_basefield_replay"] = {
        "path": component["replay"]["source"], "sha256": sha256(component["replay"]["source"])}
    original["sources"]["p192_basefield_pari"] = {
        "path": component["external_correctness"]["source"],
        "sha256": sha256(component["external_correctness"]["source"])}
    for key in ("p192_external_matrix", "p192_external_audit", "p192_resultant_matrix", "p192_resultant_audit"):
        original["sources"][key] = {"path": SOURCES[key], "sha256": sha256(SOURCES[key])}
    updates = {OUT_JSON: json.dumps(original, indent=1, ensure_ascii=False) + "\n"}
    start, end = "<!-- BEGIN P192 BASEFIELD 20261129 -->", "<!-- END P192 BASEFIELD 20261129 -->"
    md, rendered = "\n".join(p192_basefield_md(component)), p192_basefield_html(component)
    for target, content in ((OUT_MD, md), (OUT_HTML, rendered),
                            (REPO / "docs/index-calculus-scoreboard.html", rendered)):
        text = target.read_text()
        block = start + "\n" + content + "\n" + end
        if start in text:
            a, b = text.index(start), text.index(end) + len(end)
            text = text[:a] + block + text[b:]
        elif target.suffix == ".html":
            if "</body>" not in text:
                raise ValueError(f"missing body boundary: {target}")
            text = text.replace("</body>", block + "\n</body>")
        else:
            text += "\n" + block + "\n"
        updates[target] = text
    for target, text in updates.items():
        target.write_text(text)
        print(f"component-only refresh {target.relative_to(REPO)}; full baseline not certified")
    return 0


P192_ROUND72_KEYS = ("p192_round72_timing", "p192_round72_scope", "p192_round72_audit")
P192_ROUND72_START = "<!-- BEGIN P192 ROUND72 20261130 -->"
P192_ROUND72_END = "<!-- END P192 ROUND72 20261130 -->"


def p192_round72_component() -> dict:
    """Copy native medians, ratios, decisions and counts; compute no research statistic."""
    timing = load(SOURCES["p192_round72_timing"])
    scope = load(SOURCES["p192_round72_scope"])
    audit = load(SOURCES["p192_round72_audit"])
    if (timing.get("schema") != "round72-tail-multipoint-timing/v1"
            or timing.get("rounds") != 9
            or scope.get("schema") != "round72-supplementary-scope/v1"
            or scope.get("all_checks_pass") is not True
            or scope.get("journal_records_checked") != 8704
            or audit.get("schema") != "round72-tail-multipoint-audit/v1"
            or audit.get("passed") is not True
            or audit.get("checks") != {"four_arm_result_comparisons": 8916,
                                      "old_baseline_cost_comparisons": 2158,
                                      "surface_transcript_comparisons": 5944}):
        raise ValueError("complete native Round72 timing/scope/comparison records required")
    names = ["F211_sqrt", "F211_cubic", "P192_prefix28"]
    labels = ["0: explicit tail / direct (baseline)", "1: paired tail / direct",
              "2: explicit tail / FLINT rows", "3: paired tail / FLINT rows"]
    if [w.get("name") for w in timing.get("workloads", [])] != names:
        raise ValueError("Round72 fixed timing workload set changed")
    rows, setups = [], []
    expected_slots = {(r, a, replica) for r in range(9) for a in range(4) for replica in range(2)}
    for workload in timing["workloads"]:
        if (workload.get("queries_per_repetition") != 2
                or [a.get("arm") for a in workload.get("arms", [])] != [0, 1, 2, 3]
                or len(workload.get("samples", [])) != 72
                or {(s.get("round"), s.get("arm"), s.get("replica"))
                    for s in workload["samples"]} != expected_slots):
            raise ValueError("Round72 requires all nine rounds, two replicas and four arms")
        expected_aa = [False, True, True, True] if workload["name"] == "P192_prefix28" else [True] * 4
        expected_comparison = [False] * 4 if workload["name"] == "P192_prefix28" else [True] * 4
        if ([a.get("aa_pass") for a in workload["arms"]] != expected_aa
                or [a.get("comparison_aa_pass") for a in workload["arms"]] != expected_comparison):
            raise ValueError("Round72 frozen A/A decisions changed, including rejected P192 baseline")
        setups.append({"workload": workload["name"],
                       "fixture_and_reference_setup_cpu_ns": workload["fixture_and_reference_setup_cpu_ns"]})
        for arm in workload["arms"]:
            rows.append({"workload": workload["name"], "label": labels[arm["arm"]],
                         "coverage": workload["coverage"], "width": workload["width"], **arm})
    if [a.get("arm") for a in scope.get("arms", [])] != [0, 1, 2, 3]:
        raise ValueError("Round72 supplementary scope must cover every arm")
    cm_rows = []
    for arm in scope["arms"]:
        small, p192 = arm["small"], arm["p192"]
        expected_small = {"standard_rows": 450, "zero_denominator_controls": 876,
                          "cm_complete_rows": 398, "cm_target_only_rows": 398,
                          "prefix_rows": 796, "journal_records": 2122}
        expected_p192 = {"original_rows": 36, "prefix_rows": 18, "journal_records": 54}
        derived = small["target_only_transport_source_derived"]
        if (any(small.get(k) != v for k, v in expected_small.items())
                or any(p192.get(k) != v for k, v in expected_p192.items())
                or small["recomputed_summary"].get("cm_complete_same_cost_ledgers") != 398
                or small["recomputed_summary"].get("cm_complete_same_witness_sets") != 398
                or small["cm_complete_transport_recorded_operation_totals"].get("extension_mul_outside_group") != 1590
                or derived.get("classification") != "source-derived; not measured counters"
                or derived.get("extension_mul_outside_group") != 396
                or derived.get("saved_counters_changed") is not False):
            raise ValueError("Round72 complete CM/control counts and separate source-derived accounting required")
        cm_rows.append({"arm": arm["arm"], "label": labels[arm["arm"]],
                        "full_cm_rows": small["cm_complete_rows"],
                        "same_solver_ledgers": small["recomputed_summary"]["cm_complete_same_cost_ledgers"],
                        "recorded_transport_operation_totals": small["cm_complete_transport_recorded_operation_totals"],
                        "target_only_transport_source_derived": derived,
                        "recorded_cm_setup": small["cm_setup_recorded"]})
    study = "research/p192_round72_tail_multipoint_20261130"
    return {"class": "engineering diagnostic outside tables A–C",
            "measurement_date": "2026-11-30", "study": study,
            "sources": {key: SOURCES[key] for key in P192_ROUND72_KEYS},
            "report": study + "/RESULTS.md", "report_pdf": study + "/RESULTS.pdf",
            "protocol": study + "/PROTOCOL.md", "figure": study + "/query-costs.svg",
            "source_pr": "https://github.com/isogeny-labs/crypto/pull/5831",
            "raw_archive": study + "/publication/local-20261130-a.tar.gz",
            "qualification_archive": study + "/publication/qualification.tar.gz",
            "rounds": timing["rounds"], "normalized_batch_observations_per_arm": 18,
            "fixed_targets_per_batch": 2, "rows": rows, "cm_rows": cm_rows,
            "workload_setup_cpu_ns": setups, "accounting": timing["accounting"],
            "native_comparison_checks": audit["checks"],
            "journal_records_checked": scope["journal_records_checked"],
            "scope_limit": scope["scope"],
            "isolation": "Local CPU0, reported uncontended; other-process CPU 0.03 s. PSI unavailable and partial host visibility; no L2 admission. The root compiler was paused during measurement and replay.",
            "boundary": "Each observation is a batch containing two fixed targets and fresh complete instrumented solver calls. Native normalized-batch medians and ratios are copied, including regressions and rejected comparisons. They are not one-target superiority results and do not move tables A–C.",
            "limits": "No PCC ID, S score, matched-rho or L2 price, fastest-implementation or full-order P192 claim. The row evaluator is not KU MME; full-order extraction remains open. Field/group arithmetic is shared with the reference; supplementary scope checking is not independent arithmetic verification."}


def p192_round72_tables(component: dict) -> tuple[list[str], list[list[str]], list[str], list[list[str]]]:
    """Presentation of native-recorded fields only, including rejected cells."""
    header = ["Workload", "Arm", "Median CPU ns/query", "Observed min–max ns/query",
              "Recorded CPU ratio / arm 0", "Own A/A", "Comparison A/A"]
    rows = []
    for row in component["rows"]:
        status = ("Reference" if row["arm"] == 0 else "Admitted") if row["comparison_aa_pass"] else "REJECTED: baseline A/A"
        ratio = f"{row['cpu_ratio_to_baseline']:.9f}"
        if not row["comparison_aa_pass"]:
            ratio += " (retained only)"
        rows.append([row["workload"], row["label"], f"{row['median_cpu_ns_per_query']:.9g}",
                     f"{row['min_cpu_ns_per_query']:.9g}–{row['max_cpu_ns_per_query']:.9g}",
                     ratio, "Pass" if row["aa_pass"] else "FAIL", status])
    cm_header = ["Arm", "Matching full-CM solver ledgers", "Recorded full-transport field multiplications",
                 "Source-derived target-only multiplications (not measured)",
                 "Recorded calibration group-add calls", "Recorded calibration field multiplications"]
    cm_rows = [[row["label"], f"{row['same_solver_ledgers']}/{row['full_cm_rows']}",
                str(row["recorded_transport_operation_totals"]["extension_mul_outside_group"]),
                str(row["target_only_transport_source_derived"]["extension_mul_outside_group"]),
                str(row["recorded_cm_setup"]["setup_costs"]["cm_public_generator_calibration"]["group_add_calls"]),
                str(row["recorded_cm_setup"]["setup_costs"]["cm_public_generator_calibration"]["extension_mul_outside_group"])]
               for row in component["cm_rows"]]
    return header, rows, cm_header, cm_rows


def p192_round72_text(component: dict) -> list[str]:
    baseline = next(row for row in component["rows"] if row["workload"] == "P192_prefix28" and row["arm"] == 0)
    checks = component["native_comparison_checks"]
    return [component["class"] + ". " + component["boundary"],
            "Nine rounds × two A/A replicas give 18 normalized batch observations per arm. "
            "Each repetition in a batch contains two fixed targets; the ns/query values are normalized batch readings. "
            "The range is observed minimum–maximum, not a confidence interval. "
            "Arm 0 retains the predecessor explicit-tail/direct evaluator. Ratios above one remain visible, including both F211 paired-tail-only regressions.",
            "All F211 arms pass the frozen A/A rule. No P192 timing comparison is admitted: "
            f"the baseline CPU median discrepancy is {baseline['aa_median_relative_difference']:.12g} and "
            f"the wall discrepancy is {baseline['aa_wall_median_relative_difference']:.12g}, both above 0.05. "
            "The other P192 arms pass their own A/A checks; that does not admit comparisons against the rejected baseline.",
            component["accounting"],
            component["isolation"],
            f"Native comparison checks: {checks['four_arm_result_comparisons']:,} cross-arm results, "
            f"{checks['surface_transcript_comparisons']:,} surface fingerprints, "
            f"{checks['old_baseline_cost_comparisons']:,} predecessor ledgers; "
            f"the supplementary checker verifies {component['journal_records_checked']:,} ordered journal records and complete fixture membership.",
            "Full-CM solver ledgers match in every arm. Recorded full-transport counts and the source-derived "
            "target-only conversion counts below remain separate. The latter follow from psi(Q) performing one "
            "outside-group field multiplication for each non-infinite fixture; saved measured counters are unchanged. "
            "Recorded CM calibration is retained; its cubic-root search is not expanded into the operation ledger. "
            "There is no measured CM timing benefit in this study.",
            component["limits"]]


def p192_round72_md(component: dict) -> list[str]:
    header, rows, cm_header, cm_rows = p192_round72_tables(component)
    paragraphs = p192_round72_text(component)
    lines = ["## Round72 paired tails and FLINT rows · local component diagnostic", ""]
    for paragraph in paragraphs[:6]:
        lines += [paragraph + " [pcc:unverified]", ""]
    lines += ["|" + "|".join(header) + "|", "|---|---|---:|---|---:|---|---|"]
    lines += ["|" + "|".join(row) + "|" for row in rows]
    lines += ["", paragraphs[6] + " [pcc:unverified]", "", "|" + "|".join(cm_header) + "|", "|---|---:|---:|---:|---:|---:|"]
    lines += ["|" + "|".join(row) + "|" for row in cm_rows]
    lines += ["", "Combined fixture/reference/four-arm qualification CPU setup, recorded separately and excluded from query medians: "
              + "; ".join(f"{row['workload']}: {row['fixture_and_reference_setup_cpu_ns']} ns" for row in component["workload_setup_cpu_ns"])
              + ". [pcc:unverified]", "", paragraphs[7] + " [pcc:unverified]", "",
              f"[Results](../../{component['report']}) · [PDF](../../{component['report_pdf']}) · "
              f"[Recorded-value figure](../../{component['figure']}) · [Protocol](../../{component['protocol']}) · "
              f"[Source PR #5831]({component['source_pr']}) · [Raw run](../../{component['raw_archive']}) · "
              f"[Replay and mutation evidence](../../{component['qualification_archive']}).", "",
              "Native source pins: " + ", ".join(f"`{path}`" for path in component["sources"].values()) + ".", ""]
    return lines


def p192_round72_html(component: dict) -> str:
    header, rows, cm_header, cm_rows = p192_round72_tables(component)
    paragraphs = p192_round72_text(component)
    esc = html.escape
    def table(head, values):
        return ('<div class="scroll"><table><thead><tr>'
                + ''.join('<th>' + esc(cell) + '</th>' for cell in head)
                + '</tr></thead><tbody>'
                + ''.join('<tr>' + ''.join('<td>' + esc(cell) + '</td>' for cell in row) + '</tr>' for row in values)
                + '</tbody></table></div>')
    links = [(component["report"], "Results"), (component["report_pdf"], "PDF"),
             (component["figure"], "Recorded-value figure"), (component["protocol"], "Protocol"),
             (component["raw_archive"], "Raw run"), (component["qualification_archive"], "Replay and mutation evidence")]
    setup = "Combined fixture/reference/four-arm qualification CPU setup, recorded separately and excluded from query medians: " + "; ".join(
        f"{row['workload']}: {row['fixture_and_reference_setup_cpu_ns']} ns" for row in component["workload_setup_cpu_ns"])
    return ('<section class="card" id="p192-round72-20261130"><h2>Round72 paired tails and FLINT rows · local component diagnostic</h2>'
            + ''.join('<p>' + esc(paragraph) + ' [pcc:unverified]</p>' for paragraph in paragraphs[:6])
            + table(header, rows) + '<p>' + esc(paragraphs[6]) + ' [pcc:unverified]</p>' + table(cm_header, cm_rows)
            + '<p>' + esc(setup) + '. [pcc:unverified]</p><p>' + esc(paragraphs[7]) + ' [pcc:unverified]</p><p>'
            + ' · '.join('<a href="https://github.com/isogeny-labs/crypto/blob/main/' + esc(path) + '">' + esc(label) + '</a>' for path, label in links)
            + ' · <a href="' + esc(component["source_pr"]) + '">Source PR #5831</a></p><p>Native source pins: '
            + ', '.join('<code>' + esc(path) + '</code>' for path in component["sources"].values()) + '.</p></section>')


def refresh_p192_round72(check_only: bool = False) -> int:
    """Update/check only this component; never certify unrelated historical inputs."""
    original = load(str(OUT_JSON.relative_to(REPO)))
    component = p192_round72_component()
    pins = {key: {"path": SOURCES[key], "sha256": sha256(SOURCES[key])} for key in P192_ROUND72_KEYS}
    blocks = {OUT_MD: "\n".join(p192_round72_md(component)), OUT_HTML: p192_round72_html(component)}
    if check_only:
        if (original.get("p192_round72_component") != component
                or any(original["sources"].get(key) != pin for key, pin in pins.items())):
            raise ValueError("Round72 JSON component or source pins are stale")
        for target, content in blocks.items():
            text = target.read_text()
            expected = P192_ROUND72_START + "\n" + content + "\n" + P192_ROUND72_END
            if (text.count(P192_ROUND72_START) != 1 or text.count(P192_ROUND72_END) != 1
                    or expected not in text):
                raise ValueError(f"Round72 rendered component is stale: {target}")
        print("Round72 component and native source pins match; no full historical dashboard certification")
        return 0
    original["p192_round72_component"] = component
    original["sources"].update(pins)
    updates = {OUT_JSON: json.dumps(original, indent=1, ensure_ascii=False) + "\n"}
    for target, content in blocks.items():
        text = target.read_text()
        block = P192_ROUND72_START + "\n" + content + "\n" + P192_ROUND72_END
        if P192_ROUND72_START in text:
            if text.count(P192_ROUND72_START) != 1 or text.count(P192_ROUND72_END) != 1:
                raise ValueError(f"ambiguous Round72 component markers: {target}")
            first, last = text.index(P192_ROUND72_START), text.index(P192_ROUND72_END) + len(P192_ROUND72_END)
            text = text[:first] + block + text[last:]
        elif target == OUT_HTML:
            if text.count("</body>") != 1:
                raise ValueError(f"missing or ambiguous HTML body boundary: {target}")
            text = text.replace("</body>", block + "\n</body>")
        else:
            text += "\n" + block + "\n"
        updates[target] = text
    for target, text in updates.items():
        target.write_text(text)
        print(f"component-only refresh {target.relative_to(REPO)}; full baseline not certified")
    return 0


def relation_identity_component() -> dict:
    """Copy native frozen evidence; no Python measurement or statistic."""
    value = load(SOURCES["relation_identity_component"])
    if (value.get("schema") != "native-identity-audit/v1"
            or value.get("checked_answers") != 816
            or value.get("monitor_ok") is not True
            or value.get("costs_orders_and_statistics_recomputed") is not True
            or [row.get("n") for row in value.get("cases", [])] != [3, 4, 6]):
        raise ValueError("complete native identity audit required")
    return {"source": SOURCES["relation_identity_component"],
            "class": "engineering diagnostic; unsigned producer evidence",
            "report": "research/relation_degree_trace_20261115/native-identity-20261117/RESULT.md",
            "measurement_date": "2026-11-17", "audit": value,
            "limits": "Fixed p2147483647, seed7, n3/4/6 polynomial kernels. Ordinary95 neutral controls reject n4/n6; prospective simultaneous screens pass. No15x, new-target, intrinsic-regularity or ranked ECDLP claim."}


def relation_identity_md(component: dict) -> list[str]:
    lines = ["## Exact Rust identity checking (development polynomial kernel)", "",
             component["class"] + ". " + component["limits"] + " [pcc:unverified]", "",
             "Ratios above1 favor the denominator.25 paired main blocks/case; work and full-paid accounting. [pcc:unverified]", "",
             "|n|Comparison|Work median|Work lower1/720|Paid median|Paid lower1/720|Ordinary95 pass|Simultaneous pass|",
             "|---|---|---:|---:|---:|---:|---|---|"]
    for case in component["audit"]["cases"]:
        stats = case["result"]["statistics"]
        for j, label in enumerate(("prefix-Singular/prefix-Rust", "frontier-Rust/prefix-Rust", "frontier-Singular/frontier-Rust")):
            work, paid = stats[2*j], stats[2*j+1]
            lines.append(f"|{case['n']}|{label}|{work['median_paired_ratio']:.6f}|{work['adjusted_lower_1_over_720']:.6f}|{paid['median_paired_ratio']:.6f}|{paid['adjusted_lower_1_over_720']:.6f}|{case['aa_statistics']['ordinary_95_admitted']}|{case['aa_admitted']}|")
    lines += ["", f"[Result](../../{component['report']}); native source `{component['source']}`. All checks remain included; old rejected studies retained. [pcc:unverified]", ""]
    return lines


def relation_identity_html(component: dict) -> str:
    lines = relation_identity_md(component)
    header = next(x for x in lines if x.startswith("|n|"))
    rows = [x for x in lines if x.startswith("|") and not x.startswith("|---") and x != header]
    cells = lambda line, tag: "".join(f"<{tag}>{html.escape(x)}</{tag}>" for x in line.strip("|").split("|"))
    return ('<section id="relation-identity-20261117"><h2>Exact Rust identity checking · engineering diagnostic</h2><p>'
            + html.escape(component["class"] + ". " + component["limits"]) + ' [pcc:unverified]</p>'
            + '<p>25 paired main blocks/case; work and full-paid accounting. Ratios above1 favor the denominator. [pcc:unverified]</p><div class="scroll"><table><thead><tr>'
            + cells(header, "th") + '</tr></thead><tbody>' + "".join('<tr>' + cells(row, "td") + '</tr>' for row in rows)
            + '</tbody></table></div><p><a href="https://github.com/isogeny-labs/crypto/blob/main/' + component["report"]
            + '">Result and raw replay</a>. Complete checks retained; unsigned evidence. [pcc:unverified]</p></section>')


def refresh_relation_identity() -> int:
    """Narrow presentation refresh when unrelated full-build inputs are broken.

    Preserve existing ranked/native fields and their source pins byte-for-value;
    the ordinary full --check still validates the complete source set.
    """
    original = load(str(OUT_JSON.relative_to(REPO)))
    component = relation_identity_component()
    rendered_md = "\n".join(relation_identity_md(component))
    rendered_html = relation_identity_html(component)
    original["relation_identity_component"] = component
    original["sources"]["relation_identity_component"] = {"path": component["source"], "sha256": sha256(component["source"])}
    updates = {OUT_JSON: json.dumps(original, indent=1, ensure_ascii=False) + "\n"}
    start, end = "<!-- BEGIN RELATION IDENTITY 20261117 -->", "<!-- END RELATION IDENTITY 20261117 -->"
    for target, content in ((OUT_MD, rendered_md), (OUT_HTML, rendered_html), (REPO / "docs/index-calculus-scoreboard.html", rendered_html)):
        text = target.read_text()
        block = start + "\n" + content + "\n" + end
        if start in text:
            a, b = text.index(start), text.index(end) + len(end)
            text = text[:a] + block + text[b:]
        elif target.suffix == ".html":
            text = text.replace("</body>", block + "\n</body>")
        else:
            text += "\n" + block + "\n"
        updates[target] = text
    for target, text in updates.items():
        target.write_text(text)
        print(f"component-only refresh {target.relative_to(REPO)}; full baseline not certified")
    return 0


def build(allow_unvalidated: bool = False) -> dict:
    names = Names()
    frontier_audit = latest_frontier_audit()
    n83_holdout = load(SOURCES["n83_tier1_cold_holdout"])
    if (n83_holdout["schema"] != "n83.e2e-holdout-ic1/v1"
            or n83_holdout["evidence_status"] != "PASS_INDEPENDENT_REPLAY"
            or n83_holdout["hardware_tier"] != "cloud_instance_tier1"
            or len(n83_holdout["workloads"]) != 5
            or len(n83_holdout["rows"]) != 25
            or set(n83_holdout["pipeline_summaries"]) !=
            {"k1104", "k1108", "k1120", "k1152"}):
        raise ValueError("N83 cold holdout source is incomplete")
    n83_finalist_rows = load(SOURCES["n83_tier1_finalist_rows"])
    n83_finalist_validated = load(SOURCES["n83_tier1_finalist_validated"])
    n83_finalist_selection = load(SOURCES["n83_tier1_finalist_selection"])
    n83_finalist_plot = load(SOURCES["n83_tier1_finalist_plot"])
    if (n83_finalist_rows["schema"] != "n83.e2e-finalist-ic1/v1"
            or n83_finalist_rows["evidence_status"] != "PASS_INDEPENDENT_REPLAY"
            or len(n83_finalist_rows["rows"]) != 132
            or len(n83_finalist_rows["rho_rows"]) != 128
            or len(n83_finalist_rows["workloads"]) != 16
            or n83_finalist_validated["evidence_status"] != "PASS_INDEPENDENT_REPLAY"
            or n83_finalist_plot["schema"] != "n83.finalist-plot-data/v1"
            or n83_finalist_plot["validated_rows_sha256"] !=
            sha256(SOURCES["n83_tier1_finalist_validated"])
            or n83_finalist_plot["selection_sha256"] !=
            sha256(SOURCES["n83_tier1_finalist_selection"])
            or n83_finalist_selection["admission_status"] != "PASS"
            or {item["candidate_id"] for item in n83_finalist_plot["candidates"]}
            != set(n83_finalist_rows["candidates"])):
        raise ValueError("N83 finalist source is incomplete")
    small_rows = [json.loads(line) for line in (REPO / SOURCES["f6_small_cold_rows"]).read_text().splitlines() if line]
    small_replay = load(SOURCES["f6_small_cold_replay"])
    small_by_arm = {row["arm"]: row for row in small_rows}
    if (len(small_rows) != 3
            or set(small_by_arm) != {"inherited_f4", "f6_ic", "f5"}
            or small_replay["status"] != "verified"
            or len(small_replay["runs"]) != 3
            or any(row["status"] != "complete" or row["exit_status"] != 0
                   or row["workload_id"] != "f6d79f6dd9f2"
                   or row["target"] != [305, 466]
                   or row["recovered"] != "4"
                   or row["actual_usable_base_points"] != 14
                   or row["folded_columns"] != 2
                   or row["verified_relations"] != 8
                   or row["cold_inside_worker_ns"] != row["cold_phase_sum_ns"]
                   or row["online_wall_ns"] != row["online_phase_sum_ns"]
                   for row in small_rows)
            or any(not all(replay[key] for key in (
                "group_replay", "phase_closure", "relation_certified",
                "relations_replayed", "column_logs_replayed"))
                for replay in small_replay["runs"])):
        raise SystemExit("review the n9 F6-IC cold result before updating the leaderboard")
    for arm, row in small_by_arm.items():
        replay = next((r for r in small_replay["runs"]
                       if r["run_file"].endswith(f"R1-{arm}.stdout.json")), None)
        if (replay is None or replay["cold_inside_worker_ns"] != row["cold_inside_worker_ns"]
                or replay["online_ns"] != row["online_wall_ns"]):
            raise SystemExit("n9 F6-IC replay and measurement disagree")
    small_cold_diagnostic = {
        "curve": names("icv1-f2m9-tm5-4a3ea183")["slug"],
        "source": SOURCES["f6_small_cold_rows"],
        "replay": SOURCES["f6_small_cold_replay"],
        "workload_id": "f6d79f6dd9f2",
        "target": [305, 466],
        "usable_points": 14,
        "folded_columns": 2,
        "verified_relations": 8,
        "arms": {arm: {"candidate_id": row["candidate_id"],
                       "cold_inside_worker_ns": row["cold_inside_worker_ns"],
                       "online_wall_ns": row["online_wall_ns"]}
                 for arm, row in small_by_arm.items()},
        "rho_online_ms": None,
        "online_speedup": None,
        "cpu_isolation": "L0-unverified-mac",
    }
    ladder = load(SOURCES["f6_ecbench_ladder"])
    if (ladder["schema"] != "f6-ic-ladder-analysis/v2"
            or not ladder["decision"].startswith("not decidable")):
        raise SystemExit("review the F6-IC ladder decision before updating the leaderboard")
    ladder_diagnostic = {
        "source": SOURCES["f6_ecbench_ladder"],
        "decision": ladder["decision"],
        "class": "relabelling; stage diagnostic with solver word XORs unpriced (S is a lower bound)",
        "sizes": [
            {
                "m": z["m"],
                "curve": names(z["slug"])["slug"],
                "targets": z["targets_completed_both_ic_arms"],
                "rho_s": z["rho_median_s"],
                "f4_s_lower_over_rho": z["arms"]["ic-f4"]["median_s_lower_over_rho"],
                "f6_s_lower_over_rho": z["arms"]["ic-f6"]["median_s_lower_over_rho"],
                "median_log2_w4_over_w6": z["median_log2_w4_over_w6"],
            }
            for z in ladder["per_size"] if z["targets_completed_both_ic_arms"] > 0
        ],
        "online_speedup": None,
        "fully_priced_cold_speedup": None,
    }
    cross = load(SOURCES["f4_f5_f6_cross_family"])
    if cross["schema"] != "f4f5f6-cross-family-analysis/v1":
        raise SystemExit("review the F4/F5/F6 cross-family analysis before updating the leaderboard")
    establishment = load(SOURCES["frontier_establishment"])
    current_replay = establishment.get("gates", {}).get("f4_f5_f6", {}).get(
        "current_binary_all_replay", {})
    replay_total = current_replay.get("total", {})
    rho_replay = establishment.get("gates", {}).get("rho_optimization", {}).get(
        "current_binary_replays", {})
    if (establishment.get("schema") != "ecbench.frontier-establishment/v1"
            or establishment.get("all_artifact_consistency_checks_passed") is not True
            or replay_total != {"candidates": 144, "failures": 72, "reproduced": 72}
            or rho_replay != {"candidates": 720, "reproduced": 720}):
        raise SystemExit("review the 2026-10-31 frontier establishment certificate before updating the leaderboard")

    def med(arms: dict, arm: str, field: str):
        v = (arms.get(arm) or {}).get(field)
        return v["median"] if v else None

    cross_rows = []
    for key in ("K13", "R13", "K19", "R19"):
        for c in cross["sessions"][key]["cells"]:
            q = c["questions"]
            cross_rows.append({
                "session": key,
                "family": c["family"],
                "m": c["m"],
                "curve": names(c["slug"])["slug"],
                "base_points": (c["arms"].get("f6-ic") or {}).get("base_points"),
                "rho_negation_s": med(c["arms"], "rho-negation", "s"),
                "rho_strong_s": med(c["arms"], "rho-strong", "s"),
                "inherited_s": med(c["arms"], "inherited-f4", "s"),
                "f6_s": med(c["arms"], "f6-ic", "s"),
                "f5_over_f4_w": (q.get("q1_f5_over_f4_word_xors") or {}).get("ratio", {}).get("median"),
                "matrix_f4_over_inherited_w": (q.get("q2_matrix_f4_over_inherited_word_xors") or {}).get("ratio", {}).get("median"),
                "log2_inherited_over_f6_w": q["q3_log2_inherited_over_f6_word_xors"]["log2_ratio"]["median"],
                "f6_verdict": q["q3_log2_inherited_over_f6_word_xors"]["verdict"],
            })
    cross_diagnostic = {
        "source": SOURCES["f4_f5_f6_cross_family"],
        "class": "relabelling; stage diagnostic with solver word XORs unpriced (S is a lower bound)",
        "rows": cross_rows,
        "current_binary_replay": {
            "source": SOURCES["frontier_establishment"],
            "auditor_binary_sha256": establishment["source_identity"]["auditor_binary_sha256"],
            "status": establishment["gates"]["f4_f5_f6"]["status"],
            "cells": current_replay["cells"],
            "total": replay_total,
        },
        "online_speedup": None,
        "fully_priced_cold_speedup": None,
    }
    pfdr = load(SOURCES["pfdr_other_families"])
    pfdr_readme = (REPO / SOURCES["pfdr_other_families_readme"]).read_text()
    pfdr_lines = [line for line in pfdr.get("lines", []) if line.get("kind") == "struct"]
    expected_pfdr_labels = {
        f"structured|theta={theta:.2f}|d={d}"
        for theta in (0.30, 0.35) for d in (1, 2, 3)
    }
    if (pfdr.get("experiment") != "EXP-PFDR-2d36f9-R2-FAM"
            or pfdr.get("outcome") != "O-SUB-BE"
            or pfdr.get("reading") != "O-SUB-BE"
            or pfdr.get("break_even_met") is not False
            or pfdr.get("selftest_pass") is not True
            or set(pfdr.get("valid_lines", [])) != expected_pfdr_labels
            or pfdr.get("alive_lines") != []
            or pfdr.get("failed_infrastructure") != []
            or len(pfdr_lines) != 6
            or {line.get("label") for line in pfdr_lines} != expected_pfdr_labels
            or any(line.get("class") != "SUB-BE" or line.get("valid") is not True
                   or [rung.get("bits") for rung in line.get("kappa_by_rung", [])]
                   != [16, 20, 24, 28, 32]
                   for line in pfdr_lines)
            or any(pfdr.get("controls", {}).get(key, {}).get("pass") is not True
                   for key in ("C3", "C4", "C5", "C6"))
            or "19,887 jobs" not in pfdr_readme):
        raise SystemExit("review the PFDR structured-family result before updating the leaderboard")
    pfdr_family_names = {1: "Dickson", 2: "geometric progression", 3: "quadratic progression"}
    pfdr_diagnostic = {
        "source": SOURCES["pfdr_other_families"],
        "readme": SOURCES["pfdr_other_families_readme"],
        "experiment": pfdr["experiment"],
        "reading": pfdr["reading"],
        "class": "structural factor-base diagnostic; no E2E IC price and no rho comparison",
        "jobs": 19_887,
        "cells": len(pfdr["cells"]),
        "bits": [16, 20, 24, 28, 32],
        "break_even_slope": 1 / 3,
        "selftest_pass": pfdr["selftest_pass"],
        "controls_pass": all(pfdr["controls"][key]["pass"] for key in ("C3", "C4", "C5", "C6")),
        "calibration": {
            "n": pfdr["calibration"]["n"],
            "mean": pfdr["calibration"]["mean"],
            "sd": pfdr["calibration"]["sd"],
        },
        "lines": [{
            "family": pfdr_family_names[line["d"]],
            "theta": line["theta"],
            "delta_hat": line["delta_hat"],
            "ci95": line["ci95"],
            "class": line["class"],
        } for line in sorted(pfdr_lines, key=lambda line: (line["d"], line["theta"]))],
        "slope_range": [min(line["delta_hat"] for line in pfdr_lines),
                        max(line["delta_hat"] for line in pfdr_lines)],
        "largest_upper_ci95": max(line["ci95"][1] for line in pfdr_lines),
        "online_speedup": None,
        "fully_priced_cold_speedup": None,
    }
    n83_pair_docs = [load(SOURCES[key]) for key in
                     ("n83_fourbyte_pair_plain_fp2", "n83_fourbyte_pair_fp2_plain")]
    n83_pair_readme = (REPO / SOURCES["n83_fourbyte_pair_readme"]).read_text()
    expected_orders = [("plain", "fp2"), ("fp2", "plain")]
    for pair, order in zip(n83_pair_docs, expected_orders):
        arms = pair.get("arms", [])
        if (pair.get("schema") != "n83.fourbyte-paired-k1107-replay/v1"
                or pair.get("status") != "PASS_PAIRED_FULL_REPLAY"
                or pair.get("host_tier") != "shared_local_diagnostic"
                or len(arms) != 2
                or tuple(arm.get("layout") for arm in arms) != order
                or any(arm.get("status") != "PASS_INDEPENDENT_FULL_REPLAY"
                       or not arm.get("checks")
                       or not all(arm["checks"].values()) for arm in arms)
                or len({arm.get("base_hash") for arm in arms}) != 1):
            raise SystemExit("review the N83 four-byte paired replay before updating the leaderboard")
        by_layout = {arm["layout"]: arm for arm in arms}
        if (not math.isclose(pair["plain_over_fp2_index_build"],
                             by_layout["plain"]["index_build_ms"] / by_layout["fp2"]["index_build_ms"],
                             rel_tol=1e-12)
                or not math.isclose(pair["plain_over_fp2_process_wall"],
                                    by_layout["plain"]["process_wall_seconds"]
                                    / by_layout["fp2"]["process_wall_seconds"], rel_tol=1e-12)):
            raise SystemExit("N83 four-byte paired replay ratios do not rederive")
    if ("PASS_PAIRED_FULL_REPLAY" not in n83_pair_readme
            or "shared" not in n83_pair_readme
            or "does not justify selecting the FP2" not in n83_pair_readme
            or "layout for K5500" not in n83_pair_readme):
        raise SystemExit("review the N83 four-byte paired study limits before updating the leaderboard")
    n83_root_index_diagnostic = {
        "curve": "icv1-f2m83-t6151469093347-9eba6cd5",
        "sources": [SOURCES["n83_fourbyte_pair_plain_fp2"],
                    SOURCES["n83_fourbyte_pair_fp2_plain"]],
        "readme": SOURCES["n83_fourbyte_pair_readme"],
        "class": "alternating shared-host full-process diagnostic; no Tier 1 or matched-rho promotion",
        "base_columns": 1_107,
        "pairs": [{
            "order": [arm["layout"] for arm in pair["arms"]],
            "plain_over_fp2_index_build": pair["plain_over_fp2_index_build"],
            "plain_over_fp2_process_wall": pair["plain_over_fp2_process_wall"],
            "arms": [{
                "layout": arm["layout"],
                "index_build_ms": arm["index_build_ms"],
                "process_wall_seconds": arm["process_wall_seconds"],
                "online_ms": arm["online_ms"],
                "peak_rss_bytes": arm["peak_rss_bytes"],
                "root_fp2_bytes": arm["root_fp2_bytes"],
                "status": arm["status"],
            } for arm in pair["arms"]],
        } for pair in n83_pair_docs],
        "plain_over_fp2_index_build_range": [
            min(pair["plain_over_fp2_index_build"] for pair in n83_pair_docs),
            max(pair["plain_over_fp2_index_build"] for pair in n83_pair_docs),
        ],
        "plain_over_fp2_process_wall_range": [
            min(pair["plain_over_fp2_process_wall"] for pair in n83_pair_docs),
            max(pair["plain_over_fp2_process_wall"] for pair in n83_pair_docs),
        ],
        "candidate_id": None,
        "matched_rho_speedup": None,
        "tier1_speedup": None,
    }
    n83_image = load(SOURCES["n83_image_closed_degree2"])
    n83_image_readme = (REPO / SOURCES["n83_image_closed_degree2_readme"]).read_text()
    relation = n83_image.get("projected_relation", {})
    image_cost = n83_image.get("complete_cost", {})
    if (n83_image.get("schema") != "crypto.transfer-assessment/v3"
            or n83_image.get("case_id") != "n83-image-closed-degree-two-fiber"
            or n83_image.get("status") != "rejected_by_structural_and_cost_gates"
            or relation.get("identity") != "[3]P=P+[2]P"
            or relation.get("new_information") is not False
            or relation.get("useful_relation_probability") != 0
            or relation.get("independent_rank_per_identity") != 0
            or any(image_cost.get(key) is not False for key in
                   ("finite_crossover_against_strong_source_rho", "collector_admitted",
                    "eks_timing_admitted", "speedup_claim"))
            or len(n83_image.get("controls", [])) != 5
            or "scoped rejection" not in n83_image_readme
            or "No result in this directory establishes a discrete-log speedup" not in n83_image_readme):
        raise SystemExit("review the N83 degree-two image-calculus assessment before updating the leaderboard")
    n83_image_diagnostic = {
        "curve": "icv1-f2m83-t6151469093347-9eba6cd5",
        "source": SOURCES["n83_image_closed_degree2"],
        "readme": SOURCES["n83_image_closed_degree2_readme"],
        "case_id": n83_image["case_id"],
        "status": n83_image["status"],
        "class": "structural transfer rejection; collector and timing stopped before performance measurement",
        "map": n83_image["transformation"]["map"],
        "fiber_support_degrees": [1, 2],
        "projected_identity": relation["identity"],
        "useful_relation_probability": relation["useful_relation_probability"],
        "independent_rank_per_identity": relation["independent_rank_per_identity"],
        "source_rho_exponent": image_cost["source_rho_exponent"],
        "ambient_collection_exponent": image_cost["ordinary_ambient_genus3_collection_exponent"],
        "ambient_gap_bits": image_cost["ordinary_ambient_gap_bits"],
        "controls": n83_image["controls"],
        "open_obligations": n83_image["open_obligations"],
        "collector_admitted": image_cost["collector_admitted"],
        "timing_admitted": image_cost["eks_timing_admitted"],
        "speedup_claim": image_cost["speedup_claim"],
    }
    rank_columns = load(SOURCES["n37_rank_columns"])
    if (rank_columns["status"] != "independently_replayed_l0_bounded_diagnostic"
            or rank_columns["selection"]["decision"] != "COUNTED_ENGINEERING_LEAD"
            or rank_columns["selection"]["selected_k"] != 16
            or rank_columns["online_speedup"] is not None
            or rank_columns["fully_priced_cold_speedup"] is not None):
        raise SystemExit("review the n37 bounded result before updating the leaderboard")
    selected = next(c for c in rank_columns["candidates"] if c["folded_columns"] == 16)
    bounded_diagnostic = {
        "curve": names("icv1-f2m37-tm534059-32aad96b")["slug"],
        "source": SOURCES["n37_rank_columns"],
        "class": "counted engineering lead over K42; no admitted IC/rho speedup",
        "candidate_id": selected["candidate_id"],
        "usable_points": selected["usable_points"],
        "folded_columns": selected["folded_columns"],
        "measured_runs": selected["measured_runs"],
        "mean_cold_s_lower_bound": selected["mean_cold_s_lower_bound"],
        "cold_counted_over_rho_diagnostic": selected["cold_counted_over_rho_diagnostic"],
        "cold_counted_over_k42_diagnostic": selected["cold_counted_over_k42_diagnostic"],
        "online_speedup": None,
        "fully_priced_cold_speedup": None,
    }
    k8_decision = load(SOURCES["n37_k8_k16"])
    if (k8_decision["schema"] != "ecbench.k8_k16_callgrind_decision/v1"
            or k8_decision["decision"] != "select_k8_for_larger_field_gate"
            or k8_decision["workloads"] != 16
            or k8_decision["profiles"] != 64
            or not k8_decision["all_archived_and_profiled_scalars_verified"]
            or k8_decision["comparisons"][0]["numerator"] != "ic-k16"
            or k8_decision["comparisons"][0]["denominator"] != "ic-k8"
            or k8_decision["comparisons"][1]["denominator"] != "rho-strong"):
        raise SystemExit("review the untouched K8/K16 instruction result before updating the leaderboard")
    k8_prior = next(c for c in rank_columns["candidates"] if c["folded_columns"] == 8)
    k8_confirmation = {
        "curve": names("icv1-f2m37-tm534059-32aad96b")["slug"],
        "source": SOURCES["n37_k8_k16"],
        "candidate_id": k8_prior["candidate_id"],
        "usable_points": k8_prior["usable_points"],
        "folded_columns": k8_prior["folded_columns"],
        "workloads": k8_decision["workloads"],
        "profiles": k8_decision["profiles"],
        "decision": k8_decision["decision"],
        "k16_over_k8_ir": k8_decision["comparisons"][0]["ratio_of_sums"],
        "k16_over_k8_ir_ci95": k8_decision["comparisons"][0]["bootstrap_95"],
        "k8_over_rho_ir": k8_decision["comparisons"][1]["ratio_of_sums"],
        "k8_over_rho_ir_ci95": k8_decision["comparisons"][1]["bootstrap_95"],
        "online_speedup": None,
        "cold_wall_speedup": None,
    }
    online_ir_decision = load(SOURCES["n37_online_ir"])
    online_k8_claim = load(SOURCES["n37_online_k8_claim"])
    online_k16_claim = load(SOURCES["n37_online_k16_claim"])
    if (online_ir_decision["schema"] != "ecbench.n37_online_ir_decision/v1"
            or online_ir_decision["decision"] != "prioritize_k16_for_isolated_n37_online_wall_gate"
            or online_ir_decision["workloads"] != 16
            or online_ir_decision["profiles"] != 64
            or not online_ir_decision["all_archived_and_profiled_scalars_verified"]
            or online_ir_decision["online"]["aa_max_absolute_relative_deviation"] != 0
            or online_ir_decision["online"]["comparisons"][0]["numerator"] != "ic-k8"
            or online_ir_decision["online"]["comparisons"][0]["denominator"] != "ic-k16"
            or online_ir_decision["online"]["comparisons"][2]["denominator"] != "rho-strong"
            or online_ir_decision["online"]["comparisons"][0]["bootstrap_95"][0] <= 1.10):
        raise SystemExit("review the target-only n37 instruction decision before updating the leaderboard")
    for claim, count, columns in [(online_k8_claim, 592, 8), (online_k16_claim, 1184, 16)]:
        fb = claim["candidate_manifest"]["factor_base"]["inventory"]
        if (not claim["independent_validation"] or not claim["ic_scalar_verified"]
                or not claim["rho_scalar_verified"]
                or claim["isolation_levels"]["ic"] != "L0"
                or claim["isolation_levels"]["rho"] != "L0"
                or fb["usable_point_count"] != count
                or fb["effective_columns"] != columns):
            raise SystemExit("review the exact n37 IC1 claims before updating the leaderboard")
    online_ir_diagnostic = {
        "curve": names("icv1-f2m37-tm534059-32aad96b")["slug"],
        "source": SOURCES["n37_online_ir"],
        "k8_candidate_id": online_k8_claim["candidate_id"],
        "k16_candidate_id": online_k16_claim["candidate_id"],
        "workloads": online_ir_decision["workloads"],
        "profiles": online_ir_decision["profiles"],
        "decision": online_ir_decision["decision"],
        "k8_over_k16_online_ir": online_ir_decision["online"]["comparisons"][0]["ratio_of_sums"],
        "k8_over_k16_online_ir_ci95": online_ir_decision["online"]["comparisons"][0]["bootstrap_95"],
        "k16_over_rho_online_ir": online_ir_decision["online"]["comparisons"][2]["ratio_of_sums"],
        "k16_over_rho_online_ir_ci95": online_ir_decision["online"]["comparisons"][2]["bootstrap_95"],
        "k8_over_k16_cold_ir": online_ir_decision["complete_solve"]["comparisons"][0]["ratio_of_sums"],
        "online_wall_speedup": None,
    }
    native_wall_decision = load(SOURCES["n37_native_wall"])
    native_wall_evidence = load(SOURCES["n37_native_wall_evidence"])
    if (native_wall_decision["schema"] != "ecbench.native_online_wall_decision/v1"
            or native_wall_decision["status"] != "complete_exploratory_hosted"
            or native_wall_decision["decision"] != "carry_both_host_noise_exceeds_gate"
            or native_wall_decision["measured_verified_runs"] != 320
            or native_wall_decision["same_target_paired_rounds"] != 80
            or native_wall_decision["isolation_levels"] != {"L1": 320}
            or native_wall_decision["all_measured_L2"]
            or native_wall_decision["online_speedup"] is not None
            or native_wall_decision["k16_aa_max_relative_deviation"] <= .05
            or native_wall_decision["primary_one_target"]["target_index"] != 0
            or native_wall_decision["candidate_ids"]["ic-k8"] != online_k8_claim["candidate_id"]
            or native_wall_decision["candidate_ids"]["ic-k16"] != online_k16_claim["candidate_id"]
            or native_wall_evidence["decision_sha256"] != sha256(SOURCES["n37_native_wall"])
            or native_wall_evidence["records_sha256"] != native_wall_decision["records_sha256"]
            or native_wall_evidence["independent_receipt_sha256"] != native_wall_decision["independent_receipt_sha256"]):
        raise SystemExit("review the L1 native wall decision before updating the leaderboard")
    native_wall_diagnostic = {
        "curve": names("icv1-f2m37-tm534059-32aad96b")["slug"],
        "source": SOURCES["n37_native_wall"],
        "evidence": SOURCES["n37_native_wall_evidence"],
        "k8_candidate_id": native_wall_decision["candidate_ids"]["ic-k8"],
        "k16_candidate_id": native_wall_decision["candidate_ids"]["ic-k16"],
        "primary_workload_id": native_wall_decision["primary_one_target"]["workload_id"],
        "measured_verified_runs": native_wall_decision["measured_verified_runs"],
        "isolation_levels": native_wall_decision["isolation_levels"],
        "decision": native_wall_decision["decision"],
        "aa_max_relative_deviation": native_wall_decision["k16_aa_max_relative_deviation"],
        "primary_rho_over_k16_online_wall": native_wall_decision["primary_one_target"]["descriptive_rho_over_k16"],
        "panel_k8_over_k16_online_wall": native_wall_decision["panel_descriptive_ratios"]["k8_over_k16"]["ratio_of_sums"],
        "panel_k8_over_k16_online_wall_ci95": native_wall_decision["panel_descriptive_ratios"]["k8_over_k16"]["target_block_bootstrap_95"],
        "admitted_online_speedup": None,
    }
    n4153 = load(SOURCES["n41_n53_counted"])
    if (n4153["schema"] != "ecbench.n41_n53_shared_rank_decision/v1"
            or n4153["status"] != "complete_l0_counted_diagnostic"
            or n4153["online_speedup"] is not None
            or n4153["fully_priced_cold_speedup"] is not None
            or n4153["all_measured_L2"]
            or n4153["measured_runs"] != 640):
        raise SystemExit("review the n41/n53 counted decision before updating the leaderboard")

    def quotient(c: dict, key: str) -> dict:
        q = c["secondary_counted"][key]
        return {"ratio_of_sums": q["ratio_of_sums"], "ci95": q["ci95"], "pairs": q["pairs"]}
    n41_n53_diagnostic = {
        "source": SOURCES["n41_n53_counted"],
        "decision": n4153["decision"],
        "class": "accounting; counted lower bounds with native work unpriced, L0 wall exploratory, "
                 "L2 host run pending",
        "measured_runs": n4153["measured_runs"],
        "measured_verified_runs": n4153["measured_verified_runs"],
        "isolation_levels": n4153["isolation_levels"],
        "curves": [
            {"curve": names(c["curve"])["slug"], "log2_r": c["log2_r"],
             "primary_workload_id": c["primary_workload_id"],
             "arms": [{"arm": a["arm"], "measured": a["measured"], "verified": a["verified"],
                       "timeouts": a["timeouts"], "errors": a["errors"],
                       "usable_points": a.get("usable_points"), "folded_columns": a.get("folded_columns"),
                       "mean_cold_s_lower_bound": a["mean_cold_s_lower_bound"]} for a in c["arms"]],
             "k8_over_rho": quotient(c, "ic-k8_over_rho-strong"),
             "k16_over_rho": quotient(c, "ic-k16_over_rho-strong"),
             "k16_over_k8": quotient(c, "ic-k16_over_ic-k8"),
             "h1": c["h1_counted_ic_over_rho_above_one"],
             "h2_verdict": c["h2_target_only_counted_k16_over_k8"]["verdict"]}
            for c in n4153["curves"]],
        "online_speedup": None,
        "fully_priced_cold_speedup": None,
    }
    ladder, kob, kob1 = ladder_rows(names), koblitz_rows(names), koblitz_one_target_rows(names)
    native_tournament = load(SOURCES["native_tournament26"])
    if (native_tournament.get("schema") != "ic-native-tournament-measurements/1"
            or native_tournament.get("round") != "round-0026"
            or native_tournament.get("audit", {}).get("status") != "VERIFIED"
            or native_tournament.get("audit", {}).get("trial_receipts") != 1632
            or native_tournament.get("decision", {}).get("winner") != "batch16"
            or native_tournament.get("decision", {}).get("status") != "promoted"
            or len([r for r in native_tournament["rows"]
                    if r["stage"] == "confirmation" and r["arm"] == "batch16"]) != 5):
        raise ValueError("native tournament round 0026 is incomplete")
    native_tournament["source"] = SOURCES["native_tournament26"]
    native_tournament["report"] = "research/ic_candidate_tournament_20260915/runs/round-0026/REPORT.md"
    timeline = load(SOURCES["progress_timeline"])
    progress = next(series for series in timeline["series"] if series["id"] == "ec-cold")
    board = ladder + kob1 + kob
    for r in board:
        r["family"] = FAMILY_OF[r["regime"]]
    measured = {r["slug"] for r in board}
    records, n_records = curve_records()
    for r in board:
        r["curve_record"] = curve_record(records, r["slug"])
        r["factor_base"] = {"points": r["best"]["base_points"], "recipe": r["best"]["label"],
                            "variant": r["best"].get("variant"), "source": r["source"],
                            "refs": r["curve_record"]["factor_base_refs"],
                            "link_status": r["curve_record"]["factor_base_link_status"]}
    require_materialized_gate_inputs(board)
    # The validation gate (AGENTS.md, owner rule 2026-10-19): a row is validated,
    # frozen as unvalidated (pre-gate), or refused.
    preserve_frozen_curve_metadata(board, gate.load_pre_gate(gate.PRE_GATE_LEADERBOARD, REPO))
    gate.annotate_board(board, lambda r: gate.row_digest(stable(r)),
                        allow_unvalidated=allow_unvalidated)
    attach_display_operation_costs(board, names)
    leaders = {}
    for regime in ("prime", "char2", "koblitz", "koblitz_batch"):
        rows = [r for r in board if r["regime"] == regime]
        ranked = [r for r in rows if not r["best"].get("construction_artefact")] or rows
        best = min(ranked, key=lambda r: r["best"]["ratio_rho"])
        top = max(rows, key=lambda r: r["log2_r"])
        leaders[regime] = {"slug": best["slug"], "log2_r": best["log2_r"],
                           "ratio_rho": best["best"]["ratio_rho"], "s": best["best"]["s"],
                           "recipe": best["best"]["label"],
                           "one_target": best["best"].get("one_target_cold_ratio_section20"),
                           "online_speedup": best["best"].get("online_speedup"),
                           "largest": {"slug": top["slug"], "log2_r": top["log2_r"],
                                       "ratio_rho": top["best"]["ratio_rho"]}}
    return {
        "p192_basefield_component": p192_basefield_component(),
        "relation_identity_component": relation_identity_component(),
        "p192_round72_component": p192_round72_component(),
        "schema_version": 1,
        "generated_by": "scripts/build_ic_leaderboard.py",
        "unit": "none: the board has three families, each with its own unit, reference and floor "
                "(families[*].unit, .reference, .floor); S, ratio to reference and ratio to floor "
                "are comparable within a family and nowhere else",
        "what_this_is": "A view of frozen whole-pipeline ECDLP measurements, curve by curve, "
                        "each against its own family's matched reference and generic floor. "
                        "No new measurement.",
        "what_this_is_not": ["a measurement", "a speedup", "a claim about any curve not on it"],
        "class": "accounting",
        "sources": {k: {"path": v, "sha256": sha256(v)} for k, v in SOURCES.items()},
        "validation_gate": {"rule": "AGENTS.md, Validation gate (owner, 2026-10-19)",
                            "schema": gate.SCHEMA, "status_counts": gate.status_counts(board)},
        "families": families(board),
        "progress": {"source": SOURCES["progress_timeline"], "updated": timeline["updated"],
                     "series_id": progress["id"], "label": progress["label"],
                     "points": progress["points"]},
        "native_tournament_pilot": native_tournament,
        "leaders": leaders, "board": board, "oracles": oracle_rows(names),
        "bounded_diagnostics": [bounded_diagnostic],
        "jv_sieve_weak_class": jv_sieve_table(),
        "n37_k8_k16_confirmation": k8_confirmation,
        "n37_online_ir_diagnostic": online_ir_diagnostic,
        "n37_native_wall_diagnostic": native_wall_diagnostic,
        "f6_small_cold_diagnostic": small_cold_diagnostic,
        "f6_ecbench_ladder_diagnostic": ladder_diagnostic,
        "f4_f5_f6_cross_family_diagnostic": cross_diagnostic,
        "pfdr_other_families_diagnostic": pfdr_diagnostic,
        "n83_root_index_diagnostic": n83_root_index_diagnostic,
        "n83_image_closed_degree2_diagnostic": n83_image_diagnostic,
        "latest_frontier_audit": frontier_audit,
        "n83_tier1_cold_holdout": {
            "source": SOURCES["n83_tier1_cold_holdout"],
            "curve_slug": "icv1-f2m83-t6151469093347-9eba6cd5",
            "selection_status": n83_holdout["selection_status"],
            "selected_candidate_id": n83_holdout["selected_candidate_id"],
            "selection_admitted": n83_holdout["selection_admitted"],
            "pipelines": n83_holdout["pipeline_summaries"],
            "paired_intervals": n83_holdout["paired_intervals"],
            "aa_controls": n83_holdout["aa_controls"],
        },
        "n83_matched_process_diagnostic": matched_n83_diagnostic(),
        "n83_basis_setup_diagnostic": basis_n83_diagnostic(),
        "n83_tier1_finalist": {
            "source": SOURCES["n83_tier1_finalist_rows"],
            "report": "research/n83_e2e_finalist_results_20261017/RESULT.md",
            "curve_slug": "icv1-f2m83-t6151469093347-9eba6cd5",
            "run_id": n83_finalist_rows["run_id"],
            "point_count": n83_finalist_plot["points"],
            "online_selection_status": n83_finalist_selection["online"]["status"],
            "cold_selection_status": n83_finalist_selection["cold"]["status"],
            "online_selected_candidate_id": n83_finalist_selection["online"]["selected_candidate_id"],
            "cold_selected_candidate_id": n83_finalist_selection["cold"]["selected_candidate_id"],
            "candidates": [{
                "label": item["label"],
                "candidate_id": item["candidate_id"],
                "actual_usable_points": item["actual_usable_points"],
                "effective_columns": item["effective_columns"],
                "online_median_ms": item["online_quartiles_ms"][1],
                "cold_mean_s": item["cold_mean_s"],
                "rho_over_ic_online_median": item["ratio_quartiles"][1],
                "median_paired_ic_over_rho_online": item["median_paired_ic_over_rho_online"],
                "cold_mean_over_rho_mean_online": item["cold_mean_over_rho_mean_online"],
                "ic_faster_points": item["ic_faster_points"],
            } for item in n83_finalist_plot["candidates"]],
        },
        "curve_records": {
            "current_board_records": {slug: curve_record(records, slug) for slug in sorted(measured)},
            "registry": SOURCES["registry"], "schema": SOURCES["curves_schema"], "yaml": SOURCES["curves_yaml"],
            "yaml_records": n_records,
            "board_curves": len(measured),
            "board_curves_in_yaml": sum(s in records for s in measured),
            "board_curves_factor_base_reconciled": sum(
                1 for s in measured if s in records and records[s]["factor_base_refs"]),
        },
        "exponents": exponents(), "roster": [
            {**c, "curves_yaml_key": (records.get(c["slug"]) or {}).get("key"),
             "factor_base_link_status": (records.get(c["slug"]) or {}).get(
                 "factor_base_link_status", "no_curves_yaml_record")}
            for c in roster(names, measured)],
        "n41_n53_counted_diagnostic": n41_n53_diagnostic,
        # Native analysis computes these observations; this view only copies
        # and renders them, outside the fully priced rankings.
        "conductor_gap_count_diagnostic": load(SOURCES["conductor_gap_counts"]),
        "linear_algebra_component": la_component(),
        "k4_v4_component": k4_v4_component(),
        "prime_base_size_component": prime_base_size_component(),
        "prime_ksum_component": prime_ksum_component(),
        "packed_filter_component": packed_filter_component(),
        "lazy_members_component": lazy_members_component(),
        "generator_orbit_component": generator_orbit_component(),
        "lazy_columns2_component": lazy_columns2_component(),
        # A component speed-up (the linear stage after F4 in jv_cover) copied
        # from its study's frozen summary; it moves no row of tables A-C.
        "f4_fp_ic_component": f4_fp_ic_component(),
        "jv_cover_linear_stage_component": load(SOURCES["jv_cover_sparse_fglm"]),
        "postgb_linear_stage_component": postgb_linear_stage_component(),
        "ic_cover_weakclass_component": ic_cover_weakclass_component(),
        "jv_sieve_line_vs_rho_component": jv_sieve_line_vs_rho_component(),
        "k1_pt_lgrow_component": k1_pt_lgrow_component(names),
        # Table B prime rows re-measured with the k = 5 sum table, copied from the study's frozen summary.
        "tableb_ksum_component": tableb_ksum_component(),
        "tableb_binary_ksum_component": tableb_binary_ksum_component(),
        "ksum_prune_component": ksum_prune_component(),
        "tableb_rounds23_component": tableb_rounds23_component(),
        "d4_char2_frob_roots_component": d4_char2_frob_roots_component(),
        "algebraic_ladder": algebraic_ladder(),
        "pair_table_component": pair_table_component(),
        "aimed_gather_component": aimed_gather_component(),
        "mt_fieldops_component": mt_fieldops_component(),
        "genus4_followup_component": genus4_followup_component(),
        "nov13_frontier_diagnostics": nov13_frontier_diagnostics(),
        "quartic_twist_pair_component": quartic_twist_pair_component(),
        "quartic_dense_component": quartic_dense_component(),
        "quartic_polynomial_component": quartic_polynomial_component(),
        "quartic_thin_component": quartic_thin_component(),
        "planner_component": planner_component(),
        "bitop_prime_ladder": bitop_ladder(),
        "hyperelliptic_bitop_reprice": hec_bitop(),
        "s5_c4_component": s5_c4_component(),
        "pkm_symmetric_component": pkm_symmetric_component(),
        "ghs_weak_n4_component": ghs_weak_n4(),
        "ghs_weak_n4v2_component": ghs_weak_n4v2(),
        "ghs_weak_cd_chain_component": ghs_weak_cd_chain(),
        "ghs_weak_relstage_component": ghs_weak_relstage(),
        "ghs_weak_blreuse_component": ghs_weak_blreuse(),
        "ghs_weak_nrmlz_component": ghs_weak_nrmlz(),
        "ghs_weak_headline_dl1": ghs_weak_headline_dl1(),
        "phases": [{"id": i, "name": n, "what": w} for i, n, w in PHASES],
    }


# ---------------------------------------------------------------------------
# Rendering.
# ---------------------------------------------------------------------------


def g3(v: float | None) -> str:
    if v is None:
        return "—"
    if v == 0:
        return "0"
    if abs(v) >= 1000:
        return f"{v:,.0f}"
    return f"{v:.3g}"


def times(v: float) -> str:
    return f"{g3(v)}×"


def algebraic_ladder() -> dict:
    """The algebraic-decomposition IC ladder (owner criterion 2026-10-24):
    rung means and fitted slopes copied from the study's native fit; it moves
    no row of tables A-C."""
    fit = load(SOURCES["ic_m2_linear_ladder"])
    if fit.get("schema") != "ic-m2-linear-ladder-fit/v1" or not all(r["all_verified"] for r in fit["rungs"]):
        raise ValueError("algebraic ladder source is not a complete verified fit")
    return {
        "source": SOURCES["ic_m2_linear_ladder"], "study": "research/ic_m2_linear_ladder_20261024/",
        "report": "research/ic_m2_linear_ladder_20261024/REPORT.md",
        "rungs": [{k: r[k] for k in ("a", "n", "d", "cofactor", "log2_r", "targets", "mean_ic_trials",
                                     "mean_ic_s", "mean_rho_s", "ic_over_rho_wall")} for r in fit["rungs"]],
        "slope_ic_trials": fit["fit_small_cofactor"]["ic_trials"],
        "slope_ic_wall": fit["fit_small_cofactor"]["ic_wall"],
        "f4_slope": fit["f4_reference"]["slope_log2_word_xors_per_n"],
    }


def esc(s) -> str:
    return html.escape(str(s))


def gh(path: str, text: str | None = None) -> str:
    return f'<a href="{esc(GITHUB + path)}"><code>{esc(text or path)}</code></a>'


def _ghs_fit_line(f: dict) -> str:
    return (f"{f['fit']}: {f['sizes']} sizes; IC exponent {f['ic_exp_w0'][0]:.3f} "
            f"[{f['ic_exp_w0'][1]:.3f}, {f['ic_exp_w0'][2]:.3f}], rho exponent "
            f"{f['rho_exp_w0'][0]:.3f} [{f['rho_exp_w0'][1]:.3f}, {f['rho_exp_w0'][2]:.3f}], "
            f"gap rho-IC {f['gap_w0'][0]:.3f} [{f['gap_w0'][1]:.3f}, {f['gap_w0'][2]:.3f}] (w=0); "
            f"w=1: IC {f['ic_exp_w1'][0]:.3f} [{f['ic_exp_w1'][1]:.3f}, {f['ic_exp_w1'][2]:.3f}], "
            f"rho {f['rho_exp_w1'][0]:.3f}")


def _ghs_cells(r: dict) -> list[str]:
    out = []
    for i in range(3):
        out.append(f"{r['ratio'][i]:.3g} [{r['ratio_lo'][i]:.3g}, {r['ratio_hi'][i]:.3g}]")
    return out


def ghs_md(g: dict) -> list[str]:
    L = ["", "## GHS-weak E0/F_{q^3} with 4 | #E0(K): plane-quartic index calculus against matched rho", "",
         "Whole method, cold, one target, no subgroup enumeration, in F_q-multiplication equivalents; "
         "copied from the frozen summaries of `research/quartic_n4_20261019/`. **Restricted to one "
         "special GHS-weak family** (E0 over F_{q^3}, #E0(K) = 4*ell): not generic curves, not "
         "prime-order E/F_{q^3}, not any standard curve. Matched reference: plain Pollard rho "
         "(no negation map) on the same E0(K) subgroup. Class: " + g["class"] + ". Baseline for the "
         "improvement: arm A0r (all rational points as factor base). It moves no row of tables A–C. "
         "Columns give IC/rho with 95% bootstrap interval at 0, 0.1 and 1 GAE per unpriced operation.", "",
         "| arm | q | units ok | rho runs | IC/rho (w=0) | IC/rho (w=0.1) | IC/rho (w=1) | resolved |",
         "|:--|--:|--:|--:|:--|:--|:--|:--|"]
    for r in g["rows"]:
        c = _ghs_cells(r)
        L.append(f"| {r['arm']} | {r['q']} | {r['units_ok']}/{r['units']} | {r['rho_runs']} | "
                 f"{c[0]} | {c[1]} | {c[2]} | {r['resolved']} |")
    L += ["", "Fitted exponents (frozen summaries):", ""]
    for f in g["fits"]["all_sizes"]:
        L.append(f"- all sizes, {_ghs_fit_line(f)}")
    for f in g["fits"]["primary_range"]:
        L.append(f"- primary range q >= 4051, {_ghs_fit_line(f)}")
    L.append("")
    return L


def ghs_html(g: dict) -> str:
    P = ['<section id="ghs-weak-n4-20261019"><h2>GHS-weak E0/F<sub>q<sup>3</sup></sub>, 4 | #E0(K): '
         'plane-quartic index calculus against matched rho</h2>'
         '<p>Whole method, cold, one target, no subgroup enumeration, in F<sub>q</sub>-multiplication '
         'equivalents. <strong>Restricted to one special GHS-weak family</strong> (E0 over F<sub>q^3</sub> '
         'with #E0(K) = 4&middot;ell): not generic curves, not prime-order E/F<sub>q^3</sub>, not any '
         'standard curve. Matched reference: plain Pollard rho (no negation map) on the same E0(K) '
         'subgroup. Class: ' + esc(g["class"]) + '. Baseline: arm A0r. It moves no row of tables A&ndash;C. '
         'Intervals are 95% bootstrap at 0, 0.1 and 1 GAE per unpriced operation.</p>'
         '<div class="scroll"><table><thead><tr><th>arm</th><th>q</th><th>units ok</th><th>rho runs</th>'
         '<th>IC/rho (w=0)</th><th>IC/rho (w=0.1)</th><th>IC/rho (w=1)</th><th>resolved</th></tr></thead><tbody>']
    for r in g["rows"]:
        c = _ghs_cells(r)
        P.append(f'<tr><td>{esc(r["arm"])}</td><td class="n">{r["q"]}</td><td class="n">{r["units_ok"]}/{r["units"]}</td>'
                 f'<td class="n">{r["rho_runs"]}</td><td>{c[0]}</td><td>{c[1]}</td><td>{c[2]}</td>'
                 f'<td>{esc(r["resolved"])}</td></tr>')
    P.append('</tbody></table></div><ul>')
    for f in g["fits"]["all_sizes"]:
        P.append(f'<li>all sizes, {esc(_ghs_fit_line(f))}</li>')
    for f in g["fits"]["primary_range"]:
        P.append(f'<li>primary range q &ge; 4051, {esc(_ghs_fit_line(f))}</li>')
    P.append('</ul>' + gh(SOURCES["ghs_weak_n4"], 'Frozen summary (all sizes)') + ' ' +
             gh(SOURCES["ghs_weak_n4_primary"], 'Frozen summary (primary range)') + '</section>')
    return "".join(P)


def record_cell(r: dict) -> str:
    """The curve's registry, curves.yaml and factor-base references under its slug."""
    cr, fb = r["curve_record"], r["factor_base"]
    yml = (gh(cr["curves_yaml"], f'curves.yaml#{cr["curves_yaml_key"]}') if cr["curves_yaml_key"]
           else f'{gh(cr["curves_yaml"], "curves.yaml")}: no record')
    refs = (", ".join(f"<code>{esc(x)}</code>" for x in fb["refs"]) if fb["refs"]
            else "none" if not cr["curves_yaml_key"] else f'none ({esc(fb["link_status"])})')
    # |F| and the recipe have their own columns; this names where the base was defined.
    return (f'<br><span class="muted">{gh(cr["registry"], "registry")} · {yml}</span>'
            f'<br><span class="muted" title="{fb["points"]:,} points, {esc(fb["variant"] or fb["recipe"])}">'
            f'factor base: {gh(fb["source"], fb["source"].rsplit("/", 1)[-1])} · refs {refs}</span>')


def rich(s) -> str:
    """Escaped text with `code` spans, for the family definitions shared with the Markdown."""
    return re.sub(r"`([^`]+)`", r"<code>\1</code>", esc(s))


def bitop_text(b: dict) -> dict:
    """Prose and labels the bitop/v1 prime-ladder section shares between the Markdown and the page."""
    for row in b["gap_to_rho"]["rows"]:
        for arm, v in zip(b["gap_to_rho"]["arms"], row[1:]):
            if arm.startswith("ic-") and v is not None and v <= 1:
                raise SystemExit(f"{b['source']}: {arm} at {row[0]} bits is not above rho-neg; "
                                 "the bitop ladder section's scope line says it is")
    label = {b["before_arm"]: f"{b['before_arm']} (before: fixed 32-point base)",
             b["after_arm"]: f"{b['after_arm']} (per-size base)"}
    return {
        "title": "Prime ladder in bitop/v1, 16–40 bits: index calculus with a per-size base",
        "lead": ("The bitop/v1 study fixed every index-calculus base at 32 or 128 abscissae. This study lets "
                 "the pair-table arm (`ic-pair-rule`) and the m = 3 root-finding arm (`ic-rootfind-m3-rule`) "
                 "use, per bit size, the base with the smallest mean bitop/v1 cost on a separate train panel, "
                 "frozen before the hold-out sessions, and measures every arm on 25 deterministic a = −3 "
                 "prime-order curves from 16 to 40 bits. `ic-pair-b32` keeps the fixed 32-point base as the "
                 "before mark."),
        "class": b["class"],
        "unit": b["unit"],
        "scope": ("Public synthetic a = −3 prime-order curves and hash-to-subgroup targets; operation counts "
                  "only, no security claim about any deployed curve. rho-neg is cheaper than every "
                  "index-calculus arm at every size measured; the gap table is the distance remaining."),
        "aa": "rho-neg-aa is omitted: it is rho-neg run again by construction (the A/A control), with identical fits.",
        "fits_note": ("Exponents α of cost ∝ r^α fitted by `ecbench bound fit` in additions and in bitop/v1, "
                      "and the ratio to the floor, each with its 95% interval, copied from the study's bound files."),
        "gap_note": ("Per curve, each arm's mean bitop/v1 over rho-neg's (`ecbench work --counted`); "
                     "— where the arm did not run at that size."),
        "gap_labels": [label.get(a, a) for a in b["gap_to_rho"]["arms"]],
    }


def fmt_ci(v: float, ci: list, f: str) -> tuple[str, str]:
    return format(v, f), f"[{format(ci[0], f)}, {format(ci[1], f)}]"




def hec_text(h: dict) -> dict:
    """Prose the hyperelliptic bitop/v1 section shares between the Markdown and the page."""
    head = next(r for r in h["rows"] if r["genus"] == 4 and r["p"] == 61)
    if not head["ic_over_rho_ci95"][1] < 1:
        raise SystemExit(f"{h['source']}: the genus-4 p = 61 row's upper bound is not below 1; "
                         "the hyperelliptic section's lead says it is")
    b = h["before"]
    v, ci = fmt_ci(head["ic_over_rho"], head["ic_over_rho_ci95"], ".3f")
    return {
        "title": "Hyperelliptic Jacobians re-priced in bitop/v1, genus 2–4",
        "lead": (f"Round seven's 18 fb-walk rows (index calculus seed 20260916 × 5 runs, rho seed 0xC0FFEE × 40 runs "
                 f"per row) re-priced with both arms counted at the field, mod-N, hash and word level in `{h['unit']}`, "
                 f"against the full-width rho walk. Genus 4 at p = 61, N = {head['n']:,}: IC/rho {v} {ci} "
                 f"(95% bootstrap); the preregistered verdict is that the row survives (upper bound below 1). "
                 f"Before: {b['ic_over_rho']:.2f}× in round seven's in-situ unit, with slope "
                 f"{b['slope']:.2f} [{b['slope_ci95'][0]:.2f}, {b['slope_ci95'][1]:.2f}]."),
        "class": h["class"],
        "unit": h["unit"],
        "convention": ("bitop/v1 is an accounting convention with frozen gate-equivalent weights, not a physical "
                       "gate count; the Callgrind check is a relative coverage diagnostic. Known uncounted work "
                       "(memory movement, generator internals, loop control) is disclosed in the protocol. "
                       "No algorithm changed: the move from the before figure combines later code changes, "
                       "the corrected rho walk and the unit."),
        "scope": ("Toy hyperelliptic Jacobians (p ≤ 251, N ≤ 2^24), operation counts only; not an elliptic curve, "
                  "and no deployed system is hyperelliptic."),
        "rows_note": ("Per row: mean bitop/v1 of index calculus over rho's with its 95% bootstrap interval; the same "
                      "ratio excluding validation; post hoc, without rho's fixed precomputation and with the IC oracle "
                      "charged twice; and the in-situ ratio against the full-width rho. Every row verified."),
        "slopes_note": ("Per genus: least-squares slope of log2(IC/rho) in bitop/v1 on log2 N, with a two-stage "
                        "bootstrap 95% interval."),
    }


def genus4_followup_lead(g: dict) -> str:
    x = g["arms"]["x"]
    st = x["seed_stability"]
    return (f"Genus-4 hyperelliptic Jacobians over F_p, p = 16411 (group orders about 2^56), {g['n_targets']} targets on 3 "
            f"curves, 2 solver seeds each ({g['n_keys']} paired runs per arm). Every run certified; one binary "
            "(`genus_ladder`) for both IC arms and the window-free plain rho. Arm x is the double-large-prime walk with "
            "the parity prefilter, coordinate Wiedemann, the unit-T walk, the Ferrari quartic splitting test and "
            "structured Gaussian elimination; arm w is the same without Ferrari and SGE. Costs are group operations "
            "plus w GAE per native F_p operation (§5a). Frozen reading Q3 against the measured plain rho; post hoc "
            "against its expectation sqrt(pi r/2) (measured mean "
            f"{g['q_over_theory']:.3f}x of it) and against the ideal negation bound sqrt(pi r/4), the strongest "
            "available reference, which nothing below beats at w = 1. The frozen \"below rho at w = 1\" verdict for "
            f"arm x is fragile: its upper bound is below 1 for only {round(st['frac_below_1'] * 50)} of 50 bootstrap "
            "seeds. Per curve, arm x is at parity with plain rho on the two cofactor-2 curves and 0.71x on the "
            "prime-order curve, where it equals the ideal negation bound.")


def genus4_followup_markdown(g: dict) -> list[str]:
    f = lambda v: f"{v['ratio']:.3f} [{v['lo']:.3f}, {v['hi']:.3f}]"
    L = ["## Genus-4 hyperelliptic IC against plain and negation rho at p = 16411, outside tables A–C", "",
         genus4_followup_lead(g) + f" Class: {g['class']}. {g['validation'].rstrip('.')}.", "",
         "| arm | Q3 w=0.1 | Q3 w=1 (frozen) | Q4 w=1 | vs sqrt(pi r/2), w=1 | vs ideal negation, w=0.1 | vs ideal negation, w=1 |",
         "|:--|--:|--:|--:|--:|--:|--:|"]
    for a, name in (("x", "x (Ferrari + SGE)"), ("w", "w (baseline)")):
        v = g["arms"][a]
        L.append(f"| {name} | {f(v['q3']['0.1'])} | {f(v['q3']['1'])} | {f(v['q4_w1'])} | {f(v['plain_theory_w1'])} | "
                 f"{f(v['neg_ideal']['0.1'])} | {f(v['neg_ideal']['1'])} |")
    L += ["", "Per curve, arm x at w = 1 (post hoc, validator finding F7):", "",
          "| curve seed | h | r | / sqrt(pi r/2) | / ideal negation | / measured plain rho |", "|--:|--:|--:|--:|--:|--:|"]
    for c in g["curves"]:
        x = c["x"]
        L.append(f"| {c['curve_seed']} | {c['h']} | {c['r']:.3e} | {x['vs_plain_theory_w1']:.3f} | {x['vs_neg_ideal_w1']:.3f} | "
                 f"{x['vs_measured_q_q3_w1']:.3f} |")
    L += ["", f"Distance remaining: IC / ideal negation rho at w = 1. Factor-base size retuned on p = 8209 (frozen rule): "
          f"cc* = {g['cc_star']}, the existing setting. Study: [{g['study']}](../../{g['study']}); "
          f"[results](../../{g['results']}); [report](../../{g['report']}); [validator report](../../{g['validator']}).", ""]
    po = g["prime_order"]
    L += ["### Prime-order Jacobians at p = 16411 and 32771 (" + ("validated" if po["validated"] else "not validated") + ")", "",
          "Five prime-order curves per prime (#J about 2^56 and 2^60), 6 targets x 2 seeds each. x is arm x at the lab "
          f"factor base (cc 2.0); x* is arm x at cc {po['tune']['cc']}, tuned on held-out cofactor-2 curves. Ratio of IC cost "
          "to the ideal negation-rho bound sqrt(pi r/4), every emitted native operation at w GAE; the walk's per-step "
          "hash and coefficient additions are not counted (charging them moves x* at p = 16411 from 0.876 to 0.885). "
          "Confirms known asymptotics (double large prime, genus 4) on this implementation; not an elliptic-curve result.", "",
          "| p | arm | w=0 | w=0.1 | w=1 | below at all w |", "|--:|:--|--:|--:|--:|:--|"]
    for r in po["rows"]:
        L.append(f"| {r['p']} | {r['arm']} | {f(r['neg']['0'])} | {f(r['neg']['0.1'])} | {f(r['neg']['1'])} | {r['below_all_w']} |")
    L += ["", f"Slope of ln(x*/ideal negation rho) in ln p: {po['slope']['x*']['ratio_vs_neg_w1']['slope']:.3f} (two primes). "
          f"Study: [{po['study']}](../../{po['study']}); [results](../../{po['results']}); [errata](../../{po['errata']}); "
          f"[validator report](../../{po['validator']}).", ""]
    return L


def genus4_followup_html(g: dict) -> str:
    f = lambda v: f'{v["ratio"]:.3f} <span class="muted">[{v["lo"]:.3f}, {v["hi"]:.3f}]</span>'
    gh = "https://github.com/aburan28/crypto/blob/main/"
    rows = "".join(f'<tr><td>{esc(n)}</td><td>{f(g["arms"][a]["q3"]["0.1"])}</td><td>{f(g["arms"][a]["q3"]["1"])}</td>'
                   f'<td>{f(g["arms"][a]["q4_w1"])}</td><td>{f(g["arms"][a]["plain_theory_w1"])}</td>'
                   f'<td>{f(g["arms"][a]["neg_ideal"]["0.1"])}</td><td>{f(g["arms"][a]["neg_ideal"]["1"])}</td></tr>'
                   for a, n in (("x", "x (Ferrari + SGE)"), ("w", "w (baseline)")))
    crow = "".join(f'<tr><td class="n">{c["curve_seed"]}</td><td class="n">{c["h"]}</td><td class="n">{c["r"]:.3e}</td>'
                   f'<td class="n">{c["x"]["vs_plain_theory_w1"]:.3f}</td><td class="n">{c["x"]["vs_neg_ideal_w1"]:.3f}</td>'
                   f'<td class="n">{c["x"]["vs_measured_q_q3_w1"]:.3f}</td></tr>' for c in g["curves"])
    return ('<section class="card" id="genus4-followup"><h2>Genus-4 hyperelliptic IC against plain and negation rho at '
            'p = 16411, outside the priced tables</h2>'
            f'<p>{esc(genus4_followup_lead(g))} Class: {esc(g["class"])}. {esc(g["validation"].rstrip("."))}.</p>'
            '<table><thead><tr><th>arm</th><th>Q3 w=0.1</th><th>Q3 w=1 (frozen)</th><th>Q4 w=1</th>'
            '<th>vs sqrt(&pi; r/2), w=1</th><th>vs ideal negation, w=0.1</th><th>vs ideal negation, w=1</th></tr></thead>'
            f'<tbody>{rows}</tbody></table>'
            '<p>Per curve, arm x at w = 1 (post hoc, validator finding F7):</p>'
            '<table><thead><tr><th class="n">curve seed</th><th class="n">h</th><th class="n">r</th><th class="n">/ sqrt(&pi; r/2)</th>'
            f'<th class="n">/ ideal negation</th><th class="n">/ measured plain rho</th></tr></thead><tbody>{crow}</tbody></table>'
            f'<p>Distance remaining: IC / ideal negation rho at w = 1. Factor-base size retuned on p = 8209: cc* = {esc(g["cc_star"])}. '
            f'<a href="{gh}{esc(g["study"])}">Study</a>; <a href="{gh}{esc(g["results"])}">results</a>; '
            f'<a href="{gh}{esc(g["report"])}">report</a>; <a href="{gh}{esc(g["validator"])}">validator report</a>.</p>'
            + genus4_prime_order_html(g["prime_order"], f, gh) + '</section>')


def genus4_prime_order_html(po: dict, f, gh: str) -> str:
    rows = "".join(f'<tr><td class="n">{r["p"]}</td><td>{esc(r["arm"])}</td><td>{f(r["neg"]["0"])}</td><td>{f(r["neg"]["0.1"])}</td>'
                   f'<td>{f(r["neg"]["1"])}</td><td>{esc(str(r["below_all_w"]))}</td></tr>' for r in po["rows"])
    return ('<h3>Prime-order Jacobians at p = 16411 and 32771 (' + ("validated" if po["validated"] else "not validated") + ')</h3>'
            f'<p>Five prime-order curves per prime; x at cc 2.0, x* at cc {esc(po["tune"]["cc"])} (tuned on held-out curves). '
            'IC cost over the ideal negation-rho bound sqrt(&pi; r/4), every emitted native operation at w GAE (per-step walk '
            'hash and coefficient additions not counted). Confirms known asymptotics on this implementation; not an '
            'elliptic-curve result.</p><table><thead><tr><th class="n">p</th><th>arm</th><th>w=0</th><th>w=0.1</th><th>w=1</th>'
            f'<th>below at all w</th></tr></thead><tbody>{rows}</tbody></table>'
            f'<p><a href="{gh}{esc(po["study"])}">Study</a>; <a href="{gh}{esc(po["results"])}">results</a>; '
            f'<a href="{gh}{esc(po["errata"])}">errata</a>; <a href="{gh}{esc(po["validator"])}">validator report</a>.</p>')


def markdown(doc: dict) -> str:
    fams = doc["families"]
    L = ["# Index-calculus leaderboard", "",
         "Generated by `scripts/build_ic_leaderboard.py` from the frozen ranked evidence subset; the page is "
         "[`docs/ic-leaderboard.html`](../ic-leaderboard.html).  Curves are named by ICV1 slug "
         "([`docs/curves/ICV1.md`](../curves/ICV1.md)).  No row of tables A–C is below its reference; the GHS-weak section is a special family outside them and is below its matched rho.", "",
         "**There is no single unit on this page.**  The board is three tables, A, B and C.  Each is "
         "priced in its own unit, against its own reference and floor, stated at its head.  `S`, "
         "`× reference` and `× floor` are comparable within a table and nowhere else.  The same slug "
         "can appear in two tables with different `S`, because the unit, the reference and the number "
         "of targets differ. Cold IC / rho is a cost ratio: **1.0× is parity**, greater than 1.0× "
         "means IC costs more. `2^x` GAE appears only where frozen whole-pipeline counted "
         "group-addition equivalents exist; a dash is not zero operations.", "",
         "## Progress over time", "",
         "The [canonical timeline](../index-calculus-scoreboard.html#lab-progress) shows the "
         "cold one-target result points by merge date. Points use different curves and sometimes "
         "different cost units; they are not a single fixed-workload speed curve. The reference "
         "quality and unit must travel with each point. Source: "
         f"[`{doc['progress']['source']}`](../../{doc['progress']['source']}).", "",
         "Each point's `class` and its scope note travel with it. A point whose class is "
         "`accounting` is a relabelling or a changed cost model, which the success criterion "
         "("
         "[`AGENTS.md`](../../AGENTS.md), \"Success criterion\") does not count as an improvement. "
         "Where a row plots one cell of a panel, the scope note gives the panel's own figure: read "
         "that, not the plotted value, as the result.", "",
         "| Landed | Result | IC / rho (1.0× parity) | Reference | Class | Unit | Scope |",
         "|:--|:--|--:|:--|:--|:--|:--|"]
    for point in doc["progress"]["points"]:
        # class and detail used to be dropped here. They carry the qualifiers --
        # "Best cell plotted", a panel figure that disagrees with the plotted
        # cell, a failing strict gate -- so a reader of the table alone saw a
        # bare ratio that the source record contradicts.
        scope = str(point.get("detail") or "—").replace("|", "\\|")
        L.append(f"| {point['date']} | [{point['label']}]({point['source']}) | "
                 f"{times(point['value'])} | {point['reference']} | {point.get('class') or '—'} | "
                 f"{point.get('unit') or 'source-specific; see result'} | {scope} |")
    L.append("")
    L += basis_n83_markdown(doc)
    matched = doc["n83_matched_process_diagnostic"]
    L += ["## Matched legacy degree-83 local process diagnostic (measured 2026-10-14)", "",
          f"`{matched['curve']}`; accounting only, outside tables A–C. "
          "Ratios are native IC/rho costs; below 1 favors IC. No S, floor or admitted-best promotion.", "",
          "| Workload | Mean IC seconds | Mean rho seconds | Native IC/rho [95%] |",
          "|:--|--:|--:|:--|"]
    for label, key in (("8 actual cold singleton pairs", "cold"),
                       ("3 actual shared-setup pairs, 32 targets each", "batch"),
                       ("32 target online means, 3 repeats; secondary", "online")):
        row = matched[key]
        L.append(f"| {label} | {row['arithmetic_mean_ic_s']:.6f} | "
                 f"{row['arithmetic_mean_rho_s']:.6f} | {row['ic_over_rho']:.6f} "
                 f"[{row['interval_95'][0]:.6f}, {row['interval_95'][1]:.6f}] |")
    L += ["", "32 processes, 218 replayed scalar answers, 104 IC witnesses and five exact-work A/A pairs; "
          "no failed or omitted cases. " + matched["limits"], "",
          f"[Native statistics](../../{matched['source']}); "
          f"[independent replay](../../{matched['replay_source']}); "
          f"[native phases and resource records](../../{matched['presentation_source']}).", ""]
    pilot = doc["native_tournament_pilot"]
    pilot_rows = pilot["rows"]
    confirmed = [r for r in pilot_rows if r["stage"] == "confirmation" and r["arm"] == "batch16"]
    before = {r["cell"]: r for r in pilot_rows if r["stage"] == "confirmation" and r["arm"] == "incumbent"}
    paired = pilot["decision"]["winner_over_rho"]["confirmation"]["per_cell"]
    saved = pilot["decision"]["confirmation"]["per_cell"]
    L += ["## Native candidate tournament, round 0026 (separate Ir unit)", "",
          f"[Frozen per-cell data](../../{pilot['source']}) and [full result](../../{pilot['report']}) "
          "retain all arms and the exact ICV1 curve identities. One target is charged cold per job. "
          "The selected `batch16` configuration improves the incumbent, but its matched worker rho "
          "is still cheaper on every curve; this rho is not qualified as globally strongest. "
          "The factor base was fixed within each paired arm, so this panel does not choose a new base. "
          "`2^x Ir` is guest instructions, with no measured curve-addition conversion. "
          "The hosted wall times lack core-reservation and contention receipts, so the native "
          "wall condition is unqualified and promotion awaits an isolated new round. "
          "The rank floor is the deliberately weak `Ir >= K`; no scaling exponent was promoted.", "",
          "| ICV1 curve | Signed base B | Was: incumbent | batch16 | S (Ir/√r) | IC/incumbent | IC/rho (1.0× parity) |",
          "|:--|--:|--:|--:|--:|--:|--:|"]
    for r in confirmed:
        L.append(f"| `{r['curve_slug']}` | {r['signed_base_sizes'][0]} | "
                 f"2^{before[r['cell']]['log2_mean_ir']:.2f} Ir | 2^{r['log2_mean_ir']:.2f} Ir | "
                 f"{r['mean_s_ir_per_sqrt_r']:,.0f} | {saved[r['cell']]:.3f}× | {paired[r['cell']]:.3f}× |")
    L += ["", "All smoke recipes in the same Ir unit, each with 12 verified jobs; "
          "the ratios below are descriptive ratios of per-cell mean Ir:", "",
          "| ICV1 curve | Arm | 2^x Ir | IC/incumbent | IC/rho |",
          "|:--|:--|--:|--:|--:|"]
    for r in pilot_rows:
        if r["stage"] == "smoke":
            L.append(f"| `{r['curve_slug']}` | `{r['arm']}` | 2^{r['log2_mean_ir']:.2f} Ir | "
                     f"{r['ratio_to_incumbent_mean_ir']:.3f}× | {r['ratio_to_rho_mean_ir']:.3f}× |")
    L.append("")
    audit = doc["latest_frontier_audit"]
    cold = audit["cold"]
    admitted = audit["admitted_online"]
    exploratory = audit["exploratory_online"]
    replay = audit["replay_block"]
    rho = audit["rho_optimization"]
    L += [f"## Frontier audit and subsequent corrections (implementation result {audit['date']})", "",
          "This performance handoff is published beside the curve-by-curve tables. The standing rho "
          "implementation improved, while its mathematical work and every ranked IC row stayed fixed.", "",
          "| boundary | observed result | leaderboard treatment |",
          "|:--|:--|:--|",
          f"| Standing strong-rho implementation | complete-solve Callgrind: optimized / archived "
          f"baseline {rho['optimized_over_archived_baseline']:.6f}× and optimized / same-binary legacy "
          f"{rho['optimized_over_same_binary_legacy']:.6f}×; GAE {rho['ops_ratio']:.3f} "
          f"[{rho['ops_ci95'][0]:.3f}, {rho['ops_ci95'][1]:.3f}] over {rho['ops_pairs']} pairs; "
          f"{rho['replays_identical']}/{rho['measured_replays']} measured replays identical | "
          f"Implementation win; operation boundary unchanged. Native wall remained {rho['wall_level']} "
          "and is not admitted |",
          f"| Canonical medium-tier Koblitz cold operations | `{cold['method']}` / "
          f"`{cold['bound_id']}`: {cold['ops_over_floor']:.3f}× floor "
          f"[{cold['ops_ci95'][0]:.3f}, {cold['ops_ci95'][1]:.3f}], "
          f"{cold['runs']} runs at {cold['sizes']} sizes | Standing rho boundary; not an IC row |",
          f"| Retained-setup online, `{admitted['label']}` | ~~rho/IC "
          f"{admitted['rho_over_ic']:.1f}× [{admitted['ci95'][0]:.1f}, "
          f"{admitted['ci95'][1]:.1f}], {admitted['targets']} unseen targets; about "
          f"{admitted['setup_seconds_approx']:.0f} s setup excluded~~ | **Superseded** (rho had an empty "
          f"table); not an improvement. {admitted['correction']} |",
          f"| Retained-setup online, `{exploratory['label']}` | ~~rho/IC "
          f"{exploratory['rho_over_ic']:.6f}× on {exploratory['targets']} public point; complete IC "
          f"process {exploratory['complete_process_seconds']:.3f} s~~ | **Superseded** (rho had an empty "
          f"table); not an improvement. {exploratory['correction']} |",
          f"| Current-binary root-finder replay-all | current main (2026-10-19): "
          f"{replay['current']['identical']}/{replay['current']['total']} identical; "
          f"{replay['current']['failures']} mismatches across all four IC arms; the 2026-10-13 receipt "
          f"recorded {replay['identical']}/{replay['total']} with {replay['failures']} inherited-F4 "
          "mismatches | **Open regression** under investigation (sweep D, PR #2290); root-finder rows "
          "are not claimed to pass; affected stage counters blocked from promotion. "
          f"{replay['current']['correction']} |", "",
          f"[Latest result data](../../{audit['source']}); "
          f"[prior full synthesis](../../{audit['previous_source']}). {audit['reason']}", ""]
    lz = doc["lazy_members_component"]
    L += ["## Component improvement: lazy orbit-member index (2026-10-18, engineering)", "",
          "The Frobenius-folded pair table no longer names `σ^t(P_i)` for every base point at build; "
          "a hitting probe names its two summands when it happens. Same table, relations, rank and "
          "recovered logarithm (856/856 run pairs identical); it moves no row of tables A–C, which keep "
          f"the oracle each was measured with. {lz['unit']}; 95 % intervals; below 1 the numerator is "
          "cheaper.", "",
          "| curve | log₂ r | eager ÷ lazy (before ÷ after) | eager ÷ rho-strong (was) | lazy ÷ rho-strong (now) |",
          "|:--|--:|:--|:--|:--|"]
    for r in lz["rows"]:
        def ci(x):
            return f"{x['ratio']:.3f} [{x['ci95'][0]:.3f}, {x['ci95'][1]:.3f}]"
        L.append(f"| `{r['curve']}` | {r['log2_r']:.1f} | **{ci(r['eager_over_lazy'])}** | "
                 f"{ci(r['eager_over_rho_strong'])} | {ci(r['lazy_over_rho_strong'])} |")
    L += ["", f"[Report]({'../../' + lz['report']}) · [study](../../{lz['study']}) · "
              f"[data](../../{lz['source']}). Distance to rho is reported, not a gate; no ranking against "
              "rho is claimed.", "", lz["validation"], ""]
    go = doc["generator_orbit_component"]

    def gci(x):
        return f"{x['ratio']:.3f} [{x['ci95'][0]:.3f}, {x['ci95'][1]:.3f}]"

    def gband(b):
        return " / ".join(f"{v:.3f}" for v in b)
    L += ["## Component improvement: orbit-layout table and generator-orbit base (2026-10-22, engineering)", "",
          "Against the lazy orbit IC (the section above): `mitm-frobenius-layout-counted` names a hit's "
          "Frobenius images by index and adds each orbit's own pairs once per rotation class (the same "
          "relations as the lazy table on 960/960 run pairs); `generator_orbit=1` makes column 0 the "
          "orbit of G, whose logarithm is known, and `stride-generator` draws targets Q + [k]G with no "
          f"scalar multiplication. {go['unit']}; above 1 the second-named arm is cheaper. Band: mean S "
          "with native work at w = 0 / 0.1 / 1 GAE (AGENTS.md §5a).", "",
          "| curve | log₂ r | c | lazy ÷ layout | lazy ÷ gen-layout (net) | gen-layout ÷ rho-frob | "
          "band S gen-layout | band S rho-frob |",
          "|:--|--:|--:|:--|:--|:--|:--|:--|"]
    for r in go["rows"]:
        L.append(f"| `{r['curve']}` | {r['log2_r']:.1f} | {r['columns']} | {gci(r['lazy_over_layout'])} | "
                 f"**{gci(r['lazy_over_gen'])}** | {gci(r['gen_over_rho_frob'])} | {gband(r['band_gen'])} | "
                 f"{gband(r['band_rho_frob'])} |")
    L += ["", f"[Report]({'../../' + go['report']}) · [study](../../{go['study']}) · "
              f"[data](../../{go['source']}). At n = 29 (c = 1) the IC arm is below rho-frob at every band "
              "weight; at one column the pipeline is a Frobenius-folded baby-step giant-step and the "
              "crossing rests on rho-frob's fixed set-up at log₂ r = 15.4, so it is not \"faster than rho\": "
              "the gap grows with r. At n = 19 no pinned calibration row exists and the band does not "
              "re-price the IC natives.", "", go["validation"], ""]
    c2 = doc["lazy_columns2_component"]
    L += ["## Component tuning: two orbit columns under the lazy oracle (2026-10-18, engineering)", "",
          "Does `columns = 2` beat the per-curve column count frozen on 2026-10-14 now that the "
          "member-index set-up is gone? One cell of five: it is cheaper at n17 a1 and dearer at the "
          "other four, so the frozen counts stay the better choice on four of five curves. The n17 "
          "gain is a tuning result on these seeds and needs fresh seeds before it is a rule. It moves "
          f"no row of tables A–C. {c2['unit']}; 95 % intervals; below 1 the numerator is cheaper.", "",
          "| curve | log₂ r | frozen c | frozen ÷ c=2 | frozen ÷ rho-strong | c=2 ÷ rho-strong | "
          "frozen ÷ rho-frob | c=2 ÷ rho-frob |",
          "|:--|--:|--:|:--|:--|:--|:--|:--|"]
    for r in c2["rows"]:
        def ci(x):
            return f"{x['ratio']:.3f} [{x['ci95'][0]:.3f}, {x['ci95'][1]:.3f}]"
        L.append(f"| `{r['curve']}` | {r['log2_r']:.1f} | {r['frozen_c']} | **{ci(r['frozen_over_c2'])}** | "
                 f"{ci(r['frozen_over_rho_strong'])} | {ci(r['c2_over_rho_strong'])} | "
                 f"{ci(r['frozen_over_rho_frob'])} | {ci(r['c2_over_rho_frob'])} |")
    L += ["", f"[Report]({'../../' + c2['report']}) · [study](../../{c2['study']}) · "
              f"[data](../../{c2['source']}). Distance to rho is reported, not a gate; no ranking against "
              "rho is claimed (§5a band not applied).", "", c2["validation"], ""]
    cw = doc["ic_cover_weakclass_component"]
    L += ["## Component improvement: Hilbert early stop in the Joux–Vitse cover IC (2026-10-28, engineering)", "",
          "On the weak class (`jv_cover --exp dlp`, six-quadric cover over `F_p`, p = 53–503), the Hilbert stop "
          "certifies the leading forms are a regular sequence and drops every pending F4 pair the complete "
          "intersection's Hilbert function proves reduces to zero; the reduced basis is unchanged. The baseline "
          "arm reproduces the recorded S; every cell has equal residuals, relations, decompositions and relation "
          "digest, every logarithm is verified, and A/A is 1.000. The as-found form (B0) is a relabelling: S fell "
          "2.53–2.64× while the emitted native-ops counter rose 8.3–8.5×. Counted F_p multiplications only "
          f"(`{cw['unit']}`), a lower bound: the F4 driver's pair selection, matrix assembly and table lookups are "
          "unpriced, and the IC side's unpriced work is not emitted. These curves have no row in tables A–C. "
          f"The log–log slope of S/rho over p is {cw['slope']:.2f} (full F4) and {cw['slope_engineer']:.2f} "
          "(Hilbert arm). S/rho uses the negation-map reference added for validation; distance remaining, not a "
          "gate, and no cross-method rank is claimed.", "",
          "| p | cells | S before → after | S_A/S_B | IC ÷ rho-neg after (w = 0 / 0.1 / 1) | IC ÷ rho-neg before |",
          "|---:|--:|:--|:--|:--|:--|"]
    for r in cw["rows"]:
        band = " / ".join(f"{x:.1f}" for x in r["after"])
        before = " / ".join(f"{x:.1f}" for x in r["before"])
        L.append(f"| {r['p']} | {r['cells']} | {r['base']:.4g} → {r['lever']:.4g} | "
                 f"**{r['ratio']:.3f}** [{r['ratio_min']:.3f}, {r['ratio_max']:.3f}] | {band} | {before} |")
    L += ["", f"[Report]({'../../' + cw['report']}) · [study](../../{cw['study']}) · "
              f"[data](../../{cw['source']}).", "", cw["validation"], ""]
    js = doc["jv_sieve_line_vs_rho_component"]
    L += ["## Joux–Vitse cover sieve against a matched negation rho, weak class only (outside tables A–C)", "",
          "Curves over F_{p^6} with full rational 2-torsion whose class has a genus-3 cover over F_{p^2} "
          "(never prime order). Arms P (plain), H (Horner line search) and U (table line search), 8 instances per "
          "prime, against a negation-map rho on the same instances in the same binary. Per-prime reference; "
          f"`{js['unit']}`. The band is layer A: every unemitted cover F_p operation is also priced as native, the "
          f"upper-bound convention. {js['walk_note']} Distance remaining is IC ÷ rho; "
          "\"below\" means the 95% interval's upper end is under 1 at all three prices.", "",
          "| arm | scope | IC ÷ rho, U2 [95%] | layer-A band (w = 0 / 0.1 / 1) | below rho across the band |",
          "|:--|:--|:--|:--|:--|"]
    for r in js["rows"]:
        L.append(f"| {r['arm']} | {r['scope']} | **{r['s']:.4f}** [{r['lo']:.4f}, {r['hi']:.4f}] | "
                 + " / ".join(f"{x:.3f}" for x in r["band"]) + f" | {'yes' if r['below'] else 'no'} |")
    L += ["", f"[Report]({'../../' + js['report']}) · [study](../../{js['study']}) · "
              f"[data](../../{js['source']}).", "", js["validation"], ""]
    kp = doc["k1_pt_lgrow_component"]
    kt = k1_pt_lgrow_text(kp)
    L += ["## K1 Koblitz, one target, ecbench counted GAE: pair-table factor base sized for n (outside tables A–C)", "",
          kt["intro"], "",
          "| curve | n | r | recipe | gap to rho, bits (w = 0 / 0.1 / 1) [95%] | before: dimension 7 | "
          "improvement, bits [95%] | S, IC (w = 0 / 0.1 / 1) | S, rho (w = 0 / 0.1 / 1) | bitop/v1 gap | targets × rounds |",
          "|:--|--:|:--|:--|:--|:--|:--|:--|:--|:--|:--|"]
    for c in kt["cells"]:
        L.append(f"| `{c['slug']}` | {c['n']} | {c['r']} | `{c['recipe']}` | **{c['gap']}** {c['gap_ci']} | "
                 f"{c['before']} | {c['delta']} {c['delta_ci']} | {c['s']} | {c['s_rho']} | {c['bitop']} | "
                 f"{c['targets']} |")
    L += [""] + [f"- {x}" for x in kt["caveats"]]
    L += ["", f"[Report](../../{kp['report']}) · [study](../../{kp['study']}) · [data](../../{kp['source']}). "
              + kt["provenance"], "", kp["validation"], ""]
    d4 = doc["d4_char2_frob_roots_component"]
    L += ["## Component improvement: Frobenius-semilinear root finding, char-2 D₄ index calculus (2026-10-28, engineering)", "",
          "On the k = 4 characteristic-2 ladder (E over F_{(2^m)^4}, Frobenius-reduced D₄), each squaring modulo h in "
          "the F_q root finding is done as Σ aᵢ²X²ⁱ with a per-modulus table instead of a generic product and reduction "
          "(`frob_roots=1`). Same trials, relations and logarithms; every executed multiplication is still counted. "
          "These curves have no row in tables A–C. "
          f"{d4['unit']}; IC arms emit no counter for the eigen step's XOR accumulation and table lookups, so IC S is a lower bound (counted F_q multiplications only) and only rho is repriced across the §5a band; whether the gain survives pricing that work is unverified.", "",
          "| curve | target | S before → after | after ÷ before | IC ÷ rho-neg before → after (w = 0 / 0.1 / 1) |",
          "|:--|--:|:--|:--|:--|"]
    for r in d4["rows"]:
        band = " / ".join(f"{b:.2f} → {a:.2f}" for b, a in zip(r["base_over_rho"], r["lever_over_rho"]))
        L.append(f"| m = {r['m']} | {r['target']} | {r['base']:.4g} → {r['lever']:.4g} | **{r['ratio']:.4f}** | {band} |")
    pr = "; ".join(f"m = {m}: {p['ratio']:.4f} [{p['ci95'][0]:.4f}, {p['ci95'][1]:.4f}] over {p['pairs']} pair(s)"
                   for m, p in sorted(d4["paired"].items()))
    L += ["", f"Paired lever ÷ base (ecbench compare): {pr}. Rho stays ahead at every weight; the IC ÷ rho column is "
              "the distance remaining, not a gate.", "",
          f"[Report]({'../../' + d4['report']}) · [study](../../{d4['study']}) · [data](../../{d4['source']}).", "",
          d4["validation"], ""]
    for code in ("A", "B", "C"):
        if code == "C":
            L += tableb_ksum_markdown(doc)
            L += tableb_binary_ksum_md(doc["tableb_binary_ksum_component"])
            L += ksum_prune_md(doc["ksum_prune_component"])
            L += tableb_rounds23_md(doc["tableb_rounds23_component"])
        f = fams[code]
        rows = [r for r in doc["board"] if r["family"] == code]
        multi = len(f["regimes"]) > 1
        L += [f"## Table {code}: {f['title']} ({f['section']})", "",
              f"- **Unit:** {f['unit']}.  {f['unit_how']}",
              f"- **Reference:** {f['reference']}",
              f"- **Floor:** {f['floor']}",
              f"- **Targets:** {f['targets']}",
              f"- **Status:** {f['status']}"]
        if code == "A":
            L.append("- **Online reading:** The archived online-only ratios compare IC after its reusable "
                     "set-up with rho as built in that experiment. They do not establish an equal-advice "
                     "online advantage. Later retained-setup claims were superseded by "
                     "equal-advice rho controls; see the frontier audit above. The cold rows remain the "
                     "ranked comparison.")
        steps = step_line(f)
        if steps:
            L.append(f"- **Rho step:** {steps}")
        head = (["regime"] if multi else []) + ["curve", "log₂ r", "recipe", "|F|", "columns",
                                                "IC operations", "rho operations", "S, IC", "S, reference",
                                                "IC / rho", "S, floor", "× floor", "ok", "validation"]
        align = (([":--"] if multi else []) + [":--", "--:", ":--", "--:", "--:", "--:", "--:", "--:",
                                                 "--:", "--:", "--:", "--:", ":--", ":--"])
        L += ["", "| " + " | ".join(head) + " |", "|" + "|".join(align) + "|"]
        for r in rows:
            b = r["best"]
            cells = ([REGIME_NAME[r["regime"]]] if multi else []) + [
                f"`{r['slug']}`", f"{r['log2_r']:.1f}", b["label"], str(b["base_points"]),
                str(b["columns"]),
                (f"2^{b['log2_total_gae']:.2f} GAE" if "log2_total_gae" in b else "—"),
                (f"2^{r['reference_log2_total_gae']:.2f} GAE" if "reference_log2_total_gae" in r else "—"),
                g3(b["s"]), g3(r["reference_s"]),
                f"**{times(b['ratio_rho'])}**" + (f" (was {times(b['ratio_rho_section23'])}, §23)"
                                                   if "ratio_rho_section23" in b else "")
                + (f" (was {times(b['ratio_rho_rule_before'])}, {b['before_label']})" if "ratio_rho_rule_before" in b else ""),
                g3(r["floor_s"]), times(b["ratio_floor"]),
                "✓" if b["verified"] else "✗", validation_cell(r["validation"])]
            L.append("| " + " | ".join(cells) + " |")
        L.append("")
    D = doc["jv_sieve_weak_class"]
    if D["comparison_status"] != "eligible":
        L += ["## Table D: Joux-Vitse historical study, weak class only", "",
              f"**Comparison withheld.** {D['scope']}", "",
              "The archived report predates corrected hash accounting and executable control acceptance. "
              "Its ratios, price-band rankings and exponent estimates are historical observations; "
              "K1/K2 and exponent qualification are withheld. Interrupted-attempt costs are incomplete.", "",
              f"[Review qualification](../../{D['qualification']}) · [Native analysis](../../{D['source']})", ""]
        L += ["- " + reason for reason in D["comparison_blockers"]]
        L += ["", "| p | R3 retained rows | recorded IC / rho correctness | comparison |",
              "|--:|--:|:--|:--|"]
        for row in D["rows"]:
            L.append(f"| {row['p']} | {row['n_rho']} | {row['ic_all_correct']} / {row['rho_all_correct']} | withheld |")
        L.append("")
    else:
        L += [f"## Table D: Joux-Vitse sieve on E(F_p^6), weak class only (outside tables A-C)", "",
              f"**Scope: {D['scope']}**", "",
              "- **Unit:** S = F_p multiplications / (331 * sqrt(l)), the harness unit of ledger 6 (331 = one affine "
              "addition on E(F_q^3)); S+ also charges every F_p addition, lookup and native operation one multiplication.",
              "- **Reference:** `rho.R3`, Pollard rho with the negation map, batched inversion (k = 16) and distinguished "
              "points, on the same instances and host, priced in the harness unit and in a tuned unit "
              "(Karatsuba products, Chung-Hasan squarings) that credits rho alone; 16 runs per size.",
              f"- **Source:** [`{D['source']}`](../../{D['source']}). Class: {D['class']}.",
              "- Ratios are paired by instance; intervals are 95% bootstrap over instances. "
              "A ratio below 1 is the sieve cheaper; the gap to the strong rho is the distance remaining, not a gate.",
              "", "| p | log2 l | S sieve | S+ sieve | S rho (harness / tuned) | S+ rho (harness / tuned) | "
              "sieve/rho, S (harness) | sieve/rho, S (tuned) | sieve/rho, S+ (harness) | sieve/rho, S+ (tuned) | "
              "ranked over the 5a band | ok |",
              "|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|"]
        def ci(x, k="mean"):
            return f"{x[k]:.4g} [{x['ci95'][0]:.4g}, {x['ci95'][1]:.4g}]"
        def rc(x):
            return f"{x['ratio']:.4g} [{x['ci95'][0]:.4g}, {x['ci95'][1]:.4g}]"
        for r in D["rows"]:
            io = r["ic_over_rho"]
            L.append(f"| {r['p']} | {r['log2_l']:.1f} | {ci(r['ic_S'])} | {ci(r['ic_S_plus'])} | "
                     f"{r['rho_S_harness']['mean']:.3f} / {r['rho_S_tuned']['mean']:.3f} | "
                     f"{r['rho_S_plus_harness']['mean']:.3f} / {r['rho_S_plus_tuned']['mean']:.3f} | "
                     f"{rc(io['S_harness'])} | {rc(io['S_tuned'])} | {rc(io['S_plus_harness'])} | {rc(io['S_plus_tuned'])} | "
                     f"{'sieve below rho at every weight' if r['ranked_across_band'] else 'unresolved at some weight'} | "
                     f"{'✓' if r['ic_all_correct'] and r['rho_all_correct'] else '✗'} |")
        ex, er = D["exponent_ic"], D["exponent_rho_harness"]
        L += ["", f"Fitted exponent of total F_p multiplications against l over the sizes above: sieve "
              f"{ex['slope']:.3f} [{ex['ci95'][0]:.3f}, {ex['ci95'][1]:.3f}] (theory 1/3), strong rho "
              f"{er['slope']:.3f} [{er['ci95'][0]:.3f}, {er['ci95'][1]:.3f}] (theory 1/2). "
              f"Pre-registered kill rules: K1 fired at p = {D['K1_killed_at_p'] or 'none'}; "
              f"K2 narrowed at p = {D['K2_narrowed_at_p'] or 'none'}.", ""]
    L += ["## Phases, as a share of S", "",
          "Shares are fractions of each row's own `S`, so they carry no unit; read each row in the "
          "table named in its first column.", "",
          "| table | curve | " + " | ".join(n for _, n, _ in PHASES) + " |",
          "|:--|:--|" + "--:|" * len(PHASES)]
    for code in ("A", "B", "C"):
        for r in (r for r in doc["board"] if r["family"] == code):
            ph, s = r["best"]["phases_s"], r["best"]["s"]
            L.append(f"| {code} | `{r['slug']}` | " + " | ".join(
                (f"{100 * ph[i] / s:.1f}%" if i in ph else "—") for i, _, _ in PHASES) + " |")
    cr = doc["curve_records"]
    L += ["", "## Curve records and factor bases", "",
          f"Identity: [`{cr['registry']}`](../../{cr['registry']}). IC curve records: schema "
          f"[`{cr['schema']}`](../../{cr['schema']}), records [`{cr['yaml']}`](../../{cr['yaml']}) "
          f"({cr['yaml_records']} records). {cr['board_curves_in_yaml']} of the {cr['board_curves']} board curves "
          f"have a record there; {cr['board_curves_factor_base_reconciled']} have a reconciled factor base.", "",
          "The registry overview below uses current links. Frozen measurement rows retain their "
          "original link metadata; refreshing registry links does not change their validation status.", "",
          "| table | curve | curves.yaml record | factor base (points, recipe) | factor-base source | refs |",
          "|:--|:--|:--|:--|:--|:--|"]
    for code in ("A", "B", "C"):
        for r in (r for r in doc["board"] if r["family"] == code):
            record = cr["current_board_records"][r["slug"]]
            fb = {**r["factor_base"], "refs": record["factor_base_refs"],
                  "link_status": record["factor_base_link_status"]}
            key = record["curves_yaml_key"]
            L.append(f"| {code} | `{r['slug']}` | {('`' + key + '`') if key else 'none'} | "
                     f"{fb['points']:,}, {fb['variant'] or fb['recipe']} | `{fb['source']}` | "
                     + (", ".join(f"`{x}`" for x in fb["refs"]) or f"none ({fb['link_status']})") + " |")
    d = doc["bounded_diagnostics"][0]
    L += ["", "## Bounded n37 diagnostic outside tables A–C", "",
          f"The separately calibrated `{d['curve']}` shared-rank K16 candidate "
          f"(`{d['candidate_id']}`) has {d['usable_points']:,} usable points and "
          f"{d['folded_columns']} folded columns. Across {d['measured_runs']} verified "
          f"one-target runs, its mean cold counted `S` lower bound is "
          f"{d['mean_cold_s_lower_bound']:.3f}; its counted IC/rho quotient is "
          f"{d['cold_counted_over_rho_diagnostic']:.3f} and K16/K42 is "
          f"{d['cold_counted_over_k42_diagnostic']:.3f}. Native work is unpriced "
          "for both arms, and L0 timing cannot establish an online speedup. "
          "This row is intentionally outside the three fully priced unit families; "
          f"read the [frozen decision](../../{d['source']}).", ""]
    c = doc["n37_k8_k16_confirmation"]
    L += [f"The untouched {c['workloads']}-target K8/K16 confirmation selected "
          f"`{c['candidate_id']}` for the cold implementation route: K16/K8 "
          f"whole-solve Callgrind Ir is {c['k16_over_k8_ir']:.3f} "
          f"[{c['k16_over_k8_ir_ci95'][0]:.3f}, {c['k16_over_k8_ir_ci95'][1]:.3f}], "
          f"and K8/rho is {c['k8_over_rho_ir']:.3f} "
          f"[{c['k8_over_rho_ir_ci95'][0]:.3f}, {c['k8_over_rho_ir_ci95'][1]:.3f}]. "
          "All 64 profiles and 320 independent measured replays verified. "
          "The unit is simulated whole-solve instructions, not isolated online "
          "wall time; K16 remains a target-only candidate. "
          f"Read the [raw instruction decision](../../{c['source']}).", ""]
    q = doc["n37_online_ir_diagnostic"]
    L += [f"The fresh {q['workloads']}-target panel reverses the base choice inside "
          "the **target-only simulated-instruction** interval: "
          f"`{q['k16_candidate_id']}` is prioritized for an isolated n37 online "
          f"wall test because K8/K16 target-only Callgrind Ir is "
          f"{q['k8_over_k16_online_ir']:.3f} "
          f"[{q['k8_over_k16_online_ir_ci95'][0]:.3f}, "
          f"{q['k8_over_k16_online_ir_ci95'][1]:.3f}]. "
          f"K16/rho is {q['k16_over_rho_online_ir']:.3f} "
          f"[{q['k16_over_rho_online_ir_ci95'][0]:.3f}, "
          f"{q['k16_over_rho_online_ir_ci95'][1]:.3f}] in the same instruction "
          f"unit, while K8/K16 complete-solve Ir is {q['k8_over_k16_cold_ir']:.3f}. "
          "All 64 profile scalars and 320 independent measured replays verified. "
          "Mac L0 timing leaves the primary online wall speedup unknown; both "
          "bases remain live at n41/n53. "
          f"Read the [raw target-only decision](../../{q['source']}).", ""]
    w = doc["n37_native_wall_diagnostic"]
    L += [f"The next native hosted n37 screen independently replayed "
          f"{w['measured_verified_runs']}/{w['measured_verified_runs']} measured executions. "
          f"For preregistered one-target workload `{w['primary_workload_id']}`, "
          f"descriptive rho/K16 online wall is {w['primary_rho_over_k16_online_wall']:.3f}. "
          f"The separate 16-target panel has K8/K16 online wall "
          f"{w['panel_k8_over_k16_online_wall']:.3f} "
          f"[{w['panel_k8_over_k16_online_wall_ci95'][0]:.3f}, "
          f"{w['panel_k8_over_k16_online_wall_ci95'][1]:.3f}]. "
          f"All measured rows earned L1 and the identical K16 A/A maximum "
          f"deviation was {100*w['aa_max_relative_deviation']:.2f}%, above "
          "the frozen 5% gate. The admitted online speedup remains unknown; "
          "both K8 and K16 carry to the L2 host gate and n41/n53. "
          f"Read the [sealed native decision](../../{w['source']}).", ""]
    z = doc["f6_small_cold_diagnostic"]
    f4, f6, f5 = (z["arms"][arm] for arm in ("inherited_f4", "f6_ic", "f5"))
    L += ["## Complete n9 F6-IC control outside tables A–C", "",
          f"The preregistered one-target workload `{z['workload_id']}` on "
          f"`{z['curve']}` recovered the logarithm of public point "
          f"`{z['target']}` with inherited F4, F6-IC and matrix F5. "
          f"Each cold run built {z['usable_points']} usable base points, "
          f"collected {z['verified_relations']} verified ordinary relations, "
          f"solved {z['folded_columns']} folded columns and independently replayed "
          "the scalar, relations, column logs and phase totals. "
          f"Inside-worker cold times were {f4['cold_inside_worker_ns']/1e6:.3f}, "
          f"{f6['cold_inside_worker_ns']/1e6:.3f} and "
          f"{f5['cold_inside_worker_ns']/1e6:.3f} ms respectively; one-target "
          f"online times were {f4['online_wall_ns']/1e6:.3f}, "
          f"{f6['online_wall_ns']/1e6:.3f} and "
          f"{f5['online_wall_ns']/1e6:.3f} ms. These are exploratory L0 Mac "
          "wall observations on a tiny subgroup. No same-target rho reference "
          "or fully priced operation count exists, so IC/rho speedup and `S` "
          "are unknown; this control cannot enter tables A–C. "
          f"Read the [keyed measurements](../../{z['source']}) and "
          f"[independent replay](../../{z['replay']}).", ""]
    L += ["| solver | candidate | cold ms | online ms |",
          "|:--|:--|--:|--:|"]
    for arm, label in (("inherited_f4", "Inherited F4"), ("f6_ic", "F6-IC"), ("f5", "Matrix F5")):
        row = z["arms"][arm]
        L.append(f"| {label} | `{row['candidate_id']}` | "
                 f"{row['cold_inside_worker_ns']/1e6:.3f} | "
                 f"{row['online_wall_ns']/1e6:.3f} |")
    L.append("")
    y = doc["f6_ecbench_ladder_diagnostic"]
    L += ["## F6-IC E_0 ladder in ecbench, outside tables A–C", "",
          "#1333's inherited-F4 and F6-IC decomposers ran unmodified in `ic.pipeline` "
          "beside same-target strong rho on eight public one-target workloads per size. "
          "IC `S` is a lower bound: the solver's word XORs are counted but unpriced, and "
          "F6-IC's geometric point additions are charged. The F6-IC word-XOR saving "
          "vanishes once the base exceeds #1333's 256-point closure cap; charging its "
          "geometry makes the trade a relabelling. "
          f"Decision: {y['decision']} (m = 31 incomplete). "
          f"Read the [analysis](../../{y['source']}).", "",
          "| m | curve | targets | rho S | F4 S/rho (lower bound) | F6-IC S/rho (lower bound) | median log2(W4/W6) |",
          "|--:|:--|--:|--:|--:|--:|--:|"]
    for z in y["sizes"]:
        L.append(f"| {z['m']} | `{z['curve']}` | {z['targets']} | {z['rho_s']:.3f} | "
                 f"{z['f4_s_lower_over_rho']:.3f} | {z['f6_s_lower_over_rho']:.3f} | "
                 f"{z['median_log2_w4_over_w6']:.3f} |")
    L.append("")
    y = doc["f4_f5_f6_cross_family_diagnostic"]

    def f3(v):
        return "—" if v is None else f"{v:.3f}"
    L += ["## F4, F5 and F6-IC on Koblitz and generic binary curves, outside tables A–C", "",
          "Matrix F4, matrix F5, inherited F4 and F6-IC through `pdp3-binary` on eight public "
          "one-target workloads per cell, beside same-target rho. IC `S` is a lower bound "
          "(solver word XORs unpriced; F6-IC's geometric additions charged). `W` is counted "
          "solver word XORs. Prime curves have no algebraic oracle in `ecbench`. These rows "
          "remain bound to their historical binary: a 2026-10-31 current-binary all-replay "
          f"audit reproduced {y['current_binary_replay']['total']['reproduced']}/"
          f"{y['current_binary_replay']['total']['candidates']} deterministic rows; the other "
          f"{y['current_binary_replay']['total']['failures']} changed counted phase work. "
          f"Read the [historical analysis](../../{y['source']}) and "
          f"[current-binary replay certificate](../../{y['current_binary_replay']['source']}).", "",
          "| family | m | curve | base points | rho-negation S | strong rho S | inherited F4 S | F6-IC S "
          "| W F5/F4 | W F4 matrix/inherited | median log2(W inh/W F6) |",
          "|:--|--:|:--|--:|--:|--:|--:|--:|--:|--:|--:|"]
    for z in y["rows"]:
        L.append(f"| {z['family']} | {z['m']} | `{z['curve']}` | {z['base_points']} | "
                 f"{f3(z['rho_negation_s'])} | {f3(z['rho_strong_s'])} | {f3(z['inherited_s'])} | "
                 f"{f3(z['f6_s'])} | {f3(z['f5_over_f4_w'])} | {f3(z['matrix_f4_over_inherited_w'])} | "
                 f"{f3(z['log2_inherited_over_f6_w'])} |")
    L.append("")
    v = doc["n41_n53_counted_diagnostic"]

    def qmd(q: dict) -> str:
        if q["ratio_of_sums"] is None:
            return f"unknown ({q['pairs']} verified pairs)"
        ci = q["ci95"]
        return (f"{q['ratio_of_sums']:.3f} [{ci[0]:.3f}, {ci[1]:.3f}]" if ci
                else f"{q['ratio_of_sums']:.3f} (no interval)")
    L += ["## n41/n53 shared-rank counted panel, outside tables A–C", "",
          "The four n37 arms (strong signed-Frobenius rho, K8, K16 and an identical K16 control, "
          "method parameters unchanged) ran on 16 new public one-target workloads on each of the next "
          "two registered sizes, five paired rounds each, on macOS at L0. Counted cold IC/rho is a "
          "quotient of two lower bounds (native work unpriced); a cell whose arm never verifies under "
          "the frozen parameters is unknown, not a cost. "
          f"{v['measured_verified_runs']} of {v['measured_runs']} measured runs verified; "
          f"decision `{v['decision']}`; the L2 host run is pending. "
          f"Read the [frozen decision](../../{v['source']}).", "",
          "| curve | log2 r | arm | verified / measured | usable points | columns | mean cold S (lower bound) | counted IC/rho [95%] |",
          "|:--|--:|:--|--:|--:|--:|--:|:--|"]
    for c in v["curves"]:
        for a in c["arms"]:
            q = {"ic-k8": c["k8_over_rho"], "ic-k16": c["k16_over_rho"]}.get(a["arm"])
            s_txt = f"{a['mean_cold_s_lower_bound']:.3f}" if a["mean_cold_s_lower_bound"] is not None else "—"
            L.append(f"| `{c['curve']}` | {c['log2_r']:.2f} | {a['arm']} | {a['verified']}/{a['measured']} | "
                     f"{a['usable_points'] if a['usable_points'] is not None else '—'} | "
                     f"{a['folded_columns'] if a['folded_columns'] is not None else '—'} | {s_txt} | "
                     f"{qmd(q) if q else ('reference' if a['arm'] == 'rho-strong' else 'A/A control')} |")
        L.append(f"| `{c['curve']}` | {c['log2_r']:.2f} | K16 / K8 | — | — | — | — | {qmd(c['k16_over_k8'])} |")
    L.append("")
    p = doc["pfdr_other_families_diagnostic"]
    L += ["## Structured factor-base growth screen, outside tables A–C", "",
          f"The preregistered `{p['experiment']}` census ran {p['jobs']:,} deterministic local jobs "
          f"across {p['cells']} cells and five sizes ({p['bits'][0]}–{p['bits'][-1]} bits). It asks whether "
          "the coincidence multiplier κ for Dickson, geometric-progression, or quadratic-progression "
          f"x-bases grows with N fast enough to reach the frozen break-even slope δ* = {p['break_even_slope']:.3f}. "
          "It does not price a complete index-calculus pipeline and has no matched rho arm.", "",
          f"All six structured lines are valid and read `{p['reading']}`. Their five-rung slopes range from "
          f"{p['slope_range'][0]:.4f} to {p['slope_range'][1]:.4f}; the largest upper 95% limit is "
          f"{p['largest_upper_ci95']:.4f}, far below 1/3. Self-test and controls C3–C6 pass; the null "
          f"calibration is n={p['calibration']['n']}, mean {p['calibration']['mean']:.2f}, "
          f"sd {p['calibration']['sd']:.2f}.", "",
          "| family | θ | slope of log2 κ on log2 N | 95% interval | reading |",
          "|:--|--:|--:|:--|:--|"]
    for row in p["lines"]:
        L.append(f"| {row['family']} | {row['theta']:.2f} | {row['delta_hat']:.4f} | "
                 f"[{row['ci95'][0]:.4f}, {row['ci95'][1]:.4f}] | `{row['class']}` |")
    L += ["", "This is negative structural evidence, not a performance promotion: no ranked row moves and "
          "rho is not being inferred from an unpriced component. "
          f"Read the [analysis](../../{p['source']}) and [study limits](../../{p['readme']}).", ""]
    n83 = doc["n83_root_index_diagnostic"]
    L += ["## N83 four-byte root-index loop, outside tables A–C", "",
          "The plain four-byte ID31 root index and its packed two-bit fingerprint (FP2) variant ran "
          f"in both alternating orders on the same K{n83['base_columns']} base and public point. "
          "Every arm completed the full process, recovered the same scalar, and passed independent "
          "replay. Ratios below are plain / FP2, so values above 1 favor FP2.", "",
          "| order | plain / FP2 index build | plain / FP2 whole process | plain wall (s) | FP2 wall (s) |",
          "|:--|--:|--:|--:|--:|"]
    for pair in n83["pairs"]:
        arms = {arm["layout"]: arm for arm in pair["arms"]}
        L.append(f"| {' → '.join(pair['order'])} | {pair['plain_over_fp2_index_build']:.3f}× | "
                 f"{pair['plain_over_fp2_process_wall']:.3f}× | "
                 f"{arms['plain']['process_wall_seconds']:.3f} | {arms['fp2']['process_wall_seconds']:.3f} |")
    L += ["", f"The observed index-build range is {n83['plain_over_fp2_index_build_range'][0]:.3f}–"
          f"{n83['plain_over_fp2_index_build_range'][1]:.3f}× and the whole-process range is "
          f"{n83['plain_over_fp2_process_wall_range'][0]:.3f}–"
          f"{n83['plain_over_fp2_process_wall_range'][1]:.3f}×. The host was shared and its load varied "
          "substantially; two pairs do not select the K5500 layout. This is a correctness-backed "
          "optimization diagnostic, not a Tier 1 result or a matched-rho speedup, so no ranked row moves. "
          f"Read the [study and limits](../../{n83['readme']}).", ""]
    image = doc["n83_image_closed_degree2_diagnostic"]
    L += ["## N83 degree-two image calculus, outside tables A–C", "",
          f"The exact `{image['case_id']}` transfer audit is `{image['status']}`. Generic odd-degree "
          f"fibers of `{image['map']}` split into closed support degrees 1+2, but their projected "
          f"labels give only `{image['projected_identity']}`. Useful relation probability and independent "
          f"rank per identity are both {image['useful_relation_probability']}; the collector and timing "
          "stages therefore stop under the frozen protocol.", "",
          f"The ordinary ambient genus-three scale is `{image['ambient_collection_exponent']}`, about "
          f"{image['ambient_gap_bits']} bits above `{image['source_rho_exponent']}`. This is a scoped "
          "structural rejection, not zero-cost attack data: no wall time or speedup was measured, and no "
          "ranked row moves. A compact growing-degree or adaptive target-local router remains open. "
          f"Read the [assessment](../../{image['source']}) and [scope](../../{image['readme']}).", ""]
    pb = doc["prime_base_size_component"]
    L += ["## Prime-field baseline: factor-base size and oracle tuning (2026-10-29, engineering)", "",
          "Frozen protocol (backlog XP-20261016): joint choice of the low-x factor-base size N and the exact "
          "decomposition oracle, selected on train curves, decided per size on a fresh holdout curve "
          "(48 targets × 2 rounds, every arm in one session). Train picked the incumbent `ic-pair` oracle "
          "(`mitm:negation_folded=1`) at every size; only N changed. "
          f"{pb['unit']}. Ratios are paired Σ selected ÷ Σ incumbent with cluster-bootstrap 95% intervals.", "",
          "| bits | N incumbent → selected | S incumbent → selected (w = 0 / 0.1 / 1) | selected ÷ incumbent (w = 0 / 0.1 / 1) | IC ÷ rho-neg incumbent → selected (w = 0 / 0.1 / 1) | reading |",
          "|--:|:--|:--|:--|:--|:--|"]
    for r in pb["rows"]:
        s_txt = " / ".join(f"{a:.2f} → {b:.2f}" for a, b in zip(r["inc"], r["sel"]))
        q_txt = " / ".join(f"{q['ratio']:.3f} [{q['ci95'][0]:.3f}, {q['ci95'][1]:.3f}]" for q in r["ratio"])
        g_txt = " / ".join(f"{a['ratio']:.2f} → {b['ratio']:.2f}" for a, b in zip(r["inc_over_rho"], r["sel_over_rho"]))
        L.append(f"| {r['bits']} | {r['n_inc']} → {r['n_sel']} | {s_txt} | {q_txt} | {g_txt} | {r['reading']} |")
    L += ["", "Rho stays ahead at every size and weight; the IC ÷ rho column is the distance remaining, not a gate.", "",
          pb["second_host"], "",
          f"[Report]({'../../' + pb['report']}) · [study](../../{pb['study']}).", "", pb["validation"], ""]
    pk = doc["prime_ksum_component"]

    def pk_q(qs):
        return " / ".join(f"{q['ratio']:.3f} [{q['ci95'][0]:.3f}, {q['ci95'][1]:.3f}]" for q in qs)

    def pk_g(qs):
        return " / ".join(f"{q['ratio']:.2f}" for q in qs)

    L += ["## Prime-field k-sum tables against the tuned incumbent (2026-10-30, engineering)", "",
          f"Track: {pk['track']}. Registered protocol; the incumbent and both k-sum families were tuned on separate "
          "train curves by one rule and decided on 16 fresh holdout curves (4 per size, 24 targets × 2 rounds, every "
          "arm in one session per size). `ksum5-sel` is the k = 5 sum table, `inc-sel` the tuned pair-table "
          f"incumbent. {pk['unit']}. Ratios are paired Σ B ÷ Σ A with cluster-bootstrap 95% intervals.", "",
          "| bits | S holdout mean: inc-sel / ksum5-sel / rho-neg (w = 0) | ksum5-sel ÷ inc-sel (w = 0 / 0.1 / 1) | ksum4-sel ÷ inc-sel (w = 0 / 0.1 / 1) | ksum5-sel ÷ rho-neg, distance remaining (w = 0 / 0.1 / 1) | pairs |",
          "|--:|:--|:--|:--|:--|--:|"]
    for r in pk["rows"]:
        m = r["mean_s"]
        L.append(f"| {r['bits']} | {m['inc-sel'][0]:.2f} / {m['ksum5-sel'][0]:.2f} / {m['rho-neg'][0]:.2f} | "
                 f"{pk_q(r['ksum5_over_inc'])} | {pk_q(r['ksum4_over_inc'])} | {pk_g(r['ksum5_over_rho'])} | "
                 f"{r['ksum5_over_inc'][0]['pairs']} |")
    L += ["", "The k-sum arms are below the tuned incumbent at every size and weight, an improvement over that "
          "index-calculus baseline. Rho stays ahead at every size and weight (`rho-neg` < `ksum5-sel` < `inc-sel` on "
          "16 of 16 curves); the ÷ rho column is the distance remaining, not a gate. The method is generic, so its "
          "limit is BSGS, and it stays above BSGS at every size.", "",
          f"[Report]({'../../' + pk['report']}) · [README](../../{pk['readme']}) · [study](../../{pk['study']}).", "",
          pk["validation"], ""]
    pf = doc["packed_filter_component"]
    pf_s = {k: " / ".join(f"{x:.2f}" if "rho" in k else f"{x:.4f}" for x in v) for k, v in pf["sprime"].items()}
    pf_c, (pf_lo, pf_hi) = pf["corrected"], pf["corrected_ci95"]
    L += ["## Component speed-up: membership filter on the packed pair table (2026-10-29, engineering)", "",
          f"Frozen protocol (backlog XP-20261029-packed-filter); track {pf['track']}. "
          f"Label: {pf['label']}, `{pf['candidate']}` against `{pf['incumbent']}` at b = {pf['bits']}. "
          "It moves no row of tables A–C and is ranked against nothing in them.", "",
          f"- **Wall:** corrected {pf_c:.4f} [{pf_lo:.4f}, {pf_hi:.4f}], that is {100 * (1 - pf_c):.2f}% less wall "
          f"per charged GAE (95%: {100 * (1 - pf_hi):.2f}% to {100 * (1 - pf_lo):.2f}%), at identical charged GAE.",
          f"- **`bitop/v1`** {100 * (pf['bitop_ratio'] - 1):+.3f}%: the rise is build-side only; the probe-side "
          "filter test is not counted separately; the build's pass over the empty slots is not counted.",
          f"- **S′ `dgbf / dgb`** {pf_s['dgbf/dgb']} at w = 0 / 0.1 / 1: `dgbf`'s counted cost exceeds `dgb`'s at "
          "w > 0 by that ratio; `table_insert_attempts` is unpriced on every IC arm, identically between `dgb` and "
          "`dgbf`, a gap that predates this study; these figures decide nothing.",
          f"- **Distance remaining at {pf['bits']} bits:** `dgbf / rho-neg` {pf_s['dgbf/rho-neg']} and "
          f"`dgb / rho-neg` {pf_s['dgb/rho-neg']}. `rho-neg` is cheaper than both IC arms at every weight on every "
          "curve, so the §5a band permits that ranking; `dgbf` is never ranked ahead of `dgb` in the counted unit.",
          f"- **Scope:** {pf['host']}; two curves at {pf['bits']} bits; one session, {pf['pairs']} pairs.",
          f"- **Other sizes:** {pf['other_sizes']}", "",
          f"[README](../../{pf['readme']}) · [report PDF](../../{pf['report']}).", "", pf["validation"], ""]
    la = doc["linear_algebra_component"]
    L += ["## Linear-algebra engine, outside tables A–C", "",
          "The linear-algebra phase alone, on synthetic m = 3 relation matrices over a 62-bit prime "
          "(class: engineering). Whole solve from relation rows to verified logarithms, median of 3 "
          "seeds in one session; ratios are per-seed medians [min, max]. `legacy` is the filter tables "
          "A–C were measured with; `CADO-style` is `FilterOptions::cado()` (CADO-NFS's purge and merge, "
          "ported), the `ic logs` default since #1861; CADO-NFS ran its own purge + merge-dl + bwc on "
          "the same matrices (+1 coefficients). Its share of S in every row above is in the phase table, "
          f"and no row moves. Study: [{la['study']}](../../{la['study']}).", "",
          "| columns | legacy | CADO-style | legacy / CADO-style | CADO-NFS | CADO-NFS / ours | core: legacy → CADO-style (CADO-NFS) |",
          "|--:|--:|--:|:--|--:|:--|:--|"]

    def lat(q):
        return secs(q["median"])

    def lar(q):
        return f"{q['median']:.2f}× [{q['min']:.2f}, {q['max']:.2f}]"
    for r in la["rows"]:
        L.append(f"| {r['columns']:,} | {lat(r['legacy_s'])} | {lat(r['cado_style_s'])} | "
                 f"{lar(r['legacy_over_cado_style'])} | {lat(r['cado_nfs_s'])} | {lar(r['cado_nfs_over_ours'])} | "
                 f"{r['core_legacy']:,} → {r['core_cado_style']:,} ({r['core_cado_nfs']:,}) |")
    L.append("")
    pt = doc["pair_table_component"]
    L += ["## Pair-table set-up, outside tables A–C", "",
          f"The `ic.pipeline` oracle set-up (the negation-folded |F|² pair table) on {pt['curve']}, "
          "three builders of the same table (class: engineering). `scalar` is `mitm:negation_folded=1`, "
          "one affine addition per pair into one hash map; `batched` is `mitm-prime-batch`, one batched "
          "inversion per row; `blocked` is `mitm-prime-blocked`, the batched arithmetic inserted into "
          "cache-sized packed regions. Every arm counts the same additions and recovers the same "
          f"logarithm ({pt['identical_executions']}/{pt['executions']} executions identical), so S and "
          "every row above are unchanged. Mean wall per run; ratios Σ blocked / Σ other over "
          f"(target, round) pairs [per-pair min, max]; A/A {pt['aa_setup_ratio_sum']:.2f} "
          f"[{pt['aa_setup_pair_ratio'][0]:.2f}, {pt['aa_setup_pair_ratio'][1]:.2f}]. "
          f"Isolation {pt['isolation']}: descriptive. Study: [{pt['study']}](../../{pt['study']}).", "",
          "| N | set-up scalar | set-up batched | set-up blocked | blocked / batched | blocked / scalar | whole run blocked / scalar | peak RSS batched → blocked |",
          "|--:|--:|--:|--:|:--|:--|:--|:--|"]

    def pts(ms):
        return f"{ms:.0f} ms" if ms < 1000 else secs(ms / 1e3)

    def ptr(q):
        return f"{q['sum']:.2f} [{q['min']:.2f}, {q['max']:.2f}]"
    for r in pt["rows"]:
        L.append(f"| {r['N']:,} | {pts(r['setup_ms']['scalar'])} | {pts(r['setup_ms']['batch'])} | "
                 f"{pts(r['setup_ms']['blocked'])} | {ptr(r['blocked_over_batch'])} | {ptr(r['blocked_over_scalar'])} | "
                 f"{r['run_blocked_over_scalar']:.2f} | {r['rss_gib']['batch']:.2f} → {r['rss_gib']['blocked']:.2f} GiB |")
    L.append("")
    ag = doc["aimed_gather_component"]

    def agq(q):
        return f"{q['median']:.3f} [{q['ci95'][0]:.3f}, {q['ci95'][1]:.3f}]"

    def agv(r, bold):
        if r["established"] and r["established_as_run"]:
            return "**established**" if bold else "established"
        if r["established"]:
            return f"marginal (+{r['margin']:.3f}), not claimed"
        return "not established"
    L += ["## Aimed-subset gather in relation collection, outside tables A–C", "",
          f"`ic price` on {ag['curve']} (rule v3 `k0n53/T01`, aimed m = 3 collection): main against the "
          "change that gathers the aimed subset's coordinates once per unit instead of on every trial "
          "(class: engineering, #2448). On these params every arm counts the same operations and recovers the same logarithm, "
          "so S and every row above are unchanged; the board's rule v7 row for this curve was timed before the "
          f"change and is not re-priced. Callgrind instructions per process, main / candidate: "
          f"{ag['callgrind_ratio']['k0n53']:.3f} at n53, {ag['callgrind_ratio']['k0n61']:.3f} at n61. "
          "Paired native ratios main / candidate, median [95% bootstrap]; a gain is established only where "
          f"its lower end clears 1 and the same-session A/A's upper end. Intervals are corrected: the bootstrap "
          "as first run drew only odd-numbered rounds (CORRECTION.md in the study); a verdict that holds only "
          f"under the correction is marked marginal and not claimed. {ag['processes']} processes, "
          f"none contended. {ag['validation'].rstrip('.')}. Study: [{ag['study']}](../../{ag['study']}).", "",
          "| metric | 2026-10-29 A/B | rounds > 1 | 2026-10-29 A/A (42 rounds) | verdict | before: 2026-10-23 A/B | before: A/A (5 pairs) | before: verdict |",
          "|:--|:--|--:|:--|:--|:--|:--|:--|"]
    for r in ag["rows"]:
        s, b = r["session"], r["before"]
        L.append(f"| {r['metric']} | {agq(s['ab'])} | {s['ab']['above_one']} / {s['ab']['n']} | {agq(s['aa'])} | "
                 f"{agv(s, True)} | {agq(b['ab'])} | {agq(b['aa'])} | "
                 f"{agv(b, False)} |")
    L.append("")
    qt = doc["quartic_twist_pair_component"]
    L += ["## Quartic-twist pair index, outside tables A–C", "",
          "Exact signed four-factor group oracle on the canonical quartic twist. A 12-action pair orbit "
          "constructs all physical pair-sum keys from one elliptic addition; the direct-posting "
          "candidate is compared with the existing full hash table on identical residuals "
          "(class: counted component improvement). Every full signed decomposition set matches; "
          "all postings passed a separate group-addition audit and the non-timing A/A records "
          "are identical. The query counts below are the same in both arms. Setup and retained "
          "allocator-requested bytes improve, but hash CPU, an isolated native-time comparison, "
          "a complete polynomial IC pipeline and a matched rho band are absent. No priced row moves. "
          f"Study: [{qt['study']}](../../{qt['study']}).", "",
          "| p | base | residuals | full / tagged setup Fp M | full / tagged setup group ops | full / tagged query Fp M | full / tagged retained requested bytes |",
          "|--:|--:|--:|:--|:--|:--|:--|"]
    for r in qt["rows"]:
        L.append(f"| {r['p']} | {r['base_points']:,} | {r['queries']} | "
                 f"{r['full_setup_fp_muls']:,} / {r['tagged_setup_fp_muls']:,} | "
                 f"{r['full_setup_group_ops']:,} / {r['tagged_setup_group_ops']:,} | "
                 f"{r['full_query_fp_muls']:,} / {r['tagged_query_fp_muls']:,} | "
                 f"{r['full_table_live_requested_bytes']:,} / {r['tagged_table_live_requested_bytes']:,} |")
    L.append("")
    qd = doc["quartic_dense_component"]
    L += ["## Quartic-twist dense same-residual oracle, outside tables A–C", "",
          "One public target `[271]G` per canonical quartic twist. The reference retains one "
          "exact four-factor relation per residual and treats all factor logs as unknown; "
          "the candidate retains rank-raising rows from the first residual and fixes the "
          "public generator's factor log to 1 (class: counted exact-oracle improvement). "
          "A separate point-keyed signed-pair oracle replayed complete first-query counts, "
          "selected rows, rank and answer; all subgroup logs were enumerated, and A/A "
          "non-timing records match. Counted path totals include model, base, input, "
          "eigen/map, full pair table, relation stream and answer checks. These are not "
          "polynomial S5, isolated native-time or matched rho results; no priced row moves. "
          f"Study: [{qd['study']}](../../{qd['study']}).", "",
          "| p | base / folded columns | residuals before → after | first-query decompositions / scanned to rank | total Fp M before → after | total group ops before → after |",
          "|--:|:--|:--|:--|:--|:--|"]
    for r in qd["rows"]:
        L.append(f"| {r['p']} | {r['base_points']:,} / {r['folded_columns']} | "
                 f"{r['before_queries']} → {r['after_queries']} | "
                 f"{r['first_query_decompositions']:,} / {r['candidates_to_rank']} | "
                 f"{r['before_fp_muls']:,} → {r['after_fp_muls']:,} | "
                 f"{r['before_group_ops']:,} → {r['after_group_ops']:,} |")
    L.append("")
    follow = qd["tagged_followup"]
    L += ["**Combined tagged-index and dense-row follow-up, p=37.** The same 624-point base, "
          "first residual and complete 53,551 signed decompositions reach anchored rank 52 "
          "after 115 candidates. The direct-posting tagged table changes setup work, not "
          "relation yield. An independent point-keyed auditor replayed all subgroup logs, "
          "selected rows and the answer; non-timing A/A, final-source parity and complete "
          "full/tagged signed-set checks pass. Counted one-target path totals include model through answer checks "
          "inside one producer. The older full-table dense arm uses identical selected rows. "
          "The public known-log anchor and dense extraction are generic steps, so the larger "
          "one-row/query comparison is not twist-only. Polynomial S5, hash CPU, isolated wall "
          "time and matched rho GAE remain unpriced.", "",
          "| p | full dense → tagged dense Fp M | full dense → tagged dense group ops | tagged table retained requested bytes | tagged hash lookups |",
          "|--:|:--|:--|--:|--:|",
          f"| {follow['p']} | {follow['full_fp_muls']:,} → {follow['tagged_fp_muls']:,} | "
          f"{follow['full_group_ops']:,} → {follow['tagged_group_ops']:,} | "
          f"{follow['table_live_requested_bytes']:,} | {follow['tagged_lookup_calls']:,} |", ""]
    qp = doc["quartic_polynomial_component"]
    L += ["## Quartic-twist mixed-pattern polynomial IC, outside tables A–C", "",
          "Native S4/S3 polynomial relation finding on the canonical p=37 twist, one public "
          "target `[271]G`, 48 signed physical factors and four twist-folded log columns. "
          "A scalar-keyed independent audit enumerated all 1,873,633 subgroup logs, replayed "
          "complete processed signed sets, rank, factor logs, target and same-process twist24 rho. "
          "The k=1 and k=1,2 arms have identical non-timing A/A records. Single-line S5 "
          "remained incomplete and is excluded from these restricted-pattern arms. Hash/tree "
          "and allocator CPU, peak bytes, calibrated GAE, isolated wall time and same-input "
          "external Gröbner controls are missing; no priced IC/rho row moves. "
          f"[Report](../../{qp['report']}).", "",
          "| Enabled patterns | Residuals | Signed relations / rank | Counted IC Fp M / group ops | Same-target twist24 rho Fp M / group ops |",
          "|:--|--:|:--|:--|:--|"]
    for r in qp["rows"]:
        L.append(f"| {','.join(map(str, r['patterns']))} | {r['queries']} | "
                 f"{r['relations']} / {r['rank']} | {r['ic_fp_muls']:,} / {r['ic_group_ops']:,} | "
                 f"{r['rho_fp_muls']:,} / {r['rho_group_ops']:,} |")
    L.append("")
    qt = doc["quartic_thin_component"]
    L += ["## Quartic-twist native polynomial orbit-thinning grid, outside tables A–C", "",
          "All 21 preregistered orbit-complete L2 prefix choices on the six frozen p=73/97 "
          "one-target streams are shown, including the partial p=73 seed-one cases. "
          "The native S4 collector and independent point-keyed/BSGS auditor recover "
          "271 at full anchored rank in each case; first/A/A non-timing records, "
          "six full-base source parities, and a mutation rejection were checked. "
          "The full/candidate ratio is counted one-target IC Fp multiplications "
          "against the same-seed full-base path, with full-base construction and "
          "orbit-map work charged. Hash/allocator CPU, calibrated GAE and isolated "
          "timing are missing, so these are not priced S or IC/rho speed ratios. "
          f"[Report](../../{qt['report']}).", "",
          "| p/seed | L2 orbits | Base / folded columns | Residuals | Exact/poly relations | Rank | S4 failures | IC Fp M / group ops | Full/candidate Fp M | Same-target rho Fp M | Audit |",
          "|:--|--:|:--|--:|:--|--:|--:|:--|--:|--:|:--|"]
    for r in qt["rows"]:
        L.append(f"| {r['p']}/{r['seed']} | {r['l2_orbits']} | "
                 f"{r['physical_base']} / {r['folded_columns']} | {r['queries']} | "
                 f"{r['exact_relations']}/{r['polynomial_relations']} | {r['rank']} | "
                 f"{r['system_failures']} | {r['ic_fp_muls']:,} / {r['ic_group_ops']:,} | "
                 f"{r['full_over_candidate_fp_ratio']:.3f}× | {r['rho_fp_muls']:,} | "
                 f"{r['status']} |")
    L.append("")
    reuse = qt["peeled_reuse"]
    L += [f"A separate exact 24-action cache diagnostic found only "
          f"{reuse['local_duplicates']} same-residual orbit collisions among "
          f"{reuse['finite_peels']:,} finite signed L2 peels, plus "
          f"{reuse['cross_duplicates']} across residuals within the six separate "
          "streams. This bounds ideal orbit-cache solver-call reduction on these "
          f"streams before cache overhead. [Report](../../{reuse['report']}).", ""]
    pl = doc["planner_component"]

    def plq(a):
        return f"{a['ops_ratio']:.3g} [{a['ci95'][0]:.3g}, {a['ci95'][1]:.3g}]"

    def plcurve(r):
        return f"`{r['curve']}`" if r["primary"] else f"{r['tag']} (supplementary)"
    L += ["## Planner validation, outside tables A–C", "",
          f"`ic plan` / `ic bench --auto` ({pl['planner']}) chooses every `ic.pipeline` stage of a prime-field run; "
          "here its plan runs against every alternative one change away from it on six prime curves outside its "
          "evidence (class: engineering). The plan is the existing best recipe, chosen automatically, so no row "
          "above moves. Cells are S(alternative) / S(plan), ecbench `compare`, paired, cluster 95% interval, at "
          "w = 0; the band column is the ratio at w = 0, 0.1 and 1 GAE per unpriced native operation (AGENTS.md §5a). "
          "Supplementary curves are `prime_search` curves outside the registry, named by tag. "
          f"Study: [{pl['study']}](../../{pl['study']}).", "",
          "| curve | log₂ r | plan base | " + " | ".join(PLANNER_ARMS) + " | double base across the band | S(plan) / S(rho) measured | predicted |",
          "|:--|--:|:--|" + ":--|" * len(PLANNER_ARMS) + ":--|:--|--:|"]
    for r in pl["rows"]:
        db = next(a for a in r["alternatives"] if a["arm"] == "double-base")
        po = r["plan_over_rho"]
        L.append(f"| {plcurve(r)} | {r['log2_r']:.2f} | `{r['plan']['factor_base']}` | "
                 + " | ".join(plq(a) for a in r["alternatives"])
                 + f" | {' / '.join(f'{x:.2f}' for x in db['band_ratio'])} ({db['verdict']}) | "
                 f"{po['ratio']:.3g} [{po['ci95'][0]:.3g}, {po['ci95'][1]:.3g}] | {r['predicted_plan_over_rho']:.3g} |")
    L.append("")
    c4 = doc["s5_c4_component"]
    L += ["## Plain-S₅ C₄ solver stage, outside tables A–C", "",
          f"On §11.17's same instances, adding sparsest pivots, chain eigensteps and shape replay "
          f"reduces the plain-S₅ solve's mean C₄ from {c4['before_muls']:.3e} to "
          f"{c4['after_muls']:.3e} counted Fₚ multiplications ({c4['ratio']:.2f}×; class: "
          f"{c4['class']}). The committed arm covers {c4['before_n']} solves; the replay arm's "
          f"mean covers {c4['after_n']} later solves, with {c4['executions']} total outputs "
          f"oracle-equal. It includes {c4['shape_replays']} shape replays and {c4['fallbacks']} "
          f"fallback. Paired ratios are {c4['ratio']:.2f}× by ratio of means and "
          f"[{c4['paired_min']:.2f}, {c4['paired_max']:.2f}] across paired instances. "
          f"This is a solver-stage change: no full-pipeline row or curve verdict changes. "
          f"Study: [{c4['study']}](../../{c4['study']}); [report](../../{c4['report']}).", ""]
    mt = doc["mt_fieldops_component"]
    L += ["## Multi-target IC against multi-target rho: the order flips with the hash price, outside tables A–C", "",
          "Many targets on one prime-order Weierstrass curve (group orders about 2^24 to 2^32, 33 fresh curves, 22 paired "
          "configurations per cell), every operation counted in one field layer and priced at I = 10M, S = M, "
          "1 GAE = I + 2M + S, with hash-table, solver and native operations (rho step-index hashes, distinguished-point "
          "canonicalisations, IC offset-step indices) at h = 0, 0.1 and 1 GAE each (§5a). The IC is the cheapest of four "
          "ic5 variants (4-term x-only table, paired trials with one shared inversion; with or without retention and "
          "random-walk offsets); the reference is the cheapest of Kuhn-Struik retention rho and distinguished-point rho, "
          "10 runs per configuration. IC / rho and IC / BSGS per target, median [95% bootstrap]; both are the distance "
          "remaining. The IC is dearer at h = 0, about tied at h = 0.1 and cheaper at h = 1 in every cell, so every §5a "
          f"decision is unranked. Class: {mt['class']}. {mt['validation'].rstrip('.')}.", "",
          "| bits | T | IC/rho h=0 | h=0.1 | h=1 | §5a | IC/BSGS h=0 | h=1 |",
          "|--:|--:|--:|--:|--:|:--|--:|--:|"]
    for r in mt["rows"]:
        f = lambda v: f"{v['median']:.3f} [{v['ci95'][0]:.3f}, {v['ci95'][1]:.3f}]"
        L.append(f"| {r['bits']} | {r['T']} | {f(r['rho']['0'])} | {f(r['rho']['0.1'])} | {f(r['rho']['1'])} | "
                 f"{r['verdict']} | {r['bsgs']['0']['median']:.2f} | {r['bsgs']['1']['median']:.2f} |")
    L += ["", f"Study: [{mt['study']}](../../{mt['study']}); [report](../../{mt['report']}); source `{mt['source']}`. "
          f"v4, without native work priced: [{mt['v4']}](../../{mt['v4']}). "
          f"Earlier rows were measured against a rho without retention: IC5 (v3, [{mt['previous']}](../../{mt['previous']}); "
          f"its validated result is IC5 cheaper than IC4 in all 36 decisions) and IC4 (v2, [{mt['correction']}](../../{mt['correction']})).", ""]
    L += genus4_followup_markdown(doc["genus4_followup_component"])
    d13 = doc["nov13_frontier_diagnostics"]
    census = d13["live_census"]
    ftb = d13["fes_then_batched"]
    gpu = d13["gpu_fes_e2e"]
    gcomp = d13["gpu_components"]
    rust = d13["rust_diagnostics"]
    transfer = d13["transfer_remeasure"]
    fullj = d13["full_jacobian"]
    groebner = d13["groebner_free"]
    folded = d13["folded_pair_build"]
    L += ["## 14 November live-source frontier reconciliation (diagnostic; no ranked-row change)", "",
          f"The live source tree now exposes **{census['top_level_methods']} top-level ECBench methods** and "
          f"**{census['nested_algorithms']} nested algorithms** ({census['solver_backends']} system-solver backends, "
          f"{census['pdp3_engines']} PDP3 engines and {census['pkm_tower_engines']} PKM-tower engines). This is a live "
          "source census, not a rewrite of the historically frozen 74/11, 78-method or 79-method campaign snapshots. "
          "The evidence below was reconciled through 2026-11-14; none satisfies the conditions for changing Tables A–C.", "",
          "### Solver and GPU diagnostics", "",
          "The newly registered `primo-smt` backend is correctness-qualified for binary-field `descent-algebraic` "
          "systems and returns one independently checked Boolean model. It has no matched performance record and "
          "no prime-field route, so it changes the implementation census but not the measured frontier. "
          f"[Integration boundary](../../{SOURCES['primo_readme']}).", "",
          f"The validated `fes-then-batched` composition costs {ftb['ftb_over_inherited_f4_range'][0]:.3f}–"
          f"{ftb['ftb_over_inherited_f4_range'][1]:.3f}× inherited F4 at the calibration points, but remains "
          f"{min(x['ratio'] for x in ftb['distance_to_rho']):.2f}–"
          f"{max(x['ratio'] for x in ftb['distance_to_rho']):.2f}× matched rho. Across the §5a band its strict order "
          "against inherited F4 is unresolved, so this is a solver-local result, not a frontier promotion. "
          f"[Study](../../{SOURCES['fes_then_batched_readme']}).", "",
          "The GPU FES end-to-end probe is one-pod, `[pcc:unverified]`, with no independent replay. Wall time improves "
          "sharply while counted work becomes worse, so the wall column cannot substitute for the ranked cost column:", "",
          "| instance | GPU FES counted / inherited F4 | inherited-F4 wall / GPU wall | CPU-FES wall / GPU wall | inherited F4 / rho | GPU FES / rho |",
          "|:--|--:|--:|--:|--:|--:|"]
    for r in gpu["rows"]:
        cpu = "—" if r["cpu_fes_over_gpu_wall"] is None else f"{r['cpu_fes_over_gpu_wall']:.1f}×"
        L.append(f"| {r['instance']} | {r['gpu_over_inherited_counted']:.1f}× | "
                 f"{r['inherited_over_gpu_wall']:.1f}× | {cpu} | {r['inherited_over_rho']:.0f}× | "
                 f"{r['gpu_over_rho']:.0f}× |")
    L += ["", f"At kernel scope, Gray-code FES is {1/gcomp['gray_over_old']['fes26']:.1f}× (n=26) and "
          f"{1/gcomp['gray_over_old']['fes30']:.1f}× (n=30) faster than the old kernel; block-six then adds "
          f"{1/gcomp['block_b6_over_gray']['fes30']:.2f}× at n=30 and {1/gcomp['block_b6_over_gray']['fes32']:.2f}× "
          f"at n=32 (about {1/gcomp['fes30_block_b6_over_old']:.0f}× cumulative at n=30). Shared-1024 Macaulay "
          f"is {1/max(gcomp['macaulay_shared1024_over_old_range']):.2f}–"
          f"{1/min(gcomp['macaulay_shared1024_over_old_range']):.2f}× faster than the old global kernel; the later 2-D "
          f"change adds only {1/max(gcomp['macaulay_2d_over_shared1024_range']):.2f}–"
          f"{1/min(gcomp['macaulay_2d_over_shared1024_range']):.2f}×. These are component results only. "
          f"[GPU E2E report](../../{SOURCES['gpu_fes_e2e_report']}).", "",
          "### Rho, root finding, transfer and whole-Jacobian probes", "",
          f"The unverified L0 rho lane diagnostic trades more counted operations for lower wall time: lanes=8 is "
          f"{rust['rho_lanes8']['ops_ratio']:.3f}× operations and {rust['rho_lanes8']['e2e_wall_ratio']:.3f}× E2E "
          f"wall; lanes=32 is {rust['rho_lanes32']['ops_ratio']:.3f}× operations and "
          f"{rust['rho_lanes32']['e2e_wall_ratio']:.3f}× wall. The §5a ranking still selects base negation rho. "
          f"Prime batched root finding preserves counted S exactly and changes wall ns/GAE by "
          f"{rust['rootfind_prime_batch']['wall_ns_per_gae_ratio']:.3f}× "
          f"[{rust['rootfind_prime_batch']['wall_ci95'][0]:.3f}, {rust['rootfind_prime_batch']['wall_ci95'][1]:.3f}]. "
          f"[Audit](../../{SOURCES['rust_deep_audit']}).", "",
          f"The admitted transfer remeasurement has **0/{transfer['rows']} below rho**, "
          f"{transfer['above']} above and {transfer['unresolved_lower_bound']} unresolved lower-bound rows. The whole-"
          f"Jacobian L0 probe is above the calibrated band in 7/7 cells for both arms and has a minimum group-only "
          f"ratio of {fullj['min_group_only_ratio']:.1f}×, but remains unresolved because the frozen slope rule fails "
          f"(A slope {fullj['per_arm']['A']['ratio_slope_w0.1']:.3f}, CI lower "
          f"{fullj['per_arm']['A']['ratio_slope_ci95_lower']:.3f}; B slope "
          f"{fullj['per_arm']['B']['ratio_slope_w0.1']:.3f}, CI lower "
          f"{fullj['per_arm']['B']['ratio_slope_ci95_lower']:.3f}).", "",
          "### Current construction bottlenecks", "",
          f"The table-free `lin21-ht` collector uses {groebner['n41_memory_mb']['linear']:.1f} MB at n=41 versus "
          f"{groebner['n41_memory_mb']['pair_floor']:.1f} MB for the pair-table floor, and reaches n=59 at "
          f"{groebner['n59_linear_memory_mb']:.1f} MB. Its online count is still "
          f"{groebner['lin_over_pair_floor_range'][0]:.2f}–{groebner['lin_over_pair_floor_range'][1]:.2f}× the floor; "
          f"the counted slope delta {groebner['counted_slope_delta']:.4f} has CI "
          f"[{groebner['counted_slope_delta_ci95'][0]:.4f}, {groebner['counted_slope_delta_ci95'][1]:.4f}], crossing zero. "
          "This removes a memory barrier, not the work barrier.", ""]
    for s in folded["steps"]:
        L.append(f"- `{s['cell']}` folded-pair construction: {s['whole_ns_per_pair']:.2f} ns/pair; streaming plus "
                 f"sort/fill is {s['stream_and_sort_ns_per_pair']:.2f} ns/pair "
                 f"({100*s['stream_and_sort_share']:.1f}% of the whole).")
    L += ["", "The current Top filter layout is identity-equivalent in these A/B rounds and faster to build than the "
          "frozen Low layout (Low build time over Top build time; above 1 means Top builds faster):", "",
          "| cell | Low / Top build time [95%] | rounds | dropped | identity mismatches |",
          "|:--|--:|--:|--:|--:|"]
    for r in folded["layout"]:
        q = r["low_over_top_build"]
        L.append(f"| {r['cell']} | {q['median']:.3f} [{q['ci95'][0]:.3f}, {q['ci95'][1]:.3f}] | "
                 f"{r['rounds']} | {r['dropped']} | {r['identity_mismatches']} |")
    L += ["", "The old ECBench IDs therefore remain frozen on Low while the explicit `_v2` IDs name Top; this "
          "prevents a silent benchmark mutation. The prime-leads chase remains prospective/inconclusive and has no "
          "sub-square-root prime result. All entries in this reconciliation are diagnostic unless separately marked "
          "admitted above.", ""]
    pk = doc["pkm_symmetric_component"]
    L += ["## Symmetric PKM tower, F4 stage at m = 4, outside tables A–C", "",
          f"Writing the Kummer membership and S₅ in the elementary symmetric functions before expansion "
          f"(m = 4, N = 12, f4_fp, p = 786433, two random targets, uncontended) reduces the F4 stage from "
          f"{pk['before']['field_ops']:.3e} to {pk['after']['field_ops']:.3e} counted field operations "
          f"({pk['ops_ratio']:.3g}×), the widest matrix from {pk['before']['max_cols']:,} to "
          f"{pk['after']['max_cols']:,} columns ({pk['width_ratio']:.2f}×) and the time per system from "
          f"{pk['before']['s_max']:.3g} s to {pk['after']['s_max']:.3g} s ({pk['time_ratio']:.3g}×). Class: "
          f"{pk['class']}; no pipeline is priced and no curve verdict changes. {pk['validation']}", "",
          "| N | arm | D | last productive | widest matrix | field ops | s per system |",
          "|--:|:--|--:|--:|--:|--:|--:|"]
    for r in pk["rows"]:
        L.append(f"| {r['N']} | {r['arm']} | {r['D']} | {r['last_productive']} | {r['max_cols']:,} | "
                 f"{r['field_ops']:.3e} | {r['s_max']:.3g} |")
    L += ["", f"Study: [{pk['study']}](../../{pk['study']}); source `{pk['source']}`.", ""]
    L += ["## Large-prime conductor-gap counted diagnostics", "",
          "Copied from native analysis: eight independent one-target workloads per fixed curve; "
          "no transported targets. Counted S has unpriced native work. These observations do "
          "not enter tables A–C or change a full-cost ranking.", "",
          "| ell | IC floor/crater | 99% interval |", "|---:|---:|---|"]
    for session in doc["conductor_gap_count_diagnostic"]["sessions"]:
        observed = session["arms"]["ic-mitm"]["cross_curve"]
        L.append(f"| {session['ell']} | {observed['ratio_floor_over_crater']:.6f} | "
                 f"{observed['ci99'][0]:.6f} to {observed['ci99'][1]:.6f} |")
    f4 = doc["f4_fp_ic_component"]
    L += ["", "## F_p Gröbner engine (`f4_fp`) in the Jacobian-cover IC", "",
          f"Component speed-up, class {f4['class']}: `f4_fp` before and after #1717 in "
          f"{f4['pipeline']}, same seeds and the same relations. Both builds recorded "
          f"`solved=true` and `correct=true` for every DLP row (`{f4['study']}`, {f4['run']}); "
          "the archived rows have no recovered-scalar certificate for an independent replay. It moves no row of "
          "tables A–C. S/rho is a lower-bound comparison (unpriced native work is not emitted).", "",
          "| p | seed | relations | S before | S after | before ÷ after | S/rho before | S/rho after (distance to rho) |",
          "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in f4["dlp"]:
        L.append(f"| {r['p']} | {r['seed']} | {r['relations']} | {r['s_before']:.4g} | "
                 f"{r['s_after']:.4g} | {r['s_ratio']:.2f} | {r['s_over_rho_before']:.0f} | "
                 f"{r['s_over_rho_after']:.0f} |")
    L += ghs_md(doc["ghs_weak_n4_component"])
    ls = doc["jv_cover_linear_stage_component"]
    L += ["", "## Linear stage after F4 (sparse FGLM) in the Jacobian-cover IC", "",
          f"Component speed-up, class {ls['class']}: the dense linear stage against sparse FGLM "
          f"(Wiedemann / Berlekamp–Massey on M_xn, shift-chain eigenvectors) in {ls['pipeline']}, "
          f"same binary and seeds, the same relations, every DLP solved and verified by both arms "
          f"(`{ls['study']}`, {ls['run']}). It moves no row of tables A–C. "
          "S/rho is a lower-bound comparison (unpriced native work is not emitted).", "",
          "| p | seed | relations | S dense | S sparse | dense ÷ sparse | S/rho dense | S/rho sparse (distance to rho) |",
          "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in ls["dlp"]:
        L.append(f"| {r['p']} | {r['seed']} | {r['relations']} | {r['s_before']:.4g} | {r['s_after']:.4g} | "
                 f"{r['s_ratio']:.2f} | {r['s_over_rho_before']:.0f} | {r['s_over_rho_after']:.0f} |")
    pg = doc["postgb_linear_stage_component"]
    L += ["", "## Linear stage after F4 across Gröbner-basis corpora", "",
          f"Component speed-up, class {pg['class']}, in {pg['unit']}: from a monic grevlex F4 basis to every checked "
          f"F_p point, on {pg['systems']} systems in five families (`{pg['study']}`, [report]({pg['report']})). "
          "Leader: `zero_dim_la::fast_stage` (transposed Krylov, Berlekamp–Massey, gcd(f, x^p − x) roots, "
          "rational univariate read-out, AVX-512/AVX2 kernels), now the default `JV_LIN`. Incumbent: sparse FGLM "
          "(the section above). Every arm returned the same solution set on every system; fast gave up (and fell "
          f"back to dense) on {len(pg['gave_up'])}. Counted multiplications (sparse ÷ fast "
          f"{pg['counted_range'][0]:.2f}–{pg['counted_range'][1]:.2f}×) are reported, not ranked. "
          "It moves no row of tables A–C. " + pg["validation"], "",
          "| family | systems | δ | sparse ms | fast ms | **sparse ÷ fast** [95%] | dense ÷ fast | portable fast | host A | counted sparse ÷ fast |",
          "|:--|--:|--:|--:|--:|:--|--:|--:|--:|:--|"]
    for f in pg["families"]:
        dl = f"{f['delta'][0]}" if f["delta"][0] == f["delta"][1] else f"{f['delta'][0]}–{f['delta'][1]}"
        L.append(f"| {f['family']} | {f['systems']} | {dl} | {f['sparse_ms']:.4g} | {f['fast_ms']:.4g} | "
                 f"**{f['sparse_over_fast']:.2f}** [{f['ci95'][0]:.2f}, {f['ci95'][1]:.2f}] | "
                 f"{'—' if f['dense_over_fast'] is None else format(f['dense_over_fast'], '.1f')} | {f['portable']:.2f} | "
                 f"{'—' if f['host_a'] is None else format(f['host_a'], '.2f')} | {f['counted'][0]:.2f}–{f['counted'][1]:.2f} |")
    L += ["", "Inside the IC run (`jv_cover --exp dlp`, same seeds and relations, `JV_LIN=sparse` → `fast`, "
          f"same-process plain and negation-map rho; every log verified). Counted S changes by "
          f"{100 * pg['s_change'][0]:+.1f}% to {100 * pg['s_change'][1]:+.1f}%; S over the negation-map rho, the matched "
          "§5a reference, is the distance remaining.", "",
          "| p | seed | relations | linear stage s | lin ÷ | S | S/rho | S/rho (negation map) |",
          "|---:|---:|---:|:--|--:|:--|:--|:--|"]
    for r in pg["dlp"]:
        L.append(f"| {r['p']} | {r['seed']} | {r['relations']} | {r['lin_s'][0]:.1f} → {r['lin_s'][1]:.1f} | "
                 f"**{r['lin_ratio']:.2f}×** | {r['s'][0]:.4g} → {r['s'][1]:.4g} | "
                 f"{r['s_over_rho'][0]:.0f} → {r['s_over_rho'][1]:.0f} | "
                 f"{r['s_over_rho_neg'][0]:.0f} → **{r['s_over_rho_neg'][1]:.0f}** |")
    al = doc["algebraic_ladder"]
    st, sw = al["slope_ic_trials"], al["slope_ic_wall"]
    L += ["", "## Algebraic-decomposition IC ladder (linear two-summand S3), outside tables A–C", "",
          "Owner criterion (2026-10-24): relations come from solving summation-polynomial systems over an "
          "algebraically defined factor base, with no table collisions. Factor base x ∈ span{1..z^(d−1)}; the Weil "
          "descent of S3 is linear in the symmetric unknowns (x1+x2, x1x2). One-target cold solves, every scalar "
          f"verified, beside same-process strong rho (`{al['study']}`). Fitted slope of log2(trials) per bit of n: "
          f"{st['slope_log2_per_n']:.3f} [{st['boot95'][0]:.3f}, {st['boot95'][1]:.3f}] (wall "
          f"{sw['slope_log2_per_n']:.3f}); the F4 algebraic arm's solver work grows at {al['f4_slope']:.3f}. "
          "The IC ÷ rho column is the distance remaining.", "",
          "| a | n | d | cofactor | targets | mean trials | mean IC s | mean rho s | IC ÷ rho (wall) |",
          "|--:|--:|--:|--:|--:|--:|--:|--:|--:|"]
    for r in al["rungs"]:
        L.append(f"| {r['a']} | {r['n']} | {r['d']} | {r['cofactor']} | {r['targets']} | {r['mean_ic_trials']:,.0f} | "
                 f"{r['mean_ic_s']:.4g} | {r['mean_rho_s']:.3g} | {r['ic_over_rho_wall']:,.0f} |")
    L += ghs2_md(doc["ghs_weak_n4v2_component"])
    L += ghs_cd_chain_md(doc["ghs_weak_cd_chain_component"])
    L += ghs_relstage_md(doc["ghs_weak_relstage_component"])
    L += ghs_blreuse_md(doc["ghs_weak_blreuse_component"])
    L += ghs_nrmlz_md(doc["ghs_weak_nrmlz_component"])
    L += ghs_headline_dl1_md(doc["ghs_weak_headline_dl1"])
    n83 = doc["n83_tier1_cold_holdout"]
    ab = n83["paired_intervals"]["k1120|k1152"]
    close = n83["paired_intervals"]["k1120|k1104"]
    L += ["", "## N83 Tier 1 one-target cold factor-base holdout", "",
          "Five sealed public points, one fresh process per IC arm, and a same-point rho "
          "solve per point completed on one GitHub-hosted cloud instance. Each of the 25 IC "
          "arms and five rho arms passed independent replay. K1152 ran twice per point as "
          "the local A/A control. The selected candidate is `" +
          (n83["selected_candidate_id"] or "null") + "`; the frozen decision is `" +
          n83["selection_status"] + "`.", "",
          f"K1120 saves {ab['mean_ms'] / 1000:.3f} s against K1152 "
          f"(paired 95% [{ab['lower_95_ms'] / 1000:.3f}, "
          f"{ab['upper_95_ms'] / 1000:.3f}] s). Its advantage over K1104 is "
          f"{close['mean_ms'] / 1000:.3f} s "
          f"[{close['lower_95_ms'] / 1000:.3f}, "
          f"{close['upper_95_ms'] / 1000:.3f}] s. These are cold-process "
          "differences on the same five points.", "",
          "| K | actual usable points | folded columns | mean cold s | setup s | rank s | target s | mean same-point rho online s | cold IC / rho online | peak RSS MiB |",
          "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for k in (1104, 1108, 1120, 1152):
        item = n83["pipelines"][f"k{k}"]
        L.append(f"| {k} | {item['actual_usable_points']:,} | "
                 f"{item['effective_columns']:,} | "
                 f"{item['mean_cold_process_ms'] / 1000:.3f} | "
                 f"{item['mean_setup_ms'] / 1000:.3f} | "
                 f"{item['mean_rank_stage_ms'] / 1000:.3f} | "
                 f"{item['mean_targets_total_ms'] / 1000:.3f} | "
                 f"{item['mean_rho_online_ms'] / 1000:.3f} | "
                 f"{item['mean_cold_over_rho_online']:.3f} | "
                 f"{item['max_peak_rss_bytes'] / 1048576:.1f} |")
    L += ["", f"[Frozen IC1 rows and candidate identities](../../{n83['source']}). "
          "The cold process includes base and index construction, relation rank, "
          "target recovery and producer verification. Rho's interval starts with "
          "its target-dependent walk and ends with scalar verification. "
          "This wall-time panel is kept separate from Tables A–C and their "
          "operation-unit S rankings.", ""]
    b = doc["bitop_prime_ladder"]
    t = bitop_text(b)
    L += ["", f"## {t['title']}, outside tables A–C", "",
          t["lead"], "",
          f"**Class:** {t['class']}.  **Unit:** `{t['unit']}`.  **Scope:** {t['scope']} "
          f"Read the [protocol](../../{b['protocol']}) and the [frozen summary](../../{b['source']}).", "",
          t["fits_note"], "",
          "| arm | bits | tier | sizes | runs | α additions | 95% | α bitop/v1 | 95% | × floor | 95% |",
          "|:--|:--|:--|--:|--:|--:|:--|--:|:--|--:|:--|"]
    for f in b["fits"]:
        aa, aac = fmt_ci(f["alpha_additions"], f["alpha_additions_ci95"], ".3f")
        ab, abc = fmt_ci(f["alpha_bitops"], f["alpha_bitops_ci95"], ".3f")
        rf, rfc = fmt_ci(f["ratio_to_floor"], f["ratio_to_floor_ci95"], ".3g")
        L.append(f"| {f['arm']} | {f['bits']} | {f['tier']} | {f['sizes']} | {f['runs']:,} | "
                 f"{aa} | {aac} | {ab} | {abc} | {rf} | {rfc} |")
    L += ["", t["aa"], "", t["gap_note"], "",
          "| bits | " + " | ".join(t["gap_labels"]) + " |",
          "|--:|" + "--:|" * len(t["gap_labels"])]
    for row in b["gap_to_rho"]["rows"]:
        L.append(f"| {row[0]} | " + " | ".join(g3(v) for v in row[1:]) + " |")
    h = doc["hyperelliptic_bitop_reprice"]
    t = hec_text(h)
    L += ["", f"## {t['title']}, outside tables A–C", "",
          t["lead"], "",
          f"**Class:** {t['class']}.  **Unit:** `{t['unit']}`.  **Scope:** {t['scope']} {t['convention']} "
          f"Read the [study](../../{h['readme']}), the [protocol](../../{h['protocol']}) and the "
          f"[frozen analysis](../../{h['source']}); the before mark is from [round seven](../../{h['before']['source']}).", "",
          t["rows_note"], "",
          "| g | p | N | IC/rho bitop/v1 | 95% | excl. validation | post hoc: no rho precompute | "
          "post hoc: IC oracle ×2 | in-situ, full-width rho |",
          "|--:|--:|--:|--:|:--|--:|--:|--:|--:|"]
    for r in h["rows"]:
        v, ci = fmt_ci(r["ic_over_rho"], r["ic_over_rho_ci95"], ".3f")
        L.append(f"| {r['genus']} | {r['p']} | {r['n']:,} | {v} | {ci} | {r['excluding_validation']:.3f} | "
                 f"{r['post_hoc_without_rho_precompute']:.3f} | {r['post_hoc_oracle_doubled']:.3f} | "
                 f"{r['in_situ_full_width_rho']:.3f} |")
    L += ["", t["slopes_note"], "", "| genus | rows | slope | 95% |", "|--:|--:|--:|:--|"]
    for f in h["slopes"]:
        v, ci = fmt_ci(f["slope"], f["slope_ci95"], "+.3f")
        L.append(f"| {f['genus']} | {f['rows']} | {v} | {ci} |")
    L.append("")
    finalist = doc["n83_tier1_finalist"]
    L += ["", "## N83 Tier 1 sixteen-point factor-base frontier", "",
          "Eight exact packed-root configurations ran on sixteen sealed public points "
          "across two admitted cloud hosts, one fresh IC process and a same-point rho "
          "solve for every candidate-point pair. All 128 pairs passed independent "
          "replay. The frozen online and cold selectors both report `" +
          finalist["online_selection_status"] + "`; the cold K1107 factor-base "
          "size lowers process cost against K1120, while its root11 and root22 "
          "layouts remain unresolved.", "",
          "| Configuration | Actual usable points | Folded columns | Online median ms | Cold mean s | Paired rho/IC median | IC faster / 16 |",
          "|:--|--:|--:|--:|--:|--:|--:|"]
    for item in finalist["candidates"]:
        L.append(f"| {item['label']} | {item['actual_usable_points']:,} | "
                 f"{item['effective_columns']:,} | {item['online_median_ms']:.3f} | "
                 f"{item['cold_mean_s']:.3f} | "
                 f"{item['rho_over_ic_online_median']:.3f} | "
                 f"{item['ic_faster_points']}/16 |")
    L += ["", f"[Frozen 132 IC1 rows](../../{finalist['source']}) and "
          f"[provider-bound result and graph](../../{finalist['report']}). "
          "The online interval excludes reusable preparation; the separate cold "
          "column charges it. This Tier 1 wall-time panel is separate from "
          "Tables A–C and their operation-unit S rankings.", ""]
    L += ["", "## Sources", ""]
    for k, v in doc["sources"].items():
        L.append(f"- `{v['path']}` — sha256 `{v['sha256'][:16]}…`")
    k = doc["k4_v4_component"]

    def rr(v, fmt="{:.2e}"):
        return "—" if v is None else "–".join(fmt.format(x) for x in v)

    L += ["## k = 4 decomposition oracle on curves with rational 2-torsion, outside tables A–C", "",
          f"Before: {k['before']}. After: {k['after']}. Both end to end over F_p^4 "
          f"({k['e19_curves']} and {k['e24_curves']} curves, every logarithm verified), every phase "
          "charged in F_p multiplications against 16 matched negation walks per curve. "
          f"Handover from each pipeline's own constants: 2^{k['e19_handover_log2_n']:.1f} → "
          f"2^{k['e24_handover_log2_n']:.1f} (extrapolated). Class: {k['class']}, a constant; "
          f"every row still {rr(k['e24_s_over_rho_all'])}× slower than rho. "
          f"Read the [report](../../{k['report']}) and [summary](../../{k['source']}).", "",
          "| p | log2 n | E19 S/rho | E24 S/rho | E19 / E24 (by seed) | E19 C per call | E24 C per call |",
          "|--:|--:|--:|--:|--:|--:|--:|"]
    for z in k["rows"]:
        L.append(f"| {z['p']} | {z['log2_n']:.1f} | {rr(z['e19_s_over_rho'])} | {rr(z['e24_s_over_rho'])} | "
                 f"{rr(z['e19_over_e24_by_seed'], '{:.0f}')} | {rr(z['e19_c_median'])} | {rr(z['e24_c_median'])} |")
    L.append("")
    g = k["gls"]
    L += [f"**The GLS endomorphism on the V₄ line (E25).** Before: {g['before']}. After: {g['after']}. "
          f"Same curve, base and target stream ({g['curves']} GLS curves, h = 16, every logarithm verified); "
          f"handover from each arm's own constants 2^{g['handover_log2_n_a']:.1f} → 2^{g['handover_log2_n_b']:.1f} "
          f"(extrapolated). Class: {g['class']}, a constant, on this family only. "
          f"Read the [report](../../{g['report']}) and [summary](../../{g['source']}).", "",
          "| p | seed | log2 n | cols A / B | S_A / S_B | S_A / rho (negation) | S_B / rho (±ψ) |",
          "|--:|--:|--:|:--|--:|--:|--:|"]
    for z in g["rows"]:
        L.append(f"| {z['p']} | {z['seed']} | {z['log2_n']:.1f} | {z['columns'][0]} / {z['columns'][1]} | "
                 f"{z['s_a_over_s_b']:.2f} | {z['s_a_over_rho_negation']:.2e} | {z['s_b_over_rho_psi']:.2e} |")
    L.append("")
    e = k["e31"]
    R = lambda r, f="{:.2f}": f"{f.format(r[0])}–{f.format(r[1])}×"
    L += [("The chain solve (E31, phase speed-up). E25's k = 4 solve replaced by its P₂-chain solve, identical decompositions on every call; per call {pa} (A) and {pb} (B) fewer F_p multiplications. End to end on E25's 20 arm runs S_E25 / S_A is {a0} at 0 GAE, {a1} at 0.1 and {a2} at 1 (ahead across the §5a band under the registered model). B is {b0} at 0 GAE but, with its pivot-selection pass priced, falls behind E25 at 0.1 and 1 GAE: its rank is unresolved across the band. Distance remaining to the matched ⟨±ψ⟩ rho: A {r0} at 0 GAE (E25 {e0}); rho ahead at every weight. Class: engineering, a constant; validated (note §9.21–§9.24).").format(pa=R(e["per_call_a"]), pb=R(e["per_call_b"]), a0=R(e["e25_over_a"][0]),
                      a1=R(e["e25_over_a"][1]), a2=R(e["e25_over_a"][2], "{:.3f}"), b0=R(e["e25_over_b"][0]),
                      r0=R(e["s_over_rho_a"][0], "{:.2e}"), e0=R(e["s_over_rho_e25"][0], "{:.2e}"))
          + f" Read the [report](../../{e['report']}), [summary](../../{e['source']}) and "
            f"[validation](../../{e['validation']}).", "",
          "| p | seed | arm | S E25 | S A | S B | E25 / A (0, 0.1, 1 GAE) | E25 / B (0 GAE) | S_A / rho (0 GAE) |",
          "|--:|--:|:--|--:|--:|--:|:--|--:|--:|"]
    for z in e["rows"]:
        L.append(f"| {z['p']} | {z['seed']} | {z['arm']} | {z['S_E25']:.2e} | {z['S_A']:.2e} | {z['S_B']:.2e} | "
                 f"{z['E25_over_A'][0]:.2f}, {z['E25_over_A'][1]:.2f}, {z['E25_over_A'][2]:.3f} | "
                 f"{z['E25_over_B'][0]:.2f} | {z['S_over_rho_A'][0]:.2e} |")
    L.append("")
    e = k["e27"]
    L += [("The matched walk made stronger (E27, reference correction). Karatsuba F_p⁴ products and the norm inversions of 16 lockstep walks batched by Montgomery's trick take an affine addition from {a0} to {a1} F_p multiplications ({a2} with the batch share); every walk is bit-identical across the three arithmetics. The matched ⟨±ψ⟩ / negation walk becomes {w} cheaper; the index-calculus side, whose non-solve F_p⁴ work is about 2 % of S, only {ic}. Every row therefore moves further from rho, by {g0} at 0 GAE, {g1} at 0.1 and {g2} at 1; distance remaining {d0} at 0 GAE. Rho ahead at every weight. Class: a correction to the rho reference, not an improvement; validated (independent replay 11/11 runs, note §9.25 and §9.29).").format(a0=e["add_cost"][0], a1=e["add_cost"][1], a2="66.3–66.7", w=R(e["walk_ratio"], "{:.3f}"), ic=R(e["ic_ratio"], "{:.4f}"), g0=R(e["growth"][0], "{:.3f}"), g1=R(e["growth"][1], "{:.3f}"), g2=R(e["growth"][2], "{:.3f}"), d0=R(e["dist_new"][0], "{:.2e}"))
          + f" Read the [report](../../{e['report']}), [summary](../../{e['source']}) and "
            f"[validation](../../{e['validation']}).", "",
          "| p | seed | arm | S (E31 A) | S (E27) | rho E25 walk | rho E27 walk | S / rho before → after (0 GAE) | growth (0, 0.1, 1 GAE) |",
          "|--:|--:|:--|--:|--:|--:|--:|:--|:--|"]
    for z in e["rows"]:
        L.append(f"| {z['p']} | {z['seed']} | {z['arm']} | {z['S_A']:.3e} | {z['S_AK']:.3e} | {z['rho_e25']:.4g} | "
                 f"{z['rho_e27']:.4g} | {z['dist_old'][0]:.3e} → {z['dist_new'][0]:.3e} | "
                 f"{z['growth'][0]:.3f}, {z['growth'][1]:.3f}, {z['growth'][2]:.3f} |")
    L.append("")
    e = k["e30"]
    P2 = lambda r, f="{:.3f}": f"{f.format(r[0])} to {f.format(r[1])} %"
    L += [("Trivial products repriced (E30, accounting). An audit of E27's records reprices every F_p multiplication by 0, 1 or an F_p element inside an F_p⁴ product at what it would really cost: such products are {s} of S on the index-calculus side and at most 0.0002 % of the walk, so the distance to the matched rho changes by {c0} at 0 GAE, {c1} at 0.1 and {c2} at 1. Every other field reproduces E27's. Class: accounting, not an improvement; validated (independent replay, note §9.28 and §9.32). E28 (ψ fold on E19's τ_T line) and E29 (order-24 twist action on E18's j = 0 line) were replayed and their measured stages verified, but are not shown: E28's end-to-end S is a model and E29 has no index-calculus cost, so neither can pass the validation gate (note §9.30–§9.31; research/e28_tau_20261030, research/e29_twists_20261030).").format(s=P2(e["share"]), c0=P2(e["change"][0]), c1=P2(e["change"][1], "{:.4f}"), c2=P2(e["change"][2], "{:.4f}"))
          + f" Read the [report](../../{e['report']}), [summary](../../{e['source']}) and "
            f"[validation](../../{e['validation']}).", "",
          "| p | seed | arm | S (E27) | trivial-product saving | share of S | walk saving | distance change (0, 0.1, 1 GAE) |",
          "|--:|--:|:--|--:|--:|--:|--:|:--|"]
    for z in e["rows"]:
        L.append(f"| {z['p']} | {z['seed']} | {z['arm']} | {z['S_K']:.3e} | {z['saving']:.3e} | "
                 f"{100 * z['saving_share']:.3f} % | {z['walk_saving']:.3g} | "
                 + ", ".join(f"{100 * x:.4f} %" for x in z["distance_change"]) + " |")
    L.append("")
    t = glv_e32_e34_text(k)
    for key, title, src, extra in (("e32", "e32", k["e32"], True), ("e33", "e33", k["e33"], True)):
        L += [t[key] + f" Read the [report](../../{src['report']}), [summary](../../{src['source']}) and "
              f"[validation](../../{src['validation']}).", "",
              "| " + " | ".join(t[key + "_head"]) + " |",
              "|" + "|".join(":--" if i == 0 or (key == "e33" and i in (1, 5)) else "--:"
                             for i in range(len(t[key + "_head"]))) + "|"]
        L += ["| " + " | ".join(r) + " |" for r in t[key + "_rows"]]
        L.append("")
    L += [t["e34"] + f" Read the [report](../../{k['e34']['report']}), [summary](../../{k['e34']['source']}) and "
          f"[validator report](../../{k['e34']['validator_report']}).", ""]
    e40 = k["e40"]
    L += [t["e40"] + f" Read the [report](../../{e40['report']}), [summary](../../{e40['source']}) and "
          f"[validation](../../{e40['validation']}).", "",
          "| " + " | ".join(t["e40_head"]) + " |", "|:--|--:|--:|--:|"]
    L += ["| " + " | ".join(r) + " |" for r in t["e40_rows"]]
    e39 = k["e39"]
    L += ["", t["e39"] + f" Read the [report](../../{e39['report']}), [summary](../../{e39['source']}) and "
          f"[validation](../../{e39['validation']}).", "",
          "| " + " | ".join(t["e39_head"]) + " |", "|:--|:--|--:|--:|--:|:--|"]
    L += ["| " + " | ".join(r) + " |" for r in t["e39_rows"]]
    L += ["", t["e41"] + f" Read the [report](../../{k['e41']['report']}), [summary](../../{k['e41']['source']}) "
          f"and [validator report](../../{k['e41']['validator_report']}).", ""]
    L += ["<!-- BEGIN P192 BASEFIELD 20261129 -->"] + p192_basefield_md(doc["p192_basefield_component"]) + ["<!-- END P192 BASEFIELD 20261129 -->"]
    L += ["<!-- BEGIN RELATION IDENTITY 20261117 -->"] + relation_identity_md(doc["relation_identity_component"]) + ["<!-- END RELATION IDENTITY 20261117 -->"]
    L += [P192_ROUND72_START] + p192_round72_md(doc["p192_round72_component"]) + [P192_ROUND72_END]
    return "\n".join(L) + "\n"


E33_NAMES = {"chain-sparsest-counted": "B (as built, counted)", "chain-sparsest-inc": "B′ (incremental counts)",
             "chain-sparsest-est": "B″ (counted estimate)"}


def glv_e32_e34_text(k: dict) -> dict:
    """Prose and tables for E32 (measurement), E33 (accounting) and E34 (reference
    correction, gate refused: no IC arm), shared by the Markdown and HTML pages."""
    e, f = k["e32"], k["e32"]["fits"]
    R2 = lambda r, fmt="{:.1f}": f"[{fmt.format(r[0])}, {fmt.format(r[1])}]"
    e32 = ("The handover ladder (E32, measurement). E25's GLS curves at eleven sizes, {c} paired curves from 2^{lo:.1f} "
           "to 2^{hi:.1f}: E31 solver A with Karatsuba products against E27's matched ⟨±ψ⟩ walk (iii). No crossover in "
           "the measured range: rho is ahead on every curve at every weight, so n* > 2^{hi:.1f} is what is measured; "
           "the best curve is {b:,.0f}× from rho at 0 GAE. The fitted slope of log D against log n is {be:.3f} {bci} "
           "(theory −1/4), and the extrapolated crossover order log₂ n* is {n0:.1f} {c0} at 0 GAE, {n1:.1f} {c1} at "
           "0.1 and {n2:.1f} {c2} at 1, an extrapolation 37–66 bits past the top size, not a measured crossing. "
           "Class: measurement, not an improvement; validated (independent replay 66/66 runs, note §9.34 and §9.36)."
           ).format(c=e["curves"], lo=e["rows"][0]["log2n"], hi=e["reached_log2n"], b=e["best_d0"],
                    be=f["0"]["beta"], bci=R2(f["0"]["beta_ci"], "{:.3f}"),
                    n0=f["0"]["log2_nstar"], c0=R2(f["0"]["ci"]), n1=f["0.1"]["log2_nstar"], c1=R2(f["0.1"]["ci"]),
                    n2=f["1"]["log2_nstar"], c2=R2(f["1"]["ci"]))
    e32_rows = [[str(z["p"]), f"{z['log2n']:.1f}", str(z["curves"]), f"{z['d'][0]:.3g}", f"{z['d'][1]:.3g}",
                 f"{z['d'][2]:.3g}", f"{z['d_min']:.3g}–{z['d_max']:.3g}"] for z in e["rows"]]
    g = k["e33"]
    pc = g["per_call"]
    e33 = ("Solver B's pivot selection counted (E33, accounting). E31 left solver B's pivot-selection pass unpriced; "
           "counted, it is {b} native operations per call (B′, the same pivots with incremental counts, {bi}; "
           "B″, a counted sparsity estimate with different pivots, {be}). With that work priced, no B variant is "
           "ranked against solver A or E25 across the §5a band: B and B′ lead only at 0 GAE, B″ at 0 and 0.1 but "
           "not at 1. Solver A stays the ranked solve, and rho is ahead of every row at every weight. Class: "
           "accounting, not an improvement; validated (independent replay, note §9.35 and §9.37, with a "
           "fourteen-figure erratum)."
           ).format(b="–".join(f"{x:,.0f}" for x in pc["chain-sparsest-counted"]),
                    bi="–".join(f"{x:,.0f}" for x in pc["chain-sparsest-inc"]),
                    be="–".join(f"{x:,.0f}" for x in pc["chain-sparsest-est"]))
    e33_rows = [[E33_NAMES.get(r["solver"], r["solver"]), r["quantity"]]
                + ["–".join((f"{x:.3g}" if x >= 10 else f"{x:.3f}") for x in rg) for rg in r["ranges"]]
                + [r["rank"]] for r in g["ranks"]]
    e34 = ("A cheaper order-24 walk on E18's j = 0 curves (E34, reference correction; not shown as a row). A class "
           "representative that compares one coordinate of the twelve candidates first makes the order-24 walk "
           "cheaper than both order-6 walks, pooled, at every weight (1.563 / 1.254 / 1.126 against E29's order-6 "
           "walk at 0 / 0.1 / 1 GAE; 1.505 / 1.167 / 1.026 against an equally cheap order-6 walk, the last within "
           "sampling noise). E18's ψ-arm distances to rho therefore lengthen by 1.63×, 1.25× and 1.13× and the "
           "modelled handover moves 2.8, 1.3 and 0.7 bits later. Independently replayed byte for byte from a fresh "
           "build (validator report: pass), but it compares rho walks only and has no index-calculus arm, so like "
           "E29 it cannot pass the validation gate (note §9.38 and §9.39).")
    v = k["e40"]
    bd = v["bands"]
    one = lambda x: f"{x:.4f}" if x < 10 else f"{x:,.0f}"
    rg = lambda r: one(r[0]) if one(r[0]) == one(r[1]) else f"{one(r[0])}–{one(r[1])}"
    e40 = ("Macaulay rows stored from their lead (E40, component speed-up of the chain solve's matrix build). "
           "Solver A builds every Macaulay row over all 448 columns, 176,064 cells per call, and 41.6 % of them lie "
           "left of each row's lead, where the echelon and the normal forms never read. Variant V stores each row "
           "from its lead on ({c} cells per call) with exactly A's arithmetic and pays {o} counted offset operations "
           "per call. Field multiplications are identical, so V equals A at 0 GAE; with the cell traffic priced at "
           "the band V is cheaper than A by {a1} at 0.1 GAE and {a2} at 1 GAE on all {n} rows, and cheaper than E25 "
           "at every weight. That is the registered weak rank (equal at 0, strictly ahead at 0.1 and 1); the size "
           "of the gain depends on pricing one cell at 0.1 or 1 GAE (at 0.01 GAE per cell it would be about 1.06×). "
           "It moves no row of tables A–C and no 0-GAE S value. Rho is ahead of every row at every weight: on the "
           "closest row V is {r0:,.0f}×, {r1:,.0f}× and {r2:,.0f}× the matched walk (iii), A {s0:,.0f}×, "
           "{s1:,.0f}× and {s2:,.0f}×. Class: engineering (a native-work constant), validated (independent "
           "rebuild and replay, 466 recomputed figures, gate valid; note §9.50 and §9.51)."
           ).format(c="–".join(f"{x:,.0f}" for x in v["cells_v"]), o="–".join(f"{x:,.0f}" for x in v["offset_ops"]),
                    a1=rg(bd["a_over_v"][1]) + "×", a2=rg(bd["a_over_v"][2]) + "×", n=v["rows"],
                    r0=bd["v_over_rho"][0][0], r1=bd["v_over_rho"][1][0], r2=bd["v_over_rho"][2][0],
                    s0=bd["a_over_rho"][0][0], s1=bd["a_over_rho"][1][0], s2=bd["a_over_rho"][2][0])
    e40_rows = [[label] + [rg(bd[key][i]) for i in range(3)] for label, key in (
        ("S_A / S_V", "a_over_v"), ("S_E25 / S_V", "e25_over_v"),
        ("S_A / S_V, lead scans priced (σ1)", "a_over_v_sigma1"),
        ("S_A / S_V, structural work priced (σ4)", "a_over_v_sigma4"),
        ("S_V / rho (distance remaining)", "v_over_rho"), ("S_A / rho", "a_over_rho"))]
    e41 = ("The order-24 shortfall was noise (E41, reference correction; not shown as a row). E34's apparent step "
           "shortfall of the order-24 walk is two sampling errors in opposite directions; on 512 fresh walks per arm "
           "both walks run at their ideal step count, and a 32-jump table fix is not resolved. Re-measured, the "
           "order-24 reference on E18's j = 0 curves is stronger than E34 reported: 1.761 / 1.418 / 1.275 against "
           "E29's order-6 walk and 1.696 / 1.320 / 1.162 against the cheap order-6 walk at 0 / 0.1 / 1 GAE (the "
           "band-ranked order-24 arm), so E18's ψ-row distances to rho lengthen by those factors; the GLS rows above "
           "are unchanged (order 24 does not apply there). Independently replayed byte for byte (validator report: "
           "pass, six errata), but like E34 it compares rho walks only and cannot pass the validation gate (note "
           "§9.52 and §9.53).")
    g39 = k["e39"]
    NM = {"chain-fifo": "F (first arrival)", "chain-static": "S (static order)", "chain-fifo-static": "H (F, else S)",
          "chain-sparsest-est": "B″ (E33)", "chain-lifo": "L (last arrival, negative control)",
          "chain-counted": "A", "macaulay": "E25"}
    e39_rows = [[NM[r["x"]], NM[r["reference"]]] + [rg(x) for x in r["ranges"]]
                + [r["order"].replace("X ", "") + f" ({'/'.join(str(n) for n in r['rows_x_ahead'])} of {r['rows']} rows ahead)"]
                for r in g39["ranks"] if r["x"] != "chain-sparsest-est" or r["reference"] == "chain-counted"]
    f_rho, a_rho = g39["rho"]["chain-fifo"], g39["rho"]["chain-counted"]
    e39 = ("Pivot rules F, S and H in the chain solve (E39, engineering of the echelon; third pre-registered "
           "confirmation). E31's ranked solver A orders each pivot bucket by a counted rule; F takes the first row to "
           "arrive (no selection work), S a fixed per-call order from each equation's support, H takes F where an "
           "untouched row exists and S otherwise. On fresh target streams over E25's 20 GLS rows and E24's 12 rows, "
           "each of F, S and H is ahead of A and of E25 at 0, 0.1 and 1 GAE on all 32 rows; against B″ the order is "
           "unresolved, and the negative-control rule L is behind A everywhere. E36 and E37 measured the same effect "
           "but voided the rank on a failed control, and E38 stopped at its pilot; E39 registered controls that touch "
           "rows the solve reads, and every gating control passed. The gain is in the solve's own multiplications "
           "(F: 1.46–1.54× fewer at 0 GAE) and shrinks to about 1.2 % at 1 GAE, where the Macaulay build dominates "
           "(E40 above attacks that part). Rho is ahead of every row at every weight: F is {f0} rho at 0 GAE and "
           "{f2} at 1 GAE across the rows, A {a0} and {a2}. Class: engineering, validated (independent rebuild and "
           "replay of 31 runs, 7,286 summary values recomputed, gate valid; six errata, none changing a verdict; note "
           "§9.48 and §9.49)."
           ).format(f0=rg(f_rho[0]) + "×", f2=rg(f_rho[2]) + "×", a0=rg(a_rho[0]) + "×", a2=rg(a_rho[2]) + "×")
    return {"e39": e39, "e39_head": ["rule X", "against", "0 GAE", "0.1 GAE", "1 GAE", "order across the band"],
            "e39_rows": e39_rows,
            "e32": e32, "e32_head": ["p", "log₂ n", "curves", "median D (0 GAE)", "median D (0.1)", "median D (1)",
                                     "D range (0 GAE)"],
            "e32_rows": e32_rows, "e33": e33,
            "e33_head": ["solver", "ratio", "0 GAE", "0.1 GAE", "1 GAE", "rank across the band"],
            "e33_rows": e33_rows, "e34": e34,
            "e40": e40, "e40_head": ["ratio (32 rows)", "0 GAE", "0.1 GAE", "1 GAE"], "e40_rows": e40_rows,
            "e41": e41}


STYLE = """
/* Layout: one reading column; the board and the step table are the page, everything else hangs off them. */
:root {
  --ground: #e7ebef; --surface: #fbfcfd; --sunk: #f0f3f6; --ink: #0e1922; --ink-2: #354855;
  --muted: #576976; --rule: #ccd5dc; --data: #1f6fd0; --data-soft: #d7e4f6; --bound: #b3372a;
  --bound-soft: #f3dcd8;
  --ph-precomputation: #b9c3cb; --ph-setup: #9aa7b1; --ph-constructions: #c4a35a; --ph-factor_base: #2f8f83; --ph-table: #6fb7a8;
  --ph-relations: #1f6fd0; --ph-linear_algebra: #8b5bc4; --ph-descent: #d0782f; --ph-verify: #4d5b66;
  --serif: "Newsreader", "Iowan Old Style", Georgia, serif;
  --sans: "IBM Plex Sans", system-ui, -apple-system, "Segoe UI", sans-serif;
  --mono: "IBM Plex Mono", ui-monospace, "SF Mono", Menlo, monospace;
}
@media (prefers-color-scheme: dark) { :root:not([data-theme="light"]) {
  --ground: #0d1318; --surface: #151d24; --sunk: #101820; --ink: #e3eaef; --ink-2: #b6c5cf;
  --muted: #8799a6; --rule: #25323a; --data: #4e92de; --data-soft: #1c2e42; --bound: #d9604e;
  --bound-soft: #38221f;
  --ph-precomputation: #3d4a54; --ph-setup: #6c7a85; --ph-constructions: #b8954a; --ph-factor_base: #3aa698; --ph-table: #7cc4b5;
  --ph-relations: #4e92de; --ph-linear_algebra: #a57ad8; --ph-descent: #e08c45; --ph-verify: #93a3ae;
  color-scheme: dark; } }
:root[data-theme="dark"] {
  --ground: #0d1318; --surface: #151d24; --sunk: #101820; --ink: #e3eaef; --ink-2: #b6c5cf;
  --muted: #8799a6; --rule: #25323a; --data: #4e92de; --data-soft: #1c2e42; --bound: #d9604e;
  --bound-soft: #38221f;
  --ph-precomputation: #3d4a54; --ph-setup: #6c7a85; --ph-constructions: #b8954a; --ph-factor_base: #3aa698; --ph-table: #7cc4b5;
  --ph-relations: #4e92de; --ph-linear_algebra: #a57ad8; --ph-descent: #e08c45; --ph-verify: #93a3ae;
  color-scheme: dark; }
* { box-sizing: border-box; }
body { margin: 0; padding-inline: 16px; padding-block: 36px 64px; background: var(--ground); color: var(--ink);
  font-family: var(--sans); font-size: 15px; line-height: 1.55; }
.wrap { max-width: 1080px; margin: 0 auto; display: flex; flex-direction: column; gap: 28px; }
header { display: flex; flex-direction: column; gap: 12px; }
.eyebrow { font-family: var(--mono); font-size: 11px; letter-spacing: .13em; text-transform: uppercase; color: var(--muted); }
h1 { font-family: var(--serif); font-weight: 500; font-size: clamp(30px, 5.2vw, 44px); line-height: 1.08; margin: 0; text-wrap: balance; }
h2 { font-family: var(--serif); font-weight: 500; font-size: 22px; margin: 0; text-wrap: balance; }
.verdict { font-family: var(--serif); font-size: clamp(17px, 2.2vw, 20px); line-height: 1.45; color: var(--ink-2); max-width: 64ch; margin: 0; }
.facts { display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 1px; background: var(--rule);
  border: 1px solid var(--rule); border-radius: 3px; overflow: hidden; }
.fact { background: var(--surface); padding: 14px 16px; display: flex; flex-direction: column; gap: 3px; min-width: 0; }
.fact dt { font-family: var(--mono); font-size: 10.5px; letter-spacing: .1em; text-transform: uppercase; color: var(--muted); }
.fact dd { margin: 0; font-family: var(--mono); font-size: 20px; font-weight: 500; font-variant-numeric: tabular-nums; }
.fact p { margin: 0; font-size: 12.5px; color: var(--muted); line-height: 1.4; overflow-wrap: anywhere; }
.panel { background: var(--surface); border: 1px solid var(--rule); border-radius: 4px; display: flex; flex-direction: column; gap: 12px; padding-block: 18px; }
.panel > * { padding-inline: 20px; }
.panel p { margin: 0; max-width: 72ch; color: var(--ink-2); font-size: 14px; }
.scroll { overflow-x: auto; padding-inline: 0; }
table { border-collapse: collapse; width: 100%; font-size: 13px; font-variant-numeric: tabular-nums; }
th, td { padding: 7px 10px; text-align: left; border-bottom: 1px solid var(--rule); vertical-align: top; }
th { font-family: var(--mono); font-size: 10.5px; font-weight: 500; letter-spacing: .06em; text-transform: uppercase; color: var(--muted); white-space: nowrap; }
td.n, th.n { text-align: right; white-space: nowrap; }
td.recipe { min-width: 210px; }
tr.lead td { background: var(--data-soft); }
code, .slug { font-family: var(--mono); font-size: 12px; }
.slug { white-space: nowrap; }
.chip { display: inline-block; font-family: var(--mono); font-size: 10px; letter-spacing: .08em; text-transform: uppercase;
  padding: 1px 6px; border: 1px solid var(--rule); border-radius: 2px; color: var(--ink-2); white-space: nowrap; }
.ratio { font-family: var(--mono); font-weight: 600; color: var(--bound); }
.bar { display: flex; height: 12px; min-width: 160px; border-radius: 2px; overflow: hidden; background: var(--sunk); }
.bar span { display: block; height: 100%; }
.legend { display: flex; flex-wrap: wrap; gap: 6px 16px; font-size: 12px; color: var(--ink-2); }
.legend i { display: inline-block; width: 10px; height: 10px; border-radius: 2px; margin-right: 6px; vertical-align: -1px; }
.muted { color: var(--muted); }
.defs { margin-block: 0; display: flex; flex-direction: column; gap: 6px; }
.defs div { display: grid; grid-template-columns: 84px 1fr; gap: 12px; }
.defs dt { font-family: var(--mono); font-size: 10.5px; letter-spacing: .08em; text-transform: uppercase; color: var(--muted); padding-top: 2px; }
.defs dd { margin: 0; font-size: 13px; color: var(--ink-2); max-width: 90ch; }
@media (max-width: 560px) { .defs div { grid-template-columns: 1fr; gap: 1px; } }
svg text { fill: var(--ink-2); font-family: var(--mono); font-size: 10px; }
svg .axis { stroke: var(--rule); }
svg .rho { stroke: var(--bound); stroke-width: 1.5; }
details summary { cursor: pointer; font-family: var(--mono); font-size: 12px; color: var(--data); }
details summary:focus-visible, a:focus-visible { outline: 2px solid var(--data); outline-offset: 2px; }
a { color: var(--data); }
footer { font-size: 12.5px; color: var(--muted); display: flex; flex-direction: column; gap: 6px; }
.site-nav { display: flex; flex-wrap: wrap; gap: 4px 18px; padding-block: 2px 10px; border-bottom: 1px solid var(--rule);
  font-family: var(--mono); font-size: 12px; letter-spacing: .02em; }
.site-nav a { color: var(--ink-2); text-decoration: none; padding-block: 4px; }
.site-nav a:hover { color: var(--data); }
.site-nav a[aria-current="page"] { color: var(--ink); border-bottom: 2px solid var(--data); }
footer p { margin: 0; max-width: 90ch; }
"""


def phase_bar(ph: dict, s: float) -> str:
    segs = []
    for pid, name, _ in PHASES:
        v = ph.get(pid)
        if not v:
            continue
        pct = 100 * v / s
        segs.append(f'<span style="width:{pct:.2f}%;background:var(--ph-{pid})" '
                    f'title="{esc(name)}: {pct:.1f}%"></span>')
    return f'<div class="bar" role="img" aria-label="phase shares">{"".join(segs)}</div>'


def ratio_chart(board: list[dict]) -> str:
    """Each curve's best recipe on a log axis of ratio to its reference."""
    W, H, left, right = 980, 60 + 26 * 3, 150, 20
    lo, hi = 0.0, 3.0   # log10 of 1x .. 1000x
    x = lambda r: left + (math.log10(r) - lo) / (hi - lo) * (W - left - right)  # noqa: E731
    out = [f'<svg viewBox="0 0 {W} {H}" width="100%" role="img" '
           f'aria-label="Ratio to reference per curve, log scale" style="min-width:640px">']
    for t in (1, 3, 10, 30, 100, 300, 1000):
        out.append(f'<line class="axis" x1="{x(t):.1f}" y1="18" x2="{x(t):.1f}" y2="{H - 18}"/>'
                   f'<text x="{x(t):.1f}" y="{H - 4}" text-anchor="middle">{t}×</text>')
    out.append(f'<line class="rho" x1="{x(1):.1f}" y1="14" x2="{x(1):.1f}" y2="{H - 18}"/>'
               f'<text x="{x(1) + 4:.1f}" y="12">reference = 1×</text>')
    for i, regime in enumerate(("koblitz", "prime", "char2")):
        y = 36 + i * 26
        out.append(f'<text x="0" y="{y + 4}">{esc(REGIME_NAME[regime])} ({FAMILY_OF[regime]})</text>')
        for r in (r for r in board if r["regime"] == regime):
            v = r["best"]["ratio_rho"]
            out.append(f'<circle cx="{x(v):.1f}" cy="{y}" r="5" fill="var(--data)" fill-opacity=".55" '
                       f'stroke="var(--data)"><title>{esc(r["slug"])}: {times(v)} at 2^{r["log2_r"]:.1f}</title></circle>')
    out.append("</svg>")
    return "".join(out)


def page(doc: dict, standalone: bool) -> str:
    board = doc["board"]
    L = doc["leaders"]
    by_regime = {g: sorted((r for r in board if r["regime"] == g), key=lambda r: r["best"]["ratio_rho"])
                 for g in ("koblitz", "prime", "char2", "koblitz_batch")}
    head = ('<title>Index Calculus Leaderboard</title>\n'
            '<link rel="preconnect" href="https://fonts.googleapis.com">\n'
            '<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>\n'
            '<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Newsreader:opsz,wght@6..72,400;6..72,500'
            '&family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500;600&display=swap">\n'
            f"<style>{STYLE}</style>\n"
            '<link rel="stylesheet" href="ic-leaderboard/layout.css">\n'
            '<script src="ic-leaderboard/layout.js" defer></script>\n')
    P = []
    K1 = L["koblitz"]
    kob_rows = by_regime["koblitz"]
    online_lo = min(r["best"]["online_speedup"] for r in kob_rows)
    online_hi = max(r["best"]["online_speedup"] for r in kob_rows)
    cold = [r["best"]["ratio_rho"] for r in kob_rows if not r["best"]["construction_artefact"]]
    model = [r["best"]["ic_online_over_precomputation_model"] for r in kob_rows]
    site = "https://isogeny-labs.github.io/crypto/"
    nav = [("Overview", site), ("Scoreboard", site + "scoreboard/"),
           ("Leaderboard", None), ("Where things stand", site + "scoreboard/ic-current-state.html"),
           ("Algorithm lab", site + "scoreboard/algorithm-lab.html"), ("Campaign status", site + "status/"),
           ("Repository", "https://github.com/aburan28/crypto")]
    P.append('<div class="wrap"><nav class="site-nav" aria-label="Site">' + "".join(
        f'<a href="#board" aria-current="page">{esc(t)}</a>' if u is None else f'<a href="{esc(u)}">{esc(t)}</a>'
        for t, u in nav) + '</nav>')
    P.append('<header>'
             '<span class="eyebrow">ECDLP · index calculus · whole pipeline · accounting view, no new measurement</span>'
             '<h1>Index Calculus Leaderboard</h1>'
             '<p class="verdict">Every curve in this ranked frozen evidence subset, with the lowest cold '
             'one-target index-calculus recipe on it, against Pollard rho on the same curve and point. '
             'Later studies remain visible in the progress timeline. <strong>The units '
             'differ between the three tables below, and so do the references and the floors: S and the ratios '
             'are comparable inside a table and nowhere else.</strong> <strong>Cold, set-up included, no row '
             'of tables A–C is below its reference.</strong> The GHS-weak section below is a special '
             'family outside those tables with a different matched-rho result. On one unseen point of a '
             'Koblitz curve (table A), cold IC is '
             f'{g3(min(cold))}–{g3(max(cold))}× slower. Its archived {g3(online_lo)}–{g3(online_hi)}× '
             'online-only ratios compare IC after reusable set-up with rho as built, without an equal-advice '
             'control. They are phase diagnostics, not an online speedup claim; later '
             'retained-setup claims were superseded by equal-advice rho controls. The frozen generic-walk '
             f'model is {g3(min(model))}–{g3(max(model))}× faster online with the same precomputation. '
             'Prime and random-binary curves (table B), '
             f'one target each: {times(L["prime"]["ratio_rho"])} to {times(L["prime"]["largest"]["ratio_rho"])} and '
             f'{times(L["char2"]["ratio_rho"])} to {times(L["char2"]["largest"]["ratio_rho"])}.</p>'
             '<dl class="facts">')
    def unit_ref(code: str) -> str:
        f = doc["families"][code]
        return f'<br>× {esc(f["ref_short"])}, in {esc(f["unit_short"])} (table {code})'

    P.append(f'<div class="fact"><dt>Koblitz · one point, cold</dt><dd>{times(K1["ratio_rho"])}</dd>'
             f'<p>at log₂ r = {K1["log2_r"]:.1f}, <span class="slug">{esc(K1["slug"])}</span>; '
             f'archived online-only ratio {times(K1["online_speedup"])} against rho as built, without '
             f'equal-advice control; largest size {times(K1["largest"]["ratio_rho"])} cold'
             f'{unit_ref("A")}</p></div>')
    for g in ("prime", "char2"):
        ld = L[g]
        big = ld["largest"]
        P.append(f'<div class="fact"><dt>Closest · {esc(REGIME_NAME[g])}</dt><dd>{times(ld["ratio_rho"])}</dd>'
                 f'<p>at log₂ r = {ld["log2_r"]:.1f}, <span class="slug">{esc(ld["slug"])}</span>; '
                 f'at the largest size, log₂ r = {big["log2_r"]:.1f}: {times(big["ratio_rho"])}'
                 f'{unit_ref("B")}</p></div>')
    P.append(f'<div class="fact"><dt>Curves</dt><dd>{len({r["slug"] for r in board})} priced</dd>'
             f'<p>of {len(doc["roster"])} named in the repository; every one by its ICV1 slug</p></div></dl></header>')
    basis = doc["n83_basis_setup_diagnostic"]
    P.append('<section class="panel" id="n83-basis-setup-diagnostic"><h2>Bounded degree-83 basis/setup · measured2026-10-15 <span class="chip">engineering diagnostic</span></h2><p>Training-selected C3 prefix1271dense. Native complete-process cold comparison,8 matched target blocks. No ranked/ledger promotion.</p><div class="scroll"><table><thead><tr><th>Cold comparison</th><th>Mean cost ratio</th><th>Conditional95% interval</th></tr></thead><tbody>')
    for key, label in (("selected_over_rho", "C3/rho"), ("control_over_rho", "K600/rho"), ("selected_over_control", "C3/K600")):
        row = basis["cold"][key]
        P.append(f'<tr><td>{label}</td><td>{row["mean_cost_ratio"]:.9f}</td><td>[{row["conditional_95_percent_interval"][0]:.9f}, {row["conditional_95_percent_interval"][1]:.9f}]</td></tr>')
    P.append('</tbody></table></div><p>' + esc(basis["limits"]) + '</p><p>' + gh(basis["source"], "Native final evidence") + ' · ' + gh(basis["cold_source"], "Native cold statistics") + '</p></section>')
    matched = doc["n83_matched_process_diagnostic"]
    P.append('<section class="panel" id="n83-matched-process-diagnostic">'
             '<h2>Matched legacy degree-83 local process diagnostic · measured 2026-10-14 '
             '<span class="chip">accounting</span></h2>'
             f'<p><code>{esc(matched["curve"])}</code>. Native IC/rho costs; below 1 favors IC. '
             'Outside the ranked tables: S, floor and admitted-best fields remain unset.</p>'
             '<div class="scroll"><table><thead><tr><th>Workload</th><th>Mean IC seconds</th>'
             '<th>Mean rho seconds</th><th>Native IC/rho [95%]</th></tr></thead><tbody>')
    for label, key in (("8 actual cold singleton pairs", "cold"),
                       ("3 actual shared-setup pairs, 32 targets each", "batch"),
                       ("32 target online means, 3 repeats; secondary", "online")):
        row = matched[key]
        P.append(f'<tr><td>{esc(label)}</td><td>{row["arithmetic_mean_ic_s"]:.6f}</td>'
                 f'<td>{row["arithmetic_mean_rho_s"]:.6f}</td><td>{row["ic_over_rho"]:.6f} '
                 f'[{row["interval_95"][0]:.6f}, {row["interval_95"][1]:.6f}]</td></tr>')
    P.append('</tbody></table></div><p>32 processes, 218 independently replayed scalar answers, '
             '104 IC witnesses and five exact-work A/A pairs; no failed or omitted cases.</p>'
             f'<p>{esc(matched["limits"])} {gh(matched["source"], "Native statistics")} · '
             f'{gh(matched["replay_source"], "Independent replay")} · '
             f'{gh(matched["presentation_source"], "Native phases and resource records")}.</p></section>')
    P.append(f'<section class="panel" id="lookup"><h2>Find a curve, base, and rho gap</h2>'
             '<p><a href="#board">Browse the ranked curve tables</a> or '
             f'<a href="{site}browser/#curves">search every registered curve</a>. Each ranked row names '
             'the lowest cold one-target recipe in this ranked subset, its factor-base size and source, and its '
             '<strong>IC / matched rho cost ratio</strong>. <strong>1.0× is parity</strong>; above 1.0× '
             'means IC costs more. Counted total work appears as 2<sup>x</sup> GAE for the prime and '
             'random-binary ladder. Koblitz rows have a different timing unit; their counted operation '
             'total is unavailable, so the operation cells are blank. Historical 32-target batch rows '
             'remain diagnostics.</p></section>')
    P.append('<section class="panel" id="progress"><h2>Progress over time</h2>'
             f'<p>The <a href="{site}scoreboard/#lab-progress">full progress chart</a> uses the '
             'canonical merge-date timeline. These cold one-target points span different curves and '
             'cost units; read the reference quality and source before treating a move as progress. '
             f'Frozen data: {gh(doc["progress"]["source"], "progress-timeline.json")} '
             f'(updated {esc(doc["progress"]["updated"])}). The horizontal boundary is IC / rho = 1.0×.</p>'
             '<div class="scroll"><table><thead><tr><th>Landed</th><th>Result</th>'
             '<th class="n">IC / rho</th><th>Reference</th><th>Unit / status</th></tr></thead><tbody>')
    for point in doc["progress"]["points"]:
        P.append(f'<tr><td>{esc(point["date"])}</td>'
                 f'<td><a href="{esc(point["source"])}">{esc(point["label"])}</a></td>'
                 f'<td class="n"><span class="ratio">{times(point["value"])}</span></td>'
                 f'<td>{esc(point["reference"])}</td>'
                 f'<td>{esc(point.get("unit") or "source-specific; see result")}</td></tr>')
    P.append('</tbody></table></div></section>')
    pilot = doc["native_tournament_pilot"]
    pilot_rows = pilot["rows"]
    confirmed = [r for r in pilot_rows if r["stage"] == "confirmation" and r["arm"] == "batch16"]
    before = {r["cell"]: r for r in pilot_rows if r["stage"] == "confirmation" and r["arm"] == "incumbent"}
    paired = pilot["decision"]["winner_over_rho"]["confirmation"]["per_cell"]
    saved = pilot["decision"]["confirmation"]["per_cell"]
    repo_link = "https://github.com/isogeny-labs/crypto/blob/main/"
    P.append('<section class="panel" id="native-tournament-round-0026"><h2>Native tournament round 0026 · every recipe and curve</h2>'
             '<p>The selected <code>batch16</code> configuration reduces complete cold instruction cost '
             'against the same-fixture incumbent. Its matched worker rho remains cheaper on all five '
             'curves. This panel has its own Valgrind Ir unit and is outside the GAE-ranked tables. '
             '<strong>1.0× IC/rho is parity.</strong> Guest instruction counts have no measured '
             'curve-addition conversion. The factor base was fixed between paired arms; this round '
             'does not choose a different base. The rank floor is the weak Ir ≥ K, and no scaling '
             'exponent was promoted. Hosted wall times lack isolation receipts; the native wall '
             'condition is unqualified and promotion awaits an isolated new round.</p>'
             f'<p><a href="{esc(repo_link + pilot["report"])}">Full result</a> · '
             f'<a href="{esc(repo_link + pilot["source"])}">Frozen per-cell data</a> · '
             f'{pilot["audit"]["trial_receipts"]:,} native-audited trial receipts.</p>'
             '<div class="scroll"><table><caption>Confirmation, one public target per cold job. '
             'Was = incumbent on the same targets; B = verified signed factor-base size. '
             'Ratios are native paired decision values.</caption>'
             '<thead><tr><th>ICV1 curve</th><th>B</th><th>Was: incumbent</th>'
             '<th>batch16</th><th>S (Ir/√r)</th><th>IC/incumbent</th><th>IC/rho</th><th>Verified</th>'
             '</tr></thead><tbody>')
    for r in confirmed:
        P.append(f'<tr><td><code>{esc(r["curve_slug"])}</code></td>'
                 f'<td>{r["signed_base_sizes"][0]}</td>'
                 f'<td>2<sup>{before[r["cell"]]["log2_mean_ir"]:.2f}</sup> Ir</td>'
                 f'<td>2<sup>{r["log2_mean_ir"]:.2f}</sup> Ir</td>'
                 f'<td>{r["mean_s_ir_per_sqrt_r"]:,.0f}</td>'
                 f'<td>{saved[r["cell"]]:.3f}×</td><td>{paired[r["cell"]]:.3f}×</td>'
                 f'<td>{r["verified"]}/{r["verified"]}</td></tr>')
    P.append('</tbody></table></div><div class="scroll"><table>'
             '<caption>All smoke recipes, each with 12 verified jobs. Ratios are per-cell mean Ir '
             'quotients, not pooled paired intervals.</caption>'
             '<thead><tr><th>ICV1 curve</th><th>Arm</th><th>2^x Ir</th>'
             '<th>Ir/incumbent</th><th>Ir/rho</th><th>Verified</th></tr></thead><tbody>')
    for r in pilot_rows:
        if r["stage"] == "smoke":
            P.append(f'<tr><td><code>{esc(r["curve_slug"])}</code></td>'
                     f'<td><code>{esc(r["arm"])}</code></td>'
                     f'<td>2<sup>{r["log2_mean_ir"]:.2f}</sup> Ir</td>'
                     f'<td>{r["ratio_to_incumbent_mean_ir"]:.3f}×</td>'
                     f'<td>{r["ratio_to_rho_mean_ir"]:.3f}×</td>'
                     f'<td>{r["verified"]}/{r["verified"]}</td></tr>')
    center = next(r for r in confirmed if r["cell"] == "n19a0")
    prior = before["n19a0"]
    P.append('</tbody></table></div>'
             f'<p>On <code>{esc(center["curve_slug"])}</code>, factor-base/table setup is '
             f'{center["phase_mean_ir"]["factor_base_and_tables"] / 1e6:.3f} million Ir in both '
             'arms. Collection and decomposition fall from '
             f'{prior["phase_mean_ir"]["collection_and_decomposition"] / 1e6:.3f} to '
             f'{center["phase_mean_ir"]["collection_and_decomposition"] / 1e6:.3f} million Ir; '
             'verification/filtering/linear algebra fall from '
             f'{prior["phase_mean_ir"]["verify_filter_and_linear_algebra"] / 1e6:.3f} to '
             f'{center["phase_mean_ir"]["verify_filter_and_linear_algebra"] / 1e6:.3f} million Ir. '
             'PDP and linear algebra are grouped with neighboring work by the worker, so their '
             'individual slopes remain unset. This constant change does not discharge m=83.</p></section>')
    audit = doc["latest_frontier_audit"]
    acold = audit["cold"]
    admitted = audit["admitted_online"]
    exploratory = audit["exploratory_online"]
    replay = audit["replay_block"]
    rho = audit["rho_optimization"]
    P.append(f'<section class="panel" id="frontier-audit"><h2>Frontier audit and subsequent corrections · '
             f'implementation result {esc(audit["date"])} <span class="chip">accounting</span></h2>'
             '<p>The standing rho implementation improved while its mathematical work and every ranked IC '
             'row stayed fixed. Cold, retained-setup online, exploratory and failed-replay evidence remain separate.</p>'
             '<div class="scroll"><table><thead><tr><th>Boundary</th><th>Observed result</th>'
             '<th>Leaderboard treatment</th></tr></thead><tbody>'
             '<tr><td>Standing strong-rho implementation</td>'
             f'<td>complete-solve Callgrind: optimized / archived baseline '
             f'{rho["optimized_over_archived_baseline"]:.6f}× and optimized / same-binary legacy '
             f'{rho["optimized_over_same_binary_legacy"]:.6f}×; GAE {rho["ops_ratio"]:.3f} '
             f'[{rho["ops_ci95"][0]:.3f}, {rho["ops_ci95"][1]:.3f}] over {rho["ops_pairs"]} pairs; '
             f'{rho["replays_identical"]}/{rho["measured_replays"]} measured replays identical</td>'
             f'<td>Implementation win; operation boundary unchanged. Native wall remained '
             f'{esc(rho["wall_level"])} and is not admitted</td></tr>'
             '<tr><td>Canonical medium-tier Koblitz cold operations</td>'
             f'<td><code>{esc(acold["method"])}</code> / <code>{esc(acold["bound_id"])}</code>: '
             f'{acold["ops_over_floor"]:.3f}× floor [{acold["ops_ci95"][0]:.3f}, '
             f'{acold["ops_ci95"][1]:.3f}], {acold["runs"]} runs at {acold["sizes"]} sizes</td>'
             '<td>Standing rho boundary; not an IC row</td></tr>'
             f'<tr><td>Retained-setup online · <code>{esc(admitted["label"])}</code></td>'
             f'<td><s>rho/IC {admitted["rho_over_ic"]:.1f}× [{admitted["ci95"][0]:.1f}, '
             f'{admitted["ci95"][1]:.1f}], {admitted["targets"]} unseen targets; about '
             f'{admitted["setup_seconds_approx"]:.0f} s setup excluded</s></td>'
             f'<td><b>Superseded</b> (rho had an empty table); not an improvement. {esc(admitted["correction"])}</td></tr>'
             f'<tr><td>Retained-setup online · <code>{esc(exploratory["label"])}</code></td>'
             f'<td><s>rho/IC {exploratory["rho_over_ic"]:.6f}× on {exploratory["targets"]} public point; '
             f'complete IC process {exploratory["complete_process_seconds"]:.3f} s</s></td>'
             f'<td><b>Superseded</b> (rho had an empty table); not an improvement. {esc(exploratory["correction"])}</td></tr>'
             f'<tr><td>Current-binary root-finder replay-all</td><td>current main (2026-10-19): '
             f'{replay["current"]["identical"]}/{replay["current"]["total"]} identical; '
             f'{replay["current"]["failures"]} mismatches across all four IC arms; the 2026-10-13 receipt '
             f'recorded {replay["identical"]}/{replay["total"]} with {replay["failures"]} inherited-F4 mismatches</td>'
             '<td><b>Open regression</b> under investigation (sweep D, PR #2290); root-finder rows are not '
             f'claimed to pass; affected stage counters blocked from promotion. {esc(replay["current"]["correction"])}</td></tr>'
             '</tbody></table></div>'
             f'<p>{esc(audit["reason"])} {gh(audit["source"], "Latest result data")} · '
             f'{gh(audit["previous_source"], "prior full synthesis")}.</p></section>')
    lz = doc["lazy_members_component"]
    P.append('<section class="panel" id="lazy-orbit-members"><h2>Component improvement · lazy orbit-member '
             'index <span class="chip">engineering</span></h2>'
             '<p>The Frobenius-folded pair table no longer names <code>σ^t(P_i)</code> for every base point at '
             'build; a hitting probe names its two summands when it happens. Same table, relations, rank and '
             'recovered logarithm (856/856 run pairs identical). It moves no row of tables A–C. '
             f'{esc(lz["unit"])}; below 1 the numerator is cheaper.</p>'
             '<div class="scroll"><table><thead><tr><th>Curve</th><th>log₂ r</th><th>eager ÷ lazy</th>'
             '<th>eager ÷ rho-strong (was)</th><th>lazy ÷ rho-strong (now)</th></tr></thead><tbody>')
    for r in lz["rows"]:
        def ci(x):
            return f'{x["ratio"]:.3f} [{x["ci95"][0]:.3f}, {x["ci95"][1]:.3f}]'
        P.append(f'<tr><td><code>{esc(r["curve"])}</code></td><td>{r["log2_r"]:.1f}</td>'
                 f'<td><b>{ci(r["eager_over_lazy"])}</b></td><td>{ci(r["eager_over_rho_strong"])}</td>'
                 f'<td>{ci(r["lazy_over_rho_strong"])}</td></tr>')
    P.append('</tbody></table></div>'
             f'<p>{gh(lz["report"], "Report")} · {gh(lz["study"], "study")} · {gh(lz["source"], "data")}. '
             'Distance to rho is reported, not a gate; no ranking against rho is claimed.</p>'
             f'<p class="muted">{esc(lz["validation"])}</p></section>')
    go = doc["generator_orbit_component"]

    def gci(x):
        return f'{x["ratio"]:.3f} [{x["ci95"][0]:.3f}, {x["ci95"][1]:.3f}]'

    def gband(b):
        return " / ".join(f"{v:.3f}" for v in b)
    P.append('<section class="panel" id="generator-orbit"><h2>Component improvement · orbit-layout table and '
             'generator-orbit base <span class="chip">engineering</span></h2>'
             '<p>Against the lazy orbit IC: <code>mitm-frobenius-layout-counted</code> names a hit\'s Frobenius '
             'images by index and adds each orbit\'s own pairs once per rotation class (same relations, 960/960 '
             'run pairs); <code>generator_orbit=1</code> makes column 0 the orbit of G (known logarithm) and '
             '<code>stride-generator</code> draws Q + [k]G with no scalar multiplication. '
             f'{esc(go["unit"])}; above 1 the second-named arm is cheaper. Band: mean S at w = 0 / 0.1 / 1.</p>'
             '<div class="scroll"><table><thead><tr><th>Curve</th><th>log₂ r</th><th>c</th><th>lazy ÷ layout</th>'
             '<th>lazy ÷ gen-layout (net)</th><th>gen-layout ÷ rho-frob</th><th>band S gen-layout</th>'
             '<th>band S rho-frob</th></tr></thead><tbody>')
    for r in go["rows"]:
        P.append(f'<tr><td><code>{esc(r["curve"])}</code></td><td>{r["log2_r"]:.1f}</td><td>{r["columns"]}</td>'
                 f'<td>{gci(r["lazy_over_layout"])}</td><td><b>{gci(r["lazy_over_gen"])}</b></td>'
                 f'<td>{gci(r["gen_over_rho_frob"])}</td><td>{gband(r["band_gen"])}</td>'
                 f'<td>{gband(r["band_rho_frob"])}</td></tr>')
    P.append('</tbody></table></div>'
             f'<p>{gh(go["report"], "Report")} · {gh(go["study"], "study")} · {gh(go["source"], "data")}. '
             'At n = 29 (c = 1) the IC arm is below rho-frob at every band weight; at one column the pipeline '
             'is a Frobenius-folded baby-step giant-step and the crossing rests on rho-frob\'s fixed set-up at '
             'log₂ r = 15.4, so it is not “faster than rho”: the gap grows with r. At n = 19 no pinned '
             'calibration row exists and the band does not re-price the IC natives.</p>'
             f'<p class="muted">{esc(go["validation"])}</p></section>')
    c2 = doc["lazy_columns2_component"]
    P.append('<section class="panel" id="lazy-columns2"><h2>Component tuning · two orbit columns under the '
             'lazy oracle <span class="chip">engineering</span></h2>'
             '<p>Is <code>columns = 2</code> cheaper than the column count frozen on 2026-10-14 now that '
             'the member-index set-up is gone? One cell of five: cheaper at n17 a1, dearer at the other '
             'four, so the frozen counts stay the better choice on four of five curves. The n17 gain is a '
             'tuning result on these seeds and needs fresh seeds before it is a rule. It moves no row of '
             f'tables A–C. {esc(c2["unit"])}; below 1 the numerator is cheaper.</p>'
             '<div class="scroll"><table><thead><tr><th>Curve</th><th>log₂ r</th><th>frozen c</th>'
             '<th>frozen ÷ c=2</th><th>frozen ÷ rho-strong</th><th>c=2 ÷ rho-strong</th>'
             '<th>frozen ÷ rho-frob</th><th>c=2 ÷ rho-frob</th></tr></thead><tbody>')
    for r in c2["rows"]:
        def ci(x):
            return f'{x["ratio"]:.3f} [{x["ci95"][0]:.3f}, {x["ci95"][1]:.3f}]'
        P.append(f'<tr><td><code>{esc(r["curve"])}</code></td><td>{r["log2_r"]:.1f}</td><td>{r["frozen_c"]}</td>'
                 f'<td><b>{ci(r["frozen_over_c2"])}</b></td><td>{ci(r["frozen_over_rho_strong"])}</td>'
                 f'<td>{ci(r["c2_over_rho_strong"])}</td><td>{ci(r["frozen_over_rho_frob"])}</td>'
                 f'<td>{ci(r["c2_over_rho_frob"])}</td></tr>')
    P.append('</tbody></table></div>'
             f'<p>{gh(c2["report"], "Report")} · {gh(c2["study"], "study")} · {gh(c2["source"], "data")}. '
             'Distance to rho is reported, not a gate; no ranking against rho is claimed (§5a band not '
             'applied).</p>'
             f'<p class="muted">{esc(c2["validation"])}</p></section>')
    cw = doc["ic_cover_weakclass_component"]
    P.append('<section class="panel" id="ic-cover-weakclass-hilbert"><h2>Component improvement · Hilbert early '
             'stop in the Joux–Vitse cover IC <span class="chip">engineering</span></h2>'
             '<p>On the weak class (<code>jv_cover --exp dlp</code>, six-quadric cover over <code>F<sub>p</sub></code>, '
             'p = 53–503), the Hilbert stop certifies the leading forms are a regular sequence and drops every '
             'pending F4 pair the complete intersection\'s Hilbert function proves reduces to zero; the reduced '
             'basis is unchanged. The baseline arm reproduces the recorded S; every cell has equal residuals, '
             'relations, decompositions and relation digest, every logarithm is verified, and A/A is 1.000. The '
             'as-found form (B0) is a relabelling: S fell 2.53–2.64× while the emitted native-ops counter rose '
             f'8.3–8.5×. Counted F<sub>p</sub> multiplications only ({esc(cw["unit"])}), a lower bound: the F4 '
             'driver\'s pair selection, matrix assembly and table lookups are unpriced, and the IC side\'s unpriced '
             'work is not emitted. These curves have no row in tables A–C. '
             f'The log–log slope of S/rho over p is {cw["slope"]:.2f} (full F4) and {cw["slope_engineer"]:.2f} '
             '(Hilbert arm). S/rho uses the negation-map reference added for validation; distance remaining, not a '
             'gate, and no cross-method rank is claimed.</p>'
             '<div class="scroll"><table><thead><tr><th>p</th><th>cells</th><th>S before → after</th>'
             '<th>S<sub>A</sub>/S<sub>B</sub></th><th>IC ÷ rho-neg after (w = 0 / 0.1 / 1)</th>'
             '<th>IC ÷ rho-neg before</th></tr></thead><tbody>')
    for r in cw["rows"]:
        band = " / ".join(f"{x:.1f}" for x in r["after"])
        before = " / ".join(f"{x:.1f}" for x in r["before"])
        P.append(f'<tr><td>{r["p"]}</td><td>{r["cells"]}</td><td>{r["base"]:.4g} → {r["lever"]:.4g}</td>'
                 f'<td><b>{r["ratio"]:.3f}</b> [{r["ratio_min"]:.3f}, {r["ratio_max"]:.3f}]</td>'
                 f'<td>{band}</td><td>{before}</td></tr>')
    P.append('</tbody></table></div>'
             f'<p>{gh(cw["report"], "Report")} · {gh(cw["study"], "study")} · {gh(cw["source"], "data")}.</p>'
             f'<p class="muted">{esc(cw["validation"])}</p></section>')
    js = doc["jv_sieve_line_vs_rho_component"]
    P.append('<section class="panel" id="jv-sieve-line-vs-rho"><h2>Joux–Vitse cover sieve vs matched negation rho '
             '<span class="chip">weak class only</span></h2>'
             '<p>Curves over F<sub>p⁶</sub> with full rational 2-torsion whose class has a genus-3 cover over '
             'F<sub>p²</sub> (never prime order). Arms P, H and U, 8 instances per prime, against a negation-map rho '
             f'on the same instances in the same binary. Per-prime reference; {esc(js["unit"])}. Layer-A band: every '
             f'unemitted cover F<sub>p</sub> operation is also priced as native. {esc(js["walk_note"])}</p><div class="scroll"><table><thead><tr><th>arm</th><th>scope</th>'
             '<th>IC ÷ rho, U2 [95%]</th><th>layer-A band (w = 0 / 0.1 / 1)</th><th>below across band</th>'
             '</tr></thead><tbody>')
    for r in js["rows"]:
        P.append(f'<tr><td>{r["arm"]}</td><td>{esc(r["scope"])}</td><td><b>{r["s"]:.4f}</b> '
                 f'[{r["lo"]:.4f}, {r["hi"]:.4f}]</td><td>' + " / ".join(f"{x:.3f}" for x in r["band"])
                 + f'</td><td>{"yes" if r["below"] else "no"}</td></tr>')
    P.append('</tbody></table></div>'
             f'<p>{gh(js["report"], "Report")} · {gh(js["study"], "study")} · {gh(js["source"], "data")}.</p>'
             f'<p class="muted">{esc(js["validation"])}</p></section>')
    kp = doc["k1_pt_lgrow_component"]
    kt = k1_pt_lgrow_text(kp)
    P.append('<section class="panel" id="k1-pair-table-lgrow"><h2>K1 Koblitz, one target, ecbench counted GAE: '
             'pair-table factor base sized for n <span class="chip">outside tables A–C</span> '
             '<span class="chip">engineering</span></h2>'
             f'<p>{esc(kt["intro"])}</p><div class="scroll"><table><thead><tr><th>Curve</th><th>n</th><th>r</th>'
             '<th>Recipe</th><th>Gap to rho, bits (w = 0 / 0.1 / 1) [95%]</th><th>Before: dimension 7</th>'
             '<th>Improvement, bits [95%]</th><th>S, IC (w = 0 / 0.1 / 1)</th><th>S, rho (w = 0 / 0.1 / 1)</th>'
             '<th>bitop/v1 gap</th>'
             '<th>Targets × rounds</th></tr></thead><tbody>')
    for c in kt["cells"]:
        P.append(f'<tr><td><code>{esc(c["slug"])}</code></td><td>{c["n"]}</td><td>{esc(c["r"])}</td>'
                 f'<td><code>{esc(c["recipe"])}</code></td><td><b>{c["gap"]}</b> {c["gap_ci"]}</td>'
                 f'<td>{c["before"]}</td><td>{c["delta"]} {c["delta_ci"]}</td><td>{c["s"]}</td><td>{c["s_rho"]}</td>'
                 f'<td>{esc(c["bitop"])}</td><td>{c["targets"]}</td></tr>')
    P.append('</tbody></table></div><ul>' + "".join(f"<li>{esc(x)}</li>" for x in kt["caveats"]) + '</ul>'
             f'<p>{gh(kp["report"], "Report")} · {gh(kp["study"], "study")} · {gh(kp["source"], "data")}. '
             f'{esc(kt["provenance"])}</p>'
             f'<p class="muted">{esc(kp["validation"])}</p></section>')
    d4 = doc["d4_char2_frob_roots_component"]
    P.append('<section class="panel" id="d4-char2-frob-roots"><h2>Component improvement · Frobenius-semilinear '
             'root finding, char-2 D₄ <span class="chip">engineering</span></h2>'
             '<p>On the k = 4 characteristic-2 ladder, each squaring modulo h in the F<sub>q</sub> root finding is '
             'done as Σ a<sub>i</sub>²X<sup>2i</sup> with a per-modulus table instead of a generic product and '
             'reduction (<code>frob_roots=1</code>). Same trials, relations and logarithms; every executed '
             'multiplication is still counted. These curves have no row in tables A–C. '
             f'{esc(d4["unit"])}; IC S counts F<sub>q</sub> multiplications only (the eigen step\'s XOR and table-lookup work is not emitted), so it is a lower bound; '
             f'only rho is repriced across the §5a band, and whether the gain survives pricing that work is unverified.</p>'
             '<div class="scroll"><table><thead><tr><th>Curve</th><th>Target</th><th>S before → after</th>'
             '<th>after ÷ before</th><th>IC ÷ rho-neg before → after (w = 0 / 0.1 / 1)</th></tr></thead><tbody>')
    for r in d4["rows"]:
        band = " / ".join(f"{b:.2f} → {a:.2f}" for b, a in zip(r["base_over_rho"], r["lever_over_rho"]))
        P.append(f'<tr><td>m = {r["m"]}</td><td>{r["target"]}</td><td>{r["base"]:.4g} → {r["lever"]:.4g}</td>'
                 f'<td><b>{r["ratio"]:.4f}</b></td><td>{band}</td></tr>')
    pr = "; ".join(f"m = {m}: {p['ratio']:.4f} [{p['ci95'][0]:.4f}, {p['ci95'][1]:.4f}] over {p['pairs']} pair(s)"
                   for m, p in sorted(d4["paired"].items()))
    P.append('</tbody></table></div>'
             f'<p>Paired lever ÷ base (ecbench compare): {esc(pr)}. Rho stays ahead at every weight; the IC ÷ rho '
             'column is the distance remaining, not a gate.</p>'
             f'<p>{gh(d4["report"], "Report")} · {gh(d4["study"], "study")} · {gh(d4["source"], "data")}.</p>'
             f'<p class="muted">{esc(d4["validation"])}</p></section>')
    d = doc["bounded_diagnostics"][0]
    P.append(f'<section class="card" id="bounded-n37-diagnostic"><h2>New n37 counted diagnostic, outside the priced tables</h2>'
             f'<p>On <code>{esc(d["curve"])}</code>, shared-rank K16 has {d["usable_points"]:,} actual usable '
             f'points and {d["folded_columns"]} folded columns. In {d["measured_runs"]} verified '
             f'one-target runs, mean cold counted S is {d["mean_cold_s_lower_bound"]:.3f} as a lower '
             f'bound; its counted IC/rho quotient is {d["cold_counted_over_rho_diagnostic"]:.3f}, '
             f'and K16/K42 is {d["cold_counted_over_k42_diagnostic"]:.3f}. Both arms leave native '
             'work unpriced, and L0 timing gives no admitted online speedup. These figures are not '
             'comparable to tables A–C. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(d["source"])}">Frozen decision</a>. '
             'A separate whole-solve Callgrind census finds K16/K42 = 0.367 and K16/rho = 4.461 '
             'in simulated instructions on eight paired points; native wall and online speed remain unknown. '
             '<a href="https://github.com/aburan28/crypto/blob/main/research/ecbench_callgrind_solve_20261004/RESULT.md">Raw instruction replay</a>.</p></section>')
    c = doc["n37_k8_k16_confirmation"]
    P.append(f'<section class="card" id="bounded-n37-k8-confirmation"><h2>Untouched n37 K8/K16 instruction confirmation</h2>'
             f'<p>On <code>{esc(c["curve"])}</code>, K8 has {c["usable_points"]:,} usable points '
             f'and {c["folded_columns"]} folded columns. Across {c["workloads"]} new same-point '
             f'public workloads, K16/K8 whole-solve Callgrind Ir is {c["k16_over_k8_ir"]:.3f} '
             f'[{c["k16_over_k8_ir_ci95"][0]:.3f}, {c["k16_over_k8_ir_ci95"][1]:.3f}], '
             f'selecting K8 for the cold implementation route. K8/rho is '
             f'{c["k8_over_rho_ir"]:.3f} [{c["k8_over_rho_ir_ci95"][0]:.3f}, '
             f'{c["k8_over_rho_ir_ci95"][1]:.3f}] in the same instruction unit. '
             'All 64 profiles and 320 independently replayed measured records verified. '
             'This is not isolated online wall speed; K16 remains a target-only candidate. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(c["source"])}">Frozen decision</a>.</p></section>')
    q = doc["n37_online_ir_diagnostic"]
    P.append(f'<section class="card" id="bounded-n37-online-ir"><h2>Fresh n37 K8/K16 target-only instruction gate</h2>'
             f'<p>On <code>{esc(q["curve"])}</code>, K8/K16 target-only Callgrind Ir is '
             f'{q["k8_over_k16_online_ir"]:.3f} '
             f'[{q["k8_over_k16_online_ir_ci95"][0]:.3f}, '
             f'{q["k8_over_k16_online_ir_ci95"][1]:.3f}], so the frozen gate '
             'prioritizes K16 for an isolated n37 online wall test. K16/rho '
             f'target-only Ir is {q["k16_over_rho_online_ir"]:.3f} '
             f'[{q["k16_over_rho_online_ir_ci95"][0]:.3f}, '
             f'{q["k16_over_rho_online_ir_ci95"][1]:.3f}], but K8/K16 '
             f'complete-solve Ir is {q["k8_over_k16_cold_ir"]:.3f}. '
             'All 64 profiles and 320 independent native replays verified. '
             'Callgrind Ir is simulated instruction work, not isolated wall '
             'speed; n41/n53 and ECC2K-130 transfer stay open. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(q["source"])}">Frozen decision and raw replay</a>.</p></section>')
    w = doc["n37_native_wall_diagnostic"]
    P.append(f'<section class="card" id="bounded-n37-native-wall"><h2>Hosted n37 native wall screen: L1 diagnostic</h2>'
             f'<p>On <code>{esc(w["curve"])}</code>, all {w["measured_verified_runs"]} measured '
             f'executions replayed on another host class. For preregistered one-target workload '
             f'<code>{esc(w["primary_workload_id"])}</code>, descriptive rho/K16 online wall is '
             f'{w["primary_rho_over_k16_online_wall"]:.3f}. Across the separate 16-target panel, '
             f'K8/K16 online wall is {w["panel_k8_over_k16_online_wall"]:.3f} '
             f'[{w["panel_k8_over_k16_online_wall_ci95"][0]:.3f}, '
             f'{w["panel_k8_over_k16_online_wall_ci95"][1]:.3f}]. '
             f'All rows earned L1, and the identical K16 A/A maximum deviation was '
             f'{100*w["aa_max_relative_deviation"]:.2f}%, above the frozen 5% gate. '
             'No online speedup is admitted; carry K8 and K16 to an L2 host and n41/n53. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(w["source"])}">Frozen decision</a>.</p></section>')
    z = doc["f6_small_cold_diagnostic"]
    f4, f6, f5 = (z["arms"][arm] for arm in ("inherited_f4", "f6_ic", "f5"))
    P.append(f'<section class="card" id="bounded-f6-small-cold"><h2>Complete n9 F6-IC control, outside the priced tables</h2>'
             f'<p>On <code>{esc(z["curve"])}</code>, all three arms recovered the logarithm of '
             f'public point <code>{esc(z["target"])}</code> after building {z["usable_points"]} usable '
             f'base points, collecting {z["verified_relations"]} verified ordinary relations and '
             f'solving {z["folded_columns"]} folded columns. Inherited F4, F6-IC and matrix F5 '
             f'inside-worker cold times were {f4["cold_inside_worker_ns"]/1e6:.3f}, '
             f'{f6["cold_inside_worker_ns"]/1e6:.3f} and {f5["cold_inside_worker_ns"]/1e6:.3f} ms; '
             f'their one-target online times were {f4["online_wall_ns"]/1e6:.3f}, '
             f'{f6["online_wall_ns"]/1e6:.3f} and {f5["online_wall_ns"]/1e6:.3f} ms. '
             'Independent replay checked all scalars, relations, column logs and phase totals. '
             'These are exploratory L0 Mac wall observations on a tiny subgroup. With no '
             'same-target rho reference or fully priced operation count, IC/rho speedup and S '
             'remain unknown. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(z["source"])}">Keyed measurements</a> · '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(z["replay"])}">independent replay</a>.</p>')
    P.append('<table><thead><tr><th>Solver</th><th>Candidate ID</th><th>Cold ms</th><th>Online ms</th></tr></thead><tbody>')
    for arm, label in (("inherited_f4", "Inherited F4"), ("f6_ic", "F6-IC"), ("f5", "Matrix F5")):
        row = z["arms"][arm]
        P.append(f'<tr><td>{label}</td><td><code>{esc(row["candidate_id"])}</code></td>'
                 f'<td>{row["cold_inside_worker_ns"]/1e6:.3f}</td>'
                 f'<td>{row["online_wall_ns"]/1e6:.3f}</td></tr>')
    P.append('</tbody></table></section>')
    y = doc["f6_ecbench_ladder_diagnostic"]
    P.append(f'<section class="card" id="bounded-f6-ecbench-ladder"><h2>F6-IC E_0 ladder in ecbench, outside the priced tables</h2>'
             '<p>#1333\'s inherited-F4 and F6-IC decomposers ran unmodified in <code>ic.pipeline</code> '
             'beside same-target strong rho on eight public one-target workloads per size. IC S is a '
             'lower bound: the solver\'s word XORs are counted but unpriced, and F6-IC\'s geometric point '
             'additions are charged. The F6-IC word-XOR saving vanishes once the base exceeds #1333\'s '
             '256-point closure cap; charging its geometry makes the trade a relabelling. '
             f'Decision: {esc(y["decision"])} (m = 31 incomplete). '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(y["source"])}">Analysis</a>.</p>')
    P.append('<table><thead><tr><th>m</th><th>Curve</th><th>Targets</th><th>Rho S</th>'
             '<th>F4 S/rho (lower bound)</th><th>F6-IC S/rho (lower bound)</th><th>Median log₂(W4/W6)</th></tr></thead><tbody>')
    for z in y["sizes"]:
        P.append(f'<tr><td>{z["m"]}</td><td><code>{esc(z["curve"])}</code></td><td>{z["targets"]}</td>'
                 f'<td>{z["rho_s"]:.3f}</td><td>{z["f4_s_lower_over_rho"]:.3f}</td>'
                 f'<td>{z["f6_s_lower_over_rho"]:.3f}</td><td>{z["median_log2_w4_over_w6"]:.3f}</td></tr>')
    P.append('</tbody></table></section>')
    y = doc["f4_f5_f6_cross_family_diagnostic"]

    def h3(v):
        return "—" if v is None else f"{v:.3f}"
    P.append(f'<section class="card" id="bounded-f4-f5-f6-cross-family"><h2>F4, F5 and F6-IC on Koblitz and generic binary curves, outside the priced tables</h2>'
             '<p>Matrix F4, matrix F5, inherited F4 and F6-IC through <code>pdp3-binary</code> on eight public '
             'one-target workloads per cell, beside same-target rho. IC S is a lower bound: solver word XORs '
             'are unpriced and F6-IC\'s geometric additions are charged. W is counted solver word XORs. '
             'Prime curves have no algebraic oracle in <code>ecbench</code>. These rows remain bound to their '
             'historical binary: a 2026-10-31 current-binary all-replay audit reproduced '
             f'{y["current_binary_replay"]["total"]["reproduced"]}/'
             f'{y["current_binary_replay"]["total"]["candidates"]} deterministic rows; the other '
             f'{y["current_binary_replay"]["total"]["failures"]} changed counted phase work. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(y["source"])}">Historical analysis</a> · '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(y["current_binary_replay"]["source"])}">'
             'current-binary replay certificate</a>.</p>')
    P.append('<table><thead><tr><th>Family</th><th>m</th><th>Curve</th><th>Base points</th><th>Rho-negation S</th>'
             '<th>Strong rho S</th><th>Inherited F4 S</th><th>F6-IC S</th><th>W F5/F4</th>'
             '<th>W matrix F4/inherited</th><th>Median log₂(W inh/W F6)</th></tr></thead><tbody>')
    for z in y["rows"]:
        P.append(f'<tr><td>{esc(z["family"])}</td><td>{z["m"]}</td><td><code>{esc(z["curve"])}</code></td>'
                 f'<td>{z["base_points"]}</td><td>{h3(z["rho_negation_s"])}</td><td>{h3(z["rho_strong_s"])}</td>'
                 f'<td>{h3(z["inherited_s"])}</td><td>{h3(z["f6_s"])}</td><td>{h3(z["f5_over_f4_w"])}</td>'
                 f'<td>{h3(z["matrix_f4_over_inherited_w"])}</td><td>{h3(z["log2_inherited_over_f6_w"])}</td></tr>')
    P.append('</tbody></table></section>')
    v = doc["n41_n53_counted_diagnostic"]

    def qhtml(q: dict) -> str:
        if q["ratio_of_sums"] is None:
            return f'unknown ({q["pairs"]} verified pairs)'
        ci = q["ci95"]
        return (f'{q["ratio_of_sums"]:.3f} <span class="muted">[{ci[0]:.3f}, {ci[1]:.3f}]</span>' if ci
                else f'{q["ratio_of_sums"]:.3f} <span class="muted">(no interval)</span>')
    P.append(f'<section class="card" id="bounded-n41-n53-counted"><h2>n41/n53 shared-rank counted panel, outside the priced tables</h2>'
             '<p>The four n37 arms, method parameters unchanged, on 16 new public one-target workloads '
             'on each of the next two registered sizes, five paired rounds each, on macOS at L0. '
             'Counted cold IC/rho is a quotient of two lower bounds with native work unpriced; a cell '
             'whose arm never verifies under the frozen parameters is unknown, not a cost. '
             f'{v["measured_verified_runs"]} of {v["measured_runs"]} measured runs verified; decision '
             f'<code>{esc(v["decision"])}</code>; the L2 host run is pending. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(v["source"])}">Frozen decision</a>.</p>')
    P.append('<table><thead><tr><th>Curve</th><th class="n">log₂ r</th><th>Arm</th><th class="n">Verified / measured</th>'
             '<th class="n">Usable points</th><th class="n">Columns</th><th class="n">Mean cold S (lower bound)</th>'
             '<th>Counted IC/rho [95%]</th></tr></thead><tbody>')
    for c in v["curves"]:
        for a in c["arms"]:
            q = {"ic-k8": c["k8_over_rho"], "ic-k16": c["k16_over_rho"]}.get(a["arm"])
            s_txt = f'{a["mean_cold_s_lower_bound"]:.3f}' if a["mean_cold_s_lower_bound"] is not None else "—"
            P.append(f'<tr><td><code>{esc(c["curve"])}</code></td><td class="n">{c["log2_r"]:.2f}</td><td>{esc(a["arm"])}</td>'
                     f'<td class="n">{a["verified"]}/{a["measured"]}</td>'
                     f'<td class="n">{a["usable_points"] if a["usable_points"] is not None else "—"}</td>'
                     f'<td class="n">{a["folded_columns"] if a["folded_columns"] is not None else "—"}</td>'
                     f'<td class="n">{s_txt}</td>'
                     f'<td>{qhtml(q) if q else ("reference" if a["arm"] == "rho-strong" else "A/A control")}</td></tr>')
        P.append(f'<tr><td><code>{esc(c["curve"])}</code></td><td class="n">{c["log2_r"]:.2f}</td><td>K16 / K8</td>'
                 f'<td class="n">—</td><td class="n">—</td><td class="n">—</td><td class="n">—</td><td>{qhtml(c["k16_over_k8"])}</td></tr>')
    P.append('</tbody></table></section>')

    p = doc["pfdr_other_families_diagnostic"]
    P.append('<section class="card" id="pfdr-other-families"><h2>Structured factor-base growth screen, '
             'outside the priced tables</h2>'
             f'<p>The preregistered <code>{esc(p["experiment"])}</code> census ran {p["jobs"]:,} '
             f'deterministic local jobs across {p["cells"]} cells and five sizes '
             f'({p["bits"][0]}–{p["bits"][-1]} bits). It tests whether the coincidence multiplier κ '
             'for Dickson, geometric-progression, or quadratic-progression x-bases grows with N fast '
             f'enough to reach the frozen break-even slope δ* = {p["break_even_slope"]:.3f}. It does '
             'not price a complete index-calculus pipeline and has no matched rho arm.</p>'
             f'<p>All six structured lines are valid and read <code>{esc(p["reading"])}</code>. Their '
             f'five-rung slopes range from {p["slope_range"][0]:.4f} to {p["slope_range"][1]:.4f}; '
             f'the largest upper 95% limit is {p["largest_upper_ci95"]:.4f}, far below 1/3. Self-test '
             f'and controls C3–C6 pass; the null calibration is n={p["calibration"]["n"]}, mean '
             f'{p["calibration"]["mean"]:.2f}, sd {p["calibration"]["sd"]:.2f}.</p>'
             '<div class="scroll"><table><thead><tr><th>Family</th><th class="n">θ</th>'
             '<th class="n">Slope of log₂ κ on log₂ N</th><th>95% interval</th><th>Reading</th>'
             '</tr></thead><tbody>')
    for row in p["lines"]:
        P.append(f'<tr><td>{esc(row["family"])}</td><td class="n">{row["theta"]:.2f}</td>'
                 f'<td class="n">{row["delta_hat"]:.4f}</td>'
                 f'<td>[{row["ci95"][0]:.4f}, {row["ci95"][1]:.4f}]</td>'
                 f'<td><code>{esc(row["class"])}</code></td></tr>')
    P.append('</tbody></table></div><p>This is negative structural evidence, not a performance '
             'promotion: no ranked row moves and rho is not inferred from an unpriced component. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(p["source"])}">Analysis</a> · '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(p["readme"])}">study limits</a>.'
             '</p></section>')

    n83 = doc["n83_root_index_diagnostic"]
    P.append('<section class="card" id="n83-root-index"><h2>N83 four-byte root-index loop, '
             'outside the priced tables</h2><p>The plain four-byte ID31 root index and its packed '
             f'two-bit fingerprint (FP2) variant ran in both alternating orders on the same K{n83["base_columns"]} '
             'base and public point. Every arm completed the full process, recovered the same scalar, '
             'and passed independent replay. Ratios are plain / FP2, so values above 1 favor FP2.</p>'
             '<div class="scroll"><table><thead><tr><th>Order</th><th class="n">Plain / FP2 index build</th>'
             '<th class="n">Plain / FP2 whole process</th><th class="n">Plain wall (s)</th>'
             '<th class="n">FP2 wall (s)</th></tr></thead><tbody>')
    for pair in n83["pairs"]:
        arms = {arm["layout"]: arm for arm in pair["arms"]}
        P.append(f'<tr><td>{esc(" → ".join(pair["order"]))}</td>'
                 f'<td class="n">{pair["plain_over_fp2_index_build"]:.3f}×</td>'
                 f'<td class="n">{pair["plain_over_fp2_process_wall"]:.3f}×</td>'
                 f'<td class="n">{arms["plain"]["process_wall_seconds"]:.3f}</td>'
                 f'<td class="n">{arms["fp2"]["process_wall_seconds"]:.3f}</td></tr>')
    P.append('</tbody></table></div>'
             f'<p>The observed index-build range is {n83["plain_over_fp2_index_build_range"][0]:.3f}–'
             f'{n83["plain_over_fp2_index_build_range"][1]:.3f}× and the whole-process range is '
             f'{n83["plain_over_fp2_process_wall_range"][0]:.3f}–'
             f'{n83["plain_over_fp2_process_wall_range"][1]:.3f}×. The host was shared and its load '
             'varied substantially; two pairs do not select the K5500 layout. This is a correctness-backed '
             'optimization diagnostic, not a Tier 1 result or a matched-rho speedup, so no ranked row moves. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(n83["readme"])}">Study and limits</a>.'
             '</p></section>')

    image = doc["n83_image_closed_degree2_diagnostic"]
    P.append('<section class="card" id="n83-image-degree2"><h2>N83 degree-two image calculus, '
             'outside the priced tables</h2>'
             f'<p>The exact <code>{esc(image["case_id"])}</code> transfer audit is '
             f'<code>{esc(image["status"])}</code>. Generic odd-degree fibers of '
             f'<code>{esc(image["map"])}</code> split into closed support degrees 1+2, but their '
             f'projected labels give only <code>{esc(image["projected_identity"])}</code>. Useful '
             f'relation probability and independent rank per identity are both '
             f'{image["useful_relation_probability"]}; the collector and timing stages stop under '
             'the frozen protocol.</p>'
             f'<p>The ordinary ambient genus-three scale is <code>{esc(image["ambient_collection_exponent"])}</code>, '
             f'{esc(image["ambient_gap_bits"])} bits above <code>{esc(image["source_rho_exponent"])}</code>. '
             'This is a scoped structural rejection, not zero-cost attack data: no wall time or speedup '
             'was measured, and no ranked row moves. A compact growing-degree or adaptive target-local '
             'router remains open. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(image["source"])}">Assessment</a> · '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(image["readme"])}">scope</a>.'
             '</p></section>')

    pb = doc["prime_base_size_component"]
    P.append('<section class="card" id="prime-base-size"><h2>Prime-field baseline · factor-base size and oracle '
             'tuning <span class="chip">engineering</span></h2>'
             '<p>Frozen protocol (backlog XP-20261016): joint choice of the low-x factor-base size N and the exact '
             'decomposition oracle, selected on train curves, decided per size on a fresh holdout curve (48 targets '
             '× 2 rounds, every arm in one session). Train picked the incumbent <code>ic-pair</code> oracle '
             '(<code>mitm:negation_folded=1</code>) at every size; only N changed. '
             f'{esc(pb["unit"])}. Ratios are paired Σ selected ÷ Σ incumbent with cluster-bootstrap 95% intervals.</p>'
             '<div class="scroll"><table><thead><tr><th class="n">Bits</th><th>N</th><th>S incumbent → selected '
             '(w = 0 / 0.1 / 1)</th><th>selected ÷ incumbent</th><th>IC ÷ rho-neg incumbent → selected</th>'
             '<th>Reading</th></tr></thead><tbody>')
    for r in pb["rows"]:
        s_txt = " / ".join(f"{a:.2f} → {b:.2f}" for a, b in zip(r["inc"], r["sel"]))
        q_txt = " / ".join(f"{q['ratio']:.3f} [{q['ci95'][0]:.3f}, {q['ci95'][1]:.3f}]" for q in r["ratio"])
        g_txt = " / ".join(f"{a['ratio']:.2f} → {b['ratio']:.2f}" for a, b in zip(r["inc_over_rho"], r["sel_over_rho"]))
        P.append(f'<tr><td class="n">{r["bits"]}</td><td>{r["n_inc"]} → {r["n_sel"]}</td><td>{s_txt}</td>'
                 f'<td>{q_txt}</td><td>{g_txt}</td><td>{esc(r["reading"])}</td></tr>')
    P.append('</tbody></table></div>'
             '<p>Rho stays ahead at every size and weight; the IC ÷ rho column is the distance remaining, not a gate.</p>'
             f'<p>{esc(pb["second_host"])}</p>'
             f'<p>{gh(pb["report"], "Report")} · {gh(pb["study"], "study")}.</p>'
             f'<p class="muted">{esc(pb["validation"])}</p></section>')
    pk = doc["prime_ksum_component"]

    def pk_q(qs):
        return " / ".join(f"{q['ratio']:.3f} [{q['ci95'][0]:.3f}, {q['ci95'][1]:.3f}]" for q in qs)

    def pk_g(qs):
        return " / ".join(f"{q['ratio']:.2f}" for q in qs)

    P.append('<section class="card" id="prime-ksum"><h2>Prime-field k-sum tables against the tuned incumbent '
             '(2026-10-30) <span class="chip">engineering</span></h2>'
             f'<p>Track: {esc(pk["track"])}. Registered protocol; the incumbent and both k-sum families were tuned '
             'on separate train curves by one rule and decided on 16 fresh holdout curves (4 per size, 24 targets '
             '× 2 rounds, every arm in one session per size). <code>ksum5-sel</code> is the k = 5 sum table, '
             '<code>inc-sel</code> the tuned pair-table incumbent. '
             f'{esc(pk["unit"])}. Ratios are paired Σ B ÷ Σ A with cluster-bootstrap 95% intervals.</p>'
             '<div class="scroll"><table><thead><tr><th class="n">Bits</th><th>S holdout mean: inc-sel / ksum5-sel / '
             'rho-neg (w = 0)</th><th>ksum5-sel ÷ inc-sel (w = 0 / 0.1 / 1)</th><th>ksum4-sel ÷ inc-sel</th>'
             '<th>ksum5-sel ÷ rho-neg: distance remaining</th><th class="n">Pairs</th></tr></thead><tbody>')
    for r in pk["rows"]:
        m = r["mean_s"]
        P.append(f'<tr><td class="n">{r["bits"]}</td><td>{m["inc-sel"][0]:.2f} / {m["ksum5-sel"][0]:.2f} / '
                 f'{m["rho-neg"][0]:.2f}</td><td>{pk_q(r["ksum5_over_inc"])}</td><td>{pk_q(r["ksum4_over_inc"])}</td>'
                 f'<td>{pk_g(r["ksum5_over_rho"])}</td><td class="n">{r["ksum5_over_inc"][0]["pairs"]}</td></tr>')
    P.append('</tbody></table></div>'
             '<p>The k-sum arms are below the tuned incumbent at every size and weight, an improvement over that '
             'index-calculus baseline. Rho stays ahead at every size and weight (<code>rho-neg</code> &lt; '
             '<code>ksum5-sel</code> &lt; <code>inc-sel</code> on 16 of 16 curves); the ÷ rho column is the distance '
             'remaining, not a gate. The method is generic, so its limit is BSGS, and it stays above BSGS at every '
             'size.</p>'
             f'<p>{gh(pk["report"], "Report")} · {gh(pk["readme"], "README")} · {gh(pk["study"], "study")}.</p>'
             f'<p class="muted">{esc(pk["validation"])}</p></section>')
    pf = doc["packed_filter_component"]
    pf_s = {k: " / ".join(f"{x:.2f}" if "rho" in k else f"{x:.4f}" for x in v) for k, v in pf["sprime"].items()}
    pf_c, (pf_lo, pf_hi) = pf["corrected"], pf["corrected_ci95"]
    P.append('<section class="card" id="packed-filter-component"><h2>Component speed-up · membership filter on the '
             'packed pair table (2026-10-29) <span class="chip">engineering</span></h2>'
             f'<p>Frozen protocol (backlog XP-20261029-packed-filter); track {esc(pf["track"])}. '
             f'Label: {esc(pf["label"])}, <code>{esc(pf["candidate"])}</code> against '
             f'<code>{esc(pf["incumbent"])}</code> at b = {pf["bits"]}. It moves no row of the priced tables and '
             'is ranked against nothing in them.</p><ul>'
             f'<li><b>Wall:</b> corrected {pf_c:.4f} [{pf_lo:.4f}, {pf_hi:.4f}], that is {100 * (1 - pf_c):.2f}% '
             f'less wall per charged GAE (95%: {100 * (1 - pf_hi):.2f}% to {100 * (1 - pf_lo):.2f}%), at identical '
             'charged GAE.</li>'
             f'<li><b><code>bitop/v1</code></b> {100 * (pf["bitop_ratio"] - 1):+.3f}%: the rise is build-side only; '
             'the probe-side filter test is not counted separately; the build&#39;s pass over the empty slots is '
             'not counted.</li>'
             f'<li><b>S′ <code>dgbf / dgb</code></b> {pf_s["dgbf/dgb"]} at w = 0 / 0.1 / 1: <code>dgbf</code>&#39;s '
             'counted cost exceeds <code>dgb</code>&#39;s at w &gt; 0 by that ratio; <code>table_insert_attempts</code> '
             'is unpriced on every IC arm, identically between <code>dgb</code> and <code>dgbf</code>, a gap that '
             'predates this study; these figures decide nothing.</li>'
             f'<li><b>Distance remaining at {pf["bits"]} bits:</b> <code>dgbf / rho-neg</code> {pf_s["dgbf/rho-neg"]} '
             f'and <code>dgb / rho-neg</code> {pf_s["dgb/rho-neg"]}. <code>rho-neg</code> is cheaper than both IC arms '
             'at every weight on every curve, so the §5a band permits that ranking; <code>dgbf</code> is never '
             'ranked ahead of <code>dgb</code> in the counted unit.</li>'
             f'<li><b>Scope:</b> {esc(pf["host"])}; two curves at {pf["bits"]} bits; one session, {pf["pairs"]} '
             'pairs.</li>'
             f'<li><b>Other sizes:</b> {esc(pf["other_sizes"])}</li></ul>'
             f'<p>{gh(pf["readme"], "README")} · {gh(pf["report"], "report PDF")}.</p>'
             f'<p class="muted">{esc(pf["validation"])}</p></section>')
    la = doc["linear_algebra_component"]
    P.append('<section class="card" id="linear-algebra-component"><h2>Linear-algebra engine, outside the priced tables</h2>'
             '<p>The linear-algebra phase alone, on synthetic m = 3 relation matrices over a 62-bit prime '
             '(class: engineering). Whole solve from relation rows to verified logarithms, median of 3 seeds '
             'in one session; ratios are per-seed medians [min, max]. <code>legacy</code> is the filter the '
             'priced tables were measured with; <code>CADO-style</code> is CADO-NFS&#39;s purge and merge, '
             'ported, the <code>ic logs</code> default; CADO-NFS ran its own pipeline on the same matrices. '
             f'No row moves. <a href="https://github.com/aburan28/crypto/blob/main/{esc(la["study"])}">Study</a>.</p>')
    P.append('<table><thead><tr><th class="n">Columns</th><th class="n">legacy</th><th class="n">CADO-style</th>'
             '<th>legacy / CADO-style</th><th class="n">CADO-NFS</th><th>CADO-NFS / ours</th>'
             '<th>Core: legacy → CADO-style (CADO-NFS)</th></tr></thead><tbody>')
    for r in la["rows"]:
        def lq(q):
            return f'{q["median"]:.2f}× <span class="muted">[{q["min"]:.2f}, {q["max"]:.2f}]</span>'
        P.append(f'<tr><td class="n">{r["columns"]:,}</td><td class="n">{secs(r["legacy_s"]["median"])}</td>'
                 f'<td class="n">{secs(r["cado_style_s"]["median"])}</td><td>{lq(r["legacy_over_cado_style"])}</td>'
                 f'<td class="n">{secs(r["cado_nfs_s"]["median"])}</td><td>{lq(r["cado_nfs_over_ours"])}</td>'
                 f'<td>{r["core_legacy"]:,} → {r["core_cado_style"]:,} ({r["core_cado_nfs"]:,})</td></tr>')
    P.append('</tbody></table></section>')
    pt = doc["pair_table_component"]
    P.append('<section class="card" id="pair-table-component"><h2>Pair-table set-up, outside the priced tables</h2>'
             f'<p>The <code>ic.pipeline</code> oracle set-up (the negation-folded |F|² pair table) on '
             f'<code>{esc(pt["curve"])}</code>, three builders of the same table (class: engineering): '
             '<code>scalar</code> (<code>mitm:negation_folded=1</code>), <code>batched</code> '
             '(<code>mitm-prime-batch</code>) and <code>blocked</code> (<code>mitm-prime-blocked</code>, '
             'cache-sized packed regions). Every arm counts the same additions and recovers the same logarithm '
             f'({pt["identical_executions"]}/{pt["executions"]} executions identical), so S and every row above '
             'are unchanged. Mean wall per run; ratios Σ blocked / Σ other [per-pair min, max]; A/A '
             f'{pt["aa_setup_ratio_sum"]:.2f} [{pt["aa_setup_pair_ratio"][0]:.2f}, {pt["aa_setup_pair_ratio"][1]:.2f}]. '
             f'Isolation {esc(pt["isolation"])}: descriptive. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(pt["study"])}">Study</a>.</p>')
    P.append('<table><thead><tr><th class="n">N</th><th class="n">scalar</th><th class="n">batched</th>'
             '<th class="n">blocked</th><th>blocked / batched</th><th>blocked / scalar</th>'
             '<th class="n">whole run blocked / scalar</th><th>peak RSS batched → blocked</th></tr></thead><tbody>')
    for r in pt["rows"]:
        def pq(q):
            return f'{q["sum"]:.2f} <span class="muted">[{q["min"]:.2f}, {q["max"]:.2f}]</span>'

        def pm(ms):
            return f"{ms:.0f} ms" if ms < 1000 else secs(ms / 1e3)
        P.append(f'<tr><td class="n">{r["N"]:,}</td><td class="n">{pm(r["setup_ms"]["scalar"])}</td>'
                 f'<td class="n">{pm(r["setup_ms"]["batch"])}</td><td class="n">{pm(r["setup_ms"]["blocked"])}</td>'
                 f'<td>{pq(r["blocked_over_batch"])}</td><td>{pq(r["blocked_over_scalar"])}</td>'
                 f'<td class="n">{r["run_blocked_over_scalar"]:.2f}</td>'
                 f'<td>{r["rss_gib"]["batch"]:.2f} → {r["rss_gib"]["blocked"]:.2f} GiB</td></tr>')
    P.append('</tbody></table></section>')

    ag = doc["aimed_gather_component"]

    def agh(q):
        return f'{q["median"]:.3f} <span class="muted">[{q["ci95"][0]:.3f}, {q["ci95"][1]:.3f}]</span>'

    def aghv(r, bold):
        if r["established"] and r["established_as_run"]:
            return "<strong>established</strong>" if bold else "established"
        if r["established"]:
            return f'marginal (+{r["margin"]:.3f}), not claimed'
        return "not established"
    P.append('<section class="card" id="aimed-gather-component"><h2>Aimed-subset gather in relation collection, outside the priced tables</h2>'
             f'<p><code>ic price</code> on <code>{esc(ag["curve"])}</code> (rule v3 <code>k0n53/T01</code>, aimed m = 3 '
             'collection): main against the change that gathers the aimed subset&#x27;s coordinates once per unit '
             'instead of on every trial (class: engineering, #2448). On these params every arm counts the same operations and recovers '
             'the same logarithm, so S and every row above are unchanged; the rule v7 row for this curve was timed '
             f'before the change and is not re-priced. Callgrind instructions per process, main / candidate: '
             f'{ag["callgrind_ratio"]["k0n53"]:.3f} at n53, {ag["callgrind_ratio"]["k0n61"]:.3f} at n61. '
             'Paired native ratios main / candidate, median [95% bootstrap]; a gain is established only where its '
             'lower end clears 1 and the same-session A/A&#x27;s upper end. Intervals are corrected: the bootstrap as '
             'first run drew only odd-numbered rounds (CORRECTION.md in the study); a verdict that holds only under '
             f'the correction is marked marginal and not claimed. {ag["processes"]} processes, none contended. '
             f'{esc(ag["validation"].rstrip("."))}. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(ag["study"])}">Study</a>.</p>')
    P.append('<table><thead><tr><th>metric</th><th>2026-10-29 A/B</th><th class="n">rounds &gt; 1</th>'
             '<th>A/A (42 rounds)</th><th>verdict</th><th>before: 2026-10-23 A/B</th><th>before: A/A (5 pairs)</th>'
             '<th>before: verdict</th></tr></thead><tbody>')
    for r in ag["rows"]:
        s, b = r["session"], r["before"]
        P.append(f'<tr><td>{esc(r["metric"])}</td><td>{agh(s["ab"])}</td>'
                 f'<td class="n">{s["ab"]["above_one"]} / {s["ab"]["n"]}</td><td>{agh(s["aa"])}</td>'
                 f'<td>{aghv(s, True)}</td><td>{agh(b["ab"])}</td><td>{agh(b["aa"])}</td><td>{aghv(b, False)}</td></tr>')
    P.append('</tbody></table></section>')

    qt = doc["quartic_twist_pair_component"]
    P.append('<section class="card" id="quartic-twist-pair-component"><h2>Quartic-twist pair index, outside the priced tables</h2>'
             '<p>Exact signed four-factor group oracle on the canonical quartic twist. The 12-action '
             'pair orbit constructs all physical pair-sum keys from one elliptic addition. The '
             'direct-posting candidate and existing full hash table use identical residuals '
             '(class: counted component improvement). Every complete signed decomposition set matches; '
             'all postings passed a separate group-addition audit and non-timing A/A records are identical. '
             'Setup and retained allocator-requested bytes improve. An isolated native-time result, full '
             'polynomial IC pipeline and matched rho band are absent; no priced row moves. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(qt["study"])}">Study</a>.</p>')
    P.append('<table><thead><tr><th class="n">p</th><th class="n">base</th><th class="n">residuals</th>'
             '<th>full / tagged setup Fp M</th><th>full / tagged setup group ops</th>'
             '<th>full / tagged query Fp M</th><th>full / tagged retained requested bytes</th>'
             '</tr></thead><tbody>')
    for r in qt["rows"]:
        P.append(f'<tr><td class="n">{r["p"]}</td><td class="n">{r["base_points"]:,}</td>'
                 f'<td class="n">{r["queries"]}</td>'
                 f'<td>{r["full_setup_fp_muls"]:,} / {r["tagged_setup_fp_muls"]:,}</td>'
                 f'<td>{r["full_setup_group_ops"]:,} / {r["tagged_setup_group_ops"]:,}</td>'
                 f'<td>{r["full_query_fp_muls"]:,} / {r["tagged_query_fp_muls"]:,}</td>'
                 f'<td>{r["full_table_live_requested_bytes"]:,} / {r["tagged_table_live_requested_bytes"]:,}</td></tr>')
    P.append('</tbody></table></section>')

    qd = doc["quartic_dense_component"]
    P.append('<section class="card" id="quartic-dense-component"><h2>Quartic-twist dense same-residual oracle, outside the priced tables</h2>'
             '<p>One public target <code>[271]G</code> per canonical quartic twist. The reference keeps one exact '
             'four-factor relation per residual and treats all factor logs as unknown. The candidate retains '
             'rank-raising rows from the first residual and fixes the public generator factor log to 1 '
             '(class: counted exact-oracle improvement). A separate point-keyed signed-pair oracle replayed '
             'complete first-query counts, selected rows, rank and answer; all subgroup logs were enumerated, '
             'and A/A non-timing records match. Counted path totals include model, base, input, eigen/map, full '
             'pair table, relation stream and answer checks. Polynomial S5, isolated native time and matched rho '
             'remain unpriced; no priced row moves. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(qd["study"])}">Study</a>.</p>')
    P.append('<table><thead><tr><th class="n">p</th><th>base / folded columns</th>'
             '<th>residuals before → after</th><th>first-query decompositions / scanned to rank</th>'
             '<th>total Fp M before → after</th><th>total group ops before → after</th></tr></thead><tbody>')
    for r in qd["rows"]:
        P.append(f'<tr><td class="n">{r["p"]}</td>'
                 f'<td>{r["base_points"]:,} / {r["folded_columns"]}</td>'
                 f'<td>{r["before_queries"]} → {r["after_queries"]}</td>'
                 f'<td>{r["first_query_decompositions"]:,} / {r["candidates_to_rank"]}</td>'
                 f'<td>{r["before_fp_muls"]:,} → {r["after_fp_muls"]:,}</td>'
                 f'<td>{r["before_group_ops"]:,} → {r["after_group_ops"]:,}</td></tr>')
    follow = qd["tagged_followup"]
    P.append('</tbody></table><p><strong>Combined tagged-index and dense-row follow-up, p=37.</strong> '
             'The same 624-point base and first residual give the identical complete 53,551 signed '
             'decompositions, with anchored rank 52 after 115 candidates. The tagged table reduces setup '
             'work without changing relation yield. The independently replayed one-target path charges model '
             'through answer checks in one producer; A/A, final-source parity and signed-set equality pass. The generic known-log '
             'anchor and dense extraction are not twist-only. Polynomial S5, hash CPU, isolated wall time and '
             'matched rho GAE remain unpriced.</p>')
    P.append('<table><thead><tr><th class="n">p</th><th>full dense → tagged dense Fp M</th>'
             '<th>full dense → tagged dense group ops</th><th>tagged table retained requested bytes</th>'
             '<th>tagged hash lookups</th></tr></thead><tbody>')
    P.append(f'<tr><td class="n">{follow["p"]}</td>'
             f'<td>{follow["full_fp_muls"]:,} → {follow["tagged_fp_muls"]:,}</td>'
             f'<td>{follow["full_group_ops"]:,} → {follow["tagged_group_ops"]:,}</td>'
             f'<td>{follow["table_live_requested_bytes"]:,}</td>'
             f'<td>{follow["tagged_lookup_calls"]:,}</td></tr>')
    P.append('</tbody></table></section>')

    qp = doc["quartic_polynomial_component"]
    P.append('<section class="card" id="quartic-polynomial-component"><h2>Quartic-twist mixed-pattern polynomial IC, outside the priced tables</h2>'
             '<p>Native S4/S3 polynomial relation finding on the canonical p=37 twist, one public '
             'target <code>[271]G</code>, 48 signed physical factors and four twist-folded log '
             'columns. A scalar-keyed audit enumerated all subgroup logs and replayed complete '
             'processed signed sets, rank, factor logs, target and same-process twist24 rho. '
             'The k=1 and k=1,2 arms have identical non-timing A/A records. Single-line S5 '
             'remained incomplete and is excluded from these restricted-pattern arms. Hash/tree '
             'and allocator CPU, peak bytes, calibrated GAE, isolated wall time and same-input '
             'external Gröbner controls are missing; no priced row moves. '
             f'<a href="{GITHUB}{esc(qp["report"])}">Report PDF</a>.</p>')
    P.append('<table><thead><tr><th>Patterns</th><th>Residuals</th><th>Signed relations / rank</th>'
             '<th>Counted IC Fp M / group ops</th><th>Same-target rho Fp M / group ops</th>'
             '</tr></thead><tbody>')
    for r in qp["rows"]:
        P.append(f'<tr><td>{",".join(map(str, r["patterns"]))}</td><td>{r["queries"]}</td>'
                 f'<td>{r["relations"]} / {r["rank"]}</td>'
                 f'<td>{r["ic_fp_muls"]:,} / {r["ic_group_ops"]:,}</td>'
                 f'<td>{r["rho_fp_muls"]:,} / {r["rho_group_ops"]:,}</td></tr>')
    P.append('</tbody></table></section>')

    qt = doc["quartic_thin_component"]
    P.append('<section class="card" id="quartic-thin-component"><h2>Quartic-twist native polynomial orbit-thinning grid, outside the priced tables</h2>'
             '<p>All 21 preregistered orbit-complete L2 prefix choices on six frozen p=73/97 one-target '
             'streams are shown, including partial p=73 seed-one cases. Every target 271 was '
             'independently recovered at full rank. First/A/A, full-base parity and mutation '
             'checks passed. Full/candidate is a counted IC field-multiplication ratio on the '
             'same target; full-base construction and orbit-map work are charged. Hash/allocator '
             'CPU, calibrated GAE and isolated timing remain absent, so no priced S row moves. '
             f'<a href="{GITHUB}{esc(qt["report"])}">Report PDF</a>.</p>')
    P.append('<table><thead><tr><th>p/seed</th><th>L2 orbits</th><th>Base / columns</th>'
             '<th>Residuals</th><th>Exact/poly</th><th>Rank</th><th>S4 failures</th>'
             '<th>IC Fp M / group ops</th><th>Full/candidate Fp M</th>'
             '<th>Rho Fp M</th><th>Audit</th></tr></thead><tbody>')
    for r in qt["rows"]:
        P.append(f'<tr><td>{r["p"]}/{r["seed"]}</td><td>{r["l2_orbits"]}</td>'
                 f'<td>{r["physical_base"]} / {r["folded_columns"]}</td><td>{r["queries"]}</td>'
                 f'<td>{r["exact_relations"]}/{r["polynomial_relations"]}</td>'
                 f'<td>{r["rank"]}</td><td>{r["system_failures"]}</td>'
                 f'<td>{r["ic_fp_muls"]:,} / {r["ic_group_ops"]:,}</td>'
                 f'<td>{r["full_over_candidate_fp_ratio"]:.3f}×</td>'
                 f'<td>{r["rho_fp_muls"]:,}</td><td>{r["status"]}</td></tr>')
    P.append('</tbody></table>')
    reuse = qt["peeled_reuse"]
    P.append('<p>A separate exact 24-action cache diagnostic found only '
             f'{reuse["local_duplicates"]} same-residual orbit collisions among '
             f'{reuse["finite_peels"]:,} finite signed L2 peels, plus '
             f'{reuse["cross_duplicates"]} across residuals within six separate streams. '
             'This bounds ideal orbit-cache call reduction before cache overhead. '
             f'<a href="{GITHUB}{esc(reuse["report"])}">Orbit-reuse report PDF</a>.</p></section>')

    pl = doc["planner_component"]
    P.append('<section class="card" id="planner-validation"><h2>Planner validation, outside the priced tables</h2>'
             f'<p><code>ic plan</code> / <code>ic bench --auto</code> ({esc(pl["planner"])}) chooses every '
             '<code>ic.pipeline</code> stage of a prime-field run; here its plan runs against every alternative one '
             'change away from it on six prime curves outside its evidence (class: engineering). The plan is the '
             'existing best recipe, chosen automatically, so no row above moves. Cells are S(alternative) / S(plan), '
             'ecbench <code>compare</code>, paired, cluster 95% interval, at w = 0; the band column is the doubled '
             'base at w = 0, 0.1 and 1 GAE per unpriced native operation (AGENTS.md §5a). Supplementary curves are '
             '<code>prime_search</code> curves outside the registry, named by tag. '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(pl["study"])}">Study</a>.</p>')
    P.append('<table><thead><tr><th>Curve</th><th class="n">log₂ r</th><th>plan base</th>'
             + "".join(f"<th>{esc(a)}</th>" for a in PLANNER_ARMS)
             + '<th>double base across the band</th><th>S(plan) / S(rho), measured</th>'
               '<th class="n">predicted</th></tr></thead><tbody>')
    for r in pl["rows"]:
        def plh(a):
            return f'{a["ops_ratio"]:.3g} <span class="muted">[{a["ci95"][0]:.3g}, {a["ci95"][1]:.3g}]</span>'
        db = next(a for a in r["alternatives"] if a["arm"] == "double-base")
        po = r["plan_over_rho"]
        cname = f'<code>{esc(r["curve"])}</code>' if r["primary"] else f'{esc(r["tag"])} <span class="muted">(supplementary)</span>'
        P.append(f'<tr><td>{cname}</td><td class="n">{r["log2_r"]:.2f}</td>'
                 f'<td><code>{esc(r["plan"]["factor_base"])}</code></td>'
                 + "".join(f"<td>{plh(a)}</td>" for a in r["alternatives"])
                 + f'<td>{" / ".join(f"{x:.2f}" for x in db["band_ratio"])} <span class="muted">({esc(db["verdict"])})</span></td>'
                 f'<td>{po["ratio"]:.3g} <span class="muted">[{po["ci95"][0]:.3g}, {po["ci95"][1]:.3g}]</span></td>'
                 f'<td class="n">{r["predicted_plan_over_rho"]:.3g}</td></tr>')
    P.append('</tbody></table></section>')
    c4 = doc["s5_c4_component"]
    P.append('<section class="card" id="s5-c4-solver-component"><h2>Plain-S₅ C₄ solver stage, outside the priced tables</h2>'
             f'<p>On §11.17&#39;s same instances, sparsest pivots, chain eigensteps and shape replay reduce the '
             f'plain-S₅ solve from {c4["before_muls"]:.3e} to {c4["after_muls"]:.3e} counted F<sub>p</sub> '
             f'multiplications ({c4["ratio"]:.2f}×; class: {esc(c4["class"])}). The committed mean covers '
             f'{c4["before_n"]} solves; the replay arm mean covers {c4["after_n"]} later solves, with '
             f'{c4["executions"]} total outputs oracle-equal. The replay arm has {c4["shape_replays"]} shape '
             f'replays and {c4["fallbacks"]} fallback. Paired ratios span [{c4["paired_min"]:.2f}, '
             f'{c4["paired_max"]:.2f}]. This is a solver-stage change; no full-pipeline row or curve verdict '
             f'changes. <a href="https://github.com/aburan28/crypto/blob/main/{esc(c4["study"])}">Study</a>; '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(c4["report"])}">report</a>.</p></section>')
    mt = doc["mt_fieldops_component"]
    P.append('<section class="card" id="mt-fieldops-component"><h2>Multi-target IC against multi-target rho: the order flips with the hash price, outside the priced tables</h2>'
             '<p>Many targets on one prime-order Weierstrass curve (group orders about 2<sup>24</sup> to 2<sup>32</sup>, 33 fresh curves, 22 paired '
             'configurations per cell), every operation counted in one field layer and priced at I = 10M, S = M, '
             '1 GAE = I + 2M + S, with hash-table, solver and native operations (rho step-index hashes, distinguished-point '
             'canonicalisations, IC offset-step indices) at h = 0, 0.1 and 1 GAE each (§5a). The IC is the cheapest of four ic5 '
             'variants; the reference is the cheapest of Kuhn-Struik retention rho and distinguished-point rho, 10 runs per '
             'configuration. IC / rho and IC / BSGS per target, median [95% bootstrap]; both are the distance remaining. The IC '
             'is dearer at h = 0, about tied at h = 0.1 and cheaper at h = 1 in every cell, so every §5a decision is unranked. '
             f'Class: {esc(mt["class"])}. {esc(mt["validation"].rstrip("."))}.</p>'
             '<table><thead><tr><th class="n">bits</th><th class="n">T</th><th>IC/rho h=0</th><th>h=0.1</th><th>h=1</th>'
             '<th>§5a</th><th class="n">IC/BSGS h=0</th><th class="n">h=1</th></tr></thead><tbody>'
             + "".join(f'<tr><td class="n">{r["bits"]}</td><td class="n">{r["T"]}</td>'
                       + "".join(f'<td>{r["rho"][h]["median"]:.3f} <span class="muted">[{r["rho"][h]["ci95"][0]:.3f}, '
                                 f'{r["rho"][h]["ci95"][1]:.3f}]</span></td>' for h in ("0", "0.1", "1"))
                       + f'<td>{esc(r["verdict"])}</td><td class="n">{r["bsgs"]["0"]["median"]:.2f}</td>'
                       f'<td class="n">{r["bsgs"]["1"]["median"]:.2f}</td></tr>' for r in mt["rows"])
             + f'</tbody></table><p><a href="https://github.com/aburan28/crypto/blob/main/{esc(mt["study"])}">Study</a>; '
             f'v4 without native work priced: <a href="https://github.com/aburan28/crypto/blob/main/{esc(mt["v4"])}">v4</a>; '
             f'earlier rows against a rho without retention: <a href="https://github.com/aburan28/crypto/blob/main/{esc(mt["previous"])}">IC5 (v3)</a>, '
             f'<a href="https://github.com/aburan28/crypto/blob/main/{esc(mt["correction"])}">IC4 (v2)</a>.</p></section>')
    P.append(genus4_followup_html(doc["genus4_followup_component"]))
    d13 = doc["nov13_frontier_diagnostics"]
    census, ftb = d13["live_census"], d13["fes_then_batched"]
    gpu, gcomp = d13["gpu_fes_e2e"], d13["gpu_components"]
    rust, transfer = d13["rust_diagnostics"], d13["transfer_remeasure"]
    fullj, groebner, folded = d13["full_jacobian"], d13["groebner_free"], d13["folded_pair_build"]
    P.append('<section class="card" id="nov13-frontier"><h2>14 November live-source frontier reconciliation</h2>'
             f'<p><strong>Diagnostic; no ranked-row change.</strong> The live source tree exposes '
             f'{census["top_level_methods"]} top-level ECBench methods and {census["nested_algorithms"]} nested '
             f'algorithms ({census["solver_backends"]} solver backends, {census["pdp3_engines"]} PDP3 engines and '
             f'{census["pkm_tower_engines"]} PKM-tower engines). This does not rewrite the frozen historical '
             'campaign censuses.</p>'
             f'<p>The newly registered <code>primo-smt</code> backend is correctness-qualified for binary-field '
             f'<code>descent-algebraic</code> systems, but has no matched performance record and no prime-field route. '
             f'It changes the census, not the measured frontier. <a href="https://github.com/aburan28/crypto/blob/main/'
             f'{esc(SOURCES["primo_readme"])}">Integration boundary</a>.</p>'
             f'<p>Validated <code>fes-then-batched</code> costs '
             f'{ftb["ftb_over_inherited_f4_range"][0]:.3f}–{ftb["ftb_over_inherited_f4_range"][1]:.3f}× inherited '
             f'F4 at the calibration points, but remains '
             f'{min(x["ratio"] for x in ftb["distance_to_rho"]):.2f}–'
             f'{max(x["ratio"] for x in ftb["distance_to_rho"]):.2f}× matched rho. Its strict §5a order against '
             'inherited F4 is unresolved.</p>'
             '<h3>GPU FES end-to-end probe</h3><p>One pod, <code>[pcc:unverified]</code>, no independent replay. '
             'Wall improves while counted work worsens.</p><table><thead><tr><th>instance</th>'
             '<th>GPU counted / F4</th><th>F4 wall / GPU</th><th>CPU FES wall / GPU</th>'
             '<th>F4 / rho</th><th>GPU / rho</th></tr></thead><tbody>')
    for r in gpu["rows"]:
        cpu = "—" if r["cpu_fes_over_gpu_wall"] is None else f'{r["cpu_fes_over_gpu_wall"]:.1f}×'
        P.append(f'<tr><td>{esc(r["instance"])}</td><td>{r["gpu_over_inherited_counted"]:.1f}×</td>'
                 f'<td>{r["inherited_over_gpu_wall"]:.1f}×</td><td>{cpu}</td>'
                 f'<td>{r["inherited_over_rho"]:.0f}×</td><td>{r["gpu_over_rho"]:.0f}×</td></tr>')
    P.append('</tbody></table>'
             f'<p>Kernel scope: Gray-code FES is {1/gcomp["gray_over_old"]["fes26"]:.1f}× at n=26 and '
             f'{1/gcomp["gray_over_old"]["fes30"]:.1f}× at n=30; block-six adds '
             f'{1/gcomp["block_b6_over_gray"]["fes30"]:.2f}× at n=30 and '
             f'{1/gcomp["block_b6_over_gray"]["fes32"]:.2f}× at n=32 (about '
             f'{1/gcomp["fes30_block_b6_over_old"]:.0f}× cumulative at n=30). Component-only.</p>'
             '<h3>Rho, root finding, transfer and whole-Jacobian probes</h3>'
             f'<p>Lanes=8 uses {rust["rho_lanes8"]["ops_ratio"]:.3f}× operations at '
             f'{rust["rho_lanes8"]["e2e_wall_ratio"]:.3f}× E2E wall; lanes=32 uses '
             f'{rust["rho_lanes32"]["ops_ratio"]:.3f}× operations at '
             f'{rust["rho_lanes32"]["e2e_wall_ratio"]:.3f}× wall. Base negation rho still wins the §5a ranking. '
             f'Prime batched root finding preserves S and measures '
             f'{rust["rootfind_prime_batch"]["wall_ns_per_gae_ratio"]:.3f}× wall ns/GAE '
             f'[{rust["rootfind_prime_batch"]["wall_ci95"][0]:.3f}, '
             f'{rust["rootfind_prime_batch"]["wall_ci95"][1]:.3f}]. These are unverified L0 diagnostics.</p>'
             f'<p>The admitted transfer remeasurement has <strong>0/{transfer["rows"]} below rho</strong>: '
             f'{transfer["above"]} above and {transfer["unresolved_lower_bound"]} unresolved lower bounds. The '
             f'whole-Jacobian L0 probe is above the calibrated band in 7/7 cells for both arms and bottoms at '
             f'{fullj["min_group_only_ratio"]:.1f}× group-only, but its frozen slope rule fails, so it remains unresolved.</p>'
             '<h3>Construction bottlenecks</h3>'
             f'<p>Table-free <code>lin21-ht</code> uses {groebner["n41_memory_mb"]["linear"]:.1f} MB at n=41 '
             f'versus {groebner["n41_memory_mb"]["pair_floor"]:.1f} MB for the pair floor and reaches n=59 at '
             f'{groebner["n59_linear_memory_mb"]:.1f} MB. Its online count remains '
             f'{groebner["lin_over_pair_floor_range"][0]:.2f}–{groebner["lin_over_pair_floor_range"][1]:.2f}× the '
             'floor: a memory improvement, not a work-frontier change.</p><ul>')
    for s in folded["steps"]:
        P.append(f'<li><code>{esc(s["cell"])}</code>: {s["whole_ns_per_pair"]:.2f} ns/pair; streaming plus '
                 f'sort/fill is {s["stream_and_sort_ns_per_pair"]:.2f} ns/pair '
                 f'({100*s["stream_and_sort_share"]:.1f}%).</li>')
    P.append('</ul><table><thead><tr><th>cell</th><th>Low / Top build time [95%]</th><th>rounds</th>'
             '<th>dropped</th><th>identity mismatches</th></tr></thead><tbody>')
    for r in folded["layout"]:
        q = r["low_over_top_build"]
        P.append(f'<tr><td><code>{esc(r["cell"])}</code></td><td>{q["median"]:.3f} '
                 f'[{q["ci95"][0]:.3f}, {q["ci95"][1]:.3f}]</td><td>{r["rounds"]}</td>'
                 f'<td>{r["dropped"]}</td><td>{r["identity_mismatches"]}</td></tr>')
    P.append('</tbody></table><p>The old ECBench IDs remain frozen on Low; explicit <code>_v2</code> IDs name Top, '
             'preventing a silent benchmark mutation. The prime-leads chase is prospective/inconclusive and has no '
             'sub-square-root prime result.</p></section>')
    pk = doc["pkm_symmetric_component"]
    P.append('<section class="card" id="pkm-symmetric-component"><h2>Symmetric PKM tower, F4 stage at m = 4, outside the priced tables</h2>'
             f'<p>Writing the Kummer membership and S<sub>5</sub> in the elementary symmetric functions before expansion '
             f'(m = 4, N = 12, f4_fp, p = 786433, two random targets, uncontended) reduces the F4 stage from '
             f'{pk["before"]["field_ops"]:.3e} to {pk["after"]["field_ops"]:.3e} counted field operations '
             f'({pk["ops_ratio"]:.3g}×), the widest matrix from {pk["before"]["max_cols"]:,} to {pk["after"]["max_cols"]:,} '
             f'columns and the time per system from {pk["before"]["s_max"]:.3g} s to {pk["after"]["s_max"]:.3g} s '
             f'({pk["time_ratio"]:.3g}×). Class: {esc(pk["class"])}; no pipeline is priced and no curve verdict changes. '
             f'{esc(pk["validation"])}</p><table><thead><tr><th class="n">N</th><th>arm</th><th class="n">D</th>'
             '<th class="n">last productive</th><th class="n">widest matrix</th><th class="n">field ops</th>'
             '<th class="n">s per system</th></tr></thead><tbody>'
             + "".join(f'<tr><td class="n">{r["N"]}</td><td>{esc(r["arm"])}</td><td class="n">{r["D"]}</td>'
                       f'<td class="n">{r["last_productive"]}</td><td class="n">{r["max_cols"]:,}</td>'
                       f'<td class="n">{r["field_ops"]:.3e}</td><td class="n">{r["s_max"]:.3g}</td></tr>'
                       for r in pk["rows"])
             + f'</tbody></table><p><a href="https://github.com/aburan28/crypto/blob/main/{esc(pk["study"])}">Study</a>.</p></section>')

    head_cells = ('<th class="n">#</th><th>curve</th><th class="n">log₂ r</th><th>recipe</th>'
                  '<th class="n">m</th><th class="n">|F|</th><th class="n">K</th><th class="n">S, IC</th>'
                  '<th class="n">IC ops</th><th class="n">rho ops</th>'
                  '<th class="n">S, ref</th><th class="n">IC / rho</th><th class="n">S, floor</th>'
                  '<th class="n">× floor</th><th>phases</th><th>ok</th><th>validation</th>')
    ncols = 17

    def board_rows(g: str) -> None:
        for i, r in enumerate(by_regime[g], 1):
            b = r["best"]
            ci = (f'<br><span class="muted">[{g3(b["ratio_rho_ci"][0])}, {g3(b["ratio_rho_ci"][1])}]</span>'
                  if "ratio_rho_ci" in b else "")
            if "online_speedup" in b:
                ci += (f'<br><span class="muted">archived online-only rho/IC '
                       f'{g3(b["online_speedup"])}× '
                       f'[{g3(b["online_speedup_ci"][0])}, {g3(b["online_speedup_ci"][1])}]; '
                       'rho as built, without equal-advice control; '
                       f'{g3(b["online_speedup_canonical_step"])}× at the canonical step</span>'
                       f'<br><span class="muted">model: {g3(b["ic_online_over_precomputation_model"])}× slower online '
                       f'than a generic walk with the same set-up; break-even {g3(b["break_even_targets"])} targets</span>')
                if b["construction_artefact"]:
                    ci += (f'<br><span class="muted">curve construction exceeds rho\'s walk here (§23.9); '
                           f'without it {times(b["cold_ratio_without_curve_construction"])}</span>')
            if "ratio_rho_section23" in b:
                ci += (f'<br><span class="muted">was {times(b["ratio_rho_section23"])} cold, '
                       f'{g3(b["online_speedup_section23"])}× online-only ratio (§23, at v0)</span>')
            if "ratio_rho_rule_before" in b:
                ci += (f'<br><span class="muted">was {times(b["ratio_rho_rule_before"])} cold, '
                       f'{g3(b["online_speedup_rule_before"])}× online-only ratio ({b["before_label"]})</span>')
            if "ratio_rho_section21" in b:
                ci += (f'<br><span class="muted">was {times(b["ratio_rho_section21"])} (§21)</span>'
                       f'<br><span class="muted">derived one-target cold estimate: {times(b["one_target_cold_ratio_section20"])} '
                     f'(§20; not table A\'s measurement)</span>')
            rank = "—" if b.get("construction_artefact") else i
            P.append(f'<tr class="{"lead" if r["slug"] == L[g]["slug"] else ""}"><td class="n">{rank}</td>'
                     f'<td><span class="slug">{esc(r["slug"])}</span>{record_cell(r)}</td><td class="n">{r["log2_r"]:.1f}</td>'
                     f'<td class="recipe">{esc(b["label"])}</td><td class="n">{b["m"]}</td><td class="n">{b["base_points"]:,}</td>'
                     f'<td class="n">{b["columns"]:,}</td><td class="n">{g3(b["s"])}</td>'
                     f'<td class="n">{("2<sup>" + format(b["log2_total_gae"], ".2f") + "</sup> GAE") if "log2_total_gae" in b else "—"}</td>'
                     f'<td class="n">{("2<sup>" + format(r["reference_log2_total_gae"], ".2f") + "</sup> GAE") if "reference_log2_total_gae" in r else "—"}</td>'
                     f'<td class="n">{g3(r["reference_s"])}</td><td class="n"><span class="ratio">{times(b["ratio_rho"])}</span>{ci}</td>'
                     f'<td class="n">{g3(r["floor_s"])}</td><td class="n">{times(b["ratio_floor"])}</td><td>{phase_bar(b["phases_s"], b["s"])}</td>'
                     f'<td>{"✓" if b["verified"] else "✗"}</td>'
                     f'<td class="muted">{esc(r["validation"]["status"])}'
                     + (f'<br>sweep: {esc(gate.sweep_text(r["validation"]["sweep"]))}'
                        if "sweep" in r["validation"] else "") + '</td></tr>')


    def family_defs(code: str) -> str:
        f = doc["families"][code]
        defs = [("Unit", f"{f['unit']}. {f['unit_how']}"), ("Reference", f["reference"]),
                ("Floor", f["floor"]), ("Targets", f["targets"]), ("Status", f["status"])]
        if code == "A":
            defs.append(("Absolute operations", "Unavailable in these frozen timing rows; the cold "
                         "IC/rho ratio uses each matched timing reference. A dash means no counted "
                         "whole-pipeline operation total, not zero."))
            defs.append(("Online reading", "The archived online-only ratios compare IC after its reusable "
                         "set-up with rho as built in that experiment. They do not establish an equal-advice "
                         "online advantage. Later retained-setup claims were superseded by equal-advice "
                         "rho controls; see the frontier audit. The cold rows remain the ranked comparison."))
        steps = step_line(f)
        if code == "B":
            defs.append(("Absolute operations", "2^x GAE is log2 of the frozen mean total counted "
                         "group-addition equivalents for IC and matched rho, including setup. "
                         "These values are not wall-clock exponents."))
        if steps:
            defs.append(("Rho step", steps))
        return ('<dl class="defs">' + "".join(
            f'<div><dt>{esc(k)}</dt><dd>{rich(v)}</dd></div>' for k, v in defs) + '</dl>'
            f'<p class="muted">Read S, × ref and × floor in table {code} only.</p>')

    def family_table(code: str) -> None:
        f = doc["families"][code]
        multi = len(f["regimes"]) > 1
        P.append(f'<div class="scroll"><table><thead><tr>{head_cells}</tr></thead><tbody>')
        for g in f["regimes"]:
            if multi:
                P.append(f'<tr><td colspan="{ncols}"><span class="chip">{esc(REGIME_NAME[g])}</span></td></tr>')
            board_rows(g)
        P.append('</tbody></table></div>')

    # The board: the index, the chart, and what the three tables are.
    P.append('<section class="panel" id="board"><h2>The board</h2>'
             '<p>One row per curve: its best recipe, ranked within its table by the cold ratio to that table\'s '
             'reference, the whole method from set-up to a verified logarithm. <strong>There is no single unit '
             'here.</strong> Tables A, B and C below are priced in different units against different references '
             'and floors, stated at the head of each; S, × ref and × floor are comparable inside a table and '
             'nowhere else. Tables A and B solve one target per row, as AGENTS.md\'s one-target rule requires: '
             'A on one unseen public point per process against one-target rho on the same point (§23\'s comparison, '
             're-run at main as rule v9 against a matched rho, 64 points per size, rule v7\'s figures, against rho as '
             'then, kept as the before marks), B against the matched negation-map rho (ledger §18). Table C is a historical 32-target '
             'diagnostic. For the Koblitz rows of A the archived online-only ratio, the reading with rho at the canonical '
             'step and the generic-precomputation model sit beside the cold ratio as phase diagnostics; '
             'there is no equal-advice online speedup claim. The bar '
             'splits S into phases. A walked-target row on the ladder is resolved to about a factor 1.8 either '
             'way at three repetitions (ledger §13.7).</p>'
             f'<div class="scroll">{ratio_chart(board)}</div>'
             '<p class="muted">Each dot is a ratio to its own table\'s reference, in that table\'s unit; the '
             'three rows of dots are not comparable with one another.</p>'
             '<div class="legend">' + "".join(
                 f'<span><i style="background:var(--ph-{pid})"></i>{esc(n)}</span>' for pid, n, _ in PHASES)
             + '</div></section>')
    for code, anchor, title in (("A", "board-A", "Table A · Koblitz, one target"),
                                ("B", "board-B", "Table B · prime and random-binary ladder")):
        f = doc["families"][code]
        P.append(f'<section class="panel" id="{anchor}"><h2>{esc(title)} <span class="chip">{esc(f["section"])}</span></h2>'
                 + family_defs(code))
        family_table(code)
        P.append('</section>')

    P.append(tableb_binary_ksum_html(doc["tableb_binary_ksum_component"]))
    P.append(ksum_prune_html(doc["ksum_prune_component"]))
    P.append(tableb_rounds23_html(doc["tableb_rounds23_component"]))
    # Table B prime rows re-measured with the k = 5 sum table (outside tables A-C).
    tk = doc["tableb_ksum_component"]
    tt = tableb_ksum_text(tk)
    P.append(f'<section class="panel" id="tableb-ksum"><h2>{esc(tk["title"])} '
             '<span class="chip">outside tables A–C</span> <span class="chip">counted component</span></h2>'
             f'<p>{esc(tt["intro"])}</p><div class="scroll"><table><thead><tr><th>Curve</th><th>Role</th><th>w</th>'
             '<th>Table B before-mark (another harness)</th><th>Strictest incumbent: S</th><th>S, ksum5</th>'
             '<th>ksum5 / incumbent [95%]</th><th>Per-replicate ratios</th><th>S, rho-neg</th>'
             '<th>Distance remaining: ksum5 / rho-neg</th><th>ksum5 / bsgs-neg</th></tr></thead><tbody>')
    for c in tt["cells"]:
        P.append(f'<tr><td><code>{esc(c["slug"])}</code></td><td>{esc(c["role"])}</td><td>{c["w"]}</td>'
                 f'<td>{esc(c["before"])}</td><td>{esc(c["incumbent"])}</td><td>{c["ksum5"]}</td>'
                 f'<td><b>{c["ratio"]}</b> {c["ci"]}</td><td>{c["reps"]}</td><td>{c["rho_s"]}</td>'
                 f'<td>{c["gap_rho"]}</td><td>{c["over_bsgs"]}</td></tr>')
    P.append('</tbody></table></div>'
             f'<p>{esc(tt["rule"])}</p><ul>' + "".join(f"<li>{esc(x)}</li>" for x in tt["scope"]) + '</ul>'
             f'<p>{gh(tk["report"], "Report")} · {gh(tk["protocol"], "PROTOCOL.md")} · '
             f'{gh(tk["source"], "summary.json")}.</p>'
             f'<p class="muted">{esc(tk["validation"])}</p></section>')

    # Table C: the Koblitz batch, a historical diagnostic.
    fc = doc["families"]["C"]
    P.append(f'<section class="panel" id="batch"><h2>Table C · Koblitz, 32 targets in a batch '
             f'<span class="chip">{esc(fc["section"])}</span></h2>'
             '<p>The collection thread\'s rounds before §23 solved 32 targets together and priced them per target '
             'against batch rho on the same 32 (§19–§22). Under the one-target rule that is a historical '
             'diagnostic, not a primary comparison; it is kept here with its §21 figure as the before mark and '
             'the one-target cold ratio §20 derived from this run (shared phases plus one mean descent, against '
             'single-target rho), which table A\'s measured figure replaces. The phase split is the most detailed '
             'the thread has.</p>'
             + family_defs("C"))
    family_table("C")
    P.append('</section>')


    # Table D: the Joux-Vitse sieve, a weak class, against a strong rho.
    D = doc["jv_sieve_weak_class"]
    if D["comparison_status"] != "eligible":
        P.append('<section class="panel" id="jv-sieve"><h2>Table D · Joux–Vitse historical study</h2>'
                 f'<p><strong>Comparison withheld.</strong> {esc(D["scope"])}</p>'
                 '<p>The archived report predates corrected hash accounting and executable control acceptance. '
                 'Its ratios, price-band rankings and exponent estimates are historical observations; '
                 'K1/K2 and exponent qualification are withheld. Interrupted-attempt costs are incomplete.</p>'
                 f'<p><a href="{GITHUB}{D["qualification"]}">Review qualification</a> · '
                 f'<a href="{GITHUB}{D["source"]}">Native analysis with explicit eligibility</a></p><ul>')
        P.extend(f'<li>{esc(reason)}</li>' for reason in D["comparison_blockers"])
        P.append('</ul></section>')
    else:
        P.append('<section class="panel" id="jv-sieve"><h2>Table D · Joux–Vitse sieve on E(F<sub>p⁶</sub>), '
                 'weak class only <span class="chip">outside tables A–C</span></h2>'
                 f'<p><strong>{esc(D["scope"])}</strong></p>'
                 '<p>S = F<sub>p</sub> multiplications / (331·√ℓ), the harness unit; S⁺ also charges every F<sub>p</sub> '
                 'addition, lookup and native operation one multiplication. Reference: Pollard rho with the negation '
                 'map, batched inversion and distinguished points on the same instances, in the harness price and in '
                 'a tuned price that credits rho alone. Ratios are paired by instance, intervals are 95% bootstrap; '
                 'below 1 is the sieve cheaper, and the gap is a distance, not a gate.</p>'
                 '<div class="scroll"><table><thead><tr><th class="n">p</th><th class="n">log₂ ℓ</th><th class="n">S sieve</th>'
                 '<th class="n">S⁺ sieve</th><th class="n">S rho (harness / tuned)</th><th class="n">sieve/rho S (harness)</th>'
                 '<th class="n">sieve/rho S (tuned)</th><th class="n">sieve/rho S⁺ (harness)</th>'
                 '<th class="n">sieve/rho S⁺ (tuned)</th><th>§5a band</th></tr></thead><tbody>')
        def _ci(x):
            return f"{x['mean']:.4g} [{x['ci95'][0]:.3g}, {x['ci95'][1]:.3g}]"
        def _rc(x):
            return f"{x['ratio']:.4g} [{x['ci95'][0]:.3g}, {x['ci95'][1]:.3g}]"
        for r in D["rows"]:
            io = r["ic_over_rho"]
            P.append(f'<tr><td class="n">{r["p"]}</td><td class="n">{r["log2_l"]:.1f}</td><td class="n">{_ci(r["ic_S"])}</td>'
                     f'<td class="n">{_ci(r["ic_S_plus"])}</td>'
                     f'<td class="n">{r["rho_S_harness"]["mean"]:.3f} / {r["rho_S_tuned"]["mean"]:.3f}</td>'
                     f'<td class="n">{_rc(io["S_harness"])}</td><td class="n">{_rc(io["S_tuned"])}</td>'
                     f'<td class="n">{_rc(io["S_plus_harness"])}</td><td class="n">{_rc(io["S_plus_tuned"])}</td>'
                     f'<td>{"sieve below rho at every weight" if r["ranked_across_band"] else "unresolved at some weight"}</td></tr>')
        ex, er = D["exponent_ic"], D["exponent_rho_harness"]
        P.append('</tbody></table></div>'
                 f'<p>Fitted exponent of total multiplications in ℓ: sieve {ex["slope"]:.3f} '
                 f'[{ex["ci95"][0]:.3f}, {ex["ci95"][1]:.3f}] (theory 1/3); strong rho {er["slope"]:.3f} '
                 f'[{er["ci95"][0]:.3f}, {er["ci95"][1]:.3f}] (theory 1/2). K1 fired at p = '
                 f'{esc(str(D["K1_killed_at_p"] or "none"))}; K2 narrowed at p = {esc(str(D["K2_narrowed_at_p"] or "none"))}. '
                 f'Source: <a href="{GITHUB}{D["source"]}">{esc(D["source"])}</a>.</p></section>')

    # Every recipe, every curve (the ladder).
    ladder = [r for r in board if r["regime"] in ("prime", "char2")]
    variants = []
    for r in ladder:
        for v in r["recipes"]:
            if v["variant"] not in variants:
                variants.append(v["variant"])
    P.append('<section class="panel" id="recipes"><h2>Every recipe on every ladder curve</h2>'
             '<p>Table B only: ratio to the matched rho for each variant the ladder ran, three repetitions averaged. '
             'The minimum per curve is the row on the board. The balanced recipe sizes the base at the '
             'family optimum F = (c·#E·t/k)<sup>1/3</sup>, which is 0.75·r<sup>1/6</sup> in S on a '
             'prime-order curve (ledger §11.2): a rising cost against a flat reference, so this family '
             'has no crossover to find at any size.</p><div class="scroll"><table><thead><tr><th>recipe</th>')
    for r in ladder:
        P.append(f'<th class="n" title="{esc(r["slug"])}">{"p" if r["regime"] == "prime" else "b"}·{r["log2_r"]:.1f}</th>')
    P.append('</tr></thead><tbody>')
    for vname in variants:
        P.append(f'<tr><td>{esc(VARIANTS.get(vname, vname))}</td>')
        for r in ladder:
            v = next((x for x in r["recipes"] if x["variant"] == vname), None)
            best = v == r["best"]
            cell = times(v["ratio_rho"]) if v else "—"
            P.append(f'<td class="n">{"<strong>" + cell + "</strong>" if best else cell}</td>')
        P.append('</tr>')
    P.append('</tbody></table></div><p class="muted">Column heads: p = prime field, b = random binary, '
             'then log₂ r. Hover a head for the curve\'s slug.</p></section>')

    # Step by step.
    ex = doc["exponents"]
    head_kob = next(r for r in board if r["regime"] == "koblitz_batch"
                    and r["slug"] == L["koblitz_batch"]["slug"])["best"]
    head_pr = next(r for r in board if r["slug"] == L["prime"]["slug"])["best"]
    rows_steps = [
        ("setup", "#E by Schoof / Koblitz recurrence, factor, clear the cofactor", "one-off; Koblitz: 25–171 units a base point at 2^27.8 and up", "—", "—"),
        ("factor_base", "Base of |F| points: small abscissae (prime), a subspace (binary), Frobenius orbits (Koblitz)", "|F|; the balanced optimum puts |F| ∝ r^{1/3}", "prime", "factor_base"),
        ("constructions", "Orbit map, point index and decomposition classes around the work (Koblitz); built once per base since §21", "per base point; 0.4–16% of S after §21 (ledger §21.3)", "—", "—"),
        ("table", "All |F|(|F|+1)/2 pair sums, folded by negation or by ⟨σ, −1⟩; on the ladder counted inside the factor base", "|F|² / (4t) stored pairs, t the fold", "—", "—"),
        ("relations", "Draw a target, ask the PDP oracle whether it is a sum of m base points, keep verified hits", "trials ≈ (K+1) / ceiling; per trial one table probe (m = 2) or |F| (m = 3)", "prime", "relations"),
        ("linear_algebra", "Relations as rows over Z/rZ; dense Gauss–Jordan (ladder) or filter + block Wiedemann (Koblitz)", "dense K³, sparse ~K·weight", "prime", "linear_algebra"),
        ("descent", "Each target decomposed over the logged base: an m = 2 or 3 whole-base scan", "≈ 2r / |F|² probes per target; does not amortise over targets", "—", "—"),
        ("verify", "Re-add every relation; check [d]G = Q for every target", "one scalar multiplication per target", "—", "—"),
    ]
    P.append('<section class="panel" id="steps"><h2>The ECDLP, step by step</h2>'
             '<p>What each phase computes, what it costs, and how fast it grows. The exponent α is the fit of that '
             'phase\'s operations to r<sup>α</sup> on the Round-5 ladder (table B, in GAE) for the balanced recipe; rho grows as '
             'r<sup>1/2</sup>, so a phase with α above ½ loses ground at every size. The share columns are the '
             'phase\'s part of S on each family\'s leading row.</p><div class="scroll"><table><thead><tr>'
             '<th>phase</th><th>what it does</th><th>cost model</th><th class="n">α prime</th><th class="n">α binary</th>'
             f'<th class="n">share · Koblitz batch 2^{L["koblitz_batch"]["log2_r"]:.0f} (§22)</th><th class="n">share · prime 2^{L["prime"]["log2_r"]:.1f}</th></tr></thead><tbody>')
    for pid, what, model, _, fitkey in rows_steps:
        name = next(n for i, n, _ in PHASES if i == pid)
        ap = ex["prime"]["phases"].get(fitkey, {}).get("alpha") if fitkey != "—" else None
        ab = ex["char2"]["phases"].get(fitkey, {}).get("alpha") if fitkey != "—" else None
        sk = head_kob["phases_s"].get(pid)
        sp = head_pr["phases_s"].get(pid)
        share_k = f"{100 * sk / head_kob['s']:.1f}%" if sk else "—"
        share_p = f"{100 * sp / head_pr['s']:.1f}%" if sp else "—"
        P.append(f'<tr><td><i style="display:inline-block;width:9px;height:9px;border-radius:2px;background:var(--ph-{pid});margin-right:6px"></i>{esc(name)}</td>'
                 f'<td>{esc(what)}</td><td>{esc(model)}</td>'
                 f'<td class="n">{g3(ap) if ap is not None else "—"}</td><td class="n">{g3(ab) if ab is not None else "—"}</td>'
                 f'<td class="n">{share_k}</td><td class="n">{share_p}</td></tr>')
    P.append(f'<tr><td><strong>Whole method</strong></td><td>all of the above, cold</td><td>family optimum S ∝ r<sup>1/6</sup></td>'
             f'<td class="n"><strong>{g3(ex["prime"]["phases"]["total"]["alpha"])}</strong></td>'
             f'<td class="n"><strong>{g3(ex["char2"]["phases"]["total"]["alpha"])}</strong></td><td class="n">100%</td><td class="n">100%</td></tr>'
             f'<tr><td>Matched rho</td><td>negation-map r-adding walk, distinguished points</td><td>√(πr/2A)</td>'
             f'<td class="n">{g3(ex["prime"]["rho_matched"]["alpha"])}</td><td class="n">{g3(ex["char2"]["rho_matched"]["alpha"])}</td><td class="n">—</td><td class="n">—</td></tr>')
    P.append('</tbody></table></div>'
             f'<p>At the Koblitz batch headline (§22) the pipeline stored {head_kob["stored_pairs"]:,} pairs, collected '
             f'{head_kob["relations"]:,} relations from {head_kob["summands_scanned"]:,} scanned summands, reduced '
             f'{head_kob["la_rows_in"]} rows to a Wiedemann core of dimension {head_kob["la_core_dimension"]}, and '
             f'spent {g3(head_kob["descent_trials_per_target"])} descent trials per target. Koblitz top-end exponent, '
             f'ratio·√n against r over the four largest sizes: β = {g3(ex["koblitz"]["beta"])} '
             f'[{g3(ex["koblitz"]["ci"][0])}, {g3(ex["koblitz"]["ci"][1])}], against the law\'s 1/6 and the model\'s '
             f'{ex["koblitz"]["model"]}; it cannot yet tell them apart. The ladder\'s rho fits sit under ½ because '
             'set-up still shows at these sizes (ledger §18.5).</p></section>')

    # PDP oracles.
    oracle_names = []
    for o in doc["oracles"]:
        for k in o["oracles"]:
            if k not in oracle_names:
                oracle_names.append(k)
    P.append('<section class="panel" id="pdp"><h2>The point decomposition problem, per target</h2>'
             '<p>Every oracle answers the same question on the same Semaev systems: is this target a sum of m base '
             'points? Cost is group-addition equivalents per target, found and refuted averaged; FFD is the first '
             'fall degree of the Weil-restricted system. The pair table answers in 0–25 units where F4 needs 10<sup>2</sup>–10<sup>6</sup> '
             'and SAT more, which is why the board\'s recipes use it. Zero disagreements on every cell.</p>'
             '<div class="scroll"><table><thead><tr><th>curve</th><th class="n">n</th><th class="n">m</th>'
             '<th class="n">ℓ</th><th class="n">unknowns</th><th class="n">FFD</th><th class="n">hit rate</th>'
             + "".join(f'<th class="n">{esc(k)}</th>' for k in oracle_names) + '</tr></thead><tbody>')
    for o in doc["oracles"]:
        ffd = "—" if o["ffd"][0] is None else (str(o["ffd"][0]) if o["ffd"][0] == o["ffd"][1] else f"{o['ffd'][0]}–{o['ffd'][1]}")
        P.append(f'<tr><td><span class="slug">{esc(o["slug"])}</span></td><td class="n">{o["n"]}</td><td class="n">{o["m"]}</td>'
                 f'<td class="n">{o["dimension"]}</td><td class="n">{o["unknowns"]}</td><td class="n">{ffd}</td>'
                 f'<td class="n">{o["hit_rate"]:.2f}</td>')
        for k in oracle_names:
            v = o["oracles"].get(k)
            if v is None:
                P.append('<td class="n">—</td>')
            elif v["inconclusive"] and not (v["found"] or v["refuted"]):
                P.append('<td class="n muted">no answer</td>')
            else:
                P.append(f'<td class="n">{g3(v["gae_per_target"])}</td>')
        P.append('</tr>')
    P.append(f'</tbody></table></div><p class="muted">Source: <code>{esc(SOURCES["oracles"])}</code>, a stage '
             'diagnostic: one phase priced alone is not a speed (AGENTS.md §2).</p></section>')

    # The curve roster.
    fam_order = ("koblitz", "subfield", "binary", "prime")
    P.append('<section class="panel" id="curves"><h2>Every curve the repository names</h2>'
             '<p>From the curve registry. The slug is the curve\'s name in text; the EC1 alias identifies the exact '
             'representation measured (subgroup and generator included) for comparisons across repositories. '
             'Legacy spellings are what older notes and frozen reports called the curve.</p>')
    cr = doc["curve_records"]
    P.append(f'<p id="curve-records"><strong>Curve records.</strong> Identity comes from {gh(cr["registry"])}. '
             f'IC curve records follow the schema {gh(cr["schema"])} and live in {gh(cr["yaml"])} '
             f'({cr["yaml_records"]} records), which carries each curve\'s <code>factor_base_refs</code> and '
             f'<code>factor_base_link_status</code>. {cr["board_curves_in_yaml"]} of the {cr["board_curves"]} curves '
             f'on the board have a record there, and {cr["board_curves_factor_base_reconciled"]} have a reconciled '
             'factor base. This registry overview uses current links. Frozen measurement rows retain '
             'their original link metadata; registry updates do not change their validation status.</p>')
    for fam in fam_order:
        rows = [c for c in doc["roster"] if c["family"] == fam]
        if not rows:
            continue
        P.append(f'<details {"open" if fam == "koblitz" else ""}><summary>{esc(fam)} · {len(rows)} curves · '
                 f'{sum(c["on_board"] for c in rows)} on the board</summary><div class="scroll"><table><thead><tr>'
                 '<th>slug</th><th>field</th><th>coefficients</th><th class="n">#E bits</th><th>EC1</th>'
                 '<th>also called</th><th>curves.yaml</th><th>board</th></tr></thead><tbody>')
        for c in rows:
            ec1 = ", ".join(c["ec1"]) if c["ec1"] else f'<span class="muted">{esc(c["ec1_unresolved"])}</span>'
            also = ", ".join(c["standard"] + c["legacy"])
            P.append(f'<tr><td><span class="slug">{esc(c["slug"])}</span></td><td>{esc(c["field"])}</td>'
                     f'<td>{esc(c["coefficients"])}</td><td class="n">{c["order_bits"]}</td>'
                     f'<td><code>{ec1 if c["ec1"] else ""}</code>{"" if c["ec1"] else ec1}</td>'
                     f'<td>{esc(also)}</td><td>{esc(c["curves_yaml_key"] or "—")}</td>'
                     f'<td>{"✓" if c["on_board"] else ""}</td></tr>')
        P.append('</tbody></table></div></details>')
    P.append('</section>')

    # Native observations are rendered without recomputing a comparison.
    P.append('<section id="conductor-gap-counts"><h2>Large-prime conductor-gap counted diagnostics</h2>'
             '<p>Eight independent one-target workloads per fixed curve, no transported targets. '
             'Counted S leaves native work unpriced. These observations remain outside tables A–C '
             'and the full-cost rankings.</p><table><thead><tr><th>ell</th><th>IC floor/crater</th>'
             '<th>99% interval</th></tr></thead><tbody>')
    for session in doc["conductor_gap_count_diagnostic"]["sessions"]:
        observed = session["arms"]["ic-mitm"]["cross_curve"]
        P.append(f'<tr><td>{session["ell"]}</td><td>{observed["ratio_floor_over_crater"]:.6f}</td>'
                 f'<td>{observed["ci99"][0]:.6f} to {observed["ci99"][1]:.6f}</td></tr>')
    P.append('</tbody></table>' + gh(SOURCES["conductor_gap_counts"], 'Native analysis and source records') + '</section>')

    f4 = doc["f4_fp_ic_component"]
    P.append('<section id="f4-fp-ic-component"><h2>F<sub>p</sub> Gröbner engine '
             '(<code>f4_fp</code>) in the Jacobian-cover IC</h2>'
             f'<p>Component speed-up, class {esc(f4["class"])}: <code>f4_fp</code> before and after '
             f'#1717 in {esc(f4["pipeline"])}, same seeds and relations. Both builds recorded '
             '<code>solved=true</code> and <code>correct=true</code> for every DLP row; the '
             'archived rows have no recovered-scalar certificate for an independent replay. '
             'It moves no row of tables A–C. S/rho is a lower-bound '
             'comparison because native work is not emitted.</p>'
             '<table><thead><tr><th>p</th><th>seed</th><th>relations</th><th>S before</th>'
             '<th>S after</th><th>before ÷ after</th><th>S/rho before</th>'
             '<th>S/rho after</th></tr></thead><tbody>')
    for r in f4["dlp"]:
        P.append(f'<tr><td>{r["p"]}</td><td>{r["seed"]}</td><td>{r["relations"]}</td>'
                 f'<td>{r["s_before"]:.4g}</td><td>{r["s_after"]:.4g}</td>'
                 f'<td>{r["s_ratio"]:.2f}</td><td>{r["s_over_rho_before"]:.0f}</td>'
                 f'<td>{r["s_over_rho_after"]:.0f}</td></tr>')
    P.append('</tbody></table>' + gh(SOURCES["f4_fp_ic_effect"], 'Frozen engineering summary') + '</section>')
    P.append(ghs_html(doc["ghs_weak_n4_component"]))
    ls = doc["jv_cover_linear_stage_component"]
    P.append('<section id="jv-cover-linear-stage-component"><h2>Linear stage after F4 (sparse FGLM) in the Jacobian-cover IC</h2>'
             f'<p>Component speed-up, class {esc(ls["class"])}: the dense linear stage against sparse FGLM '
             f'(Wiedemann / Berlekamp–Massey on M<sub>x<sub>n</sub></sub>, shift-chain eigenvectors) in {esc(ls["pipeline"])}, '
             'same binary and seeds, the same relations, every DLP solved and verified by both arms. It moves no row '
             'of tables A–C. S/rho is a lower-bound comparison (unpriced native work is not emitted); the sparse '
             'column is the distance remaining to rho.</p>'
             '<table><thead><tr><th>p</th><th>seed</th><th>relations</th><th>S dense</th><th>S sparse</th>'
             '<th>dense ÷ sparse</th><th>S/rho dense</th><th>S/rho sparse</th></tr></thead><tbody>')
    for r in ls["dlp"]:
        P.append(f'<tr><td>{r["p"]}</td><td>{r["seed"]}</td><td>{r["relations"]}</td><td>{r["s_before"]:.4g}</td>'
                 f'<td>{r["s_after"]:.4g}</td><td>{r["s_ratio"]:.2f}</td><td>{r["s_over_rho_before"]:.0f}</td>'
                 f'<td>{r["s_over_rho_after"]:.0f}</td></tr>')
    P.append('</tbody></table>' + gh(ls["study"], 'Study, run report and raw records') + '</section>')

    pg = doc["postgb_linear_stage_component"]
    P.append('<section id="postgb-linear-stage-component"><h2>Linear stage after F4 across Gröbner-basis corpora</h2>'
             f'<p>Component speed-up, class {esc(pg["class"])}, in {esc(pg["unit"])}: from a monic grevlex F4 basis to '
             f'every checked F<sub>p</sub> point, on {pg["systems"]} systems in five families. Leader: '
             '<code>zero_dim_la::fast_stage</code> (transposed Krylov, Berlekamp–Massey, gcd(f, x<sup>p</sup> − x) roots, '
             'rational univariate read-out, AVX-512/AVX2 kernels), now the default <code>JV_LIN</code>. Incumbent: sparse '
             'FGLM (the section above). Every arm returned the same solution set on every system; fast gave up (and fell '
             f'back to dense) on {len(pg["gave_up"])}. Counted multiplications (sparse ÷ fast '
             f'{pg["counted_range"][0]:.2f}–{pg["counted_range"][1]:.2f}×) are reported, not ranked. '
             f'It moves no row of tables A–C. {esc(pg["validation"])}</p>'
             '<table><thead><tr><th>family</th><th>systems</th><th>δ</th><th>sparse ms</th><th>fast ms</th>'
             '<th>sparse ÷ fast [95%]</th><th>dense ÷ fast</th><th>portable fast</th><th>host A</th>'
             '<th>counted sparse ÷ fast</th></tr></thead><tbody>')
    for f in pg["families"]:
        dl = f"{f['delta'][0]}" if f["delta"][0] == f["delta"][1] else f"{f['delta'][0]}–{f['delta'][1]}"
        P.append(f'<tr><td>{esc(f["family"])}</td><td>{f["systems"]}</td><td>{dl}</td><td>{f["sparse_ms"]:.4g}</td>'
                 f'<td>{f["fast_ms"]:.4g}</td><td><b>{f["sparse_over_fast"]:.2f}</b> [{f["ci95"][0]:.2f}, {f["ci95"][1]:.2f}]</td>'
                 f'<td>{"—" if f["dense_over_fast"] is None else format(f["dense_over_fast"], ".1f")}</td>'
                 f'<td>{f["portable"]:.2f}</td><td>{"—" if f["host_a"] is None else format(f["host_a"], ".2f")}</td>'
                 f'<td>{f["counted"][0]:.2f}–{f["counted"][1]:.2f}</td></tr>')
    P.append('</tbody></table><p>Inside the IC run (<code>jv_cover --exp dlp</code>, same seeds and relations, '
             '<code>JV_LIN=sparse</code> → <code>fast</code>, same-process plain and negation-map rho; every log '
             f'verified). Counted S changes by {100 * pg["s_change"][0]:+.1f}% to {100 * pg["s_change"][1]:+.1f}%; S over '
             'the negation-map rho, the matched §5a reference, is the distance remaining.</p>'
             '<table><thead><tr><th>p</th><th>seed</th><th>relations</th><th>linear stage s</th><th>lin ÷</th>'
             '<th>S</th><th>S/rho</th><th>S/rho (negation map)</th></tr></thead><tbody>')
    for r in pg["dlp"]:
        P.append(f'<tr><td>{r["p"]}</td><td>{r["seed"]}</td><td>{r["relations"]}</td>'
                 f'<td>{r["lin_s"][0]:.1f} → {r["lin_s"][1]:.1f}</td><td><b>{r["lin_ratio"]:.2f}×</b></td>'
                 f'<td>{r["s"][0]:.4g} → {r["s"][1]:.4g}</td><td>{r["s_over_rho"][0]:.0f} → {r["s_over_rho"][1]:.0f}</td>'
                 f'<td>{r["s_over_rho_neg"][0]:.0f} → <b>{r["s_over_rho_neg"][1]:.0f}</b></td></tr>')
    P.append('</tbody></table>' + gh(pg["study"], 'Study, report, run records and validation') + '</section>')

    al = doc["algebraic_ladder"]
    st = al["slope_ic_trials"]
    P.append('<section id="algebraic-ic-ladder-20261024"><h2>Algebraic-decomposition IC ladder (linear two-summand S3)</h2>'
             '<p>Owner criterion (2026-10-24): relations come from solving summation-polynomial systems over an '
             'algebraically defined factor base, with no table collisions. The Weil descent of S3 is linear in the '
             'symmetric unknowns (x1+x2, x1x2) over the factor base x ∈ span{1..z<sup>d−1</sup>}. One-target cold '
             'solves, every scalar verified, beside same-process strong rho. It moves no row of tables A–C. '
             f'Slope of log<sub>2</sub>(trials) per bit of n: {st["slope_log2_per_n"]:.3f} '
             f'[{st["boot95"][0]:.3f}, {st["boot95"][1]:.3f}]; the F4 algebraic arm: {al["f4_slope"]:.3f}. '
             'The last column is the distance remaining to rho.</p>'
             '<table><thead><tr><th>a</th><th>n</th><th>d</th><th>cofactor</th><th>targets</th><th>mean trials</th>'
             '<th>mean IC s</th><th>mean rho s</th><th>IC ÷ rho (wall)</th></tr></thead><tbody>')
    for r in al["rungs"]:
        P.append(f'<tr><td>{r["a"]}</td><td>{r["n"]}</td><td>{r["d"]}</td><td>{r["cofactor"]}</td><td>{r["targets"]}</td>'
                 f'<td>{r["mean_ic_trials"]:,.0f}</td><td>{r["mean_ic_s"]:.4g}</td><td>{r["mean_rho_s"]:.3g}</td>'
                 f'<td>{r["ic_over_rho_wall"]:,.0f}</td></tr>')
    P.append('</tbody></table>' + gh(al["study"], 'Study, report, raw records and validation') + '</section>')
    P.append(ghs2_html(doc["ghs_weak_n4v2_component"]))
    P.append(ghs_cd_chain_html(doc["ghs_weak_cd_chain_component"]))
    P.append(ghs_relstage_html(doc["ghs_weak_relstage_component"]))
    P.append(ghs_blreuse_html(doc["ghs_weak_blreuse_component"]))
    P.append(ghs_nrmlz_html(doc["ghs_weak_nrmlz_component"]))
    P.append(ghs_headline_dl1_html(doc["ghs_weak_headline_dl1"]))

    n83 = doc["n83_tier1_cold_holdout"]
    baseline = n83["paired_intervals"]["k1120|k1152"]
    close = n83["paired_intervals"]["k1120|k1104"]
    P.append('<section id="n83-tier1-cold-20261016"><h2>N83 Tier 1 cold factor-base holdout</h2>'
             '<p>Five sealed one-target points; 25 independently replayed IC arms and five '
             'same-point rho solves on one GitHub-hosted cloud instance. K1152 ran A/B on '
             'each point. The frozen selection status is <code>' +
             esc(n83["selection_status"]) + '</code>; selected candidate <code>' +
             esc(n83["selected_candidate_id"] or "null") + '</code>.</p>'
             f'<p>K1120 saves {baseline["mean_ms"] / 1000:.3f} s against K1152 '
             f'(paired 95% {baseline["lower_95_ms"] / 1000:.3f} to '
             f'{baseline["upper_95_ms"] / 1000:.3f} s). Its {close["mean_ms"] / 1000:.3f} s '
             f'advantage over K1104 has a 95% interval of '
             f'{close["lower_95_ms"] / 1000:.3f} to '
             f'{close["upper_95_ms"] / 1000:.3f} s.</p>'
             '<div class="scroll"><table><thead><tr><th>K</th><th>Usable points</th>'
             '<th>Columns</th><th>Cold s</th><th>Setup s</th><th>Rank s</th>'
             '<th>Target s</th><th>Rho online s</th><th>Cold IC / rho online</th>'
             '<th>Peak RSS MiB</th></tr></thead><tbody>')
    for k in (1104, 1108, 1120, 1152):
        item = n83["pipelines"][f"k{k}"]
        P.append(f'<tr><td>{k}</td><td>{item["actual_usable_points"]:,}</td>'
                 f'<td>{item["effective_columns"]:,}</td>'
                 f'<td>{item["mean_cold_process_ms"] / 1000:.3f}</td>'
                 f'<td>{item["mean_setup_ms"] / 1000:.3f}</td>'
                 f'<td>{item["mean_rank_stage_ms"] / 1000:.3f}</td>'
                 f'<td>{item["mean_targets_total_ms"] / 1000:.3f}</td>'
                 f'<td>{item["mean_rho_online_ms"] / 1000:.3f}</td>'
                 f'<td>{item["mean_cold_over_rho_online"]:.3f}</td>'
                 f'<td>{item["max_peak_rss_bytes"] / 1048576:.1f}</td></tr>')
    P.append('</tbody></table></div><p>The cold interval includes base and index '
             'construction, relation rank, target recovery and producer verification. '
             'Rho starts with its target-dependent walk and ends after scalar verification. '
             'This Tier 1 wall-time panel uses its own unit and sits outside the '
             'operation-unit S rankings.</p>' +
             gh(n83["source"], 'Frozen IC1 rows and candidate identities') + '</section>')

    k = doc["k4_v4_component"]

    def rh(v, fmt="{:.2e}"):
        return "—" if v is None else "–".join(fmt.format(x) for x in v)

    P.append('<section id="k4-v4-line"><h2>k = 4 decomposition oracle on curves with rational 2-torsion, '
             'outside tables A–C</h2>'
             f'<p>Before: {esc(k["before"])}. After: {esc(k["after"])}. Both end to end over '
             f'F<sub>p⁴</sub> ({k["e19_curves"]} and {k["e24_curves"]} curves, every logarithm verified), '
             'every phase charged in F<sub>p</sub> multiplications against 16 matched negation walks per curve. '
             f'Handover from each pipeline&rsquo;s own constants: 2<sup>{k["e19_handover_log2_n"]:.1f}</sup> &rarr; '
             f'2<sup>{k["e24_handover_log2_n"]:.1f}</sup> (extrapolated). Class: {esc(k["class"])}, a constant; '
             f'every row still {rh(k["e24_s_over_rho_all"])}&times; slower than rho.</p>'
             '<div class="scroll"><table><thead><tr><th>p</th><th>log2 n</th><th>E19 S/rho</th>'
             '<th>E24 S/rho</th><th>E19 / E24 (by seed)</th><th>E19 C per call</th><th>E24 C per call</th>'
             '</tr></thead><tbody>')
    for z in k["rows"]:
        P.append(f'<tr><td>{z["p"]}</td><td>{z["log2_n"]:.1f}</td><td>{rh(z["e19_s_over_rho"])}</td>'
                 f'<td>{rh(z["e24_s_over_rho"])}</td><td>{rh(z["e19_over_e24_by_seed"], "{:.0f}")}</td>'
                 f'<td>{rh(z["e19_c_median"])}</td><td>{rh(z["e24_c_median"])}</td></tr>')
    g = k["gls"]
    P.append('</tbody></table></div>' + gh(k["source"], 'Frozen study summary')
             + f'<h3>The GLS endomorphism on the V₄ line (E25)</h3><p>Before: {esc(g["before"])}. '
             f'After: {esc(g["after"])}. Same curve, base and target stream ({g["curves"]} GLS curves, '
             f'h = 16, every logarithm verified); handover from each arm&rsquo;s own constants '
             f'2<sup>{g["handover_log2_n_a"]:.1f}</sup> &rarr; 2<sup>{g["handover_log2_n_b"]:.1f}</sup> '
             f'(extrapolated). Class: {esc(g["class"])}, a constant, on this family only.</p>'
             '<div class="scroll"><table><thead><tr><th>p</th><th>seed</th><th>log2 n</th><th>cols A / B</th>'
             '<th>S_A / S_B</th><th>S_A / rho (negation)</th><th>S_B / rho (±ψ)</th></tr></thead><tbody>')
    for z in g["rows"]:
        P.append(f'<tr><td>{z["p"]}</td><td>{z["seed"]}</td><td>{z["log2_n"]:.1f}</td>'
                 f'<td>{z["columns"][0]} / {z["columns"][1]}</td><td>{z["s_a_over_s_b"]:.2f}</td>'
                 f'<td>{z["s_a_over_rho_negation"]:.2e}</td><td>{z["s_b_over_rho_psi"]:.2e}</td></tr>')
    e = k["e31"]
    R = lambda r, f="{:.2f}": f"{f.format(r[0])}–{f.format(r[1])}×"
    P.append('</tbody></table></div>' + gh(g["source"], 'Frozen study summary')
             + '<h3>The chain solve (E31)</h3><p>' + esc(("The chain solve (E31, phase speed-up). E25's k = 4 solve replaced by its P₂-chain solve, identical decompositions on every call; per call {pa} (A) and {pb} (B) fewer F_p multiplications. End to end on E25's 20 arm runs S_E25 / S_A is {a0} at 0 GAE, {a1} at 0.1 and {a2} at 1 (ahead across the §5a band under the registered model). B is {b0} at 0 GAE but, with its pivot-selection pass priced, falls behind E25 at 0.1 and 1 GAE: its rank is unresolved across the band. Distance remaining to the matched ⟨±ψ⟩ rho: A {r0} at 0 GAE (E25 {e0}); rho ahead at every weight. Class: engineering, a constant; validated (note §9.21–§9.24).").format(
                 pa=R(e["per_call_a"]), pb=R(e["per_call_b"]), a0=R(e["e25_over_a"][0]),
                 a1=R(e["e25_over_a"][1]), a2=R(e["e25_over_a"][2], "{:.3f}"), b0=R(e["e25_over_b"][0]),
                 r0=R(e["s_over_rho_a"][0], "{:.2e}"), e0=R(e["s_over_rho_e25"][0], "{:.2e}"))) + '</p>'
             '<div class="scroll"><table><thead><tr><th>p</th><th>seed</th><th>arm</th><th>S E25</th><th>S A</th>'
             '<th>S B</th><th>E25 / A (0, 0.1, 1 GAE)</th><th>E25 / B (0 GAE)</th><th>S_A / rho (0 GAE)</th>'
             '</tr></thead><tbody>')
    for z in e["rows"]:
        P.append(f'<tr><td>{z["p"]}</td><td>{z["seed"]}</td><td>{z["arm"]}</td><td>{z["S_E25"]:.2e}</td>'
                 f'<td>{z["S_A"]:.2e}</td><td>{z["S_B"]:.2e}</td><td>{z["E25_over_A"][0]:.2f}, '
                 f'{z["E25_over_A"][1]:.2f}, {z["E25_over_A"][2]:.3f}</td><td>{z["E25_over_B"][0]:.2f}</td>'
                 f'<td>{z["S_over_rho_A"][0]:.2e}</td></tr>')
    P.append('</tbody></table></div>' + gh(e["source"], 'Frozen study summary'))
    e = k["e27"]
    P.append('<h3>The matched walk made stronger (E27)</h3><p>' + esc(("The matched walk made stronger (E27, reference correction). Karatsuba F_p⁴ products and the norm inversions of 16 lockstep walks batched by Montgomery's trick take an affine addition from {a0} to {a1} F_p multiplications ({a2} with the batch share); every walk is bit-identical across the three arithmetics. The matched ⟨±ψ⟩ / negation walk becomes {w} cheaper; the index-calculus side, whose non-solve F_p⁴ work is about 2 % of S, only {ic}. Every row therefore moves further from rho, by {g0} at 0 GAE, {g1} at 0.1 and {g2} at 1; distance remaining {d0} at 0 GAE. Rho ahead at every weight. Class: a correction to the rho reference, not an improvement; validated (independent replay 11/11 runs, note §9.25 and §9.29).").format(a0=e["add_cost"][0], a1=e["add_cost"][1], a2="66.3–66.7", w=R(e["walk_ratio"], "{:.3f}"), ic=R(e["ic_ratio"], "{:.4f}"), g0=R(e["growth"][0], "{:.3f}"), g1=R(e["growth"][1], "{:.3f}"), g2=R(e["growth"][2], "{:.3f}"), d0=R(e["dist_new"][0], "{:.2e}"))) + '</p>'
             '<div class="scroll"><table><thead><tr><th>p</th><th>seed</th><th>arm</th><th>S (E31 A)</th>'
             '<th>S (E27)</th><th>rho E25 walk</th><th>rho E27 walk</th><th>S / rho before → after (0 GAE)</th>'
             '<th>growth (0, 0.1, 1 GAE)</th></tr></thead><tbody>')
    for z in e["rows"]:
        P.append(f'<tr><td>{z["p"]}</td><td>{z["seed"]}</td><td>{z["arm"]}</td><td>{z["S_A"]:.3e}</td>'
                 f'<td>{z["S_AK"]:.3e}</td><td>{z["rho_e25"]:.4g}</td><td>{z["rho_e27"]:.4g}</td>'
                 f'<td>{z["dist_old"][0]:.3e} → {z["dist_new"][0]:.3e}</td>'
                 f'<td>{z["growth"][0]:.3f}, {z["growth"][1]:.3f}, {z["growth"][2]:.3f}</td></tr>')
    P.append('</tbody></table></div>' + gh(e["source"], 'Frozen study summary') + ' · '
             + gh(e["validation"], 'Validation'))
    e = k["e30"]
    P2 = lambda r, f="{:.3f}": f"{f.format(r[0])} to {f.format(r[1])} %"
    P.append('<h3>Trivial products repriced (E30)</h3><p>' + esc(("Trivial products repriced (E30, accounting). An audit of E27's records reprices every F_p multiplication by 0, 1 or an F_p element inside an F_p⁴ product at what it would really cost: such products are {s} of S on the index-calculus side and at most 0.0002 % of the walk, so the distance to the matched rho changes by {c0} at 0 GAE, {c1} at 0.1 and {c2} at 1. Every other field reproduces E27's. Class: accounting, not an improvement; validated (independent replay, note §9.28 and §9.32). E28 (ψ fold on E19's τ_T line) and E29 (order-24 twist action on E18's j = 0 line) were replayed and their measured stages verified, but are not shown: E28's end-to-end S is a model and E29 has no index-calculus cost, so neither can pass the validation gate (note §9.30–§9.31; research/e28_tau_20261030, research/e29_twists_20261030).").format(s=P2(e["share"]), c0=P2(e["change"][0]), c1=P2(e["change"][1], "{:.4f}"), c2=P2(e["change"][2], "{:.4f}"))) + '</p>'
             '<div class="scroll"><table><thead><tr><th>p</th><th>seed</th><th>arm</th><th>S (E27)</th>'
             '<th>trivial-product saving</th><th>share of S</th><th>walk saving</th>'
             '<th>distance change (0, 0.1, 1 GAE)</th></tr></thead><tbody>')
    for z in e["rows"]:
        P.append(f'<tr><td>{z["p"]}</td><td>{z["seed"]}</td><td>{z["arm"]}</td><td>{z["S_K"]:.3e}</td>'
                 f'<td>{z["saving"]:.3e}</td><td>{100 * z["saving_share"]:.3f} %</td>'
                 f'<td>{z["walk_saving"]:.3g}</td><td>'
                 + ", ".join(f"{100 * x:.4f} %" for x in z["distance_change"]) + '</td></tr>')
    P.append('</tbody></table></div>' + gh(e["source"], 'Frozen study summary') + ' · '
             + gh(e["validation"], 'Validation'))
    t = glv_e32_e34_text(k)
    for key, h in (("e32", "The handover ladder (E32)"), ("e33", "Solver B's pivot selection counted (E33)")):
        src = k[key]
        P.append(f'<h3>{esc(h)}</h3><p>' + esc(t[key]) + '</p><div class="scroll"><table><thead><tr>'
                 + "".join(f"<th>{esc(c)}</th>" for c in t[key + "_head"]) + '</tr></thead><tbody>')
        for r in t[key + "_rows"]:
            P.append("<tr>" + "".join(f"<td>{esc(c)}</td>" for c in r) + "</tr>")
        P.append('</tbody></table></div>' + gh(src["source"], 'Frozen study summary') + ' · '
                 + gh(src["validation"], 'Validation') + ' · ' + gh(src["report"], 'Report'))
    P.append('<h3>A cheaper order-24 walk (E34, not shown as a row)</h3><p>' + esc(t["e34"]) + '</p>'
             + gh(k["e34"]["source"], 'Frozen study summary') + ' · '
             + gh(k["e34"]["validator_report"], 'Validator report'))
    P.append('<h3>Macaulay rows stored from their lead (E40)</h3><p>' + esc(t["e40"]) + '</p>'
             '<div class="scroll"><table><thead><tr>'
             + "".join(f"<th>{esc(c)}</th>" for c in t["e40_head"]) + '</tr></thead><tbody>')
    for r in t["e40_rows"]:
        P.append("<tr>" + "".join(f"<td>{esc(c)}</td>" for c in r) + "</tr>")
    P.append('</tbody></table></div>' + gh(k["e40"]["source"], 'Frozen study summary') + ' · '
             + gh(k["e40"]["validation"], 'Validation') + ' · ' + gh(k["e40"]["report"], 'Report'))
    P.append('<h3>Pivot rules F, S and H (E39)</h3><p>' + esc(t["e39"]) + '</p>'
             '<div class="scroll"><table><thead><tr>'
             + "".join(f"<th>{esc(c)}</th>" for c in t["e39_head"]) + '</tr></thead><tbody>')
    for r in t["e39_rows"]:
        P.append("<tr>" + "".join(f"<td>{esc(c)}</td>" for c in r) + "</tr>")
    P.append('</tbody></table></div>' + gh(k["e39"]["source"], 'Frozen study summary') + ' · '
             + gh(k["e39"]["validation"], 'Validation') + ' · ' + gh(k["e39"]["report"], 'Report'))
    P.append('<h3>The order-24 shortfall was noise (E41, not shown as a row)</h3><p>' + esc(t["e41"]) + '</p>'
             + gh(k["e41"]["source"], 'Frozen study summary') + ' · '
             + gh(k["e41"]["validator_report"], 'Validator report') + '</section>')
    b = doc["bitop_prime_ladder"]
    t = bitop_text(b)
    P.append(f'<section class="card" id="bitop-prime-ladder"><h2>{esc(t["title"])}, outside the priced tables</h2>'
             f'<p>{rich(t["lead"])}</p>'
             f'<p><strong>Class:</strong> {esc(t["class"])}. <strong>Unit:</strong> <code>{esc(t["unit"])}</code>. '
             f'<strong>Scope:</strong> {esc(t["scope"])} '
             f'{gh(b["protocol"], "Protocol")} · {gh(b["source"], "Frozen summary")}.</p>'
             f'<p>{rich(t["fits_note"])}</p>'
             '<div class="scroll"><table><thead><tr><th>Arm</th><th>Bits</th><th>Tier</th><th class="n">Sizes</th>'
             '<th class="n">Runs</th><th class="n">α additions [95%]</th><th class="n">α bitop/v1 [95%]</th>'
             '<th class="n">× floor [95%]</th></tr></thead><tbody>')
    for f in b["fits"]:
        aa, aac = fmt_ci(f["alpha_additions"], f["alpha_additions_ci95"], ".3f")
        ab, abc = fmt_ci(f["alpha_bitops"], f["alpha_bitops_ci95"], ".3f")
        rf, rfc = fmt_ci(f["ratio_to_floor"], f["ratio_to_floor_ci95"], ".3g")
        P.append(f'<tr><td><code>{esc(f["arm"])}</code></td><td>{esc(f["bits"])}</td><td>{esc(f["tier"])}</td>'
                 f'<td class="n">{f["sizes"]}</td><td class="n">{f["runs"]:,}</td>'
                 f'<td class="n">{aa} <span class="muted">{aac}</span></td>'
                 f'<td class="n">{ab} <span class="muted">{abc}</span></td>'
                 f'<td class="n">{rf} <span class="muted">{rfc}</span></td></tr>')
    P.append(f'</tbody></table></div><p class="muted">{esc(t["aa"])}</p><p>{rich(t["gap_note"])}</p>'
             '<div class="scroll"><table><thead><tr><th class="n">Bits</th>'
             + "".join(f'<th class="n">{esc(x)}</th>' for x in t["gap_labels"]) + '</tr></thead><tbody>')
    for row in b["gap_to_rho"]["rows"]:
        P.append(f'<tr><td class="n">{row[0]}</td>' + "".join(f'<td class="n">{g3(v)}</td>' for v in row[1:]) + '</tr>')
    h = doc["hyperelliptic_bitop_reprice"]
    t = hec_text(h)
    P.append(f'<section class="card" id="hyperelliptic-bitop"><h2>{esc(t["title"])}, outside the priced tables</h2>'
             f'<p>{rich(t["lead"])}</p>'
             f'<p><strong>Class:</strong> {esc(t["class"])}. <strong>Unit:</strong> <code>{esc(t["unit"])}</code>. '
             f'<strong>Scope:</strong> {esc(t["scope"])} {esc(t["convention"])} '
             f'{gh(h["readme"], "Study")} · {gh(h["protocol"], "Protocol")} · {gh(h["source"], "Frozen analysis")} · '
             f'{gh(h["before"]["source"], "Round seven (before)")}.</p>'
             f'<p>{rich(t["rows_note"])}</p>'
             '<div class="scroll"><table><thead><tr><th class="n">g</th><th class="n">p</th><th class="n">N</th>'
             '<th class="n">IC/rho bitop/v1 [95%]</th><th class="n">Excl. validation</th>'
             '<th class="n">Post hoc: no rho precompute</th><th class="n">Post hoc: IC oracle ×2</th>'
             '<th class="n">In-situ, full-width rho</th></tr></thead><tbody>')
    for r in h["rows"]:
        v, ci = fmt_ci(r["ic_over_rho"], r["ic_over_rho_ci95"], ".3f")
        P.append(f'<tr><td class="n">{r["genus"]}</td><td class="n">{r["p"]}</td><td class="n">{r["n"]:,}</td>'
                 f'<td class="n">{v} <span class="muted">{ci}</span></td>'
                 f'<td class="n">{r["excluding_validation"]:.3f}</td>'
                 f'<td class="n">{r["post_hoc_without_rho_precompute"]:.3f}</td>'
                 f'<td class="n">{r["post_hoc_oracle_doubled"]:.3f}</td>'
                 f'<td class="n">{r["in_situ_full_width_rho"]:.3f}</td></tr>')
    P.append(f'</tbody></table></div><p>{rich(t["slopes_note"])}</p>'
             '<div class="scroll"><table><thead><tr><th class="n">Genus</th><th class="n">Rows</th>'
             '<th class="n">Slope [95%]</th></tr></thead><tbody>')
    for f in h["slopes"]:
        v, ci = fmt_ci(f["slope"], f["slope_ci95"], "+.3f")
        P.append(f'<tr><td class="n">{f["genus"]}</td><td class="n">{f["rows"]}</td>'
                 f'<td class="n">{v} <span class="muted">{ci}</span></td></tr>')
    P.append('</tbody></table></div></section>')

    finalist = doc["n83_tier1_finalist"]
    P.append('<section id="n83-tier1-finalist-20261017"><h2>N83 sixteen-point Tier 1 factor-base frontier</h2>'
             '<p>Eight exact configurations, each with a fresh one-target IC process and '
             'a same-point rho solve on each of sixteen sealed public points. Two cloud '
             'hosts and all 128 pairs passed independent replay. The frozen online and '
             'cold configuration selectors both report <code>' +
             esc(finalist["online_selection_status"]) + '</code>. K1107 lowers '
             'cold process cost against the K1120 reference within both root layouts.</p>'
             '<div class="scroll"><table><thead><tr><th>Configuration</th>'
             '<th>Usable points</th><th>Columns</th><th>Online median ms</th>'
             '<th>Cold mean s</th><th>Median rho / IC online</th>'
             '<th>IC faster / 16</th></tr></thead><tbody>')
    for item in finalist["candidates"]:
        P.append(f'<tr><td>{esc(item["label"])}</td>'
                 f'<td>{item["actual_usable_points"]:,}</td>'
                 f'<td>{item["effective_columns"]:,}</td>'
                 f'<td>{item["online_median_ms"]:.3f}</td>'
                 f'<td>{item["cold_mean_s"]:.3f}</td>'
                 f'<td>{item["rho_over_ic_online_median"]:.3f}</td>'
                 f'<td>{item["ic_faster_points"]}/16</td></tr>')
    P.append('</tbody></table></div><p>The online interval starts after reusable '
             'preparation; the cold interval charges it. All 28 candidate pairs use '
             'the frozen exact sign-flip and Bonferroni rule. These Tier 1 wall times '
             'remain separate from operation-unit S rankings.</p>' +
             gh(finalist["source"], 'Frozen 132 IC1 rows') + ' · ' +
             gh(finalist["report"], 'Provider-bound result and graph') + '</section>')

    # Footer.
    P.append('<footer><p><strong>What this is not.</strong> A view of frozen measurements, class accounting: no row '
             'here was measured for this page, and nothing is a speedup. Records kept in other units, wall-clock '
             'panels and batched producers awaiting independent replay, are in '
             '<a href="https://github.com/aburan28/crypto/blob/main/docs/ic/BOUNDARY_TARGETS.md">docs/ic/BOUNDARY_TARGETS.md</a>; the canonical page is the '
             '<a href="https://isogeny-labs.github.io/crypto/scoreboard/">index-calculus scoreboard</a>. No IC pipeline has been priced '
             'end to end on ECC2K-130 or on the m = 83 confidence gate (AGENTS.md §8a).</p>'
             f'<p>Current through ledger §{LEDGER_COVERED_THROUGH}; latest frontier audit '
             f'{esc(doc["latest_frontier_audit"]["date"])}. Built by '
             '<code>scripts/build_ic_leaderboard.py</code> from: '
             + ", ".join(f'<code>{esc(v["path"])}</code> ({v["sha256"][:12]})' for v in doc["sources"].values())
             + '. Curves are named by ICV1 slug (<a href="https://github.com/aburan28/crypto/blob/main/docs/curves/ICV1.md">docs/curves/ICV1.md</a>); '
             f'curve records: {gh(SOURCES["curves_schema"])} and {gh(SOURCES["curves_yaml"])} '
             '(<a href="#curve-records">coverage</a>).</p></footer></div>')
    # Presentation only: new diagnostic counts/ratios are derived in Rust and
    # supplied as a native-generated fragment, never recomputed here.
    if doc.get("native_augmentation"):
        P.append((REPO / "docs/ic/ecbench-diagnostics.fragment.html").read_text())
    body = "\n".join(P)
    body += "<!-- BEGIN P192 BASEFIELD 20261129 -->\n" + p192_basefield_html(doc["p192_basefield_component"]) + "\n<!-- END P192 BASEFIELD 20261129 -->\n"
    body += "<!-- BEGIN RELATION IDENTITY 20261117 -->\n" + relation_identity_html(doc["relation_identity_component"]) + "\n<!-- END RELATION IDENTITY 20261117 -->\n"
    body += P192_ROUND72_START + "\n" + p192_round72_html(doc["p192_round72_component"]) + "\n" + P192_ROUND72_END + "\n"
    if standalone:
        return ('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
                '<meta name="viewport" content="width=device-width, initial-scale=1">\n'
                '<meta name="description" content="Every curve priced end to end by index calculus in this '
                'repository, with the best recipe, the phase split and the ratio to matched Pollard rho.">\n'
                f"{head}</head>\n<body>\n{body}\n</body>\n</html>\n")
    return head + body + "\n"


def stable(o):
    """Round every float to 12 significant figures.

    Phase totals are sums and means of many frozen readings, and their last
    one or two digits differ between Python builds (summation and mean
    rounding), which made `--check` call the committed file stale on a
    runner whose interpreter differed from the author's.  Twelve figures is
    far below anything the page or a ratio reads, and identical everywhere.
    """
    if isinstance(o, float):
        return float(f"{o:.12g}") if math.isfinite(o) else o
    if isinstance(o, dict):
        return {k: stable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [stable(v) for v in o]
    return o


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh-p192-basefield", action="store_true", help="refresh local component only; no full-build/gate assertion")
    ap.add_argument("--refresh-relation-identity", action="store_true", help="refresh only frozen identity component; no full-build/gate assertion")
    ap.add_argument("--refresh-p192-round72", action="store_true", help="refresh only frozen Round72 component; no full-build/gate assertion")
    ap.add_argument("--check-p192-round72", action="store_true", help="check only Round72 rendering and source pins; no full-build/gate assertion")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--artifact", type=Path)
    ap.add_argument("--allow-unvalidated", action="store_true",
                    help="local build only: mark rows without a VALIDATION.json 'unvalidated' "
                         "instead of refusing them (CI never passes this)")
    args = ap.parse_args()
    if args.refresh_p192_round72 or args.check_p192_round72:
        if (args.check or args.allow_unvalidated or args.artifact or args.refresh_p192_basefield
                or args.refresh_relation_identity or (args.refresh_p192_round72 and args.check_p192_round72)):
            ap.error("Round72 component mode must be used alone; it does not replace full --check")
        return refresh_p192_round72(check_only=args.check_p192_round72)
    if args.refresh_p192_basefield:
        if args.check or args.allow_unvalidated or args.artifact or args.refresh_relation_identity:
            ap.error("component-only refresh cannot stand in for full --check")
        return refresh_p192_basefield()
    if args.refresh_relation_identity:
        if args.check or args.allow_unvalidated or args.artifact:
            ap.error("component-only refresh cannot stand in for full --check")
        return refresh_relation_identity()
    if args.check and args.allow_unvalidated:
        ap.error("--check never allows unvalidated rows")
    doc = build(allow_unvalidated=args.allow_unvalidated)
    # Round only the JSON: rendering compares recipe rows by identity.
    serialized = stable(doc)
    # This diagnostic copies native results without Python-derived arithmetic;
    # preserve their full binary64 values instead of rounding their evidence.
    serialized["n83_matched_process_diagnostic"] = doc["n83_matched_process_diagnostic"]
    serialized["n83_basis_setup_diagnostic"] = doc["n83_basis_setup_diagnostic"]
    serialized["relation_identity_component"] = doc["relation_identity_component"]
    serialized["p192_basefield_component"] = doc["p192_basefield_component"]
    serialized["p192_round72_component"] = doc["p192_round72_component"]
    outs = {OUT_JSON: json.dumps(serialized, indent=1, ensure_ascii=False) + "\n",
            OUT_MD: markdown(doc), OUT_HTML: page(doc, standalone=True)}
    if args.check:
        sections = [int(m) for m in re.findall(r"^## (\d+)\.", (REPO / LEDGER).read_text(), re.M)]
        latest = max(sections, default=0)
        if latest > LEDGER_COVERED_THROUGH:
            print(f"{LEDGER} has §{latest}; the leaderboard is current through §{LEDGER_COVERED_THROUGH}. "
                  "Point SOURCES at the round's frozen files and regenerate, or confirm the round "
                  "changes nothing on the page; then raise LEDGER_COVERED_THROUGH (AGENTS.md §7b).",
                  file=sys.stderr)
            return 1
        stale = [str(p.relative_to(REPO)) for p, t in outs.items()
                 if not p.exists() or p.read_text() != t]
        for s in stale:
            print(f"{s} is stale; run scripts/build_ic_leaderboard.py", file=sys.stderr)
            actual = (REPO / s).read_text().splitlines() if (REPO / s).exists() else []
            expected = outs[REPO / s].splitlines()
            for line in islice(difflib.unified_diff(actual, expected, fromfile=f"{s} (committed)",
                                                   tofile=f"{s} (generated)", n=1), 24):
                print(line, file=sys.stderr)
        return 1 if stale else 0
    for p, t in outs.items():
        p.write_text(t)
        print(f"wrote {p.relative_to(REPO)}")
    if args.artifact:
        args.artifact.write_text(page(doc, standalone=False))
        print(f"wrote {args.artifact}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
