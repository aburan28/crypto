def median: sort as $xs | ($xs | length) as $n | ($xs[((($n - 1) / 2) | floor)] + $xs[(($n / 2) | floor)]) / 2;
def relation_keys: map(.verified_relation_keys[]?) | unique;
def summary: {
  n: length,
  attempts: (map(.targets) | add),
  reported: (map(.reported_targets) | add),
  success: (map(.attempts_with_verified_relations) | add),
  distinct: (relation_keys | length),
  distinct_per_invocation_sum: (map(.distinct_verified_relations) | add),
  charged_seconds: (map(.elapsed_including_independent_check_ns) | add / 1e9),
  pilot_seconds: (map(.elapsed_ns) | add / 1e9),
  peak_kib: (map(.peak_process_rss_kib) | max),
  solver_ms: (map(.solver_ms) | add),
  symbolic_ms_rounded: (map(.symbolic_ms_rounded) | add),
  triangular_ms_rounded: (map(.triangular_ms_rounded) | add),
  residual_ms_rounded: (map(.residual_ms_rounded) | add),
  basis_update_ms_rounded: (map(.basis_update_ms_rounded) | add),
  verification_ms: (map(.oracle_s) | add * 1000),
  recovery_ms: (map(.recovery_s) | add * 1000),
  group_failures: (map(.group_check_failures) | add),
  oracle_failures: (map(.oracle_failures) | add),
  timeouts: (map(.timeouts) | add),
  oversize: (map(.oversize) | add),
  nonzero_exit: (map(select(.child_status != 0 or .measurement_status != 0)) | length),
  mismatches: (map(select(.outcomes_match_first_control == false)) | length)
} | . + {rate: (.distinct / .charged_seconds), native_rate: (.distinct / .pilot_seconds)};
group_by([.case, .mode, .variant])[] | {
  case: .[0].case,
  mode: .[0].mode,
  variant: .[0].variant,
  relation_keys_match: ((map(select(.arm == "control")) | relation_keys) == (map(select(.arm != "control")) | relation_keys)),
  control: (map(select(.arm == "control")) | summary),
  candidate: (map(select(.arm != "control")) | summary),
  round_gains_pct: (group_by(.round) | map(
    (map(select(.arm == "control")) | summary) as $a |
    (map(select(.arm != "control")) | summary) as $b |
    100 * (($b.rate / $a.rate) - 1))),
  aa_spread_pct: (group_by(.round) | map(
    (map(select(.arm == "control") | .elapsed_including_independent_check_ns)) |
    100 * (max / min - 1)))
} | . + {
  pooled_gain_pct: (100 * (.candidate.rate / .control.rate - 1)),
  rss_saving_pct: (100 * (1 - .candidate.peak_kib / .control.peak_kib)),
  median_round_gain_pct: (.round_gains_pct | median)
}
