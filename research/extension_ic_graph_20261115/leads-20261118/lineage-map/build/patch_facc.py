#!/usr/bin/env python3
"""F-acc: charge the roots_by_incidence walk's modular additions.

lineage-map/PROTOCOL.md section 1 (F-acc). The frozen callers take `.0` and
drop the (adds, lookups) counters; lookups are charged inside the function
(words(3*lookups)), but the additions were charged nowhere on the run50 path
(the 2026-12-04 07:30 audit: "This preserves paired CROSSMUL ratios but keeps
absolute costs and exponent fits as lower bounds"). This patch:

 1. tracks the walk's conditional reductions (`b0 -= p`) in the returned
    `adds` counter — it becomes adds + subs, the full modular-addition work
    of the walk — charging the tracking as word ops alongside the existing
    slot-index charge (words(3*lookups + subs));
 2. charges the returned counter at the four `.0` call sites via
    hook_adds(p, adds) (the F_p-addition primitive), so every arm of the
    composition run carries the same incidence charge.

The internal jv_sieve.rs callers keep their 3-tuple binding; their reported
`enum_adds` counter now includes the conditional reductions (a reported
counter, not an output-compared field; recorded in the execution log).

Usage: python3 -I patch_facc.py <mini23 dir>
"""
import sys

root = sys.argv[1]
sieve = root + "/src/cryptanalysis/jv_sieve.rs"


def sub(path, old, new):
    s = open(path).read()
    assert s.count(old) == 1, f"{path}: anchor not unique/found: {old[:70]!r}"
    open(path, "w").write(s.replace(old, new))


# F1: track the conditional reductions.
sub(sieve,
    "    let (mut adds, mut lookups) = (0u64, 0u64);",
    "    let (mut adds, mut lookups, mut subs) = (0u64, 0u64, 0u64);")

# F2: count the conditional reduction inside the walk.
sub(sieve,
    """        for b1 in 1..pu {
            b0 += v;
            if b0 >= p {
                b0 -= p;
            }
            adds += 1;
            lookups += 1;""",
    """        for b1 in 1..pu {
            b0 += v;
            if b0 >= p {
                b0 -= p;
                subs += 1; // F-acc: the conditional reduction is F_p addition work
            }
            adds += 1;
            lookups += 1;""")

# F3: charge the tracking and return the full modular-addition work.
sub(sieve,
    """    super::jv_bitops::words(3 * lookups);
    (out, adds, lookups)""",
    """    // F-acc: the conditional-reduction tracking is word work, charged with
    // the slot-index charge; the returned `adds` is now adds + subs, the full
    // modular-addition work of the walk (the frozen callers dropped it).
    super::jv_bitops::words(3 * lookups + subs);
    (out, adds + subs, lookups)""")

# F4-F7: charge at the four `.0` call sites.
FACC_CALL = """{ind}// F-acc: charge the incidence walk's modular additions (the frozen caller
{ind}// dropped them; the slot lookups are charged inside the function).
{ind}let (hints, inc_adds, _inc_lookups) = {call}spec.p, &nu, &ab, &mut slot);
{ind}work::hook_adds(spec.p, inc_adds);"""

for rel, ind, call in [
    ("run50/jv_extension_deferred_pair_dlp.rs", "        ", "sieve::roots_by_incidence("),
    ("run50/jv_extension_quadratic_pair_dlp.rs", "        ", "sieve::roots_by_incidence("),
    ("run50/jv_extension_sparse_dlp.rs", "        ", "sieve::roots_by_incidence("),
    ("cryptanalysis/jv_sieve_two_large_prime_dlp.rs", "            ", "roots_by_incidence("),
]:
    path = f"{root}/src/{rel}"
    old = f"{ind}let hints = {call}spec.p, &nu, &ab, &mut slot).0;"
    new = FACC_CALL.format(ind=ind, call=call)
    sub(path, old, new)

print("facc patch applied")
