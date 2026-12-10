#!/usr/bin/env python3
"""Finite-size scope check for the Liu-Zhang-Ren deterministic prime-field
preprint (opencryptology.org/2026/3020) under the parameter interface quoted
in crypto:research/prime_cube_threshold_20261207/DETERMINISTIC_LEAD_REVIEW.md.

Spec as quoted by the review (not re-derived from the PDF, whose text
extraction inverted ceiling/floor symbols in places - the review's PDF
SHA-256s are recorded in SCOPE-CHECK.md):

  b   = ceil(log2 p)
  m   = max(2, ceil(ceil(log2 (b + 2)) ^ (1/4)))
  rho = residual-network width bound, rho <= log2(4 m)   (Saroha's critique)
  eps = 2^-17                                             (preprint)

The review states that with eps = 2^-17 "the recursion cannot start under the
critique's stated interface" but does not quote the interface inequality
verbatim. This check therefore reports initiability under an explicit
threshold tau on rho (tau = 17 = log2(1/eps), and tau = 4 for completeness)
and labels the assumption. It reproduces the review's own parameter check,
computes the m breakpoints b_k, and tabulates (b-range, m, rho_max, startable).
"""
import math

def ceil_log2(n: int) -> int:
    assert n >= 1
    return (n - 1).bit_length()

def m_of_b(b: int) -> int:
    a = ceil_log2(b + 2)
    k = 1
    while k ** 4 < a:
        k += 1
    return max(2, k)

def b_min_for_m(k: int) -> int:
    """Smallest b with m_of_b(b) >= k, by binary search (m monotone in b)."""
    lo, hi = 1, 1
    while m_of_b(hi) < k:
        hi *= 2
    lo = hi // 2
    while lo < hi:
        mid = (lo + hi) // 2
        if m_of_b(mid) >= k:
            hi = mid
        else:
            lo = mid + 1
    return lo

def main() -> None:
    # Review's own check, verbatim in intent.
    a = lambda b: (b + 1).bit_length()
    m = lambda b: max(2, next(x for x in range(1, 5) if x ** 4 >= a(b)))
    assert all(m(b) == 2 for b in range(1, 65535))
    assert m(65535) == 3
    print("review parameter check: PASS")

    # Cross-check against the spec implementation.
    assert all(m_of_b(b) == m(b) for b in range(1, 200000))
    assert m_of_b(65535) == 3 and m_of_b(65534) == 2

    breakpoints = {k: b_min_for_m(k) for k in (3, 4, 5, 6)}
    print("m breakpoints (smallest b with m >= k):")
    for k, b in breakpoints.items():
        print(f"  m >= {k}:  b >= {b}  (= 2^{int(math.log2(b + 2))}-class bound)")

    print()
    print("| b range | m | rho_max = log2(4m) | startable @ tau=17 | startable @ tau=4 |")
    print("|---|---|---|---|---|")
    rows = [
        (1, breakpoints[3] - 1, 2),
        (breakpoints[3], breakpoints[4] - 1, 3),
        (breakpoints[4], breakpoints[5] - 1, 4),
    ]
    for lo, hi, mv in rows:
        rho = math.log2(4 * mv)
        print(f"| {lo} .. {hi} | {mv} | {rho:.3f} | "
              f"{'yes' if rho >= 17 else 'no'} | {'yes' if rho >= 4 else 'no'} |")
    print()
    print("Conclusion: m <= 3 for every b < "
          f"{breakpoints[4]} (i.e. every p below 2^{int(math.log2(breakpoints[4] + 2))}), "
          "so rho <= log2(12) ~ 3.585 and the specified recursion cannot "
          "start under any interface threshold tau >= 4, in particular the "
          "review's tau = 17 = log2(1/eps) with eps = 2^-17. The claim's "
          "finite costs are vacuous at every feasible field size; this "
          "scopes, but does not verify, the cost theorem.")

if __name__ == "__main__":
    main()
