# G23 · Test criteria

Parent [G22](../g22/README.md) at d3552bd. Keep the original point encoding and one independent affine membership test per bucket. Target two variable-total or three fixed-total labels in a prime-order group. The main proposed improvement is a sublinear list threshold via an auxiliary bipartite graph of equations, with polynomially many buckets, a short random seed and a linear bit-edge predicate. Aim for the G22 scale S=(r/F)^(1/(m−1)) up to logarithms. Quantify any loss and what the method can and cannot establish.

1. Expand a hypothetical test point using m−1 list points in a fixed row. Cancel the unknown internal labels of a graph of actual rows to enforce a dense weighted sum test. Check both totals, all signs, demands, exceptional values and the exact projection over the true field. The existence of a graph without its compatibility and rank implications is insufficient.
2. Audit the graph cuts controlling the second moment. Include arbitrary cross-edge matches and buckets with three or more selected inputs elsewhere in the pool. Compare the cut exponents with exact small edge deletions and sample affine equations directly. Seek a growing graph approaching the limiting exponent of this proof.
3. Price the use of many buckets, including any prehash, family choice, code comparison, local degree, description length, list access, output, cold rank work, verification, memory, failures and retries. Separate evaluation rank from full column rank. Test whether stronger coverage can be purchased by additional short seeds.
4. Include exhaustive small checks and adversarial balanced injections. Use fresh matched streams on previously verified public toy curves, including p=3329, RNG seed 2303329, at least twelve builds and both coefficient types. Compare prescribed compressed, balanced adversarial and shuffled encodings with identical accepted code words. Measure projected dimension and invisible directions. Avoid treating a finite benchmark as an asymptotic argument.

A failure of the flow rank, cut inequality, averaged contamination estimate, bucket conditioning, or evaluation transfer falsifies the respective step. No random permutation of the point labels may be assumed in the fixed-code claim.

## Additional held-out fixtures

For a fresh curve check beyond the two familiar public fixtures, take the first prime p at or above each of 2617 and 2833. Use a=5 and the least positive constant term giving a nonsingular curve with prime order r distinct from p and p+1. Take seeds 2300000+p, twelve matched builds and exactly the same layouts, thresholds and tag rules. Publish both curves and all outcomes. The ecdb metadata retry returned HTTP 503, so enumerate and verify these small synthetic public fixtures locally.
