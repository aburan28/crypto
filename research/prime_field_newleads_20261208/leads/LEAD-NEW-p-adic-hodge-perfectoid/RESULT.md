# p-adic Hodge theory proxy experiment

- Closure: **POSITIVE** under the producer's absolute-correlation threshold.
- The producer recorded 20 curves, four each at 101, 103, 107, 109 and 113. [pcc:unverified]

The field named `hodge_tate_weight` stores the least nonnegative residue of `4*a**3 + 27*b**2` modulo p. Its sample mean is 52.35. The response is `sqrt(pi * n / 2)`, where n counts affine points on each curve. Its sample mean is approximately 12.90. [Producer](run.py) · [Saved curve records](closure_result.json)

The Pearson correlation of these two quantities is −0.34264861024448917. Its absolute value exceeds the runner's cutoff of 0.3. This establishes the reported label for the two proxies on the sampled curves. Hodge–Tate weights and discrete-log running times were both unmeasured. [Producer's threshold](run.py)
