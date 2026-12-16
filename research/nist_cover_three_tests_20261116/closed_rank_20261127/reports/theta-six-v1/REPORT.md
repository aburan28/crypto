# P-192 theta characteristics on the fixed cover

For the P-192 kernel3 quartic, the sum required for a divisor in $|3\theta|$ differs from both signs of all eight prior nonzero targets. The two arithmetic streams agree on 15,390,826 unordered triples. The grouped and indexed joins agree. The joins produced 0 distinct weighted rows. Full, auxiliary and closed ranks are 237, 231 and 6. The exhaustive small fixture has weighted rank two. The isolated unit row raises numerical rank but fails both elliptic checks. No fixture entered the actual matrix. No theta divisor was constructed. See [the native result](../../evidence/theta-six-v1/calls/full/stdout.json) and [protocol](../../THETA_SIX_PROTOCOL.md). [pcc:unverified]

![Each call ran once. The table gives the recorded wall times.](calls.pdf)

| Call | Exit | Recorded wall seconds |
|---|---|---|
|build|0|20.592|
|plan|0|19.025|
|full|0|207.065|

The wrapper took 246.804 seconds on Linux 6.18.64 x86_64.
The [resource limits](../../evidence/theta-six-v1/resource-envelope.txt) were one CPU,
1 GiB of virtual memory, 300 seconds for the build and 600 seconds per worker.
The inputs were fixed. A single execution gives no estimate of timing variation.

The [source snapshot](../../evidence/theta-six-v1/source/) is tied to commit

~~~
49f2fa71e9d769418e83b6e2bada6bbe9c43696e
~~~

The [execution assessment](../../cards/CARD-p192-theta-six-20261215-1.assessment.yaml)
verified all eight output digests. The automated relay check flagged six lines
because the saved receipt sorts paths alphabetically, while the live log uses
the order in the task card. The original log matches the reconstructed live
output byte for byte. The assessment covers execution only.
See the [study report](../../REPORT.md) for the geometric scope and rank argument.
