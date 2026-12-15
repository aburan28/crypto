# Critical window after #8209

Fix a small absolute support cutoff α√N from SG §2 near c_e and a
single sum. Let E be existence of a circuit at least this large.
At a fixed target the chance of any smaller circuit is O(1/k)
by the expected total grid and nongrid bounds and translation.
E increases in the sample. Its median is asymptotic to c_e√N by
#8209 (above threshold rule out all defect coming from small
circuits by the same fixed-target estimate).

For a lower width bound delete a uniformly chosen letter conditioned
on its isolation. This leaves E unchanged. The original sample is
biased by its isolated count, the smaller by its number of isolated
extension choices. Both biases cost O(1/√k) in total variation.
The latter follows from bounded changes O(k) and mean Θ(N).
For the former use the transposition martingale from #8209 §5
since only incident rows can change isolation of other letters.
Hence successive event probabilities differ by O(1/√k).

For an upper width bound start s steps above a lower fixed quantile
and delete letters uniformly. At each step while E holds the chance
of dropping defect is bounded below by a constant because any site
of a witnessing circuit suffices. Thus with at least the lower
quantile probability minus exp(−Ω(s)), initial defect exceeds bs,
by coupling to Bernoulli trials until E fails. If this upper size
still has probability bounded away from one, defect is zero there
with probability bounded away from zero. Variance O(k) from #8209
forces s=O(√k). This appears to settle width between fixed quantiles.
Centering and joint events conditional on degree matches remain.
