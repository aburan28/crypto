# P-192 degree-311 local evaluator timing

Source and frozen protocol: [study](../../research/p192_fp5_velu_20261129/).
The [report PDF](TIMING_REPORT.pdf) and figures are copies of the study artifacts.
[Raw result](../../research/p192_fp5_velu_20261129/timing/local-20261129-a/result.json)
and [bench record](../records/20261129T2143Z-p192-degree311-local-timing.json)
retain the complete run. The [local validation](TIMING_VALIDATION.json) is not
an independent PCC or matched-rho certificate.

Nine interleaved rounds: median trace thread CPU 2.336 ms/call; paired
original/trace CPU ratio 9.503 and paired/trace ratio 5.047. CPU A/A passed;
trace wall A/A failed its frozen individual-ratio bound. The raw wall samples
remain available, but no wall speed claim is admitted. [pcc:unverified]

Addition references use native Rust Fp affine and OpenSSL P-192 on the same
fixtures. An external evaluator for the same degree-311 map was not run;
OpenSSL supplies the addition denominator only. No fastest-implementation
claim, end-to-end walk comparison or L2 admission is made.

Rendering: from the study directory run `python3 plot_timing.py`, then
`pandoc TIMING_REPORT.md --pdf-engine=xelatex -o TIMING_REPORT.pdf`.
The script renders retained native statistics and does not rerun the benchmark.
