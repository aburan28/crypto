# P-192 degree-311 base-field evaluation

[Report](BASEFIELD_REPORT.pdf), [native raw result](../../research/p192_fp5_velu_20261129/basefield/local-20261129-a/result.json),
[frozen protocol](../../research/p192_fp5_velu_20261129/BASEFIELD_PROTOCOL.md),
[benchmark record](../records/20261129T2219Z-p192-degree311-basefield-local.json).
The report/plots are copies of the study artifacts; the study is the source.

Nine interleaved rounds: median polynomial A thread CPU162.265 us/call,
trace2193.284 us. Paired trace/polynomial ratios: CPU13.021889,
wall12.998551. All six A/A controls, 28 signed P-192 full-point outputs,
eight additive pairs and the exact coefficient identity pass. [pcc:unverified]

Construction/descent48.382 ms CPU; exact identity and mutation536.582 ms;
extended qualification955.624 ms. These setup/validation stages are separate
from per-call timing. No L2 admission or same-map external comparison;
OpenSSL provides only addition references. This diagnostic component entry
is outside the admitted IC table. The local validation file is not a PCC
or independent replay certificate.

Render from the study directory with `python3 plot_basefield.py`, Graphviz
on `basefield-flow.dot`, and `pandoc BASEFIELD_REPORT.md --pdf-engine=xelatex`.
Rendering does not repeat the experiment.
