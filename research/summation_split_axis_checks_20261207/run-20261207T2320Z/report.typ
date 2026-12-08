#set page(paper: "a4", margin: 20mm)
#set text(font: "DejaVu Sans", size: 10pt)
#set heading(numbering: none)
= Rust tensor loop-order asymmetric-grid checks

The producer-written differential runner accepted 2560 deterministic small-grid cases across five prime fields. The optimized and frozen baseline returned identical complete bases for every case; direct grid enumeration also matched each reported point count. A repeat produced byte-identical summary output. This is unreviewed local evidence. [pcc:unverified]

#image("chart.svg", width: 100%)

The five groups each contain 512 cases, for 16212 total evaluated grid points and 7808 input zeros. Every returned basis polynomial was checked at each input zero. Six malformed or unsupported checks were repeated for each field; the non-prime-field control is repeated, so the 30 checks are not 30 independent input families. [pcc:unverified]

== Scope and method

The fixed generator uses one to four variables and distinct, independently selected domain widths from one through `min(p, 3)`. Its four input classes are zero, one, planted-factor and random sparse polynomials. It permits duplicate monomials and zero coefficients. The production source and pre-change baseline were compiled as sibling Rust modules. A separate `u128` evaluator checked each grid; full output equality was checked against the baseline. The seed rule, generator, source hashes, output digest encoding and commands are retained with the run. [pcc:unverified]

The output SHA-256 was `fcbba6cf84a9ca043c22cda6a34f0541f43f0d1c34824a518ac89bb931a87520` for both executions. The executable SHA-256 was `715f4b729452299be2ee952bfe3a795d6bfc476a3e75fd1ad8a2cd6fde0adbdc`; it linked a prebuilt helper library whose hash is recorded but whose complete source revision was not independently pinned. The checker and runs were written by the producer; no independent signed replay has been completed. [pcc:unverified]

This finite screen does not prove correctness for all supported grids and makes no performance claim. A clean source build, independent review and isolated timing remain outstanding. No canonical ECDLP scoreboard or curve diagram changes follow from this bounded correctness check.
