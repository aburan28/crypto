#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
#set par(justify: false)
= Round72 coordinate extractor
Source checkpoint · 2026-11-30 · Tracking #5805

The missing coordinate-input zero-index extractor is implemented in native
C++/GMP. Q is supplied only through its point coordinates. The candidate
retains zero baby/chunks of the two-channel surface, localizes leaf factors,
verifies signed point witnesses, and checks every returned scalar against Q.

#image("source-flow.svg", width: 100%)

== Evidence at this checkpoint
Development builds 01 and 02 passed. Both development runs cover F11 scalars
0 through 3 in two layouts, including zero-denominator, wrong-sign,
changed-scalar and rational-shift controls. Full finite and P192 suites
have not yet run. This source report is retained as a pre-run checkpoint.

== Frozen next test
All scalar targets on F11/r7, F17/r19 and F211/r199, two layouts, plus the
original 24 planted-U, nine synthetic and three actual P192 prefix inputs.
The CM control transports all F211 inputs and separately changes Q alone.
Exact operation counters and complete raw rows are retained. There is no
timing comparison. Full construction, bounds and controls: PROTOCOL.md.

== Accounting and source limits
Group additions are opaque units; field operations outside group primitives
are counted separately. Logical storage slots are not measured RSS. The direct
reference is algorithmically separate but shares arithmetic primitives.
Classical sparse evaluation is implemented; the KU backend is open.

Sources reviewed: Round71 surface proof/native formula, Round72 scope, retained
degree311/CM assessment, and Jao–Miller–Venkatesan theorem 1.1 and Figure 1.
The JMV table gives P192 conductor c_pi=1; it does not supply an easier solver.
Historical development logs and input hashes accompany this checkpoint.
