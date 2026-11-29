# P-192 quartic residual-flip screen: frozen protocol

Run on `C: v^4=x^3-3x+b` over the NIST P-192 prime, with elliptic projection `(x,v) -> (x,v^2)`. Fix the factor base to the projected points from all quartic lifts at integer `x=0..9999`.

Enumerate exactly 10,000 distinct-abscissa seed pairs by increasing gap and then left index, as in the existing P-192 secant sweep. For each complete section `A+B+R+S`, form the second line through `R` and `tau(S)=(x_S,-v_S)`. Count it as an alternate candidate even if it does not split. If its remaining intersections `U,V` are distinct and rational, verify both complete quartic sections and their projected elliptic sums. The two rows cancel the projected `R,S` columns, leaving `A+B-U-V=O`. Count accepted two-line rows, their distinct projected forms, closed rows with both `U,V` in the frozen base, and exact modular closed rank. Do not add new points to the base.

Retain every failed candidate in the aggregate counts. Report process wall time and peak RSS. If `closed_rank+1` is below the factor-base column count, stop before linear solving or target descent, recording those stages as *not reached*. No scalar-recovery or speedup claim follows. The signed point equation is checked for each accepted two-line row; a recovered target log, if any, would require separate final signed-point verification.

The source uses only public curve and point coordinates; no target scalar is used or recovered. It is a bounded collector diagnostic, not a target-input evaluator or `PCC-*` claim. The prior 10,000-pair sweep and its F103 control provide the comparison; the Joux–Vitse author PDF and Tian's prime-order cover paper explain why a same-field cover alone supplies no descent advantage. No random-yield estimate is promoted to a theorem.
