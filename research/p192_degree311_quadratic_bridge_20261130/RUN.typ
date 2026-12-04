#set page(paper: "a4", margin: 18mm)
#set text(font: "DejaVu Sans", size: 10pt)
= Local quadratic bridge run
Run local-20261130-a · record 20261130T0635Z-p192-degree311-quadratic-bridge

Both frozen complete modes exited zero. The source and copied executable were
published and verified first. Each process was pinned to CPU0 with a
120-second deadline and 2-GiB virtual-memory cap. No dedicated occupancy
monitor or admitted timing comparison was used.

#image("shift-calls.svg", width: 100%)

The toy process enumerated every 2,401 affine coordinate pair and checked all
48 curve points, including infinity and both finite kernel poles, against
direct Velu with signed outputs. P192 passed all 23 named checks, including
28 saved signed rational fixtures, the actual quadratic shift and six signed
translation indices.

#table(columns: (1.3fr, 1fr, 1fr, 1fr), inset: 5pt,
  [Mode], [CPU ns], [Wall ns], [RSS KiB],
  [Complete toy], [17,837,882], [17,840,572], [5,236],
  [P192 qualification], [388,547,626], [388,569,186], [6,928],
)

Fresh O2 source replay matches every semantic result field, omitting only the
declared resource observations. Changed y, changed cost, false check and
removed point copies all reject. The two diagnostic builds were warning-free;
all frozen hashes pass. These are shared-arithmetic checks.

Every output, command, manifest and deliberate failure is retained in the run
and qualification archives. The preceding four-point development run remains
separate. No complete scientific failure or unchanged retry occurred. Existing
local/Git custody applies; no S3 or L2 admission is asserted.

The earlier broad Rust test attempt ended by SIGKILL with failures and no
final summary. Its logs remain in the preceding study; no green root suite is
claimed. Public transport and actual endpoint extraction/cost work have not
run here. Reproduction and archive checks: README.md and PROTOCOL.md.
