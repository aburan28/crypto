# expspec specs for the prime-field index-calculus open leads (2026-12-18)

Planning record: 31 `crypto.experiment/v1` specs, one per experiment of the registry isogeny-labs/cryptanalysis#2987 (the Markdown `PROTOCOL.md` of each lead is the frozen file each spec pins by SHA-256). None is approved or run; `status: draft`. Every spec uses the same crate CLI contract (`<bin> cell --cell <id> --out <json>` and `<bin> summarize --dir <out> --out summary.json` with `decision`, `replay_identical` and the primary metric), a single free local host (`workstation`), `max_cost_usd: 0`, and the house agent pattern (Haiku executor, Sonnet director, no paid hosts, no git/PR autonomy). Blocked leads carry their tool requirement in the header comment; they become submittable unchanged once the tool exists (or a paid/EKS host is added under `hosts.candidates` after owner approval).

Validate: `cd tools/expspec && go build -o /tmp/expspec . && cd ../.. && /tmp/expspec validate experiments/specs/<id>.yaml`.

| Spec | Lead | Source repository |
|---|---|---|
| `EXP-PRIMEIC-CARTIER-001.yaml` | CARTIER-001. | see `source.repo` |
| `EXP-PRIMEIC-COLEMAN-001.yaml` | COLEMAN-001. | see `source.repo` |
| `EXP-PRIMEIC-D83-001.yaml` | D83-001. | see `source.repo` |
| `EXP-PRIMEIC-ENC0102-001.yaml` | ENC0102-001. | see `source.repo` |
| `EXP-PRIMEIC-F2-001.yaml` | F2-001. | see `source.repo` |
| `EXP-PRIMEIC-G2-001.yaml` | G2-001. | see `source.repo` |
| `EXP-PRIMEIC-GRAEFFEFILTER-001.yaml` | GRAEFFEFILTER-001. | see `source.repo` |
| `EXP-PRIMEIC-KUMMOB-001.yaml` | KUMMOB-001. | see `source.repo` |
| `EXP-PRIMEIC-L10-001.yaml` | L10-001. | see `source.repo` |
| `EXP-PRIMEIC-L11-001.yaml` | L11-001. | see `source.repo` |
| `EXP-PRIMEIC-L12-001.yaml` | L12-001. | see `source.repo` |
| `EXP-PRIMEIC-L13-001.yaml` | L13-001. | see `source.repo` |
| `EXP-PRIMEIC-L1E-001.yaml` | L1E-001. | see `source.repo` |
| `EXP-PRIMEIC-L3-001.yaml` | L3-001. | see `source.repo` |
| `EXP-PRIMEIC-L5-001.yaml` | L5-001. | see `source.repo` |
| `EXP-PRIMEIC-L8-001.yaml` | L8-001. | see `source.repo` |
| `EXP-PRIMEIC-MOON8-001.yaml` | MOON8-001. | see `source.repo` |
| `EXP-PRIMEIC-PP1P2-001.yaml` | PP1P2-001. | see `source.repo` |
| `EXP-PRIMEIC-ROOTNO-001.yaml` | ROOTNO-001. | see `source.repo` |
| `EXP-PRIMEIC-S1-001.yaml` | S1-001. | see `source.repo` |
| `EXP-PRIMEIC-S2-001.yaml` | S2-001. | see `source.repo` |
| `EXP-PRIMEIC-S3-001.yaml` | S3-001. | see `source.repo` |
| `EXP-PRIMEIC-S4-001.yaml` | S4-001. | see `source.repo` |
| `EXP-PRIMEIC-S5-001.yaml` | S5-001. | see `source.repo` |
| `EXP-PRIMEIC-S6-001.yaml` | S6-001. | see `source.repo` |
| `EXP-PRIMEIC-S8-001.yaml` | S8-001. | see `source.repo` |
| `EXP-PRIMEIC-SHA2-001.yaml` | SHA2-001. | see `source.repo` |
| `EXP-PRIMEIC-SYNS3-001.yaml` | SYNS3-001. | see `source.repo` |
| `EXP-PRIMEIC-THREEWAY-001.yaml` | THREEWAY-001. | see `source.repo` |
| `EXP-PRIMEIC-X-001.yaml` | X-001. | see `source.repo` |
| `EXP-PRIMEIC-XEDNIFFDEG2-001.yaml` | XEDNIFFDEG2-001. | see `source.repo` |
