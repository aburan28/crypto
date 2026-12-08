# BTMS1 canonical binary-factorization panel

Status: frozen pre-outcome protocol. The panel runner does not exist at the
time of this document, and no panel candidate has been generated or scored.

## Question

Can coordinated replacement of ternary Boolean factors by exact binary
networks lower the strict tensor-contraction cost of the canonical width-three
schoolbook multiplier once elimination order is searched again?

The positive hypothesis is structural: a binary expansion may add gates while
removing enough ternary-factor adjacency to reduce a separator or exact table
work. The null is that the added interfaces preserve or worsen the strict
cost. This experiment is a finite discovery panel, not a family, scaling or
index-calculus claim. `[pcc:unverified]`

## Prior evidence and separation

The parent BTMS1 study normalized away model 14's apparent shared-width gain.
The seven-gate carry alias did not recur at width three. The guarded final
column identity `MAJ(x,h,d) = h AND (x OR d)` is exact on reachable states but
adds two exact operations at equal strict width at width three. Those tests
changed a carry function locally.

This panel instead starts from the typed, semantically normalized canonical
network and changes the topology of several exact ternary factors in concert.
It invokes no SAT solver and solves no discrete-log relation. SAT remains a
possible later representation synthesizer only if a load-bearing topology is
found here.

## Frozen source network

1. Construct the registered three-bit schoolbook multiplier with the existing
   BTMS1 builder.
2. Apply the existing local semantic normalization.
3. Validate the resulting typed candidate and replay all `2^(2*3) = 64`
   input assignments.
4. Abort unless the baseline has exactly 25 slots, 21 live nonconstant gates,
   four trailing `CONST0` padding slots, three live `XOR3` gates and three live
   `MAJ3` gates.
5. Abort unless strict replay gives width 8, lower bound 6, 6,482 exact table
   operations, 87 strict edges, maximum degree 4 and 21 live gates, with
   canonical digest
   `ba309879e084aa046693ffa779b8cdbecdb191c80ebcff230c0a703720def370`.

Ternary sites are numbered independently by original topological slot order.
Within a site, the already sorted sources are called `a`, `b`, `c`. Pair
choices are ordered `(a,b)|c`, `(a,c)|b`, `(b,c)|a`.

## Exact rewrite templates

Every replacement remaps all downstream gate and output references, emits
gates in the written order, recomputes the shared elimination order and pads
only at the end. The fixed 25-slot BTMS1 schema and four-added-gate budget do
not change.

### X: XOR association, cost +1 gate

For a selected pair `p,q` and remaining source `r`, replace

```text
XOR3(a,b,c)
```

by

```text
u   = XOR2(p,q)
out = XOR2(u,r)
```

All three pair choices are included.

### M: mux-form majority, cost +3 gates

For a selected pair `p,q` and remaining source `r`, replace

```text
MAJ3(a,b,c)
```

by

```text
u   = XOR2(p,q)
v   = AND2(p,q)
w   = AND2(r,u)
out = OR2(v,w)
```

The branches `v` and `w` are disjoint, but `OR2` is the frozen representative.
Changing it to `XOR2` has the same factor scopes and is therefore not counted
as another topology. All three pair choices are included.

### S: sum-of-products majority, cost +4 gates

Create the three products

```text
u = AND2(a,b)
v = AND2(a,c)
w = AND2(b,c)
```

then combine one selected pair by `OR2` and combine that intermediate with the
remaining product by a second `OR2`. The three choices of first product pair
are included. Boolean variants with identical factor scopes are deliberately
quotiented out.

Each template is independently checked on all eight local truth assignments
before any multiplier score is admitted.

## Frozen finite panel

The runner enumerates these labeled configurations in lexicographic order:

1. **X-only:** each of the three XOR sites is unchanged or uses one of three
   pair choices: `4^3 = 64` configurations, including the baseline once.
2. **M plus optional X:** choose one of three MAJ sites and one of three M pair
   choices, then choose no X rewrite or exactly one of three XOR sites with one
   of three pair choices: `3 * 3 * (1 + 3 * 3) = 90` configurations.
3. **S-only:** choose one of three MAJ sites and one of three S association
   choices: `3 * 3 = 9` configurations.

The total is exactly **163 labeled configurations**. No carry alias, guarded
high-carry replacement, additional Boolean simplification or second MAJ
expansion is admitted. Candidate hashes are used to avoid lowering exact byte
duplicates twice, while every label and its multiplicity remain in the report.

## Controls

For every labeled configuration:

- validate source ordering, arity, liveness, outputs, slot count and shared
  order;
- compare all 64 outputs with the frozen baseline;
- independently compare every output with integer multiplication;
- record candidate JSON SHA-256 and canonical-network SHA-256;
- reject the entire panel on the first semantic or multiplication difference.

Three load-bearing mutation controls are fixed:

- in the first X template candidate, change the outer `XOR2` to `AND2`;
- in the first M template candidate, change the final `OR2` to `AND2`;
- in the first S template candidate, change the final `OR2` to `AND2`.

Each mutant must have a recorded first multiplier counterexample. Failure to
detect any mutant makes the run `INVALID`.

The complete command is run twice into fresh directories. Its report,
candidate files and standard output must be byte-identical, and all captured
standard error files must be empty. The baseline and winning candidate are
also replayed with the preserved pre-panel runner; strict fields, exact order
and canonical digest must match.

## Order search and score

For each unique candidate, build the strict ordinary-edge/equality-tree
network through the existing canonical lowering. Search both minimum-fill and
minimum-degree elimination, each with the deterministic order plus 63 seeded
tie-breaking restarts. Select the smaller `(width, log2 work)` order and then
recompute exact table operations from that explicit order.

The promotion score is lexicographic and frozen as:

1. strict width;
2. exact table operations, including initial and elimination tables;
3. strict edge count;
4. strict maximum degree;
5. live nonconstant gates.

Canonical digest is a deterministic final ordering key only. It cannot turn a
cost tie into an improvement. Shared width, strict lower bound, strict vertex
count, interface edges, selected orders and configuration multiplicity are
reported but do not override the score.

## Decision gate

- **BETTER_DISCOVERY:** all controls pass and at least one candidate has a
  strictly smaller frozen score than the baseline.
- **PANEL_STOP:** all controls pass and no candidate has a smaller frozen
  score.
- **INVALID:** a shape, truth-table, exhaustive replay, mutation,
  determinism, independent replay or accounting control fails.

Width four is not opened by this command. A `BETTER_DISCOVERY` is still only a
finite observation. Before any promotion, a successor protocol must remotely
freeze a role-based family transfer rule, untouched width-four and width-five
cells, and measurements of cut rank, precision growth, peak memory and exact
operations. Promotion requires a held-out scaling improvement and then a
family proof before insertion into the complete relation-collection and linear
algebra cost model.

If the result is `PANEL_STOP`, this declared binary-factorization class is
closed at the strict finite gate. It does not disprove every equivalent Boolean
network, prefix multiplier, carry-save topology or SAT-synthesized family.

## Artifact contract

The eventual command will write only inside a caller-supplied empty directory:

- `report.json` with all 163 labels, hashes, scores and controls;
- `baseline-candidate.json` and `best-candidate.json`;
- `candidates/` containing each unique candidate named by SHA-256;
- `mutations/` containing the three mutants and witnesses.

The source commit, protocol hash, toolchain, release-runner hash and preserved
replay-runner hash must be bound in a remotely visible `PRECALL.json` before
the first panel invocation. No timing, SAT conflict, scaling or complete-cost
claim is authorized by this protocol. `[pcc:unverified]`
