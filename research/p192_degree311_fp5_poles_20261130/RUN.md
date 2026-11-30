# Prospective native run instructions

No scientific mode has run. Compile and review only, freeze immutable source,
inputs, runtime/header identities and executable bytes, publish and check exact
remote study blobs, then create a clean-source record before calling modes.
The registered protocol is [PROTOCOL.md](PROTOCOL.md).

```sh
bash research/p192_degree311_fp5_poles_20261130/run-local.sh
bash research/p192_degree311_fp5_poles_20261130/qualify.sh
```

The original wrapper executes one full P192 suite. Fresh qualification has
21 commands: an O2 build, one suite, one strict comparison, nine mutation
creations and nine required rejections. Nine command exits must be 1; all other
exits and the final wrapper must be 0. A failed fresh build or main suite stops
its dependent commands; an unsuccessful comparison does not discard the
independent mutation controls. Every mode has a 180-second deadline and 2 GiB
virtual-memory limit, pinned to CPU 0. These are descriptive local resources,
not L2 or a timing-comparison admission.

Both wrappers refuse existing output directories and retain argv, stdout/stderr,
wait4 resource receipts, exits, UTC stamps and source/output manifests. An EXIT
trap finalizes those receipts on failure. The fresh executable is made read-only
and checked again after modes. Scientific failures stay recorded; repairs use
new source/freeze/record/output identities, never overwritten outputs.

Extract the published frozen executable archive at the repository root and
check EXECUTABLES.sha256 and every FROZEN_INPUTS.sha256 entry. The generated
adapter changes only the old outer main name. The original evaluator, bridge,
replay sources and historical inputs must match their retained hashes. Runtime
and header paths describe this host; another machine needs its own separately
recorded build/runtime identity. No historical Python scientific producer is run.

Native comparison may regenerate a complete additional suite. Its checker report
is a separate, charged execution; failed comparisons may stop earlier and keep
partial ledgers. Mutation creation and all failed control work remain in raw
receipts. No evaluation fallback hides a candidate mismatch.

Existing local/Git custody authorization applies. There is no S3 or L2 admission.
The predecessor's global record gate and source migration CI were failing; the
new suite does not repair those historical issues or establish full-suite green.
The full-order Round72 scalar-extraction goal remains open.
