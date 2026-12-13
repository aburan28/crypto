# Local run admission

The user explicitly requested that this effort run locally, retain compact
artifacts in Git, and ignore S3. On 2026-12-10, before either scientific
command, `scripts/checkpoint.sh gate` exited nonzero with:

```text
checkpoint: no way to upload: no AWS profile 'ecc-challenges-new', no CHECKPOINT_UPLOAD_TOKEN, no /home/agent/.config/checkpoint/upload-token
checkpoint: cannot upload, so nothing was checkpointed
```

The two receipts in this directory therefore record
`checkpoint_gate_passed: false` and an explicit checkpoint/backend override.
They do not claim that the missing S3 checkpoint passed. The complete protocol
and instrument source were already committed and pushed at
`05124b25f2a21dda39fc45c915655b4b7a40f8ed`; draft PR #7713 is the remote
resume point. `[pcc:unverified]`

Conductor was separately unavailable with `command not found`. This does not
alter the resource limits or authorize any scope beyond the ACTIVE entry and
PR #7713.

