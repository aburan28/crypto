# Compact-addition control: actual native and independent GP results

One local execution from clean published d54d59fb9a passed all declared controls. Rust checked **7396 additions** over four full degree3/p43 groups, with branches origin340, inverse168, tangent168, chord6720, and rejected168 norm-preserving wrong fibers. Independent GP checked172input images, all7396sums against explicit Weierstrass/Velu arithmetic, and all168invalid roots.

On the actual120-bit prime candidate, GP-only formula control passed1089sums,32inverse pairs and32wrong-fiber checks. It computed65canonical images, binding the first32finite images to the archived Rust construction. Native large-field arithmetic and matched120timings remain unimplemented here. Full root/norm input validation is retained. The old native summary replay-pending flag is historical; the later GP certificate establishes completed replay.

[Report](report.pdf), [literal evidence](evidence.json), and [whole raw/source/input/binary archive](whole-raw.tar.xz). All build/native/GP/wrapper exits0; scientific stderr empty. Frozen caps180/60/120seconds,4GiB/GP512MB; sequential, no numerical rerun. Execution clocks include compilation and are not performance measurements.

Whole archive417456bytes, SHA256c20eb06976fae9fedef93767343f6515bba9bbc4e54e1fc47bb624efab1b0c97. Extract into a fresh directory and run sha256sum -c SHA256SUMS inside cocycle-recovery-a. Deterministically repack with tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -cJf using the same directory prefix. Whole Git custody authorized; no S3 upload claimed. A post-command open-record snapshot is intentional; final closed record is separate.

The120-bit degree is1329227995784915872903164452570400763; q=2489023279 is32bits. Independent global End review and conventional target coefficients remain pending; the original certified80-bit conductor-crossing goal remains active. This control does not certify that crossing. [pcc:unverified]

Sources checked (KB unavailable fallback): frozen PROTOCOL.md; Galbraith–Smith2006 arXivmath/0610073v1sections2–3, Proposition2.1/Example3.3; MIT2022Lecture23; exact existing degree3 and actual120 fixtures. Finite controls support implementation; they do not replace the normalization-at-O proof obligation. Dechene2006/033 inaccessible, not cited as read.
