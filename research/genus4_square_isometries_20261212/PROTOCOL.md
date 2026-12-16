# Quartic targets under isometries of the fixed pair

Keep the 2,816 classes, selected lifts B and quotient charts of
[#8004](https://github.com/isogeny-labs/crypto/blob/b9496bd53a50214e0c5e6116caf783dcb6c7b30b/research/genus4_square_criterion_20261212/README.md)
on the two genus four kernels over F11. Let G be the isometry
group of B stabilizing L setwise. Move only the target by G.
Keep the Frobenius operator and its induced involution P fixed.

Determine the image of G on Q/2Q by lifting quotient changes.
Partition all 425,984 targets into orbits and record the number
of members passing both tests of #8004. Separate original squares,
newly reachable squares and misses by displacement rank and
involution type. Compare with changes commuting with P.

Check the resulting classification against #7996, #8000 and #8004.
Include point-ID conjugators, negative controls, native Rust replay
and a source-linked report. Test whether rank alone can decide
reachability. Finite geometry only, with no discrete-log solving
or inference about ambient varieties. [pcc:unverified]
