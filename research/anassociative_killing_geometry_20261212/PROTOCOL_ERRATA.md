# Protocol Errata (`anassociative_killing_geometry_20261212`)

`PROTOCOL.md` is kept byte-identical to its pre-data commit (`3cac35135aa`). One clerical prose correction is recorded here:
1. In `PROTOCOL.md` §2, the descriptive mod-$p$ $j$-invariants listed in prose for $E_{1009} : y^2 = x^3 + 3x + 5/\mathbb{F}_{1009}$ are $j(E_{1009}) \equiv 969 \pmod{1009}$ and $j(E_{1009}^{\mathrm{hor}}) \equiv 513 \pmod{1009}$ (written `250` and `307` in prose), and for $E_{5003}^{\mathrm{hor}}$ over $\mathbb{F}_{5003}$ is $j(E_{5003}^{\mathrm{hor}}) \equiv 4209 \pmod{5003}$ (written `4399` in prose). All curves satisfy $j, j^{\mathrm{hor}} \notin \{0, 1728\}$ and $j \neq j^{\mathrm{hor}}$, and the machine-checked values in `records/SUMMARY.json` are exact `[pcc:unverified]`.
