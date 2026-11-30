# H116 Frobenius affine-torsor source gate

Protocol `H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-001`, the complete
`AGL(2,Z/4)` enumeration, the quotient-decorated cycle control, exact affine
conjugacy partition, modulus-2 positive control, launch manifest, literature
screen and source-linked visual report were frozen before executing the
modulus-4 census entry point. [pcc:unverified]

```text
e5b8e3e08ef1317d4f1f72bea433f3fb056e08bd2f8726d763f0d4d3fcfaee7a  CHIRAL_FROBENIUS_RETURN_PHASE_PROTOCOL.md
173e849ed53d461be492eb129e6d7ac18f5ee2eecf9dfbbfa46609af98cfce39  CHIRAL_FROBENIUS_AFFINE_TORSOR_LAUNCH.json
fbbb481d1cbb6a6686205d4fd194efd6dabb677b68738ecc4c9f6392b5d17fac  h116_affine_torsor_conjugacy.rs
8dadfb57243d80294213d5aed2ba054b9411eda7f99629a129f7c847660a7f1e  reports/search-20261130T0247Z/REPORT.md
a6980c4b4668f435428053f9a179f3470b9fd2be52ac70a1bb115462ce73f899  reports/search-20261130T0247Z/REPORT.pdf
40886392b2bed6e4d54fe75fff09c8e1a3402f80abc73373dbcb59245c591942  reports/search-20261130T0247Z/return-phase.dot
8d4e506f95b97fb60a46e33ff527ede49e6f4b98690cf08274bae7a08e2d19c1  reports/search-20261130T0247Z/return-phase.svg
69171df79d01563d1e04b18e2cd5809c67d0b9b8546651daf1eaffe0869df7e7  reports/search-20261130T0247Z/return-phase.png
```

Pre-run build gate:

```text
rustc 1.100.0 (0ef1bc386 2026-11-09)
h116 affine torsor selftest: pass mod2_elements=24 mod2_classes=5 cycle_types=5
be727b8cb19c25925444a26fbbb507eac3cc914826662ab7976236be7f5f0131  /tmp/h116_affine_torsor_conjugacy
```

The source compiled under `--edition=2021 -O -D warnings`.  The self-test
executed only the classical modulus-2 control and hand-written modular
arithmetic fixtures.  The modulus-4 census, its primary collision statistic,
its class representatives and its result JSON did not exist when this gate
was written.  The first permissible modulus-4 run is from the first pushed
commit containing these exact bytes. [pcc:unverified]
