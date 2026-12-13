250 (feature, label) tests; Bonferroni threshold at family-wise 1%: z > 3.94. Control features (one enumeration step) are excluded from findings.

| family | feature | label | MI (bits) | z | held-out z | held-out advantage | verdict |
|---|---|---|---|---|---|---|---|
| control | control: x(R + P0) or x(R - P0) in FB | D2 | 5.63e-03 | 578.85 | 604.64 | +0.0055 | control |
| control | control: x(R - P0) in FB | D2 | 2.85e-03 | 257.50 | 287.77 | +0.0030 | control |
| control | control: x(R - P0) in FB | D2 | 2.85e-03 | 257.50 | 287.77 | +0.0030 | control |
| integer | x = a^2 + b^2 over Z | D2 | 3.20e-05 | 3.09 | -0.66 | +0.0004 | none |
| isogeny | x(phi_13 R) mod 4 | D2 | 5.94e-05 | 2.75 | 0.00 | +0.0000 | none |
| size | y size | D3 | 8.67e-05 | 2.68 | 2.09 | -0.0033 | none |
| residue | x mod 3 | D3 | 4.90e-05 | 2.63 | -0.04 | -0.0026 | none |
| twist-frobenius | x(tR) mod 3 | D2 | 3.46e-05 | 2.42 | -1.02 | -0.0001 | none |
| character | legendre(3x^2 + a) | D3 | 2.58e-05 | 2.31 | -0.74 | +0.0008 | none |
| lattice | lin6: log2 |b1| (scaled) | D3 | 6.21e-05 | 2.13 | -0.90 | -0.0016 | none |
| lattice | lin6: log2 |b1| / det^(1/6) | D3 | 6.21e-05 | 2.13 | -0.90 | -0.0016 | none |
| rational | continued fraction length of x/p | D2 | 1.15e-04 | 2.13 | 0.27 | -0.0012 | none |
| integer | x is prime | D2 | 2.45e-05 | 2.03 | -0.65 | -0.0001 | none |
| rational | min |b x mod p| for b <= 64 | D3 | 6.34e-05 | 2.03 | 1.80 | +0.0025 | none |
| lattice | hg10: shortest non-trivial (not 0 mod p) vs HG bound | D3 | 5.95e-05 | 2.01 | -0.85 | -0.0015 | none |
| lattice | hg15: shortest non-trivial (not 0 mod p) vs HG bound | D3 | 5.95e-05 | 2.01 | -0.85 | -0.0015 | none |
| lattice | hg10: shortest non-trivial (not 0 mod p) vs HG bound | D2 | 6.51e-05 | 2.00 | -0.41 | -0.0009 | none |
| lattice | hg15: shortest non-trivial (not 0 mod p) vs HG bound | D2 | 6.51e-05 | 2.00 | -0.41 | -0.0009 | none |
| bits | bit length x | D2 | 1.12e-04 | 2.00 | 3.87 | -0.0051 | none |
| residue | x mod 8 | D3 | 5.78e-05 | 1.99 | 0.77 | +0.0040 | none |
| lattice | lin6: log2 |b1| (scaled) | D2 | 6.39e-05 | 1.99 | -0.47 | -0.0009 | none |
| lattice | lin6: log2 |b1| / det^(1/6) | D2 | 6.39e-05 | 1.99 | -0.47 | -0.0009 | none |
| isogeny | x(phi_13 R) size | D3 | 6.50e-05 | 1.81 | 0.00 | +0.0000 | none |
| padic | smart lift x+p mod 3 | D3 | 2.93e-05 | 1.72 | -0.38 | -0.0013 | none |
| residue | x mod 4 | D3 | 2.98e-05 | 1.66 | 0.63 | +0.0031 | none |
| isogeny | x(phi_13 R) mod 2 | D2 | 1.79e-05 | 1.64 | 0.00 | +0.0000 | none |
| padic | smart lift diff mod 4 | D2 | 3.90e-05 | 1.56 | -1.17 | +0.0005 | none |
| bits | bit length x | D3 | 9.70e-05 | 1.55 | -0.43 | -0.0011 | none |
| padic | legendre smart lift x+p | D2 | 1.51e-05 | 1.53 | 2.23 | +0.0034 | none |
| isogeny | legendre x(phi_13 R) | D2 | 1.59e-05 | 1.52 | 0.00 | +0.0000 | none |
| isogeny | x(phi_13 R) mod 8 | D2 | 4.10e-05 | 1.47 | 0.00 | +0.0000 | none |
| residue | y mod 3 | D2 | 2.21e-05 | 1.47 | -0.60 | -0.0006 | none |
| isogeny | y(phi_13 R) mod 2 | D3 | 1.55e-05 | 1.44 | 0.00 | +0.0000 | none |
| integer | p-x is 256-smooth | D2 | 1.43e-05 | 1.39 | -0.59 | -0.0005 | none |
| integer | Omega(x): prime factors with multiplicity | D2 | 6.73e-05 | 1.35 | 0.52 | -0.0004 | none |
| twist-frobenius | twist abscissa x*d mod 3 | D3 | 1.85e-05 | 1.35 | 0.62 | -0.0016 | none |
| padic | smart lift x+p mod 2 | D2 | 1.23e-05 | 1.32 | -0.43 | -0.0013 | none |
| twist-frobenius | x(tR) size | D3 | 3.73e-05 | 1.15 | 0.92 | +0.0005 | none |
| integer | x = a^2 + ab + b^2 over Z | D3 | 1.16e-05 | 1.13 | -0.25 | +0.0011 | none |
| integer | y is 64-smooth | D3 | 1.01e-05 | 1.13 | -0.27 | -0.0009 | none |
| isogeny | x(phi_13 R) mod 8 | D3 | 3.41e-05 | 1.13 | 0.00 | +0.0000 | none |
| integer | x is 1024-smooth | D3 | 1.43e-05 | 1.10 | -0.53 | +0.0011 | none |
| lattice | lin6: consistent small root in LLL basis | D2 | 1.14e-05 | 1.08 | 0.00 | +0.0000 | none |
| bits | trailing zeros x | D3 | 7.86e-05 | 1.07 | 1.31 | +0.0006 | none |
| twist-frobenius | twist abscissa x*d mod 2 | D3 | 1.25e-05 | 1.06 | -0.08 | -0.0017 | none |
| integer | bit length of largest prime factor of y | D2 | 5.77e-05 | 1.04 | 0.13 | -0.0000 | none |
| multiple | x(4R) size | D3 | 3.81e-05 | 1.00 | -0.37 | -0.0027 | none |
| isogeny | x(phi_7 R) size | D3 | 3.67e-05 | 1.00 | -1.53 | -0.0009 | none |
| rational | max partial quotient of x/p | D2 | 3.58e-05 | 0.98 | 0.03 | -0.0036 | none |
| bits | top 4 bits x | D3 | 3.24e-05 | 0.92 | 0.03 | +0.0000 | none |
| character | legendre(y) | D3 | 1.05e-05 | 0.90 | 0.30 | +0.0023 | none |
| residue | x mod 16 | D2 | 3.99e-05 | 0.87 | -0.63 | +0.0009 | none |
| twist-frobenius | twist abscissa x*d mod 4 | D3 | 1.70e-05 | 0.86 | -0.43 | -0.0020 | none |
| padic | smart lift x+p size | D2 | 2.31e-05 | 0.84 | -1.02 | -0.0008 | none |
| residue | x mod 16 | D3 | 3.75e-05 | 0.83 | -0.19 | -0.0002 | none |
| bits | popcount x | D2 | 5.73e-05 | 0.80 | 1.17 | -0.0005 | none |
| residue | x mod 4 | D2 | 8.59e-06 | 0.78 | -0.55 | +0.0008 | none |
| lattice | ratrec3: log2 |b1| of c0 + c1 x0 + c2 x0^2 = 0 | D3 | 2.54e-05 | 0.78 | -0.80 | -0.0014 | none |
| character | legendre(x -1) | D3 | 8.68e-06 | 0.73 | -0.04 | +0.0024 | none |
| integer | bit length of largest prime factor of p-x | D2 | 2.23e-05 | 0.73 | 1.22 | -0.0010 | none |
| integer | bit length of largest prime factor of p-x | D3 | 3.07e-05 | 0.72 | -0.34 | -0.0017 | none |
| integer | x = a^2 + b^2 over Z | D3 | 8.61e-06 | 0.72 | 1.89 | +0.0031 | none |
| isogeny | x(phi_7 R) mod 8 | D2 | 1.96e-05 | 0.68 | -1.17 | -0.0009 | none |
| padic | smart lift x+p size | D3 | 2.37e-05 | 0.67 | 0.09 | +0.0031 | none |
| residue | x mod 9 | D3 | 2.49e-05 | 0.67 | -0.67 | -0.0007 | none |
| isogeny | y(phi_7 R) mod 2 | D2 | 4.87e-06 | 0.61 | 2.47 | +0.0033 | none |
| residue | x mod 32 | D2 | 3.77e-05 | 0.61 | -0.68 | +0.0027 | none |
| integer | x is 64-smooth | D3 | 6.22e-06 | 0.58 | -0.50 | +0.0006 | none |
| integer | x is 1024-smooth | D2 | 3.69e-06 | 0.56 | 5.02 | -0.0042 | significant on one curve only |
| multiple | x(2R) mod 8 | D3 | 1.66e-05 | 0.56 | -0.67 | +0.0019 | none |
| integer | bit length of largest prime factor of x | D3 | 2.77e-05 | 0.49 | 1.03 | -0.0012 | none |
| isogeny | x(phi_7 R) mod 3 | D3 | 8.18e-06 | 0.48 | 1.13 | -0.0007 | none |
| isogeny | x(phi_7 R) mod 8 | D3 | 1.39e-05 | 0.48 | -0.76 | -0.0003 | none |
| integer | omega(x): distinct prime factors | D2 | 2.44e-05 | 0.48 | 0.66 | -0.0030 | none |
| residue | x mod 3 | D2 | 8.52e-06 | 0.44 | -0.69 | +0.0009 | none |
| padic | smart lift x+p mod 4 | D3 | 7.31e-06 | 0.41 | -0.93 | -0.0017 | none |
| integer | bit length of largest prime factor of x | D2 | 2.56e-05 | 0.41 | 1.82 | +0.0010 | none |
| multiple | legendre x(2R) | D3 | 1.06e-05 | 0.40 | 0.49 | +0.0026 | none |
| padic | legendre smart lift diff | D3 | 1.28e-05 | 0.39 | 0.35 | +0.0023 | none |
| twist-frobenius | x(tR) mod 2 | D2 | 4.02e-06 | 0.38 | -0.11 | +0.0015 | none |
| twist-frobenius | twist abscissa x*d mod 8 | D3 | 1.13e-05 | 0.38 | 0.72 | -0.0035 | none |
| bits | trailing zeros x | D2 | 4.64e-05 | 0.37 | -0.89 | +0.0018 | none |
| integer | smallest prime factor of x (capped at 32) | D3 | 1.92e-05 | 0.34 | -1.74 | -0.0011 | none |
| character | legendre(x^2 + a) | D2 | 1.63e-05 | 0.34 | 0.30 | +0.0019 | none |
| size | y size | D2 | 8.46e-06 | 0.33 | -0.78 | +0.0011 | none |
| twist-frobenius | twist abscissa x*d size | D2 | 4.74e-06 | 0.27 | 5.07 | -0.0038 | significant on one curve only |
| bits | popcount x | D3 | 3.41e-05 | 0.27 | 0.72 | -0.0036 | none |
| twist-frobenius | x(tR) mod 4 | D2 | 3.59e-06 | 0.21 | -0.87 | +0.0010 | none |
| residue | x mod 8 | D2 | 2.43e-06 | 0.20 | -0.78 | +0.0015 | none |
| padic | smart lift diff size | D3 | 1.16e-05 | 0.20 | -0.85 | -0.0017 | none |
| isogeny | x(phi_13 R) size | D2 | 9.17e-06 | 0.20 | 0.00 | +0.0000 | none |
| multiple | x(4R) size | D2 | 2.91e-06 | 0.18 | -0.54 | -0.0009 | none |
| padic | smart lift diff mod 4 | D3 | 8.92e-06 | 0.18 | -0.97 | +0.0006 | none |
| twist-frobenius | twist abscissa x*d mod 3 | D2 | 3.80e-06 | 0.17 | 2.13 | -0.0034 | none |
| residue | x mod 2 | D3 | 5.75e-07 | 0.17 | 0.05 | -0.0021 | none |
| isogeny | x(phi_13 R) mod 3 | D2 | 1.82e-06 | 0.14 | 0.00 | +0.0000 | none |
| integer | y is 1024-smooth | D3 | 2.95e-06 | 0.13 | -0.52 | -0.0009 | none |
| lattice | ratrec2: log2 lambda1 of {(a,b): a = b x0} | D3 | 3.84e-06 | 0.13 | 2.63 | +0.0008 | none |
| residue | x mod 7 | D2 | 2.16e-06 | 0.11 | 2.32 | -0.0024 | none |
| padic | smart lift x+p mod 4 | D2 | 6.59e-07 | 0.11 | -0.83 | -0.0013 | none |
| residue | x mod 13 | D3 | -1.51e-06 | 0.10 | -0.19 | +0.0014 | none |
| residue | x mod 5 | D3 | 3.58e-06 | 0.09 | -1.22 | +0.0009 | none |
| lattice | ratrec3: log2 |b1| of c0 + c1 x0 + c2 x0^2 = 0 | D2 | 6.80e-06 | 0.06 | -0.67 | -0.0006 | none |
| padic | smart lift x mod 4 | D2 | 1.24e-05 | 0.05 | -0.09 | -0.0004 | none |
| multiple | x(2R) size | D3 | 1.40e-06 | 0.03 | 1.23 | +0.0035 | none |
| twist-frobenius | legendre x(tR) | D2 | 1.05e-05 | 0.01 | -0.87 | +0.0002 | none |
| padic | smart lift x mod 4 | D3 | 6.52e-06 | 0.01 | -0.32 | -0.0016 | none |
| size | x size | D3 | -2.42e-06 | 0.00 | 1.29 | -0.0017 | none |
| lattice | hg10: log2 |b1| - log2(p/sqrt(dim)) [millibits, int] | D2 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| lattice | hg10: log2 |b1| - log2(p/sqrt(dim)) [millibits, int] | D3 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| lattice | hg10: first two polys share root in range | D2 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| lattice | hg10: first two polys share root in range | D3 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| lattice | hg15: log2 |b1| - log2(p/sqrt(dim)) [millibits, int] | D2 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| lattice | hg15: log2 |b1| - log2(p/sqrt(dim)) [millibits, int] | D3 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| lattice | hg15: first two polys share root in range | D2 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| lattice | hg15: first two polys share root in range | D3 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| character | cubic character of x | D2 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| character | cubic character of x | D3 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| semaev | squares among disc_v S3(u, ., x), first 8 FB u | D2 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| semaev | squares among disc_v S3(u, ., x), first 8 FB u | D3 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| semaev | legendre disc_v S3(0, ., x) | D2 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| semaev | legendre disc_v S3(0, ., x) | D3 | 0.00e+00 | 0.00 | 0.00 | +0.0000 | none |
| isogeny | x(phi_11 R) size | D2 | 0.00e+00 | 0.00 | -1.04 | +0.0000 | none |
| isogeny | x(phi_11 R) size | D3 | 0.00e+00 | 0.00 | 0.50 | +0.0000 | none |
| isogeny | x(phi_11 R) mod 2 | D2 | 0.00e+00 | 0.00 | 1.89 | +0.0000 | none |
| isogeny | x(phi_11 R) mod 2 | D3 | 0.00e+00 | 0.00 | -0.53 | +0.0000 | none |
| isogeny | x(phi_11 R) mod 3 | D2 | 0.00e+00 | 0.00 | 0.85 | +0.0000 | none |
| isogeny | x(phi_11 R) mod 3 | D3 | 0.00e+00 | 0.00 | -0.98 | +0.0000 | none |
| isogeny | x(phi_11 R) mod 4 | D2 | 0.00e+00 | 0.00 | 2.16 | +0.0000 | none |
| isogeny | x(phi_11 R) mod 4 | D3 | 0.00e+00 | 0.00 | -0.23 | +0.0000 | none |
| isogeny | x(phi_11 R) mod 8 | D2 | 0.00e+00 | 0.00 | 2.28 | +0.0000 | none |
| isogeny | x(phi_11 R) mod 8 | D3 | 0.00e+00 | 0.00 | -0.68 | +0.0000 | none |
| isogeny | legendre x(phi_11 R) | D2 | 0.00e+00 | 0.00 | 1.20 | +0.0000 | none |
| isogeny | legendre x(phi_11 R) | D3 | 0.00e+00 | 0.00 | 0.64 | +0.0000 | none |
| isogeny | y(phi_11 R) mod 2 | D2 | 0.00e+00 | 0.00 | -0.33 | +0.0000 | none |
| isogeny | y(phi_11 R) mod 2 | D3 | 0.00e+00 | 0.00 | 1.96 | +0.0000 | none |
| character | legendre(x +3) | D2 | 1.10e-05 | -0.00 | -0.22 | -0.0013 | none |
| control | control: x(R + P0) or x(R - P0) in FB | D3 | -5.36e-08 | -0.02 | 1.84 | +0.0005 | control |
| padic | smart lift x size | D2 | 1.21e-05 | -0.03 | 0.70 | -0.0020 | none |
| integer | smallest prime factor of x (capped at 32) | D2 | 9.59e-06 | -0.04 | -0.79 | -0.0006 | none |
| residue | x mod 7 | D3 | -7.28e-07 | -0.04 | -1.00 | -0.0011 | none |
| padic | smart lift x mod 2 | D3 | 4.92e-06 | -0.07 | -0.96 | +0.0002 | none |
| residue | x mod 9 | D2 | 2.46e-06 | -0.07 | -1.09 | -0.0016 | none |
| padic | smart lift x mod 3 | D2 | 9.17e-06 | -0.08 | -0.37 | -0.0010 | none |
| integer | Omega(x): prime factors with multiplicity | D3 | 1.44e-05 | -0.09 | -1.40 | +0.0018 | none |
| integer | x is 256-smooth | D2 | -1.88e-06 | -0.09 | -0.77 | -0.0000 | none |
| bits | top 4 bits x | D2 | -8.65e-06 | -0.16 | 4.68 | -0.0005 | significant on one curve only |
| integer | 2-adic valuation of p - x | D2 | -4.37e-07 | -0.16 | -2.08 | +0.0014 | none |
| lattice | ratrec2: log2 lambda2/lambda1 | D3 | -6.32e-06 | -0.17 | 2.86 | +0.0017 | none |
| isogeny | x(phi_7 R) mod 2 | D2 | -2.59e-06 | -0.18 | -0.68 | +0.0004 | none |
| padic | legendre smart lift x+p | D3 | -2.26e-06 | -0.19 | -0.58 | +0.0013 | none |
| isogeny | x(phi_7 R) size | D2 | -7.79e-06 | -0.20 | -1.22 | -0.0010 | none |
| integer | y is 256-smooth | D2 | -2.23e-06 | -0.20 | 1.67 | -0.0026 | none |
| character | legendre(3x^2 + a) | D2 | -2.53e-06 | -0.21 | -0.10 | +0.0018 | none |
| padic | legendre smart lift x | D3 | 3.74e-06 | -0.22 | -0.69 | -0.0010 | none |
| isogeny | x(phi_7 R) mod 3 | D2 | -4.63e-06 | -0.22 | -1.00 | +0.0005 | none |
| character | legendre(x +2) | D2 | -4.06e-06 | -0.23 | 0.41 | -0.0021 | none |
| twist-frobenius | x(tR) mod 8 | D2 | -8.30e-06 | -0.25 | -0.16 | +0.0032 | none |
| integer | 2-adic valuation of x + 1 | D2 | 9.60e-06 | -0.25 | -0.44 | -0.0003 | none |
| padic | smart lift x mod 2 | D2 | 7.67e-06 | -0.25 | 0.94 | -0.0022 | none |
| padic | legendre smart lift x | D2 | 7.04e-06 | -0.27 | -0.38 | -0.0006 | none |
| residue | x mod 11 | D2 | -8.39e-06 | -0.29 | 1.44 | -0.0000 | none |
| padic | smart lift diff mod 3 | D2 | 6.75e-06 | -0.31 | -1.10 | +0.0006 | none |
| twist-frobenius | twist abscissa x*d mod 8 | D2 | -1.21e-05 | -0.31 | 0.33 | -0.0021 | none |
| integer | y is 64-smooth | D2 | -3.44e-06 | -0.33 | 0.07 | -0.0011 | none |
| twist-frobenius | x(tR) mod 2 | D3 | -3.31e-06 | -0.34 | 0.83 | -0.0029 | none |
| lattice | ratrec2: log2 lambda1 of {(a,b): a = b x0} | D2 | -8.66e-06 | -0.35 | -1.27 | -0.0004 | none |
| isogeny | x(phi_13 R) mod 2 | D3 | -4.11e-06 | -0.36 | 0.00 | +0.0000 | none |
| integer | bit length of largest prime factor of y | D3 | -5.87e-06 | -0.37 | 1.02 | -0.0016 | none |
| padic | smart lift diff mod 3 | D3 | -9.95e-07 | -0.37 | 0.38 | +0.0016 | none |
| integer | x+1 is 64-smooth | D3 | -4.20e-06 | -0.37 | -0.43 | +0.0008 | none |
| lattice | lin6: consistent small root in LLL basis | D3 | 2.30e-06 | -0.40 | 0.00 | +0.0000 | none |
| control | control: x(R - P0) in FB | D3 | -5.07e-06 | -0.41 | -0.19 | +0.0002 | control |
| control | control: x(R - P0) in FB | D3 | -5.07e-06 | -0.41 | -0.19 | +0.0002 | control |
| multiple | legendre x(2R) | D2 | 7.39e-06 | -0.41 | -0.66 | +0.0003 | none |
| residue | x mod 11 | D3 | -1.60e-05 | -0.42 | 0.77 | +0.0030 | none |
| character | legendre(x +1) | D2 | -5.50e-06 | -0.42 | -0.24 | +0.0012 | none |
| integer | x is 256-smooth | D3 | -4.58e-06 | -0.42 | -0.44 | +0.0010 | none |
| integer | y is 256-smooth | D3 | -4.18e-06 | -0.44 | 2.08 | -0.0034 | none |
| integer | x+1 is 256-smooth | D2 | -4.95e-06 | -0.45 | -0.53 | -0.0007 | none |
| isogeny | x(phi_13 R) mod 4 | D3 | -8.70e-06 | -0.48 | 0.00 | +0.0000 | none |
| integer | p-x is 256-smooth | D3 | -5.75e-06 | -0.48 | -0.58 | +0.0006 | none |
| integer | x is 64-smooth | D2 | -4.84e-06 | -0.49 | -0.51 | -0.0003 | none |
| isogeny | legendre x(phi_7 R) | D3 | -8.77e-07 | -0.50 | -0.64 | +0.0011 | none |
| integer | p-x is 1024-smooth | D3 | -5.34e-06 | -0.50 | -0.60 | +0.0004 | none |
| padic | legendre smart lift diff | D2 | 4.94e-06 | -0.50 | -0.22 | +0.0025 | none |
| residue | x mod 32 | D3 | -3.21e-05 | -0.51 | -0.42 | +0.0021 | none |
| integer | p-x is 64-smooth | D2 | -5.88e-06 | -0.52 | 0.83 | -0.0013 | none |
| twist-frobenius | twist abscissa x*d mod 4 | D2 | -1.20e-05 | -0.52 | 0.90 | -0.0034 | none |
| character | legendre(y) | D2 | -6.47e-06 | -0.53 | 1.22 | +0.0025 | none |
| padic | smart lift x+p mod 2 | D3 | -5.67e-06 | -0.56 | -0.72 | +0.0006 | none |
| residue | y mod 3 | D3 | -8.36e-06 | -0.56 | 0.13 | -0.0025 | none |
| isogeny | x(phi_7 R) mod 4 | D2 | -1.03e-05 | -0.56 | -0.63 | -0.0012 | none |
| padic | smart lift diff mod 2 | D2 | 4.00e-06 | -0.57 | -0.92 | +0.0015 | none |
| integer | y is 1024-smooth | D2 | -6.21e-06 | -0.58 | 3.76 | -0.0034 | none |
| integer | x+1 is 1024-smooth | D2 | -6.15e-06 | -0.58 | -0.17 | +0.0013 | none |
| integer | p-x is 1024-smooth | D2 | -6.41e-06 | -0.58 | 0.88 | -0.0025 | none |
| residue | x mod 2 | D2 | -7.64e-06 | -0.59 | -0.19 | +0.0013 | none |
| multiple | x(2R) mod 8 | D2 | -1.96e-05 | -0.59 | -1.08 | +0.0004 | none |
| integer | p-x is 64-smooth | D3 | -7.76e-06 | -0.60 | -0.35 | -0.0007 | none |
| twist-frobenius | legendre x(tR) | D3 | -2.06e-06 | -0.61 | -0.60 | +0.0006 | none |
| isogeny | legendre x(phi_13 R) | D3 | -7.65e-06 | -0.61 | 0.00 | +0.0000 | none |
| integer | x is prime | D3 | -7.89e-06 | -0.61 | -0.51 | -0.0007 | none |
| twist-frobenius | twist abscissa x*d mod 2 | D2 | -7.23e-06 | -0.61 | -0.74 | -0.0001 | none |
| isogeny | x(phi_7 R) mod 2 | D3 | -6.72e-06 | -0.62 | -0.44 | -0.0012 | none |
| integer | x+1 is 64-smooth | D2 | -7.27e-06 | -0.62 | 0.94 | +0.0014 | none |
| rational | min |b x mod p| for b <= 64 | D2 | -2.15e-05 | -0.63 | -0.28 | -0.0009 | none |
| residue | y mod 2 | D2 | -6.85e-06 | -0.63 | -0.33 | -0.0011 | none |
| twist-frobenius | twist abscissa x*d size | D3 | -2.23e-05 | -0.64 | 3.61 | -0.0050 | none |
| character | legendre(x +2) | D3 | -7.20e-06 | -0.64 | -0.68 | -0.0012 | none |
| padic | smart lift diff mod 2 | D3 | -3.20e-06 | -0.64 | -0.40 | +0.0004 | none |
| isogeny | legendre x(phi_7 R) | D2 | 4.42e-06 | -0.65 | -0.85 | +0.0002 | none |
| integer | x+1 is 256-smooth | D3 | -7.84e-06 | -0.66 | -0.71 | -0.0005 | none |
| residue | y mod 2 | D3 | -7.52e-06 | -0.66 | -0.61 | +0.0009 | none |
| integer | x+1 is 1024-smooth | D3 | -7.84e-06 | -0.67 | -0.74 | -0.0002 | none |
| character | legendre(x^2 + a) | D3 | -3.24e-06 | -0.67 | -0.66 | +0.0008 | none |
| isogeny | y(phi_7 R) mod 2 | D3 | -7.82e-06 | -0.68 | -0.59 | +0.0007 | none |
| integer | omega(x): distinct prime factors | D3 | -1.17e-05 | -0.70 | -1.26 | -0.0021 | none |
| character | legendre(x +3) | D3 | -4.06e-06 | -0.70 | 0.52 | -0.0024 | none |
| character | legendre(x +1) | D3 | -7.57e-06 | -0.71 | -0.72 | -0.0004 | none |
| integer | x = a^2 + ab + b^2 over Z | D2 | -7.65e-06 | -0.71 | -0.78 | -0.0002 | none |
| integer | 2-adic valuation of x + 1 | D3 | -7.75e-06 | -0.76 | 0.30 | +0.0009 | none |
| isogeny | x(phi_7 R) mod 4 | D3 | -1.50e-05 | -0.76 | -0.79 | +0.0018 | none |
| multiple | x(2R) size | D2 | -2.63e-05 | -0.78 | 1.53 | -0.0023 | none |
| character | legendre(x -1) | D2 | -7.62e-06 | -0.80 | -0.89 | +0.0004 | none |
| character | legendre(x +0) | D2 | 3.83e-06 | -0.80 | -0.67 | -0.0007 | none |
| rational | max partial quotient of x/p | D3 | -2.64e-05 | -0.80 | 1.41 | -0.0014 | none |
| isogeny | y(phi_13 R) mod 2 | D2 | -7.92e-06 | -0.81 | 0.00 | +0.0000 | none |
| rational | continued fraction length of x/p | D3 | -1.97e-05 | -0.81 | 3.82 | -0.0016 | none |
| integer | 2-adic valuation of p - x | D3 | -2.51e-05 | -0.83 | 0.25 | -0.0023 | none |
| padic | smart lift x+p mod 3 | D2 | -1.30e-05 | -0.84 | -0.95 | +0.0006 | none |
| character | legendre(x +0) | D3 | -5.54e-06 | -0.84 | 2.65 | +0.0039 | none |
| lattice | ratrec2: log2 lambda2/lambda1 | D2 | -2.80e-05 | -0.85 | -1.11 | -0.0012 | none |
| twist-frobenius | x(tR) mod 4 | D3 | -1.61e-05 | -0.86 | 0.96 | -0.0025 | none |
| multiple | x(3R) size | D3 | -2.70e-05 | -0.88 | 1.31 | -0.0016 | none |
| isogeny | x(phi_13 R) mod 3 | D3 | -1.42e-05 | -0.90 | 0.00 | +0.0000 | none |
| integer | bit length of largest prime factor of x+1 | D3 | -3.44e-05 | -0.93 | -0.11 | -0.0011 | none |
| twist-frobenius | x(tR) mod 3 | D3 | -1.33e-05 | -0.96 | -1.14 | -0.0006 | none |
| size | x size | D2 | -3.26e-05 | -1.03 | 3.73 | -0.0028 | none |
| character | quartic character of x | D2 | -7.96e-06 | -1.04 | -0.17 | +0.0000 | none |
| character | quartic character of x | D3 | -1.38e-05 | -1.06 | 0.81 | +0.0000 | none |
| padic | smart lift x mod 3 | D3 | -1.18e-05 | -1.07 | -0.78 | -0.0014 | none |
| twist-frobenius | x(tR) size | D2 | -4.01e-05 | -1.15 | -0.75 | -0.0013 | none |
| twist-frobenius | x(tR) mod 8 | D3 | -3.36e-05 | -1.16 | 0.27 | -0.0008 | none |
| padic | smart lift x size | D3 | -3.42e-05 | -1.18 | 0.20 | -0.0023 | none |
| integer | bit length of largest prime factor of x+1 | D2 | -4.33e-05 | -1.22 | -0.20 | +0.0004 | none |
| multiple | x(3R) size | D2 | -4.45e-05 | -1.25 | 3.90 | +0.0020 | none |
| residue | x mod 5 | D2 | -2.97e-05 | -1.29 | -0.46 | +0.0023 | none |
| padic | smart lift diff size | D2 | -3.72e-05 | -1.56 | -1.13 | -0.0001 | none |
| residue | x mod 13 | D2 | -6.84e-05 | -2.09 | -0.45 | +0.0003 | none |
